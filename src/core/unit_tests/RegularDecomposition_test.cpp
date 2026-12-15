/*
 * Copyright (C) 2026 The ESPResSo project
 *
 * This file is part of ESPResSo.
 *
 * ESPResSo is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * ESPResSo is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#define BOOST_TEST_MODULE RegularDecomposition test
#define BOOST_TEST_DYN_LINK

#include <boost/test/unit_test.hpp>

#include "EspressoCoreGlobalConfig.hpp"

#include "BoxGeometry.hpp"
#include "LocalBox.hpp"
#include "Particle.hpp"
#include "cell_system/Cell.hpp"
#include "cell_system/CellParticleStorage.hpp"
#include "cell_system/MigrationStaging.hpp"
#include "cell_system/RegularDecomposition.hpp"
#include "communication.hpp"
#include "particle_store/ParticleStore.hpp"

#include <utils/Vector.hpp>
#include <utils/index.hpp>
#include <utils/mpi/gather_buffer.hpp>

#include <boost/mpi.hpp>
#include <boost/mpi/collectives.hpp>
#include <boost/serialization/vector.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <utility>
#include <vector>

BOOST_TEST_GLOBAL_FIXTURE(EspressoCoreGlobalConfig);

/* Red/black balance of the cell pairing: on a fully periodic global cell grid
 * with at least three cells per direction, every cell owns (red) exactly half
 * of its 26 neighbor cells, also across the periodic boundaries, and every
 * pair of neighboring cells is owned by exactly one of its two cells, on one
 * or several MPI ranks. */
BOOST_AUTO_TEST_CASE(red_black_balance) {
  auto const &node_grid = ::communicator.node_grid;
  ::communicator.set_node_grid(node_grid);
  // cells of size 1 (= interaction range), ceil(4 / node_grid) cells per
  // rank and direction: a 4x4x4 global cell grid on 1, 2 and 4 ranks per
  // direction, 6 cells per direction on 3 ranks
  Utils::Vector3i local_cells_per_dir;
  Utils::Vector3d box_l;
  for (auto i : {0u, 1u, 2u}) {
    local_cells_per_dir[i] = (4 + node_grid[i] - 1) / node_grid[i];
    box_l[i] = node_grid[i] * local_cells_per_dir[i];
  }
  BoxGeometry box;
  box.set_length(box_l);
  for (auto i : {0u, 1u, 2u}) {
    box.set_periodic(i, true);
  }
  auto const local_box = LocalBox::make_regular_decomposition(
      box.length(), ::communicator.calc_node_index(), node_grid);
  RegularDecomposition dd{::communicator.comm, 1., box, local_box,
                          std::nullopt};

  Utils::Vector3i global_grid;
  for (auto i : {0u, 1u, 2u}) {
    global_grid[i] = dd.cell_grid[i] * node_grid[i];
    BOOST_REQUIRE_EQUAL(dd.cell_grid[i], local_cells_per_dir[i]);
    BOOST_REQUIRE_GE(global_grid[i], 3);
  }
  auto const n_cells_global = global_grid[0] * global_grid[1] * global_grid[2];

  // folded global linear index of a cell (local or ghost) of this rank
  auto const global_index = [&](Cell const *cell) {
    auto const idx = static_cast<int>(cell - dd.cells.data());
    BOOST_REQUIRE(idx >= 0 and idx < static_cast<int>(dd.cells.size()));
    Utils::Vector3i const ghost_pos{
        idx % dd.ghost_cell_grid[0],
        (idx / dd.ghost_cell_grid[0]) % dd.ghost_cell_grid[1],
        idx / (dd.ghost_cell_grid[0] * dd.ghost_cell_grid[1])};
    Utils::Vector3i pos;
    for (auto i : {0u, 1u, 2u}) {
      pos[i] = (ghost_pos[i] - 1 + dd.cell_offset[i] + global_grid[i]) %
               global_grid[i];
    }
    return Utils::get_linear_index(pos, global_grid);
  };

  // unordered pairs as (smaller, larger) global index, flattened
  std::vector<int> local_pairs;
  for (auto cell : dd.local_cells()) {
    BOOST_CHECK_EQUAL(cell->neighbors().red().size(), 13u);
    BOOST_CHECK_EQUAL(cell->neighbors().black().size(), 13u);
    auto const ind1 = global_index(cell);
    for (auto neighbor : cell->neighbors().red()) {
      auto const ind2 = global_index(neighbor);
      BOOST_CHECK_NE(ind1, ind2);
      local_pairs.emplace_back(std::min(ind1, ind2));
      local_pairs.emplace_back(std::max(ind1, ind2));
    }
  }

  Utils::Mpi::gather_buffer(local_pairs, ::communicator.comm);
  if (::communicator.comm.rank() == 0) {
    std::map<std::pair<int, int>, int> counts;
    for (std::size_t k = 0; k < local_pairs.size(); k += 2) {
      ++counts[{local_pairs[k], local_pairs[k + 1]}];
    }
    // 13 pairs per cell (26 neighbors, each pair counted once), every pair
    // occurs exactly once
    BOOST_CHECK_EQUAL(counts.size(),
                      static_cast<std::size_t>(13 * n_cells_global));
    BOOST_CHECK(std::ranges::all_of(
        counts, [](auto const &kv) { return kv.second == 1; }));
  }
}

namespace {
/* Rebuild @p store from the local cells: per cell in cell order, the
 * surviving committed rows, then the staged rows. */
void commit_cells(RegularDecomposition &dd, ParticleStore &store) {
  std::size_t n_rows = 0u;
  for (auto cell : dd.local_cells()) {
    n_rows += cell->rows().size() + cell->staged().size();
  }
  ParticleStore next{};
  next.allocate_rows(n_rows, 0u);
  std::size_t row = 0u;
  for (auto cell : dd.local_cells()) {
    auto const offset = row;
    for (int const live_row : cell->rows()) {
      next.copy_row(store, live_row, static_cast<int>(row++));
    }
    for (auto const &staged : cell->staged()) {
      next.copy_row(*staged.source_store, staged.source_row,
                    static_cast<int>(row++));
    }
    cell->set_range(offset, row - offset);
    cell->staged().clear();
  }
  store = std::move(next);
}
} // namespace

/* The local resort stages the moved particles in the serial order: cells in
 * order, rows in order. After the commit, every particle is in the cell of
 * its position and the pending-removed particles are gone. */
BOOST_AUTO_TEST_CASE(resort_moves_match_serial_order) {
  auto const &comm = ::communicator.comm;
  auto const &node_grid = ::communicator.node_grid;
  ::communicator.set_node_grid(node_grid);
  // cells of size 1, a 4x4x4 local cell grid on every rank
  BoxGeometry box;
  box.set_length(4. * Utils::Vector3d(node_grid));
  for (auto i : {0u, 1u, 2u}) {
    box.set_periodic(i, true);
  }
  auto const local_box = LocalBox::make_regular_decomposition(
      box.length(), ::communicator.calc_node_index(), node_grid);
  RegularDecomposition dd{comm, 1., box, local_box, std::nullopt};
  for (auto i : {0u, 1u, 2u}) {
    BOOST_REQUIRE_EQUAL(dd.cell_grid[i], 4);
  }

  constexpr int n_part = 2000;
  constexpr int n_removed = 5;
  auto const id_offset = comm.rank() * n_part;
  std::mt19937 rng(42u + static_cast<unsigned>(comm.rank()));
  std::uniform_real_distribution<double> unit(0., 1.);

  ParticleStore store{};
  for (auto &cell : dd.cells) {
    cell.set_store(store);
  }

  // Sort randomly placed particles into their cells.
  {
    ParticleStore source{};
    source.allocate_rows(n_part, 0u);
    for (int row = 0; row < n_part; ++row) {
      source.seed_default_row(row);
      source.id(row) = id_offset + row;
      Utils::Vector3d pos;
      for (auto i : {0u, 1u, 2u}) {
        pos[i] = local_box.my_left()[i] + unit(rng) * local_box.length()[i];
      }
      source.position_reference(row) = pos;
      auto cell = dd.particle_to_cell(source.make_view(row));
      BOOST_REQUIRE(cell != nullptr);
      CellParticleStorage::insert_staged_row(*cell, source, row);
    }
    commit_cells(dd, store);
  }

  // Displace 20 % of the particles by up to one cell size.
  for (int row = 0; row < n_part; ++row) {
    if (unit(rng) < 0.2) {
      Utils::Vector3d pos = store.position_value(row);
      for (auto i : {0u, 1u, 2u}) {
        pos[i] += (2. * unit(rng) - 1.) * dd.cell_size[i];
      }
      store.position_reference(row) = pos;
    }
  }
  std::set<int> removed_ids;
  while (removed_ids.size() < n_removed) {
    auto const row = static_cast<int>(unit(rng) * n_part) % n_part;
    store.mark_pending_removal(row);
    removed_ids.insert(store.id(row));
  }

  // Serial reference walk: the cell index of each folded position.
  auto const reference_cell_index = [&](Utils::Vector3d pos) {
    Utils::Vector3i image_box{};
    box.fold_position(pos, image_box);
    Utils::Vector3i cpos;
    for (auto i : {0u, 1u, 2u}) {
      cpos[i] = static_cast<int>(std::floor(pos[i] * dd.inv_cell_size[i])) + 1 -
                dd.cell_offset[i];
      if (cpos[i] < 1 or cpos[i] > dd.cell_grid[i]) {
        return -1;
      }
    }
    return Utils::get_linear_index(cpos, dd.ghost_cell_grid);
  };
  // Every moved particle, local target or not, takes the next staging row.
  std::map<Cell const *, std::vector<int>> expected_staged_ids;
  std::map<int, int> expected_staging_row;
  std::map<int, int> live_row_of_id;
  for (auto cell : dd.local_cells()) {
    auto const cell_index = static_cast<int>(cell - dd.cells.data());
    for (int const row : cell->rows()) {
      auto const target = reference_cell_index(store.position_value(row));
      if (target != cell_index) {
        auto const id = store.id(row);
        auto const staging_row = static_cast<int>(expected_staging_row.size());
        expected_staging_row[id] = staging_row;
        live_row_of_id[id] = row;
      }
      if (target >= 0 and target != cell_index) {
        expected_staged_ids[&dd.cells.at(static_cast<std::size_t>(target))]
            .push_back(store.id(row));
      }
    }
  }

  BOOST_REQUIRE_GT(expected_staged_ids.size(), 1u);
  // More movers than threads, spread over many cells.
  BOOST_REQUIRE_GT(expected_staging_row.size(), 200u);

  ParticleStore staging_store{};
  staging_store.allocate_rows(4u * n_part, 0u);
  int staging_next_row = 0;
  MigrationStaging staging;
  staging.store = &staging_store;
  staging.stage_row = [&](int live_row) {
    staging_store.copy_row(store, live_row, staging_next_row);
    return staging_next_row++;
  };
  staging.reserve_rows = [&](int count) {
    auto const first_row = staging_next_row;
    staging_next_row += count;
    BOOST_REQUIRE_LE(staging_next_row, 4 * n_part);
    return first_row;
  };

  dd.resort(false, staging);

  // Each moved row is pending-removed and copied, with its folded position,
  // into the staging row of its place in the serial order.
  for (auto const &[id, live_row] : live_row_of_id) {
    BOOST_CHECK(store.is_pending_removal(live_row));
    auto const staging_row = expected_staging_row.at(id);
    BOOST_REQUIRE_EQUAL(staging_store.id(staging_row), id);
    BOOST_CHECK(staging_store.position_value(staging_row) ==
                store.position_value(live_row));
    BOOST_CHECK(staging_store.image_box_value(staging_row) ==
                store.image_box_value(live_row));
  }

  // Staged particles of this rank, in staging order; particles received from
  // other ranks are staged after them.
  for (auto cell : dd.local_cells()) {
    std::vector<int> staged_ids;
    for (auto const &staged : cell->staged()) {
      BOOST_REQUIRE(staged.source_store == &staging_store);
      auto const id = staging_store.id(staged.source_row);
      if (id >= id_offset and id < id_offset + n_part) {
        staged_ids.push_back(id);
        BOOST_CHECK_EQUAL(staged.source_row, expected_staging_row.at(id));
      }
    }
    auto const &expected = expected_staged_ids[cell];
    BOOST_CHECK_EQUAL_COLLECTIONS(staged_ids.begin(), staged_ids.end(),
                                  expected.begin(), expected.end());
  }

  commit_cells(dd, store);

  std::size_t n_local = 0u;
  for (auto cell : dd.local_cells()) {
    for (int const row : cell->rows()) {
      ++n_local;
      BOOST_CHECK(dd.particle_to_cell(store.make_view(row)) == cell);
    }
  }
  std::vector<int> all_removed_ids(removed_ids.begin(), removed_ids.end());
  Utils::Mpi::gather_buffer(all_removed_ids, comm);
  boost::mpi::broadcast(comm, all_removed_ids, 0);
  std::set<int> const all_removed(all_removed_ids.begin(),
                                  all_removed_ids.end());
  BOOST_REQUIRE_EQUAL(all_removed.size(),
                      static_cast<std::size_t>(comm.size() * n_removed));
  for (auto cell : dd.local_cells()) {
    for (int const row : cell->rows()) {
      BOOST_CHECK(not all_removed.contains(store.id(row)));
    }
  }
  auto const n_total =
      boost::mpi::all_reduce(comm, n_local, std::plus<std::size_t>());
  BOOST_CHECK_EQUAL(n_total, static_cast<std::size_t>(comm.size()) *
                                 static_cast<std::size_t>(n_part - n_removed));
}
