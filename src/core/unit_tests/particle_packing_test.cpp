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

#define BOOST_TEST_MODULE "Ghost particle packing test"
#define BOOST_TEST_DYN_LINK

#include <boost/test/unit_test.hpp>

#include <config/config.hpp>

#include "KokkosGlobalConfig.hpp"
#include "ParticleStoreTestFixture.hpp"

#include "BondList.hpp"
#include "BoxGeometry.hpp"
#include "Particle.hpp"
#include "cell_system/Cell.hpp"
#include "ghost_cell_fixture.hpp"
#include "ghosts.hpp"
#include "ghosts/particle_packing.hpp"

#include <utils/Vector.hpp>
#include <utils/quaternion.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <vector>

BOOST_TEST_GLOBAL_CONFIGURATION(KokkosGlobalConfig);

using namespace GhostComm;

namespace {
/** Two local cells of three particles each, some of which leave the box after
 *  the shift, and two ghost cells of the same sizes that receive them. */
struct ShiftFixture {
  BoxGeometry box;
  GhostTest::CellFixture cells{{3u, 3u, 3u, 3u}, 2u};
  std::array<Cell *, 2> local_cells{{cells.ptr(0u), cells.ptr(1u)}};
  std::array<Cell *, 2> ghost_cells{{cells.ptr(2u), cells.ptr(3u)}};
  Utils::Vector3d const shift{10., 0., -10.};

  ShiftFixture() {
    box.set_length({10., 10., 10.});
    int id = 0;
    for (std::size_t c = 0u; c < local_cells.size(); ++c) {
      for (std::size_t i = 0u; i < 3u; ++i, ++id) {
        auto p = cells.particle(c, i);
        p.id() = id;
        p.pos() = Utils::Vector3d{0.5 + 3. * static_cast<double>(i),
                                  9.5 - 0.7 * id, 0.1 * id};
        p.image_box() = Utils::Vector3i{id, -id, 2 * id};
#ifdef ESPRESSO_BOND_CONSTRAINT
        p.pos_last_time_step() =
            Utils::Vector3d(p.pos()) - Utils::Vector3d{0.01, 0.02, 0.03};
#endif
      }
    }
  }
};
} // namespace

BOOST_AUTO_TEST_CASE(transmit_size) {
  BoxGeometry box;
  auto const pos_size = sizeof(Utils::Vector3d) + sizeof(Utils::Vector3i);
  BOOST_CHECK_EQUAL(calc_transmit_size(box, GHOSTTRANS_POSITION), pos_size);
  // bonds go to a separate buffer
  BOOST_CHECK_EQUAL(
      calc_transmit_size(box, GHOSTTRANS_POSITION | GHOSTTRANS_BONDS),
      pos_size);
  BOOST_CHECK_EQUAL(
      calc_transmit_size(box, GHOSTTRANS_POSITION | GHOSTTRANS_MOMENTUM),
      calc_transmit_size(box, GHOSTTRANS_POSITION) +
          calc_transmit_size(box, GHOSTTRANS_MOMENTUM));
#ifdef ESPRESSO_BOND_CONSTRAINT
  BOOST_CHECK_EQUAL(
      calc_transmit_size(box, GHOSTTRANS_POSITION | GHOSTTRANS_POS_LAST),
      pos_size + sizeof(Utils::Vector3d));
#endif
  ShiftFixture f;
  BOOST_CHECK_EQUAL(
      calc_transmit_size(f.local_cells, f.box, GHOSTTRANS_POSITION),
      6u * pos_size);
  BOOST_CHECK_EQUAL(
      calc_transmit_size(f.local_cells, f.box, GHOSTTRANS_PARTNUM),
      2u * sizeof(unsigned int));
  for (auto const parts : {GHOSTTRANS_POSITION, GHOSTTRANS_PARTNUM}) {
    CommBuf buf;
    pack_cells(buf, f.local_cells, f.shift, f.box, parts);
    BOOST_CHECK_EQUAL(buf.size(),
                      calc_transmit_size(f.local_cells, f.box, parts));
  }
}

/* The receiver sees the shifted, folded position and image box. */
BOOST_AUTO_TEST_CASE(position_round_trip) {
  ShiftFixture f;
  std::vector<unsigned> const data_parts{
      GHOSTTRANS_POSITION,
#ifdef ESPRESSO_BOND_CONSTRAINT
      GHOSTTRANS_POSITION | GHOSTTRANS_POS_LAST,
#endif
  };
  for (auto const parts : data_parts) {
    CommBuf buf;
    pack_cells(buf, f.local_cells, f.shift, f.box, parts);
    unpack_cells(buf, f.ghost_cells, f.box, parts);
    for (std::size_t c = 0u; c < f.local_cells.size(); ++c) {
      for (std::size_t i = 0u; i < 3u; ++i) {
        auto const src = f.cells.particle(c, i);
        auto const dst = f.cells.particle(c + f.local_cells.size(), i);
        Utils::Vector3d pos = Utils::Vector3d(src.pos()) + f.shift;
        Utils::Vector3i img = src.image_box();
        f.box.fold_position(pos, img);
        BOOST_CHECK_EQUAL(Utils::Vector3d(dst.pos()), pos);
        BOOST_CHECK_EQUAL(Utils::Vector3i(dst.image_box()), img);
#ifdef ESPRESSO_BOND_CONSTRAINT
        if (parts & GHOSTTRANS_POS_LAST) {
          // sent unshifted
          BOOST_CHECK_EQUAL(Utils::Vector3d(dst.pos_last_time_step()),
                            Utils::Vector3d(src.pos_last_time_step()));
        } else {
          BOOST_CHECK_EQUAL(Utils::Vector3d(dst.pos_last_time_step()),
                            Utils::Vector3d{});
        }
#endif
      }
    }
  }
}

namespace {
/** Give every field a value that differs from the new-particle default. */
void populate(Particle &p) {
  p.id() = 5;
  p.mol_id() = 6;
  p.type() = 7;
  p.propagation() = 8;
  p.pos() = Utils::Vector3d{0.1, 0.2, 0.3};
  p.image_box() = Utils::Vector3i{1, -2, 3};
  p.v() = Utils::Vector3d{1., 2., 3.};
  p.force() = Utils::Vector3d{4., 5., 6.};
#ifdef ESPRESSO_ROTATION
  p.rotation() = 0b101u;
  p.quat() = Utils::Quaternion<double>{{0.5, 0.5, -0.5, 0.5}};
  p.omega() = Utils::Vector3d{7., 8., 9.};
  p.torque() = Utils::Vector3d{10., 11., 12.};
#endif
#ifdef ESPRESSO_ROTATIONAL_INERTIA
  p.rinertia() = Utils::Vector3d{1.5, 2.5, 3.5};
#endif
#ifdef ESPRESSO_MASS
  p.mass() = 2.5;
#endif
#ifdef ESPRESSO_ELECTROSTATICS
  p.q() = -1.5;
#endif
#ifdef ESPRESSO_DIPOLES
  p.dipm() = 0.75;
#endif
#ifdef ESPRESSO_LB_ELECTROHYDRODYNAMICS
  p.mu_E() = Utils::Vector3d{-1., -2., -3.};
#endif
#ifdef ESPRESSO_VIRTUAL_SITES_RELATIVE
  p.vs_relative().to_particle_id = 3;
  p.vs_relative().distance = 0.25;
#endif
#ifdef ESPRESSO_THERMOSTAT_PER_PARTICLE
#ifdef ESPRESSO_PARTICLE_ANISOTROPY
  p.gamma() = Utils::Vector3d{2., 3., 4.};
#ifdef ESPRESSO_ROTATION
  p.gamma_rot() = Utils::Vector3d{5., 6., 7.};
#endif
#else
  p.gamma() = 2.;
#ifdef ESPRESSO_ROTATION
  p.gamma_rot() = 5.;
#endif
#endif
#endif
#ifdef ESPRESSO_EXTERNAL_FORCES
  p.fixed() = 0b010u;
  p.ext_force() = Utils::Vector3d{-4., -5., -6.};
#ifdef ESPRESSO_ROTATION
  p.ext_torque() = Utils::Vector3d{-7., -8., -9.};
#endif
#endif
#ifdef ESPRESSO_ENGINE
  p.swimming().f_swim = 1.25;
  p.swimming().swimming = true;
  p.swimming().is_engine_force_on_fluid = true;
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
  p.pos_last_time_step() = Utils::Vector3d{0.4, 0.5, 0.6};
  p.rattle_correction() = Utils::Vector3d{0.01, 0.02, 0.03};
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  p.dip_fld() = Utils::Vector3d{0.7, 0.8, 0.9};
#endif
  auto const partners = std::array<int, 2>{{1, 2}};
  p.bonds().insert(BondView{0, partners});
}

/** Pack @p cell into a buffer whose bytes start out as @p fill. */
CommBuf pack_prefilled(Cell &cell, BoxGeometry const &box, unsigned flags,
                       char fill) {
  std::array<Cell *, 1> cells{{&cell}};
  CommBuf buf;
  buf.resize(calc_transmit_size(box, flags));
  std::fill(buf.data(), buf.data() + buf.size(), fill);
  pack_cells(buf, cells, Utils::Vector3d{}, box, flags);
  return buf;
}
} // namespace

// For every combination of data parts, packing a one-particle cell fills
// exactly calc_transmit_size() bytes: bytes the serializer leaves unwritten
// keep the prefill pattern, which differs between the two buffers. Builds
// with assertions also check bytes_written() and bytes_read() in
// pack_cells() and unpack_cells().
BOOST_AUTO_TEST_CASE(transmit_size_matches_packed_bytes) {
  BoxGeometry box;
  ParticleStoreTestFixture fixture{2u};
  auto source = fixture.make();
  populate(source);
  fixture.make(); // target row, default values
  Cell source_cell;
  source_cell.set_store(fixture.store);
  source_cell.set_range(0u, 1u);
  Cell target_cell;
  target_cell.set_store(fixture.store);
  target_cell.set_range(1u, 1u);
  std::array<Cell *, 1> target_cells{{&target_cell}};

  auto constexpr flags_all = GHOSTTRANS_ALL & ~GHOSTTRANS_PARTNUM;
  for (unsigned flags = 0u; flags <= flags_all; ++flags) {
    if ((flags & ~flags_all) != 0u) {
      continue;
    }
#ifdef ESPRESSO_BOND_CONSTRAINT
    if ((flags & GHOSTTRANS_POS_LAST) and not(flags & GHOSTTRANS_POSITION)) {
      continue;
    }
#endif
    BOOST_TEST_CONTEXT("data parts " << flags) {
      auto const size = calc_transmit_size(box, flags);
      auto sent = pack_prefilled(source_cell, box, flags, '\xAA');
      BOOST_REQUIRE_EQUAL(sent.size(), size);
      auto const sent_bytes =
          std::vector<char>(sent.data(), sent.data() + size);
      auto const sent_bonds = sent.bonds();
      unpack_cells(sent, target_cells, box, flags);
      auto echoed = pack_prefilled(target_cell, box, flags, '\x55');
      BOOST_REQUIRE_EQUAL(echoed.size(), size);
      BOOST_CHECK(std::ranges::equal(sent_bytes,
                                     std::span(echoed.data(), echoed.size())));
      BOOST_CHECK(sent_bonds == echoed.bonds());
    }
  }
}
