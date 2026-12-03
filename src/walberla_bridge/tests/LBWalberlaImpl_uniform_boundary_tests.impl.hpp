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

/*
 * The uniform-velocity boundary sweep must give the same populations,
 * velocities and boundary forces as the per-link sweep, bit for bit.
 * Every test runs a fluid that may select the uniform sweep next to a
 * reference fluid that always runs the per-link sweep.
 */

#define BOOST_TEST_MODULE "LB uniform boundary sweep"
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_NO_MAIN

#if defined(__NVCC__)
// Fix for https://i10git.cs.fau.de/walberla/walberla/-/issues/244
#pragma nv_diagnostic push
#pragma nv_diag_suppress 554 // unreachable conversion operator
#endif

#include <boost/test/unit_test.hpp>

#include "../src/BoundaryHandling.hpp"
#include "../src/lattice_boltzmann/LBWalberlaImpl.hpp"

#include <walberla_bridge/Architecture.hpp>
#include <walberla_bridge/LatticeWalberla.hpp>

#include <utils/Vector.hpp>

#include <boost/mpi/collectives/all_reduce.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpl/list.hpp>

#include <mpi.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static Utils::Vector3i mpi_shape;

namespace {

using walberla::BoundaryKernelPolicy;

auto constexpr n_steps = 15;
auto const grid_size = Utils::Vector3i{{10, 8, 12}};

template <typename FT, lbmpy::Arch Architecture>
using Fluid = walberla::LBWalberlaImpl<FT, Architecture>;

template <typename FT, lbmpy::Arch Architecture>
std::shared_ptr<Fluid<FT, Architecture>>
make_fluid(std::shared_ptr<LatticeWalberla> const &lattice,
           BoundaryKernelPolicy policy, double kT) {
  auto fluid = std::make_shared<Fluid<FT, Architecture>>(lattice, 1.2, 1.0);
  fluid->set_collision_model(kT, 7u);
  fluid->set_external_force({2e-4, -1e-4, 5e-5});
  fluid->set_boundary_kernel_policy(policy);
  fluid->ghost_communication();
  return fluid;
}

Utils::Vector3i flat_index_to_node(std::size_t index);

/**
 * Porous walls: random solid nodes, about 40 % of the lattice.
 * With @p interior_only, nodes on the faces of the MPI subdomains are fluid,
 * so no wall value has to reach a ghost layer by communication.
 *
 * The moving walls use the interior variant: in the GPU test executables,
 * which instantiate the GPU fluids next to the library, wall values received
 * in the ghost layer are zero. This happens with the per-link sweep alone
 * and does not happen through the Python interface; the uniform sweep
 * cannot be selected where it happens, since the link values differ.
 */
std::vector<int> porous_raster(bool interior_only = false) {
  std::mt19937 rng(42u);
  std::bernoulli_distribution solid(0.4);
  std::vector<int> raster(static_cast<std::size_t>(Utils::product(grid_size)));
  for (std::size_t i = 0u; i < raster.size(); ++i) {
    raster[i] = solid(rng) ? 1 : 0;
    if (interior_only) {
      auto const node = flat_index_to_node(i);
      for (int a = 0; a < 3; ++a) {
        auto const width = grid_size[a] / mpi_shape[a];
        auto const local = node[a] % width;
        if (local == 0 or local == width - 1) {
          raster[i] = 0;
        }
      }
    }
  }
  return raster;
}

/** Nodes of the raster: all of them, or every other one. */
std::vector<int> sub_raster(std::vector<int> const &raster) {
  auto out = raster;
  for (std::size_t i = 0; i < out.size(); i += 2u) {
    out[i] = 0;
  }
  return out;
}

Utils::Vector3i flat_index_to_node(std::size_t index) {
  auto const n_z = static_cast<std::size_t>(grid_size[2]);
  auto const n_y = static_cast<std::size_t>(grid_size[1]);
  return {{static_cast<int>(index / (n_y * n_z)),
           static_cast<int>((index / n_z) % n_y),
           static_cast<int>(index % n_z)}};
}

/** Whether the uniform sweep runs on every rank. */
bool uniform_on_all_ranks(bool local) {
  return boost::mpi::all_reduce(boost::mpi::communicator(), local,
                                std::logical_and<>());
}

/** Whether the uniform sweep runs on no rank. */
bool uniform_on_no_rank(bool local) {
  return not boost::mpi::all_reduce(boost::mpi::communicator(), local,
                                    std::logical_or<>());
}

/** Bitwise comparison of two vectors, with a readable message. */
boost::test_tools::predicate_result
bitwise_equal(std::vector<double> const &val, std::vector<double> const &ref) {
  boost::test_tools::predicate_result res(true);
  if (val.size() != ref.size()) {
    res = false;
    res.message() << "size " << val.size() << " != " << ref.size();
    return res;
  }
  std::size_t n_diff = 0u;
  auto max_diff = 0.;
  for (std::size_t i = 0u; i < val.size(); ++i) {
    if (std::bit_cast<std::uint64_t>(val[i]) !=
        std::bit_cast<std::uint64_t>(ref[i])) {
      ++n_diff;
      max_diff = std::max(max_diff, std::abs(val[i] - ref[i]));
    }
  }
  if (n_diff) {
    res = false;
    res.message() << n_diff << " of " << val.size()
                  << " values differ, max |difference| " << max_diff;
  }
  return res;
}

std::vector<double> to_vector(Utils::Vector3d const &v) {
  return {v[0], v[1], v[2]};
}

/** Compare everything the boundary sweep influences. */
template <typename FluidPtr>
void check_same_state(FluidPtr const &val, FluidPtr const &ref,
                      std::vector<int> const &raster,
                      std::string const &stage) {
  BOOST_TEST_CONTEXT(stage) {
    Utils::Vector3i const lower{};
    BOOST_TEST(bitwise_equal(val->get_slice_population(lower, grid_size),
                             ref->get_slice_population(lower, grid_size)));
    BOOST_TEST(bitwise_equal(val->get_slice_velocity(lower, grid_size),
                             ref->get_slice_velocity(lower, grid_size)));
    BOOST_TEST(bitwise_equal(to_vector(val->get_boundary_force()),
                             to_vector(ref->get_boundary_force())));
    BOOST_TEST(
        bitwise_equal(to_vector(val->get_boundary_force_from_shape(raster)),
                      to_vector(ref->get_boundary_force_from_shape(raster))));
    auto const part = sub_raster(raster);
    BOOST_TEST(
        bitwise_equal(to_vector(val->get_boundary_force_from_shape(part)),
                      to_vector(ref->get_boundary_force_from_shape(part))));
    // the boundary force is not trivially zero
    auto const total =
        boost::mpi::all_reduce(boost::mpi::communicator(),
                               ref->get_boundary_force().norm(), std::plus<>());
    BOOST_TEST(total > 0.);
  }
}

template <typename FluidPtr> void integrate(FluidPtr const &fluid, int steps) {
  for (int i = 0; i < steps; ++i) {
    fluid->integrate();
  }
}

template <typename FluidPtr>
void set_walls(FluidPtr const &fluid, std::vector<int> const &raster,
               Utils::Vector3d const &velocity) {
  fluid->update_boundary_from_shape(raster, to_vector(velocity));
}

/** Set a node's boundary velocity, as the Python node interface does. */
template <typename FluidPtr>
void set_node_velocity(FluidPtr const &fluid, Utils::Vector3i const &node,
                       std::optional<Utils::Vector3d> const &velocity) {
  if (velocity) {
    fluid->set_node_velocity_at_boundary(node, *velocity);
  } else {
    fluid->remove_node_from_boundary(node);
  }
  fluid->ghost_communication();
  fluid->reallocate_ubb_field();
}

/**
 * Copy the state of @p src into @p dst the way a checkpoint does:
 * write the node states, then communicate, reallocate the boundary
 * links and recompute the derived fields.
 */
template <typename FluidPtr>
void copy_like_checkpoint(FluidPtr const &src, FluidPtr const &dst) {
  for (int i = 0; i < grid_size[0]; ++i) {
    for (int j = 0; j < grid_size[1]; ++j) {
      for (int k = 0; k < grid_size[2]; ++k) {
        auto const node = Utils::Vector3i{{i, j, k}};
        if (auto const pop = src->get_node_population(node)) {
          dst->set_node_population(node, *pop);
          dst->set_node_last_applied_force(
              node, *src->get_node_last_applied_force(node));
          if (*src->get_node_is_boundary(node)) {
            dst->set_node_velocity_at_boundary(
                node, *src->get_node_velocity_at_boundary(node));
          }
        }
      }
    }
  }
  dst->ghost_communication();
  dst->reallocate_ubb_field();
  dst->update_derived_fields();
}

/** The first boundary node with a fluid node in +x direction. */
std::optional<Utils::Vector3i>
wall_node_next_to_fluid(std::vector<int> const &raster) {
  for (std::size_t i = 0u; i < raster.size(); ++i) {
    if (raster[i] == 0) {
      continue;
    }
    auto const node = flat_index_to_node(i);
    auto neighbor = node;
    neighbor[0] = (node[0] + 1) % grid_size[0];
    auto const n_index = static_cast<std::size_t>(
        (neighbor[0] * grid_size[1] + neighbor[1]) * grid_size[2] +
        neighbor[2]);
    if (raster[n_index] == 0) {
      return node;
    }
  }
  return std::nullopt;
}

} // namespace

template <typename FT, lbmpy::Arch Architecture> struct Fixture {
  std::shared_ptr<LatticeWalberla> lattice;
  /** Walls everywhere, also across the subdomain faces. */
  std::vector<int> full_raster;
  /** Walls inside the subdomains only, for moving walls. */
  std::vector<int> interior_raster;

  Fixture()
      : lattice{std::make_shared<LatticeWalberla>(grid_size, mpi_shape,
                                                  mpi_shape, 1u)},
        full_raster{porous_raster()}, interior_raster{porous_raster(true)} {}

  auto const &raster_for(Utils::Vector3d const &velocity) const {
    return velocity == Utils::Vector3d{} ? full_raster : interior_raster;
  }

  auto fluid(BoundaryKernelPolicy policy, double kT = 0.) const {
    return make_fluid<FT, Architecture>(lattice, policy, kT);
  }

  /** Uniform and per-link sweeps agree for a uniform wall velocity. */
  void check_equivalence(Utils::Vector3d const &velocity, double kT) const {
    auto const &raster = raster_for(velocity);
    auto const uniform = fluid(BoundaryKernelPolicy::automatic, kT);
    auto const reference = fluid(BoundaryKernelPolicy::per_link, kT);
    set_walls(uniform, raster, velocity);
    set_walls(reference, raster, velocity);
    BOOST_TEST(uniform_on_all_ranks(uniform->uniform_boundary_kernel_active()));
    BOOST_TEST(uniform_on_no_rank(reference->uniform_boundary_kernel_active()));
    integrate(uniform, n_steps);
    integrate(reference, n_steps);
    check_same_state(uniform, reference, raster, "after integration");
  }

  /** The selection follows node-wise changes, both ways. */
  void check_switching() const {
    auto const &raster = interior_raster;
    auto const fluid_auto = fluid(BoundaryKernelPolicy::automatic, 1e-4);
    auto const reference = fluid(BoundaryKernelPolicy::per_link, 1e-4);
    auto const both = [&](auto const &f) {
      f(fluid_auto);
      f(reference);
    };
    auto const zero = Utils::Vector3d{};

    // walls at rest
    both([&](auto const &f) { set_walls(f, raster, zero); });
    BOOST_TEST(
        uniform_on_all_ranks(fluid_auto->uniform_boundary_kernel_active()));
    both([](auto const &f) { integrate(f, n_steps); });
    check_same_state(fluid_auto, reference, raster, "walls at rest");

    // one node moves: its rank falls back to the per-link sweep
    auto const node = wall_node_next_to_fluid(raster);
    BOOST_REQUIRE(node.has_value());
    auto const target = *node;
    auto const moving = Utils::Vector3d{{0.01, -0.005, 0.002}};
    both([&](auto const &f) { set_node_velocity(f, target, moving); });
    if (lattice->node_in_local_domain(target)) {
      BOOST_TEST(not fluid_auto->uniform_boundary_kernel_active());
    }
    BOOST_TEST(
        not uniform_on_all_ranks(fluid_auto->uniform_boundary_kernel_active()));
    both([](auto const &f) { integrate(f, n_steps); });
    check_same_state(fluid_auto, reference, raster, "one moving node");

    // the node is at rest again
    both([&](auto const &f) { set_node_velocity(f, target, zero); });
    BOOST_TEST(
        uniform_on_all_ranks(fluid_auto->uniform_boundary_kernel_active()));
    both([](auto const &f) { integrate(f, n_steps); });
    check_same_state(fluid_auto, reference, raster, "at rest again");

    // the node becomes fluid, then solid again: links change, values do not
    both([&](auto const &f) { set_node_velocity(f, target, std::nullopt); });
    BOOST_TEST(
        uniform_on_all_ranks(fluid_auto->uniform_boundary_kernel_active()));
    both([](auto const &f) { integrate(f, n_steps); });
    both([&](auto const &f) { set_node_velocity(f, target, zero); });
    both([](auto const &f) { integrate(f, n_steps); });
    check_same_state(fluid_auto, reference, raster, "node removed and added");

    // the whole domain moves uniformly: the uniform sweep runs again
    both([&](auto const &f) { set_walls(f, raster, moving); });
    BOOST_TEST(
        uniform_on_all_ranks(fluid_auto->uniform_boundary_kernel_active()));
    both([](auto const &f) { integrate(f, n_steps); });
    check_same_state(fluid_auto, reference, raster, "uniform moving walls");

    // no boundaries left
    both([](auto const &f) { f->clear_boundaries(); });
    BOOST_TEST(fluid_auto->get_boundary_force() == Utils::Vector3d{});
    both([](auto const &f) { integrate(f, n_steps); });
    Utils::Vector3i const lower{};
    BOOST_TEST(
        bitwise_equal(fluid_auto->get_slice_population(lower, grid_size),
                      reference->get_slice_population(lower, grid_size)));
  }

  /** A fluid loaded from a uniform-boundary checkpoint is uniform again. */
  void check_checkpoint(Utils::Vector3d const &velocity) const {
    auto const &raster = raster_for(velocity);
    auto const source = fluid(BoundaryKernelPolicy::automatic);
    set_walls(source, raster, velocity);
    integrate(source, n_steps);

    auto const loaded = fluid(BoundaryKernelPolicy::automatic);
    auto const reference = fluid(BoundaryKernelPolicy::per_link);
    copy_like_checkpoint(source, loaded);
    copy_like_checkpoint(source, reference);
    BOOST_TEST(uniform_on_all_ranks(loaded->uniform_boundary_kernel_active()));
    BOOST_TEST(uniform_on_no_rank(reference->uniform_boundary_kernel_active()));
    // update_derived_fields() ran the boundary sweep: same boundary forces
    check_same_state(loaded, reference, raster, "after loading");
    integrate(loaded, n_steps);
    integrate(reference, n_steps);
    check_same_state(loaded, reference, raster, "after loading and running");
  }
};

#if defined(__CUDACC__) and defined(ESPRESSO_TEST_BUILD_FOR_GPU)
auto constexpr arch = lbmpy::Arch::GPU;
#else
auto constexpr arch = lbmpy::Arch::CPU;
#endif

using test_types = boost::mpl::list<float, double>;

BOOST_AUTO_TEST_CASE_TEMPLATE(walls_at_rest, FT, test_types) {
  Fixture<FT, arch>().check_equivalence({}, 0.);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(walls_at_rest_thermalized, FT, test_types) {
  Fixture<FT, arch>().check_equivalence({}, 1e-4);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(uniform_moving_walls, FT, test_types) {
  Fixture<FT, arch>().check_equivalence({{0.01, -0.02, 0.005}}, 1e-4);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(switching, FT, test_types) {
  Fixture<FT, arch>().check_switching();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(checkpoint_walls_at_rest, FT, test_types) {
  Fixture<FT, arch>().check_checkpoint({});
}

BOOST_AUTO_TEST_CASE_TEMPLATE(checkpoint_moving_walls, FT, test_types) {
  Fixture<FT, arch>().check_checkpoint({{0.01, -0.02, 0.005}});
}

int main(int argc, char **argv) {
  int n_nodes;
  MPI_Init(&argc, &argv);
  MPI_Comm_size(MPI_COMM_WORLD, &n_nodes);
  MPI_Dims_create(n_nodes, 3, mpi_shape.data());
  walberla::mpi_init();

  auto const res = boost::unit_test::unit_test_main(init_unit_test, argc, argv);
  MPI_Finalize();
  return res;
}

#if defined(__NVCC__)
#pragma nv_diagnostic pop
#endif
