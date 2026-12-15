/*
 * Copyright (C) 2021-2026 The ESPResSo project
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

#define BOOST_TEST_MODULE EspressoSystemStandAlone test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
namespace utf = boost::unit_test;

#include "ParticleFactory.hpp"
#include "ParticleStoreTestFixture.hpp"
#include "particle_management.hpp"

#include "BondList.hpp"
#include "EspressoCoreGlobalConfig.hpp"
#include "Observable_stat.hpp"
#include "Particle.hpp"
#include "PropagationMode.hpp"
#include "accumulators/TimeSeries.hpp"
#include "actor/registration.hpp"
#include "bond_error.hpp"
#include "bonded_interactions/bonded_interaction_data.hpp"
#include "bonded_interactions/fene.hpp"
#include "bonded_interactions/harmonic.hpp"
#include "cell_system/Cell.hpp"
#include "cell_system/CellParticleStorage.hpp"
#include "cell_system/CellStructure.hpp"
#include "cell_system/CellStructureType.hpp"
#include "collision_detection/utils.hpp"
#include "communication.hpp"
#include "cuda/utils.hpp"
#include "electrostatics/coulomb.hpp"
#include "electrostatics/p3m.hpp"
#include "energy_inline.hpp"
#include "errorhandling.hpp"
#include "forces_inline.hpp"
#include "galilei/Galilei.hpp"
#include "integrate.hpp"
#include "integrators/Propagation.hpp"
#include "magnetostatics/dipoles.hpp"
#include "magnetostatics/dp3m.hpp"
#include "nonbonded_interactions/lj.hpp"
#include "nonbonded_interactions/nonbonded_interaction_data.hpp"
#include "observables/ParticleVelocities.hpp"
#include "observables/PidObservable.hpp"
#include "p3m/FFTBackendLegacy.hpp"
#include "p3m/FFTBuffersLegacy.hpp"
#include "particle_node.hpp"
#include "system/System.hpp"

#include <instrumentation/fe_trap.hpp>

#include <utils/Vector.hpp>
#include <utils/index.hpp>
#include <utils/math/int_pow.hpp>
#include <utils/math/sqr.hpp>

#include <boost/mpi.hpp>
#include <boost/mpi/collectives/all_reduce.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

namespace espresso {
// ESPResSo system instance
static std::shared_ptr<System::System> system;
} // namespace espresso

struct GlobalConfig : public EspressoCoreGlobalConfig {
  GlobalConfig() {
    ErrorHandling::init_error_handling(comm_cart);
    espresso::system = System::System::create();
    espresso::system->set_cell_structure_topology(CellStructureType::REGULAR);
    ::System::set_system(espresso::system);
  }
  ~GlobalConfig() {
    espresso::system.reset();
    ::System::reset_system();
    ErrorHandling::deinit_error_handling();
  }
};

BOOST_TEST_GLOBAL_CONFIGURATION(GlobalConfig);
BOOST_AUTO_TEST_SUITE(suite)

static void remove_translational_motion(System::System &system) {
  Galilei{}.kill_particle_motion(system, false);
}

BOOST_FIXTURE_TEST_CASE(espresso_system_stand_alone, ParticleFactory) {
  auto constexpr tol = 8. * 100. * std::numeric_limits<double>::epsilon();
  auto const comm = boost::mpi::communicator();
  auto const rank = comm.rank();
  auto const n_nodes = comm.size();
#if defined(ESPRESSO_FPE)
  auto const trap = fe_trap::make_unique_scoped();
#endif

  auto const box_l = 12.;
  auto const box_center = box_l / 2.;
  auto const time_step = 0.001;
  auto const skin = 0.4;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(time_step);
  system.cell_structure->set_verlet_skin(skin);

  // particle properties
  auto const pid1 = 9;
  auto const pid2 = 2;
  auto const pid3 = 5;
  auto const pid4 = 4;
  auto const type_a = 1;
  auto const type_b = 3;
  auto const type_c = 2;
  auto const max_type = std::max({type_a, type_b, type_c});
  system.nonbonded_ias->make_particle_type_exist(max_type);

  // we need at least 2 MPI ranks to test the communication logic, therefore
  // place particles close to the interface between different MPI domains
  auto const start_positions = std::unordered_map<int, Utils::Vector3d>{
      {pid1, {box_center - 0.1, box_center - 0.1, 1.0}},
      {pid2, {box_center + 0.1, box_center - 0.1, 1.0}},
      {pid3, {box_center + 0.1, box_center + 0.1, 1.0}},
      {pid4, {box_center - 0.1, box_center + 0.1, 1.1}}};
  create_particle(start_positions.at(pid1), pid1, type_a);
  create_particle(start_positions.at(pid2), pid2, type_b);
  create_particle(start_positions.at(pid3), pid3, type_b);
  create_particle(start_positions.at(pid4), pid4, type_c);
  if (n_nodes % 2 == 0) {
    BOOST_REQUIRE_EQUAL(get_particle_node_parallel(pid1), rank ? -1 : 0);
    BOOST_REQUIRE_GE(get_particle_node_parallel(pid2), rank ? -1 : 1);
    BOOST_REQUIRE_GE(get_particle_node_parallel(pid3), rank ? -1 : 1);
  }
  set_particle_property(pid1, &Particle::mol_id, type_a);
  set_particle_property(pid2, &Particle::mol_id, type_b);
  set_particle_property(pid3, &Particle::mol_id, type_b);

  auto const reset_particle_positions = [&start_positions]() {
    for (auto const &[pid, pos] : start_positions) {
      set_particle_pos(pid, pos);
    }
  };

  // check observables
  {
    auto const pid5 = 10;
    auto const pids = std::vector<int>{pid2, pid3, pid1, pid5};
    Observables::ParticleReferenceRange particle_range{};
    // get_local_particle returns by-value views; keep them in a reserved
    // buffer.
    std::vector<Particle> owned_views;
    owned_views.reserve(pids.size());
    for (int pid : pids) {
      if (auto const p = system.cell_structure->get_local_particle(pid)) {
        owned_views.emplace_back(*p);
        particle_range.emplace_back(owned_views.back());
      }
    }
    // Attach this hand-made particle to a standalone store that outlives the
    // particle_range.
    ParticleStoreTestFixture fx;
    auto p = fx.make();
    p.id() = pid5;
    p.pos() = {1., 1., 1.};
    p.image_box() = {1, -1, 0};
    if (rank == 0) {
      particle_range.emplace_back(p);
    }
    for (auto const use_folded_positions : {true, false}) {
      auto const vec = Observables::detail::get_all_particle_positions(
          comm, particle_range, pids, {}, use_folded_positions);
      if (rank == 0) {
        BOOST_CHECK_EQUAL(vec.size(), 4ul);
        for (std::size_t i = 0ul; i < pids.size(); ++i) {
          Utils::Vector3d dist{};
          if (pids[i] == pid5) {
            dist = Utils::Vector3d(p.pos()) - vec[i];
            if (not use_folded_positions) {
              dist += Utils::Vector3i(p.image_box()) * box_l;
            }
          } else {
            dist = start_positions.at(pids[i]) - vec[i];
          }
          BOOST_CHECK_LE(dist.norm(), tol);
        }
      } else {
        BOOST_CHECK_EQUAL(vec.size(), 0ul);
      }
    }
  }

  // check accumulators
  if (n_nodes == 1) {
    auto const pids = std::vector<int>{pid2};
    auto obs = std::make_shared<Observables::ParticleVelocities>(pids);
    auto acc = Accumulators::TimeSeries(&system, 1, obs);

    auto const obs_shape = obs->shape();
    auto const ref_shape = std::vector<std::size_t>{pids.size(), 3u};
    BOOST_REQUIRE_EQUAL_COLLECTIONS(obs_shape.begin(), obs_shape.end(),
                                    ref_shape.begin(), ref_shape.end());

    remove_translational_motion(system);
    for (int i = 0; i < 5; ++i) {
      set_particle_v(pid2, {static_cast<double>(i), 0., 0.});

      acc.update(comm);
      auto const time_series = acc.time_series();
      BOOST_REQUIRE_EQUAL(time_series.size(), i + 1);

      auto const acc_value = time_series.back();
      auto const obs_value = (*obs)(comm);
      auto const &p = get_particle_data(pid2);
      BOOST_TEST(obs_value == p.v(), boost::test_tools::per_element());
      BOOST_TEST(acc_value == p.v(), boost::test_tools::per_element());
    }
  }

  // check kinetic energy
  {
    remove_translational_motion(system);
    for (int i = 0; i < 5; ++i) {
      set_particle_v(pid2, {static_cast<double>(i), 0., 0.});
      auto const &obs_energy = system.calculate_energy();
      auto const p_opt = copy_particle_to_head_node(comm, system, pid2);
      if (rank == 0) {
        auto const &p = *p_opt;
        auto const kinetic_energy = 0.5 * p.mass() * p.v().norm2();
        BOOST_CHECK_CLOSE(obs_energy.kinetic_lin[0], kinetic_energy, tol);
      }
    }
  }

  // check electrostatics
#ifdef ESPRESSO_P3M
  {
    // add charges
    set_particle_property(pid1, &Particle::q, +0.5);
    set_particle_property(pid2, &Particle::q, -0.5);

    // set up P3M
    auto const prefactor = 2.;
    auto tuning = TuningParameters{1, {std::nullopt, std::nullopt}, false};
    auto p3m = P3MParameters{false,
                             0.0,
                             3.5,
                             Utils::Vector3i::broadcast(12),
                             Utils::Vector3d::broadcast(0.5),
                             5,
                             0.615,
                             1e-3};
    auto solver =
        new_coulomb_p3m(std::move(p3m), tuning, prefactor, false, Arch::CPU);
    add_actor(comm, espresso::system, system.coulomb.impl->solver, solver,
              [&system]() { system.on_coulomb_change(); });
    BOOST_CHECK(not solver->is_gpu());

    // measure energies and forces
    auto const step = 0.02;
    auto const pos1 = start_positions.at(pid1);
    Utils::Vector3d pos2{box_center, box_center - 0.1, 1.0};
    for (int i = 0; i < 10; ++i) {
      // move particle
      pos2[0] += step;
      set_particle_pos(pid2, pos2);
      auto const r = (pos2 - pos1).norm();
      // at very short distances, the real-space contribution to
      // the energy is much larger than the k-space contribution
      auto const energy_ref = -prefactor * 0.25 / r;
      auto const &obs_energy = system.calculate_energy();
      if (rank == 0) {
        auto const energy_p3m = obs_energy.coulomb[0] + obs_energy.coulomb[1];
        BOOST_CHECK_CLOSE(energy_p3m, energy_ref, 0.002);
      }
      if (n_nodes != 3) {
        system.integrate(0, INTEG_REUSE_FORCES_NEVER);
        if (rank == 0) {
          auto pf = get_particle_property(pid1, &Particle::force);
          BOOST_REQUIRE(pf.has_value());
          BOOST_CHECK_CLOSE((*pf)[0u], -energy_ref / r, 0.04);
          BOOST_CHECK_LE(std::abs((*pf)[1u]), 1e-12);
          BOOST_CHECK_LE(std::abs((*pf)[2u]), 1e-12);
#ifdef ESPRESSO_ROTATION
          auto tf = get_particle_property(pid1, &Particle::torque);
          BOOST_REQUIRE(tf.has_value());
          BOOST_CHECK_EQUAL(tf->norm(), 0.);
#endif // ESPRESSO_ROTATION
        }
      }
    }
    set_particle_pos(pid2, start_positions.at(pid2));

    // deactivate actor
    solver->detach_system(espresso::system);
    system.coulomb.impl->solver = std::nullopt;
    system.on_coulomb_change();
    auto const &obs_energy = system.calculate_energy();
    if (rank == 0) {
      auto const energy_p3m = obs_energy.coulomb[0] + obs_energy.coulomb[1];
      BOOST_CHECK_EQUAL(energy_p3m, 0.);
    }
  }
#endif // ESPRESSO_P3M

  // check magnetostatics
#ifdef ESPRESSO_DP3M
  {
    // add charges
    set_particle_property(pid1, &Particle::dipm, +0.5);
    set_particle_property(pid2, &Particle::dipm, -0.5);

    // set up P3M
    auto const prefactor = 2.;
    auto tuning = TuningParameters{1, {std::nullopt, std::nullopt}, false};
    auto p3m = P3MParameters{false,
                             0.0,
                             3.5,
                             Utils::Vector3i::broadcast(12),
                             Utils::Vector3d::broadcast(0.5),
                             5,
                             0.615,
                             1e-3};
    auto solver = new_dipolar_p3m_heffte(std::move(p3m), tuning, prefactor,
                                         false, Arch::CPU);
    add_actor(comm, espresso::system, system.dipoles.impl->solver, solver,
              [&system]() { system.on_dipoles_change(); });
    BOOST_CHECK(not solver->is_gpu());

    // measure energies and forces
    auto const step = 0.02;
    auto const pos1 = start_positions.at(pid1);
    Utils::Vector3d pos2{box_center, box_center - 0.1, 1.0};
    for (int i = 0; i < 10; ++i) {
      // move particle
      pos2[0] += step;
      set_particle_pos(pid2, pos2);
      auto const r = (pos2 - pos1).norm();
      // at very short distances, the real-space contribution to
      // the energy is much larger than the k-space contribution
      auto const energy_ref = -prefactor * 0.25 / Utils::int_pow<3>(r);
      auto const &obs_energy = system.calculate_energy();
      if (rank == 0) {
        auto const energy_p3m = obs_energy.dipolar[0] + obs_energy.dipolar[1];
        BOOST_CHECK_CLOSE(energy_p3m, energy_ref, 0.002);
      }
      if (n_nodes != 3) {
        system.integrate(0, INTEG_REUSE_FORCES_NEVER);
        if (rank == 0) {
          auto pf = get_particle_property(pid1, &Particle::force);
          BOOST_REQUIRE(pf.has_value());
          BOOST_CHECK_CLOSE((*pf)[0u], -3. * energy_ref / r, 0.002);
          BOOST_CHECK_LE(std::abs((*pf)[1u]), 1e-12);
          BOOST_CHECK_LE(std::abs((*pf)[2u]), 1e-12);
#ifdef ESPRESSO_ROTATION
          auto tf = get_particle_property(pid1, &Particle::torque);
          BOOST_REQUIRE(tf.has_value());
          BOOST_CHECK_LE(tf->norm(), 1e-12);
#endif // ESPRESSO_ROTATION
        }
      }
    }
    set_particle_pos(pid2, start_positions.at(pid2));

    // deactivate actor
    solver->detach_system(espresso::system);
    system.dipoles.impl->solver = std::nullopt;
    system.on_dipoles_change();
    auto const &obs_energy = system.calculate_energy();
    if (rank == 0) {
      auto const energy_p3m = obs_energy.dipolar[0] + obs_energy.dipolar[1];
      BOOST_CHECK_EQUAL(energy_p3m, 0.);
    }
  }
#endif // ESPRESSO_DP3M

  // check non-bonded energies
#ifdef ESPRESSO_LENNARD_JONES
  {
    // distance between particles
    auto const dist = 0.2;
    // set up LJ potential
    auto const eps = 1.0;
    auto const sig = 0.11;
    auto const shift = 0.0;
    auto const offset = 0.1;
    auto const min = 0.0;
    auto const r_off = dist - offset;
    auto const cut = r_off + 1e-3; // LJ for only 2 pairs: AB BB
    LJ_Parameters lj{eps, sig, cut, offset, min, shift};
    system.nonbonded_ias->get_ia_param(type_a, type_b).lj = lj;
    system.nonbonded_ias->get_ia_param(type_b, type_b).lj = lj;
    system.on_non_bonded_ia_change();

    // matrix indices and reference energy value
    auto const n_pairs = Utils::lower_triangular(max_type, max_type);
    auto const lj_pair_ab = Utils::lower_triangular(type_b, type_a);
    auto const lj_pair_bb = Utils::lower_triangular(type_b, type_b);
    auto const frac6 = Utils::int_pow<6>(sig / r_off);
    auto const lj_energy = 4.0 * eps * (Utils::sqr(frac6) - frac6 + shift);

    // measure energies
    auto const &obs_energy = system.calculate_energy();
    if (rank == 0) {
      for (int i = 0; i < n_pairs + 1; ++i) {
        // particles were set up with type == mol_id
        auto const ref_inter = (i == lj_pair_ab) ? lj_energy : 0.;
        auto const ref_intra = (i == lj_pair_bb) ? lj_energy : 0.;
        BOOST_CHECK_CLOSE(obs_energy.non_bonded_inter[i], ref_inter, 1e-10);
        BOOST_CHECK_CLOSE(obs_energy.non_bonded_intra[i], ref_intra, 1e-10);
      }
    }
  }
#endif // ESPRESSO_LENNARD_JONES

  // check bonded energies
  {
    // distance between particles
    auto const dist = 0.2;
    // set up a harmonic bond and a FENE bond, with a gap
    auto const harm_bond_id = 0;
    auto const none_bond_id = 1;
    auto const fene_bond_id = 2;
    {
      // set up a harmonic bond
      auto const bond = HarmonicBond(200.0, 0.3, 1.0);
      auto const bond_ia = std::make_shared<Bonded_IA_Parameters>(bond);
      system.bonded_ias->insert(harm_bond_id, bond_ia);
    }
    {
      // set up a FENE bond
      auto const bond = FeneBond(300.0, 1.0, 0.3);
      auto const bond_ia = std::make_shared<Bonded_IA_Parameters>(bond);
      system.bonded_ias->insert(fene_bond_id, bond_ia);
    }
    auto const &harm_bond =
        std::get<HarmonicBond>(*system.bonded_ias->at(harm_bond_id));
    auto const &fene_bond =
        std::get<FeneBond>(*system.bonded_ias->at(fene_bond_id));
    insert_particle_bond(pid2, harm_bond_id, {pid1});
    insert_particle_bond(pid2, fene_bond_id, {pid3});

    // measure energies
    auto const &obs_energy = system.calculate_energy();
    if (rank == 0) {
      auto const none_energy = 0.0;
      auto const harm_energy =
          0.5 * harm_bond.k * Utils::sqr(harm_bond.r - dist);
      auto const fene_energy =
          -0.5 * fene_bond.k * Utils::sqr(fene_bond.drmax) *
          std::log(1.0 - Utils::sqr((dist - fene_bond.r0) / fene_bond.drmax));
      BOOST_CHECK_CLOSE(obs_energy.bonded[none_bond_id], none_energy, 0.0);
      BOOST_CHECK_CLOSE(obs_energy.bonded[harm_bond_id], harm_energy, 1e-10);
      BOOST_CHECK_CLOSE(obs_energy.bonded[fene_bond_id], fene_energy, 1e-10);
    }
  }

  // check integration
  {
    // set up velocity-Verlet integrator
    espresso::system->propagation->set_integ_switch(INTEG_METHOD_NVT);

    // reset system
    remove_translational_motion(system);
    reset_particle_positions();

    // recalculate forces without propagating the system
    system.integrate(0, INTEG_REUSE_FORCES_CONDITIONALLY);

    // particles are arranged in a right triangle
    auto const p1_opt = copy_particle_to_head_node(comm, system, pid1);
    auto const p2_opt = copy_particle_to_head_node(comm, system, pid2);
    auto const p3_opt = copy_particle_to_head_node(comm, system, pid3);
    if (rank == 0) {
      auto const &p1 = *p1_opt;
      auto const &p2 = *p2_opt;
      auto const &p3 = *p3_opt;
      // forces are symmetric
      BOOST_CHECK_CLOSE(p1.force()[0], -p2.force()[0], tol);
      BOOST_CHECK_CLOSE(p3.force()[1], -p2.force()[1], tol);
      // periodic image contributions to the electrostatic force are negligible
      BOOST_CHECK_LE(std::abs(p1.force()[1]), tol);
      BOOST_CHECK_LE(std::abs(p1.force()[2]), tol);
      BOOST_CHECK_LE(std::abs(p2.force()[2]), tol);
      // zero long-range contribution for uncharged particles
      BOOST_CHECK_EQUAL(p3.force()[0], 0.);
      BOOST_CHECK_EQUAL(p3.force()[2], 0.);
      // velocities are not propagated
      BOOST_CHECK_EQUAL(p1.v().norm(), 0.);
      BOOST_CHECK_EQUAL(p2.v().norm(), 0.);
      BOOST_CHECK_EQUAL(p3.v().norm(), 0.);
    }

    // check integrated trajectory; the time step is chosen
    // small enough so that particles don't travel too far
#ifndef NDEBUG
    auto const pos_com = Utils::Vector3d{box_center, box_center, 1.0};
#endif
    auto const pids = std::vector<int>{pid1, pid2, pid3};
    for (int i = 0; i < 10; ++i) {
      std::unordered_map<int, Utils::Vector3d> expected;
      for (auto pid : pids) {
        auto p_opt = copy_particle_to_head_node(comm, system, pid);
        if (rank == 0) {
          auto &p = *p_opt;
          p.v() += 0.5 * time_step * Utils::Vector3d(p.force()) / p.mass();
          p.pos() += time_step * Utils::Vector3d(p.v());
          expected[pid] = p.pos();
        }
      }
      system.integrate(1, INTEG_REUSE_FORCES_CONDITIONALLY);
      for (auto pid : pids) {
        auto const p_opt = copy_particle_to_head_node(comm, system, pid);
        if (rank == 0) {
          auto &p = *p_opt;
          BOOST_CHECK_LE((Utils::Vector3d(p.pos()) - expected[pid]).norm(),
                         tol);
          assert((Utils::Vector3d(p.pos()) - pos_com).norm() < 0.5);
        }
      }
    }
  }

  // check particle resort
  {
    auto constexpr global_resort = true;
    auto &cs = *system.cell_structure;
    // The id->row index is rebuilt on every store sync, so check_particle_index
    // does not throw before the resort.
    cs.check_particle_index();
    // no exception is thrown after resort
    cs.resort_particles(global_resort);
    cs.check_particle_index();
  }

  // check particle folding exception propagation
  if (n_nodes != 3) {
    auto constexpr global_resort = false;
    auto &cs = *system.cell_structure;
    set_particle_property(
        pid1, &Particle::image_box,
        Utils::Vector3i::broadcast(std::numeric_limits<int>::min()));
    if (rank == 0) {
      BOOST_CHECK_THROW(cs.resort_particles(global_resort), std::runtime_error);
    }
    set_particle_property(
        pid1, &Particle::image_box,
        Utils::Vector3i::broadcast(std::numeric_limits<int>::max()));
    if (rank == 0) {
      BOOST_CHECK_THROW(cs.resort_particles(global_resort), std::runtime_error);
    }
    // no exception is thrown with original position
    set_particle_property(pid1, &Particle::pos, start_positions.at(pid1));
    set_particle_property(pid1, &Particle::image_box, {0, 0, 0});
    cs.resort_particles(global_resort);
  }

  // check bond counting
  {
    auto &cs = *system.cell_structure;
    auto init_n_pairs = 0;
    auto init_n_angles = 0;
    auto init_n_dihes = 0;
    for (auto const &p : cs.local_particles()) {
      if (p.id() == pid2) {
        init_n_pairs = 2;
      }
    }
    BOOST_CHECK_EQUAL(cs.get_local_pair_bond_numbers(), init_n_pairs);
    BOOST_CHECK_EQUAL(cs.get_local_angle_bond_numbers(), init_n_angles);
    BOOST_CHECK_EQUAL(cs.get_local_dihedral_bond_numbers(), init_n_dihes);
#ifdef ESPRESSO_COLLISION_DETECTION
    auto const has_particles = [&cs](std::vector<int> const &pids) {
      return std::ranges::all_of(pids, [&cs](int pid) {
        return cs.get_local_particle(pid).has_value();
      });
    };
    auto const pair_pids = std::vector<int>{pid1, pid2};
    auto const angle_pids = std::vector<int>{pid1, pid2, pid3};
    auto const dihe_pids = std::vector<int>{pid1, pid2, pid3, pid4};
    auto const n_new_pairs = has_particles(pair_pids) ? 1 : 0;
    auto const n_new_angles = has_particles(angle_pids) ? 1 : 0;
    auto const n_new_dihes = has_particles(dihe_pids) ? 1 : 0;
    if (n_new_pairs) {
      cs.add_new_bond(2, pair_pids); // local update
    }
    BOOST_CHECK_EQUAL(cs.get_local_pair_bond_numbers(),
                      init_n_pairs + n_new_pairs);
    BOOST_CHECK_EQUAL(cs.get_local_angle_bond_numbers(), init_n_angles);
    BOOST_CHECK_EQUAL(cs.get_local_dihedral_bond_numbers(), init_n_dihes);
    if (n_new_angles) {
      cs.add_new_bond(3, angle_pids); // local update
    }
    BOOST_CHECK_EQUAL(cs.get_local_pair_bond_numbers(),
                      init_n_pairs + n_new_pairs);
    BOOST_CHECK_EQUAL(cs.get_local_angle_bond_numbers(),
                      init_n_angles + n_new_angles);
    BOOST_CHECK_EQUAL(cs.get_local_dihedral_bond_numbers(), init_n_dihes);
    if (n_new_dihes) {
      cs.add_new_bond(4, dihe_pids); // local update
    }
    BOOST_CHECK_EQUAL(cs.get_local_pair_bond_numbers(),
                      init_n_pairs + n_new_pairs);
    BOOST_CHECK_EQUAL(cs.get_local_angle_bond_numbers(),
                      init_n_angles + n_new_angles);
    BOOST_CHECK_EQUAL(cs.get_local_dihedral_bond_numbers(),
                      init_n_dihes + n_new_dihes);
    cs.clear_new_bonds();
    cs.set_local_bond_numbers(init_n_pairs, init_n_angles, init_n_dihes);
    cs.rebuild_bond_list();
    BOOST_CHECK_EQUAL(cs.get_local_pair_bond_numbers(), init_n_pairs);
    BOOST_CHECK_EQUAL(cs.get_local_angle_bond_numbers(), init_n_angles);
    BOOST_CHECK_EQUAL(cs.get_local_dihedral_bond_numbers(), init_n_dihes);
#endif // ESPRESSO_COLLISION_DETECTION
  }

  // check exceptions from sanity checks
  {
    auto const &cs = *system.cell_structure;
    auto ptr = system.cell_structure->get_local_particle(pid2);
    if (ptr and not ptr->is_ghost()) {
      auto &p = *ptr;
      Utils::Vector3d const pos = p.pos();
      p.pos() = Utils::Vector3d::broadcast(0.99 * box_l);
      BOOST_CHECK_THROW(cs.check_particle_sorting(), std::runtime_error);
      p.pos() = pos;
      p.id() = cs.get_max_local_particle_id() + 1;
      BOOST_CHECK_THROW(cs.check_particle_index(), std::runtime_error);
      p.id() = -1;
      BOOST_CHECK_THROW(cs.check_particle_index(), std::runtime_error);
      p.id() = pid1;
      BOOST_CHECK_THROW(cs.check_particle_index(), std::runtime_error);
      p.id() = pid2;
      cs.check_particle_sorting();
      cs.check_particle_index();
    }
  }

  // check propagator exceptions
  {
    auto &propagation = *system.propagation;
    auto const old_integ_switch = propagation.integ_switch;
    auto const old_default_propagation = propagation.default_propagation;
    propagation.integ_switch = -1;
    BOOST_CHECK_THROW(propagation.update_default_propagation(0),
                      std::runtime_error);
    BOOST_CHECK_EQUAL(propagation.default_propagation, old_default_propagation);
    propagation.integ_switch = old_integ_switch;
  }

  // check bond exceptions
  {
    auto const is_head_node = rank == 0;
    auto &cell_structure = *system.cell_structure;
    BOOST_CHECK_THROW(throw BondResolutionError(), std::exception);
    BOOST_CHECK_THROW(throw BondUnknownTypeError(), std::exception);
    BOOST_CHECK_THROW(throw BondInvalidSizeError(2), std::exception);
    BOOST_CHECK_EQUAL(BondInvalidSizeError(2).size, 2);
#ifdef ESPRESSO_COLLISION_DETECTION
    BOOST_CHECK_THROW(CollisionDetection::get_part(cell_structure, 777),
                      std::runtime_error);
#endif
    {
      std::array<int, 3> partner_ids{{3, 2, 1}};
      if (is_head_node) {
        bond_broken_error(0, partner_ids);
      }
      auto const messages =
          ErrorHandling::mpi_gather_runtime_errors_all(is_head_node);
      flush_runtime_errors_local();
      if (is_head_node) {
        BOOST_REQUIRE_EQUAL(messages.size(), 1ul);
        BOOST_CHECK_EQUAL(messages.front().what(),
                          "bond broken between particles 0, 3, 2, 1");
      } else {
        BOOST_REQUIRE(messages.empty());
      }
    }
    {
      std::array<int, 3> partner_ids{{3, -1, 1}};
      if (is_head_node) {
        bond_resolution_error(partner_ids);
      }
      auto const messages =
          ErrorHandling::mpi_gather_runtime_errors_all(is_head_node);
      flush_runtime_errors_local();
      if (is_head_node) {
        BOOST_REQUIRE_EQUAL(messages.size(), 1ul);
        BOOST_CHECK_EQUAL(
            messages.front().what(),
            "bond partner not found on local node, could only find: 3, 1");
      } else {
        BOOST_REQUIRE(messages.empty());
      }
    }
    if (n_nodes == 1) {
      auto const report_broken_bond_pid1_pid2 =
          [](Particle &p, int bond_id, std::span<Particle *> bond_partners) {
            return p.id() == pid2 and bond_id == 0 and
                   bond_partners.front()->id() == pid1;
          };
      auto const report_no_broken_bonds =
          [](Particle &, int, std::span<Particle *>) { return false; };
      cell_structure.bond_loop(report_broken_bond_pid1_pid2);
      insert_particle_bond(pid3, 0, {99, 101});
      cell_structure.bond_loop(report_no_broken_bonds);
      cell_structure.get_local_particle(pid3)->bonds().clear();
      system.on_particle_change();
      auto const messages =
          ErrorHandling::mpi_gather_runtime_errors_all(is_head_node);
      flush_runtime_errors_local();
      BOOST_REQUIRE_EQUAL(messages.size(), 2ul);
      BOOST_CHECK_EQUAL(messages[0].what(),
                        "bond broken between particles 2, 9");
      BOOST_CHECK_EQUAL(
          messages[1].what(),
          "bond partner not found on local node, could only find: 99, 101");
    }
  }

  // check exceptions
  {
    BOOST_CHECK_THROW(get_particle_node_parallel(-1), std::domain_error);
    if (rank == 0) {
      BOOST_CHECK_THROW(get_particle_node_parallel(12345), std::runtime_error);
    } else {
      get_particle_node_parallel(12345);
    }
    ParticleStoreTestFixture fx{8u};
    std::vector<Particle> plist{};
    plist.reserve(5u);
    for (std::size_t i = 0u; i < 5u; ++i) {
      plist.emplace_back(fx.make());
    }
    std::vector<Particle *> plist_ptr{};
    for (auto &p : plist) {
      plist_ptr.emplace_back(&p);
    }
    auto const energy_kernel = [&](std::size_t n) {
      auto const &box_geo = *system.box_geo;
      auto const none = NoneBond{};
      auto const beg = std::begin(plist_ptr);
      calc_bonded_energy(none, plist[0], {beg, n}, box_geo, nullptr);
    };
    auto const force_kernel = [&](std::size_t n) {
      auto const &box_geo = *system.box_geo;
      auto const &pl = plist; // alias to improve code coverage
      auto const none = NoneBond{};
      if (n == 1u) {
        calc_bond_pair_force(none, {}, pl[0].q() * pl[1].q(), nullptr);
      } else if (n == 2u) {
        auto const vec1 = box_geo.get_mi_vector(pl[1].pos(), pl[0].pos());
        auto const vec2 = box_geo.get_mi_vector(pl[2].pos(), pl[0].pos());
        calc_bonded_three_body_force(none, vec1, vec2);
      } else if (n == 3u) {
        calc_bonded_four_body_force(none, box_geo, pl[0].pos(), pl[1].pos(),
                                    pl[2].pos(), pl[3].pos(), pl[0].v(),
                                    pl[2].v(), pl[0].image_box());
      }
    };
    static_cast<void>(energy_kernel(0u));
    BOOST_CHECK_THROW(energy_kernel(1u), BondUnknownTypeError);
    BOOST_CHECK_THROW(energy_kernel(2u), BondUnknownTypeError);
    BOOST_CHECK_THROW(energy_kernel(3u), BondUnknownTypeError);
    BOOST_CHECK_THROW(energy_kernel(4u), BondInvalidSizeError);
    static_cast<void>(force_kernel(0u));
    BOOST_CHECK_THROW(force_kernel(1u), BondUnknownTypeError);
    BOOST_CHECK_THROW(force_kernel(2u), BondUnknownTypeError);
    BOOST_CHECK_THROW(force_kernel(3u), BondUnknownTypeError);
#ifdef ESPRESSO_CUDA
    BOOST_CHECK_THROW(
        invoke_skip_cuda_exceptions([]() { throw std::runtime_error(""); }),
        std::runtime_error);
    invoke_skip_cuda_exceptions([]() { throw cuda_runtime_error(""); }); // safe
#endif
  }
}

// get_local_particle resolves an id via the id->store-row map and returns a
// by-value view; an absent id yields an empty optional. A rank that holds only
// a ghost copy of a particle resolves its id to that ghost.
BOOST_FIXTURE_TEST_CASE(id_to_row_resolution, ParticleFactory) {
  auto const comm = boost::mpi::communicator();
  auto const rank = comm.rank();
  auto const box_l = 12.;
  auto const box_center = box_l / 2.;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(0.001);
  system.cell_structure->set_verlet_skin(0.4);
  auto &cs = *system.cell_structure;

  auto const pid_a = 7;
  auto const pid_b = 8;
  auto const absent_pid = 4242;
  // Particle a sits next to the box corner, so on more than one rank another
  // rank holds a ghost copy of it.
  create_particle({0.05, 0.05, 0.05}, pid_a, 0);
  create_particle({box_center + 0.05, box_center, 1.0}, pid_b, 0);
  cs.ensure_particle_store_synchronized();

  // Present local: the view aliases the store row the cell iteration reports.
  for (auto const &p : cs.local_particles()) {
    if (p.id() == pid_a or p.id() == pid_b) {
      auto const resolved = cs.get_local_particle(p.id());
      BOOST_REQUIRE(resolved.has_value());
      BOOST_CHECK_EQUAL(resolved->id(), p.id());
      BOOST_CHECK_EQUAL(resolved->store(), p.store());
      BOOST_CHECK_EQUAL(resolved->store_row(), p.store_row());
    }
  }

  // Absent id: empty optional on every rank.
  BOOST_CHECK(not cs.get_local_particle(absent_pid).has_value());

  // Present ghost: locals win over ghost copies, so the id resolves to the
  // local on the owning rank and to the ghost on a neighbour.
  cs.update_ghosts_and_resort_particle(Cells::DATA_PART_PROPERTIES);
  {
    auto const has_pid_a = [](Particle const &p) { return p.id() == pid_a; };
    auto const locals = cs.local_particles();
    auto const ghosts = cs.ghost_particles();
    auto const holds_local =
        std::any_of(locals.begin(), locals.end(), has_pid_a);
    auto const holds_ghost =
        std::any_of(ghosts.begin(), ghosts.end(), has_pid_a);
    auto const resolved_a = cs.get_local_particle(pid_a);
    BOOST_CHECK_EQUAL(resolved_a.has_value(), holds_local or holds_ghost);
    if (resolved_a) {
      BOOST_CHECK_EQUAL(resolved_a->id(), pid_a);
      BOOST_CHECK_EQUAL(resolved_a->is_ghost(), not holds_local);
    }
    auto const n_owners = boost::mpi::all_reduce(
        comm, static_cast<int>(holds_local), std::plus<int>());
    auto const n_ghost_resolutions = boost::mpi::all_reduce(
        comm, static_cast<int>(resolved_a and resolved_a->is_ghost()),
        std::plus<int>());
    BOOST_CHECK_EQUAL(n_owners, 1);
    if (comm.size() > 1) {
      BOOST_CHECK_GE(n_ghost_resolutions, 1);
    }
  }

  // After remove: no stale entry remains, not even a ghost copy.
  {
    auto const owns_b_before = cs.get_local_particle(pid_b).has_value() and
                               not cs.get_local_particle(pid_b)->is_ghost();
    remove_particle(pid_b);
    if (owns_b_before) {
      BOOST_CHECK(not cs.get_local_particle(pid_b).has_value());
    }
    system.on_particle_change();
  }

  // After add + resort: a freshly added id resolves to a live row.
  {
    auto const pid_c = 11;
    create_particle({box_center, box_center + 0.05, 1.0}, pid_c, 0);
    cs.resort_particles(/* global */ true);
    cs.check_particle_index();
    auto const owns_c =
        static_cast<int>(cs.get_local_particle(pid_c).has_value() and
                         not cs.get_local_particle(pid_c)->is_ghost());
    auto const total_c = boost::mpi::all_reduce(comm, owns_c, std::plus<int>());
    if (rank == 0) {
      BOOST_CHECK_EQUAL(total_c, 1); // owned by exactly one rank
    }
    remove_particle(pid_c);
    system.on_particle_change();
  }

  remove_particle(pid_a);
  system.on_particle_change();
}

// The non-bonded loop keeps its Verlet list as pairs of store rows. Removing
// a particle rebuilds the store and renumbers the rows; the next loop must see
// the remaining particle pairs. A further loop without changes reuses the
// list.
BOOST_FIXTURE_TEST_CASE(verlet_list_after_store_rebuild, ParticleFactory) {
  auto const comm = boost::mpi::communicator();
  auto const box_l = 12.;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(0.001);
  system.cell_structure->set_verlet_skin(0.4);
  auto &cs = *system.cell_structure;
  cs.use_verlet_list = true;

  // Particles a, b and c interact. Particle c shares the position and cell
  // of a and comes first in that cell, so removing it moves the row of a.
  auto const pid_a = 30;
  auto const pid_b = 31;
  auto const pid_c = 32;
  create_particle({3.0, 0.5, 0.5}, pid_c, 0);
  create_particle({3.0, 0.5, 0.5}, pid_a, 0);
  create_particle({3.3, 0.5, 0.5}, pid_b, 0);

  auto const cutoff2 = Utils::sqr(0.4);
  auto const criterion = [cutoff2](Particle const &, Particle const &,
                                   double const dist2) {
    return dist2 <= cutoff2;
  };
  auto const pair_ids = [&]() {
    cs.update_ghosts_and_resort_particle(Cells::DATA_PART_POSITION |
                                         Cells::DATA_PART_PROPERTIES);
    std::vector<std::pair<int, int>> pairs;
    cs.non_bonded_loop(
        [&pairs](Particle const &p1, Particle const &p2, auto const &) {
          pairs.emplace_back(std::min(p1.id(), p2.id()),
                             std::max(p1.id(), p2.id()));
        },
        criterion);
    std::ranges::sort(pairs);
    return pairs;
  };
  auto const local_row = [&cs](int pid) {
    auto const p = cs.get_local_particle(pid);
    return (p and not p->is_ghost()) ? p->store_row() : -1;
  };

  using Pairs = std::vector<std::pair<int, int>>;
  auto const pairs_before = pair_ids();
  auto const row_a_before = local_row(pid_a);
  auto const n_ranks_with_pairs = boost::mpi::all_reduce(
      comm,
      static_cast<int>(pairs_before ==
                       Pairs{{pid_a, pid_b}, {pid_a, pid_c}, {pid_b, pid_c}}),
      std::plus<int>());
  BOOST_REQUIRE_EQUAL(n_ranks_with_pairs, 1);

  auto expected = pairs_before;
  std::erase_if(expected, [pid_c](auto const &pair) {
    return pair.first == pid_c or pair.second == pid_c;
  });
  remove_particle(pid_c);
  BOOST_CHECK(pair_ids() == expected);
  if (row_a_before != -1) {
    BOOST_CHECK_LT(local_row(pid_a), row_a_before);
  }

  BOOST_CHECK(pair_ids() == expected);
}

// A store rebuild lays out the cells in order, local cells before ghost
// cells. Each cell holds its surviving rows in their old order, then its
// staged rows.
BOOST_FIXTURE_TEST_CASE(plan_store_rebuild_order, ParticleFactory) {
  auto const comm = boost::mpi::communicator();
  // Single-rank: deterministic cell ordering / row assignment.
  if (comm.size() != 1) {
    return;
  }
  auto const box_l = 12.;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(0.001);
  system.cell_structure->set_verlet_skin(0.4);
  auto &cs = *system.cell_structure;

  // Two particles per cell in four cells.
  auto const first_pid = 100;
  auto pid = first_pid;
  for (auto const x : {1.0, 4.0, 7.0, 10.0}) {
    create_particle({x, 1.0, 1.0}, pid++, 0);
    create_particle({x, 1.1, 1.0}, pid++, 0);
  }
  cs.resort_particles(/* global */ false);

  // Move two particles to other cells, then remove two others.
  auto const moved_pids = std::vector<int>{first_pid + 1, first_pid + 4};
  auto const removed_pids = std::vector<int>{first_pid + 2, first_pid + 7};
  cs.get_local_particle(moved_pids[0])->pos() = {7.0, 6.0, 1.0};
  cs.get_local_particle(moved_pids[1])->pos() = {1.0, 6.0, 6.0};
  for (auto const removed_pid : removed_pids) {
    cs.remove_particle(removed_pid);
  }
  cs.resort_particles(/* global */ false, /* commit */ false);

  // Stage new ghost rows into two ghost cells.
  auto const &decomposition = std::as_const(cs).decomposition();
  auto const ghost_cells = decomposition.ghost_cells();
  BOOST_REQUIRE_GE(ghost_cells.size(), 2u);
  CellParticleStorage::resize_ghost_storage(*ghost_cells.front(), 2u);
  CellParticleStorage::resize_ghost_storage(*ghost_cells.back(), 1u);

  // Expected layout: per cell, the live rows in old order, then the staged
  // rows; local cells before ghost cells.
  auto const &store = cs.particle_store();
  std::vector<std::pair<std::size_t, std::size_t>> expected_ranges;
  std::vector<int> expected_ids;
  std::vector<int> old_rows;
  std::vector<int> staged_local_ids;
  auto const plan_cell = [&](Cell const &cell, bool is_local) {
    auto const offset = expected_ids.size();
    for (int const row : cell.rows()) {
      old_rows.push_back(row);
      expected_ids.push_back(store.id(row));
    }
    for (auto const &staged : cell.staged()) {
      auto const id = staged.source_store == nullptr
                          ? -1
                          : staged.source_store->id(staged.source_row);
      expected_ids.push_back(id);
      if (is_local) {
        staged_local_ids.push_back(id);
      }
    }
    expected_ranges.emplace_back(offset, expected_ids.size() - offset);
  };
  for (auto const *cell : decomposition.local_cells()) {
    plan_cell(*cell, true);
  }
  auto const number_of_local_rows = expected_ids.size();
  for (auto const *cell : ghost_cells) {
    plan_cell(*cell, false);
  }

  // The moved particles are staged, the removed ones are gone, and every
  // surviving row moves to exactly one new row.
  std::ranges::sort(staged_local_ids);
  BOOST_TEST(staged_local_ids == moved_pids, boost::test_tools::per_element());
  for (auto const removed_pid : removed_pids) {
    BOOST_CHECK(std::ranges::find(expected_ids, removed_pid) ==
                expected_ids.end());
  }
  BOOST_CHECK_EQUAL(number_of_local_rows, 6u);
  BOOST_CHECK_EQUAL(expected_ids.size(), 9u);
  std::ranges::sort(old_rows);
  BOOST_CHECK(std::ranges::adjacent_find(old_rows) == old_rows.end());

  cs.ensure_particle_store_synchronized();

  BOOST_CHECK_EQUAL(store.number_of_local_particles(), number_of_local_rows);
  BOOST_REQUIRE_EQUAL(store.number_of_particles(), expected_ids.size());
  for (std::size_t row = 0u; row < expected_ids.size(); ++row) {
    BOOST_CHECK_EQUAL(store.id(static_cast<int>(row)), expected_ids[row]);
  }
  auto expected_range = expected_ranges.begin();
  auto const check_range = [&expected_range](Cell const &cell) {
    auto const &[offset, count] = *expected_range++;
    BOOST_CHECK_EQUAL(cell.offset(), offset);
    BOOST_CHECK_EQUAL(cell.count(), count);
    BOOST_CHECK(cell.staged().empty());
  };
  for (auto const *cell : decomposition.local_cells()) {
    check_range(*cell);
  }
  for (auto const *cell : ghost_cells) {
    check_range(*cell);
  }
  BOOST_CHECK(expected_range == expected_ranges.end());

  system.on_particle_change();
}

// The store rebuild copies every staged row into its planned row, also when
// there are many more staged rows than threads.
BOOST_FIXTURE_TEST_CASE(store_rebuild_copies_staged_rows, ParticleFactory) {
  auto const comm = boost::mpi::communicator();
  // Single-rank: deterministic cell ordering / row assignment.
  if (comm.size() != 1) {
    return;
  }
  auto const box_l = 12.;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(0.001);
  system.cell_structure->set_verlet_skin(0.4);
  auto &cs = *system.cell_structure;

  constexpr int n_part = 800;
  constexpr int first_pid = 1000;
  std::mt19937 rng(7u);
  std::uniform_real_distribution<double> coordinate(0., box_l);
  auto const random_position = [&]() {
    return Utils::Vector3d{coordinate(rng), coordinate(rng), coordinate(rng)};
  };
  for (int i = 0; i < n_part; ++i) {
    create_particle(random_position(), first_pid + i, 0);
  }
  cs.resort_particles(/* global */ false);

  // Give every particle a distinct velocity. Move every other one to a
  // random position and give it a bond and an exclusion to its next id.
  for (int i = 0; i < n_part; ++i) {
    auto p = cs.get_local_particle(first_pid + i);
    BOOST_REQUIRE(p.has_value());
    p->v() = Utils::Vector3d{1., 2., 3.} * static_cast<double>(i);
    if (i % 2 == 1) {
      p->pos() = random_position();
      auto const partner = first_pid + (i + 1) % n_part;
      p->bonds().insert(BondView(0, std::span<int const>(&partner, 1u)));
#ifdef ESPRESSO_EXCLUSIONS
      p->exclusions().push_back(partner);
#endif
    }
  }
  cs.resort_particles(/* global */ false, /* commit */ false);

  // Expected rows: per cell, the live rows in old order, then the staged
  // rows; local cells before ghost cells.
  struct Row {
    int id;
    Utils::Vector3d pos;
    Utils::Vector3d v;
    // Bond id and partner ids of each bond, then the exclusions.
    std::vector<int> sidecars;
    bool operator==(Row const &) const = default;
  };
  auto const read_row = [](ParticleStore const &source, int const row) {
    Row result{source.id(row),
               source.position_value(row),
               source.velocity_value(row),
               {}};
    for (auto const bond : source.bonds_sidecar_reference(row)) {
      result.sidecars.push_back(bond.bond_id());
      std::ranges::copy(bond.partner_ids(),
                        std::back_inserter(result.sidecars));
    }
#ifdef ESPRESSO_EXCLUSIONS
    result.sidecars.push_back(-1);
    std::ranges::copy(source.exclusions_sidecar_reference(row),
                      std::back_inserter(result.sidecars));
#endif
    return result;
  };
  auto const &store = cs.particle_store();
  std::vector<Row> expected_rows;
  std::size_t n_staged = 0u;
  std::size_t n_staged_with_bonds = 0u;
  auto const plan_cell = [&](Cell const &cell) {
    for (int const row : cell.rows()) {
      expected_rows.push_back(read_row(store, row));
    }
    for (auto const &staged : cell.staged()) {
      BOOST_REQUIRE(staged.source_store != nullptr);
      expected_rows.push_back(
          read_row(*staged.source_store, staged.source_row));
      ++n_staged;
      if (not staged.source_store->bonds_sidecar_reference(staged.source_row)
                  .empty()) {
        ++n_staged_with_bonds;
      }
    }
  };
  auto const &decomposition = std::as_const(cs).decomposition();
  for (auto const *cell : decomposition.local_cells()) {
    plan_cell(*cell);
  }
  for (auto const *cell : decomposition.ghost_cells()) {
    plan_cell(*cell);
  }
  BOOST_REQUIRE_GT(n_staged, 200u);
  BOOST_REQUIRE_GT(n_staged_with_bonds, 200u);

  cs.ensure_particle_store_synchronized();

  BOOST_REQUIRE_EQUAL(store.number_of_particles(), expected_rows.size());
  for (std::size_t i = 0u; i < expected_rows.size(); ++i) {
    BOOST_CHECK(read_row(store, static_cast<int>(i)) == expected_rows[i]);
  }

  system.on_particle_change();
}

// The particle index resolves an id to its local row. An id without a local
// row resolves to its first ghost row. The pack order holds every local row,
// then each ghost row the index resolves to, in row order.
BOOST_FIXTURE_TEST_CASE(ghost_index_first_row_wins, ParticleFactory) {
  auto const comm = boost::mpi::communicator();
  // Single-rank: deterministic cell ordering / row assignment.
  if (comm.size() != 1) {
    return;
  }
  auto const box_l = 12.;
  auto &system = *espresso::system;
  system.set_box_l(Utils::Vector3d::broadcast(box_l));
  system.set_time_step(0.001);
  system.cell_structure->set_verlet_skin(0.4);
  auto &cs = *system.cell_structure;

  auto const local_pids = std::vector<int>{3, 1, 4, 2};
  auto x = 1.0;
  for (auto const pid : local_pids) {
    create_particle({x, 1.0, 1.0}, pid, 0);
    x += 3.0;
  }
  cs.resort_particles(/* global */ false);

  // A single rank has no ghost communication: stage ghost rows by hand.
  auto const &decomposition = std::as_const(cs).decomposition();
  auto const ghost_cells = decomposition.ghost_cells();
  BOOST_REQUIRE_GE(ghost_cells.size(), 3u);
  CellParticleStorage::resize_ghost_storage(*ghost_cells[0], 2u);
  CellParticleStorage::resize_ghost_storage(*ghost_cells[1], 3u);
  CellParticleStorage::resize_ghost_storage(*ghost_cells[2], 2u);
  cs.ensure_particle_store_synchronized();

  // Ghost ids, in row order: images of locals, two ghost-only ids with
  // several rows each, and unfilled rows.
  auto &store = cs.particle_store();
  auto const n_local = store.number_of_local_particles();
  auto const n_total = store.number_of_particles();
  BOOST_REQUIRE_EQUAL(n_local, local_pids.size());
  auto const ghost_ids = std::vector<int>{9, 4, -1, 7, 9, 3, 7};
  BOOST_REQUIRE_EQUAL(n_total - n_local, ghost_ids.size());
  for (std::size_t i = 0u; i < ghost_ids.size(); ++i) {
    store.id(static_cast<int>(n_local + i)) = ghost_ids[i];
  }
  cs.mark_particle_store_dirty();
  cs.ensure_particle_store_synchronized();
  cs.set_index_map();

  // Locals resolve to their own row.
  for (std::size_t row = 0u; row < n_local; ++row) {
    auto const resolved =
        cs.get_local_particle(store.id(static_cast<int>(row)));
    BOOST_REQUIRE(resolved.has_value());
    BOOST_CHECK_EQUAL(resolved->store_row(), static_cast<int>(row));
  }
  // A ghost-only id resolves to its first ghost row.
  auto const first_ghost_row = [n_local](std::size_t i) {
    return static_cast<int>(n_local + i);
  };
  BOOST_REQUIRE(cs.get_local_particle(9).has_value());
  BOOST_CHECK_EQUAL(cs.get_local_particle(9)->store_row(), first_ghost_row(0));
  BOOST_REQUIRE(cs.get_local_particle(7).has_value());
  BOOST_CHECK_EQUAL(cs.get_local_particle(7)->store_row(), first_ghost_row(3));
  BOOST_CHECK(not cs.get_local_particle(5).has_value());

  // Pack order: the local rows, then the resolved ghost rows.
  std::vector<int> expected_rows;
  for (std::size_t row = 0u; row < n_local; ++row) {
    expected_rows.push_back(static_cast<int>(row));
  }
  expected_rows.push_back(first_ghost_row(0));
  expected_rows.push_back(first_ghost_row(3));
  std::vector<int> unique_rows;
  for (auto const *p : cs.get_unique_particles()) {
    unique_rows.push_back(p->store_row());
  }
  BOOST_TEST(unique_rows == expected_rows, boost::test_tools::per_element());
  BOOST_CHECK_EQUAL(cs.get_cached_max_local_particle_id(), 9);

  // Indexing ghosts again keeps the ids already indexed, even when a lower
  // ghost row now holds the same id.
  store.id(first_ghost_row(2)) = 7;
  cs.index_ghost_particles();
  BOOST_REQUIRE(cs.get_local_particle(7).has_value());
  BOOST_CHECK_EQUAL(cs.get_local_particle(7)->store_row(), first_ghost_row(3));
  BOOST_CHECK_EQUAL(cs.get_local_particle(9)->store_row(), first_ghost_row(0));

  system.on_particle_change();
}

BOOST_AUTO_TEST_SUITE_END()
