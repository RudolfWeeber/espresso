/*
 * Copyright (C) 2010-2026 The ESPResSo project
 * Copyright (C) 2002,2003,2004,2005,2006,2007,2008,2009,2010
 *   Max-Planck-Institute for Polymer Research, Theory Group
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

/** \file
 *  Functions to compute the electric field acting on the induced charges,
 *  excluding forces other than the electrostatic ones. Detailed information
 *  about the ICC* method is included in the corresponding header file
 *  \ref icc.hpp.
 */

#include <config/config.hpp>

#ifdef ESPRESSO_ELECTROSTATICS

#include "icc.hpp"

#include "BoxGeometry.hpp"
#include "Particle.hpp"
#include "PropagationMode.hpp"
#include "actor/visitors.hpp"
#include "cell_system/CellStructure.hpp"
#include "cell_system/for_each_particle.hpp"
#include "communication.hpp"
#include "electrostatics/coulomb.hpp"
#include "electrostatics/coulomb_inline.hpp"
#include "electrostatics/p3m.hpp"
#include "errorhandling.hpp"
#include "forces_cabana.hpp"
#include "integrators/Propagation.hpp"
#include "short_range_cabana.hpp"
#include "system/System.hpp"

#include <utils/mpi/gather_buffer.hpp>

#include <boost/mpi/collectives/all_reduce.hpp>
#include <boost/mpi/operations.hpp>

#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

/**
 * @brief Real-space Coulomb pair forces for the ICC iteration.
 *
 * Evaluates only the charge-charge force and scatters it into the local
 * force view (indices into @ref CellStructure::get_unique_particles, ghosts
 * included), like the pair kernels of @ref System::System::calculate_forces.
 * Pairs beyond the Coulomb cutoff are skipped before the force kernel is
 * called. The ELC pair corrections are omitted: they only act with a
 * dielectric contrast, which @ref ICCStar::sanity_check rejects.
 */
struct ICCPairForceKernel {
  CellStructure::AoSoA_pack const &aosoa;
  CellStructure::ScatterForce local_force;
  BoxGeometry const &box_geo;
  double coulomb_cut_sq;
  Coulomb::ShortRangeForceKernel::kernel_type const *coulomb_kernel;
#ifdef ESPRESSO_P3M
  CoulombP3M const *p3m;
#endif

  /** @brief Force on @p i from @p j, or nullopt beyond the cutoff. */
  std::optional<Utils::Vector3d> force(double x_i, double y_i, double z_i,
                                       double q_i, std::size_t j) const {
    auto const q_j = aosoa.charge(j);
    if (q_j == 0.)
      return std::nullopt;
    auto const d =
        box_geo.get_mi_vector(x_i, y_i, z_i, aosoa.position(j, 0),
                              aosoa.position(j, 1), aosoa.position(j, 2));
    auto const dist_sq = d.norm2();
    if (dist_sq > coulomb_cut_sq)
      return std::nullopt;
    return coulomb_pair_force(q_i * q_j, d, std::sqrt(dist_sq), coulomb_kernel
#ifdef ESPRESSO_P3M
                              ,
                              p3m
#endif
    );
  }

  /** @brief One pair (link-cell loop). */
  void operator()(std::size_t const i, std::size_t const j) const {
    auto const q_i = aosoa.charge(i);
    if (q_i == 0.)
      return;
    if (auto const f = force(aosoa.position(i, 0), aosoa.position(i, 1),
                             aosoa.position(i, 2), q_i, j)) {
      auto access_force = local_force.access();
      access_force(i, 0) += (*f)[0];
      access_force(i, 1) += (*f)[1];
      access_force(i, 2) += (*f)[2];
      access_force(j, 0) -= (*f)[0];
      access_force(j, 1) -= (*f)[1];
      access_force(j, 2) -= (*f)[2];
    }
  }

  /** @brief All half-list neighbors of @p i (Verlet list loop). The i-side
   *  force is accumulated in a register and scattered once.
   */
  void operator()(std::size_t const i, int const n_neighbors,
                  Kokkos::View<int **, Kokkos::LayoutRight,
                               Kokkos::HostSpace> const &neighbors) const {
    auto const q_i = aosoa.charge(i);
    if (n_neighbors == 0 or q_i == 0.)
      return;
    auto const x_i = aosoa.position(i, 0);
    auto const y_i = aosoa.position(i, 1);
    auto const z_i = aosoa.position(i, 2);
    auto access_force = local_force.access();
    Utils::Vector3d f_i{};
    for (int n = 0; n < n_neighbors; ++n) {
      auto const j = static_cast<std::size_t>(neighbors(i, n));
      if (auto const f = force(x_i, y_i, z_i, q_i, j)) {
        f_i += *f;
        access_force(j, 0) -= (*f)[0];
        access_force(j, 1) -= (*f)[1];
        access_force(j, 2) -= (*f)[2];
      }
    }
    access_force(i, 0) += f_i[0];
    access_force(i, 1) += f_i[1];
    access_force(i, 2) += f_i[2];
  }
};

/** Calculate the electrostatic forces between source charges (= real charges)
 *  and wall charges. For each electrostatic method, the proper functions
 *  for short- and long-range parts are called. Long-range parts are calculated
 *  directly, short-range parts need helper functions according to the particle
 *  data organisation. This is a modified version of
 *  @ref System::System::calculate_forces.
 *
 *  The short-range part runs in parallel over the Cabana Verlet list if it is
 *  filled, over the link cells otherwise (the same choice as the pair loop of
 *  @ref cabana_short_range), and scatters into the local force view, which
 *  the caller reduces into the particles.
 */
static void force_calc_icc(
    System::System const &system, CellStructure &cell_structure,
    Coulomb::ShortRangeForceKernel::result_type const &coulomb_kernel) {
  // reset forces
  auto const reset_kernel = [](Particle &p) { p.force_and_torque() = {}; };
  cell_structure.for_each_local_particle(reset_kernel);
  cell_structure.for_each_ghost_particle(reset_kernel);
  cell_structure.reset_local_force_buffers();

  if (not coulomb_kernel)
    return;

  auto const coulomb_cut = system.coulomb.cutoff();
  ICCPairForceKernel const kernel{cell_structure.get_aosoa(),
                                  cell_structure.get_scatter_force(),
                                  *system.box_geo,
                                  coulomb_cut * coulomb_cut,
                                  get_ptr(coulomb_kernel)
#ifdef ESPRESSO_P3M
                                      ,
                                  get_toplevel_p3m_solver(system.coulomb)
#endif
  };
  using execution_space = Kokkos::DefaultHostExecutionSpace;

  // Same choice as cabana_short_range: update_cabana_state fills the Verlet
  // list under exactly this condition; use_verlet_list is cleared when the
  // list cannot be allocated.
  if (system.propagation->integ_switch != INTEG_METHOD_STEEPEST_DESCENT and
      cell_structure.use_verlet_list) {
    auto const &verlet_list = cell_structure.get_verlet_list_cabana();
    auto const &counts = verlet_list.counts;
    auto const &neighbors = verlet_list.neighbors;
    Kokkos::parallel_for(
        "icc_coulomb_verlet",
        // one row per local particle
        Kokkos::RangePolicy<execution_space>(std::size_t{0}, counts.extent(0)),
        [&kernel, &counts, &neighbors](std::size_t const i) {
          kernel(i, counts(i), neighbors);
        });
    Kokkos::fence();
    return;
  }

  // Link-cell fallback (Verlet list off or steepest descent).
  // The candidate filter matches the Coulomb branch of VerletCriterion
  // without the skin.
  struct CoulombCriterion {
    double cut_sq;
    /** @brief Bound used by the pair search to discard candidates. */
    double eff_max_cut2() const { return cut_sq; }
    bool operator()(Particle const &p1, Particle const &p2,
                    double const dist2) const {
      return dist2 <= cut_sq and p1.q() != 0. and p2.q() != 0.;
    }
  };
  CoulombCriterion const criterion{coulomb_cut * coulomb_cut};
  auto const pair_operator = [&kernel](int const i, int const j) {
    kernel(static_cast<std::size_t>(i), static_cast<std::size_t>(j));
  };
  cell_structure.cell_list_loop([&](std::span<Cell *const> cells,
                                    BoxGeometry const &box) {
    link_cell_kokkos(cells, box, criterion, cell_structure.get_id_to_index(),
                     cell_structure.get_max_unique_particle_id(), pair_operator,
                     pair_operator);
  });
  Kokkos::fence();
}

/** @brief Index of an ICC particle in the ICC arrays, or -1. */
static int icc_index(icc_data const &cfg, int pid) {
  return (pid >= cfg.first_id and pid < cfg.first_id + cfg.n_icc)
             ? pid - cfg.first_id
             : -1;
}

/** @brief Whether two times differ by @p steps time steps (to 1e-6 of a
 *  time step: the simulation time accumulates rounding errors). */
static bool steps_apart(double later, double earlier, double time_step,
                        int steps) {
  return time_step > 0. and
         std::abs((later - earlier) - steps * time_step) <= 1e-6 * time_step;
}

/**
 * @brief Whether a call at @p sim_time starts a new MD step that follows the
 * two steps of @p history: the times are one time step apart each. Repeated
 * calls at the same time (the start of an integration, energy calculations)
 * and any other jump in time (a reset, a checkpoint without history) do not.
 * The decision is the same on all ranks (global times and history).
 */
static bool follows_history(icc_history const &history, double sim_time,
                            double time_step) {
  return history.n_entries == 2 and
         steps_apart(sim_time, history.time_now, time_step, 1) and
         steps_apart(history.time_now, history.time_prev, time_step, 1);
}

void ICCStar::iteration() {
  try {
    sanity_check();
  } catch (std::runtime_error const &err) {
    runtimeErrorMsg() << err.what();
    return;
  }

  auto &system = get_system();
  auto &cell_structure = *system.cell_structure;
  auto const &coulomb = system.coulomb;
  auto const prefactor = std::visit(
      [](auto const &ptr) { return ptr->prefactor; }, *coulomb.impl->solver);
  auto const pref = 1. / (prefactor * 2. * std::numbers::pi);
  auto const kernel = coulomb.pair_force_kernel();
  icc_cfg.citeration = 0;

  auto const sim_time = system.get_sim_time();
  auto const time_step = system.get_time_step();
  auto const n_icc = static_cast<std::size_t>(icc_cfg.n_icc);
  // A repeated call at the time of the newest entry restarts from the
  // charges that call started from (q_start); a call at the next time step
  // starts from the charges extrapolated from the two previous steps,
  // q = 2 q(t) - q(t - dt). Both need the entries of all local ICC particles
  // on this rank; the decision is collective.
  auto const repeated = icc_cfg.extrapolate and history.n_entries > 0 and
                        steps_apart(sim_time, history.time_now, time_step, 0);
  auto restart = false;
  auto extrapolated = false;
  if (icc_cfg.extrapolate) {
    auto const holds = [](std::vector<char> const &local, int id) {
      return static_cast<std::size_t>(id) < local.size() and
             local[static_cast<std::size_t>(id)] != 0;
    };
    auto holds_now = true;
    auto holds_prev = true;
    cell_structure.for_each_local_particle(
        [&](Particle const &p) {
          auto const id = icc_index(icc_cfg, p.id());
          if (id >= 0) {
            holds_now = holds_now and holds(history.local_now, id);
            holds_prev = holds_prev and holds(history.local_prev, id);
          }
        },
        false);
    auto const holds_local = (holds_now ? 1 : 0) | (holds_prev ? 2 : 0);
    auto const holds_all = boost::mpi::all_reduce(
        comm_cart, holds_local, boost::mpi::bitwise_and<int>());
    restart =
        repeated and history.q_start.size() == n_icc and (holds_all & 1) != 0;
    extrapolated = not repeated and
                   follows_history(history, sim_time, time_step) and
                   holds_all == 3;
  }
  if (restart) {
    cell_structure.for_each_local_particle([this](Particle &p) {
      auto const id = icc_index(icc_cfg, p.id());
      if (id >= 0) {
        p.q() = history.q_start[static_cast<std::size_t>(id)];
      }
    });
  } else if (extrapolated) {
    cell_structure.for_each_local_particle([this](Particle &p) {
      auto const id = icc_index(icc_cfg, p.id());
      if (id >= 0) {
        auto const i = static_cast<std::size_t>(id);
        p.q() = 2. * history.q_now[i] - history.q_prev[i];
      }
    });
  }
  if (restart or extrapolated) {
    cell_structure.ghosts_update(Cells::DATA_PART_PROPERTIES);
    update_aosoa_charges(cell_structure);
  }
  if (restart) {
    extrapolated = history.extrapolated;
  } else if (icc_cfg.extrapolate) {
    history.q_start.resize(n_icc);
    cell_structure.for_each_local_particle([this](Particle const &p) {
      auto const id = icc_index(icc_cfg, p.id());
      if (id >= 0) {
        history.q_start[static_cast<std::size_t>(id)] = p.q();
      }
    });
  }
  // A fixed number of iterations instead of the convergence test; with
  // extrapolation only in the calls that extrapolated.
  auto const fixed =
      icc_cfg.iterations > 0 and (extrapolated or not icc_cfg.extrapolate);
  auto const n_iterations = fixed ? icc_cfg.iterations : icc_cfg.max_iterations;

  using execution_space = Kokkos::DefaultHostExecutionSpace;
  auto const &unique_particles = cell_structure.get_unique_particles();
  auto &local_force = cell_structure.get_local_force();

  auto global_max_rel_diff = 0.;
  auto const n_local = cell_structure.count_local_particles();
  std::vector<double> running_density_max;

  for (int j = 0; j < n_iterations; j++) {
    auto charge_density_max = 0.;

    // calculate electrostatic forces (SR+LR) excluding self-interactions
    force_calc_icc(system, cell_structure, kernel);
    system.coulomb.calc_long_range_force();
    // Reduce the scattered forces into the particles before the ghost force
    // reduction: the short-range kernel scatters onto ghosts too, and those
    // contributions only reach their owners via ghosts_reduce_forces.
    cell_structure.contribute_and_reset_force_replicas();
    kokkos_parallel_range_for<execution_space>(
        "reduction", std::size_t{0}, unique_particles.size(),
        [&local_force, &unique_particles](std::size_t const i) {
          auto &force = unique_particles.at(i)->force();
          force[0] += local_force(i, 0);
          force[1] += local_force(i, 1);
          force[2] += local_force(i, 2);
        });
    Kokkos::fence();
    cell_structure.ghosts_reduce_forces();

    auto max_rel_diff = 0.;

    // Per-particle charge update. The relative difference uses a running
    // maximum of the old charge densities in particle order, so that maximum
    // is computed serially from per-particle values before the parallel
    // update; this reproduces the serial loop exactly.
    running_density_max.assign(n_local, 0.);
    kokkos_parallel_range_for<execution_space>(
        "icc_density_old", std::size_t{0}, n_local, [&](std::size_t const i) {
          auto const &p = *unique_particles.at(i);
          auto const pid = p.id();
          if (pid >= icc_cfg.first_id and
              pid < icc_cfg.n_icc + icc_cfg.first_id and p.q() != 0.) {
            running_density_max[i] =
                std::abs(p.q() / icc_cfg.areas[pid - icc_cfg.first_id]);
          }
        });
    Kokkos::fence();
    for (std::size_t i = 0; i < n_local; ++i) {
      charge_density_max = std::max(charge_density_max, running_density_max[i]);
      running_density_max[i] = charge_density_max;
    }

    int n_zero_charge = 0;
    int n_zero_field = 0;
    auto constexpr no_particle = std::numeric_limits<std::size_t>::max();
    auto first_too_large = no_particle;
    Kokkos::parallel_reduce(
        "icc_charge_update", Kokkos::RangePolicy<execution_space>(0, n_local),
        [&](std::size_t const i, double &max_diff, int &zero_charge,
            int &zero_field, std::size_t &too_large) {
          auto &p = *unique_particles.at(i);
          auto const pid = p.id();
          if (pid < icc_cfg.first_id or pid >= icc_cfg.n_icc + icc_cfg.first_id)
            return;
          if (p.q() == 0.) {
            zero_charge += 1;
            return;
          }
          auto const id = pid - icc_cfg.first_id;
          /* the dielectric-related prefactor: */
          auto const eps_in = icc_cfg.epsilons[id];
          auto const eps_out = icc_cfg.eps_out;
          auto const del_eps = (eps_in - eps_out) / (eps_in + eps_out);
          /* calculate the electric field at the certain position */
          auto const local_e_field = p.force() / p.q() + icc_cfg.ext_field;

          if (local_e_field.norm2() == 0.) {
            zero_field += 1;
          }

          auto const charge_density_old = p.q() / icc_cfg.areas[id];

          auto const charge_density_update =
              del_eps * pref * (local_e_field * icc_cfg.normals[id]) +
              2. * icc_cfg.eps_out / (icc_cfg.eps_out + icc_cfg.epsilons[id]) *
                  icc_cfg.sigmas[id];
          /* relative variation: never use an estimator which can be negative
           * here */
          auto const charge_density_new =
              (1. - icc_cfg.relaxation) * charge_density_old +
              (icc_cfg.relaxation) * charge_density_update;

          /* Take the largest error to check for convergence */
          auto const relative_difference =
              std::abs((charge_density_new - charge_density_old) /
                       (running_density_max[i] +
                        std::abs(charge_density_new + charge_density_old)));

          max_diff = std::max(max_diff, relative_difference);

          p.q() = charge_density_new * icc_cfg.areas[id];

          /* check if the charge now is more than 1e6, to determine if ICC
           * still leads to reasonable results. This is kind of an arbitrary
           * measure but does a good job of spotting divergence! */
          if (std::abs(p.q()) > 1e6) {
            too_large = std::min(too_large, i);
          }
        },
        Kokkos::Max<double>(max_rel_diff), Kokkos::Sum<int>(n_zero_charge),
        Kokkos::Sum<int>(n_zero_field),
        Kokkos::Min<std::size_t>(first_too_large));
    Kokkos::fence();
    // Kokkos::Max starts from its identity; keep the serial starting value 0
    max_rel_diff = std::max(max_rel_diff, 0.);

    if (n_zero_charge != 0) {
      runtimeErrorMsg() << "ICC found zero electric charge on a particle. This "
                           "must never happen";
    }
    if (n_zero_field != 0) {
      runtimeErrorMsg() << "ICC found zero electric field on a charge. This "
                           "must never happen";
    }
    if (first_too_large != no_particle) {
      auto const &p = *unique_particles.at(first_too_large);
      runtimeErrorMsg() << "Particle with id " << p.id()
                        << " has a charge (q=" << p.q()
                        << ") that is too large for the ICC algorithm";
      max_rel_diff = std::numeric_limits<double>::max();
    }

    /* Update charges on ghosts. */
    cell_structure.ghosts_update(Cells::DATA_PART_PROPERTIES);
    // refresh local properties
    update_aosoa_charges(cell_structure);

    icc_cfg.citeration++;

    boost::mpi::all_reduce(comm_cart, max_rel_diff, global_max_rel_diff,
                           boost::mpi::maximum<double>());

    if (not fixed and global_max_rel_diff < icc_cfg.convergence)
      break;
  }

  // The iterations above scattered coulomb forces into the local force
  // buffers; leave them zeroed so the force calculation that follows this
  // charge update does not accumulate on top of stale contributions.
  cell_structure.reset_local_force_buffers();

  if (not fixed and global_max_rel_diff > icc_cfg.convergence) {
    runtimeErrorMsg()
        << "ICC failed to converge in the given number of maximal steps.";
  }

  if (icc_cfg.extrapolate) {
    // A call at a new time shifts the history; a repeated call at the same
    // time replaces the newest entry.
    if (not repeated) {
      std::swap(history.q_prev, history.q_now);
      std::swap(history.local_prev, history.local_now);
      history.time_prev = history.time_now;
      history.time_now = sim_time;
      history.n_entries = std::min(history.n_entries + 1, 2);
    }
    history.extrapolated = extrapolated;
    history.q_prev.resize(n_icc);
    history.q_now.resize(n_icc);
    history.local_prev.resize(n_icc, 0);
    history.local_now.assign(n_icc, 0);
    cell_structure.for_each_local_particle([this](Particle const &p) {
      auto const id = icc_index(icc_cfg, p.id());
      if (id >= 0) {
        auto const i = static_cast<std::size_t>(id);
        history.q_now[i] = p.q();
        history.local_now[i] = 1;
      }
    });
  }

  system.on_particle_charge_change();
  // The iterations replaced the particle forces by the electrostatic forces
  // on the induced charges. A call outside of the force calculation (the
  // start of an integration, energy calculations) must not leave them for
  // the next time step; in the force calculation, the forces are computed
  // next and the flag is cleared.
  system.propagation->recalc_forces = true;
}

icc_history ICCStar::gather_history() const {
  auto const &cell_structure = *get_system().cell_structure;
  auto const n = static_cast<std::size_t>(icc_cfg.n_icc);
  auto const has_start = history.q_start.size() == n;
  std::vector<int> ids;
  std::vector<int> levels;
  std::vector<double> q_prev;
  std::vector<double> q_now;
  std::vector<double> q_start;
  if (history.n_entries > 0) {
    cell_structure.for_each_local_particle(
        [&](Particle const &p) {
          auto const id = icc_index(icc_cfg, p.id());
          if (id >= 0) {
            auto const i = static_cast<std::size_t>(id);
            auto const holds = [i](std::vector<char> const &local) {
              return i < local.size() and local[i] != 0;
            };
            // the number of entries this rank holds for the particle
            levels.push_back(holds(history.local_now)
                                 ? (holds(history.local_prev) ? 2 : 1)
                                 : 0);
            ids.push_back(id);
            q_prev.push_back(history.q_prev[i]);
            q_now.push_back(history.q_now[i]);
            q_start.push_back(has_start ? history.q_start[i] : 0.);
          }
        },
        false); // serial: the buffers in the same order
  }
  Utils::Mpi::gather_buffer(ids, comm_cart);
  Utils::Mpi::gather_buffer(levels, comm_cart);
  Utils::Mpi::gather_buffer(q_prev, comm_cart);
  Utils::Mpi::gather_buffer(q_now, comm_cart);
  Utils::Mpi::gather_buffer(q_start, comm_cart);
  icc_history out;
  out.n_entries = history.n_entries;
  out.time_prev = history.time_prev;
  out.time_now = history.time_now;
  out.extrapolated = history.extrapolated;
  if (comm_cart.rank() == 0 and history.n_entries > 0) {
    if (ids.size() != n) {
      throw std::runtime_error("ICC history: found " +
                               std::to_string(ids.size()) + " of the " +
                               std::to_string(n) + " ICC particles");
    }
    // entries that the present owner of a particle does not hold (it changed
    // rank) are dropped: only the complete entries are returned
    out.n_entries =
        std::min(history.n_entries, *std::ranges::min_element(levels));
    if (out.n_entries == 0) {
      return icc_history{};
    }
    out.q_prev.assign(n, 0.);
    out.q_now.assign(n, 0.);
    if (has_start) {
      out.q_start.assign(n, 0.);
    }
    for (std::size_t k = 0; k < ids.size(); ++k) {
      auto const i = static_cast<std::size_t>(ids[k]);
      out.q_prev[i] = q_prev[k];
      out.q_now[i] = q_now[k];
      if (has_start) {
        out.q_start[i] = q_start[k];
      }
    }
  }
  return out;
}

void ICCStar::set_history(icc_history new_history) {
  if (new_history.n_entries < 0 or new_history.n_entries > 2) {
    throw std::domain_error("ICC history: 'n_entries' must be 0, 1 or 2");
  }
  auto const n = static_cast<std::size_t>(icc_cfg.n_icc);
  if (new_history.n_entries > 0 and
      (new_history.q_prev.size() != n or new_history.q_now.size() != n)) {
    throw std::invalid_argument(
        "ICC history: 'q_prev' and 'q_now' need one entry per ICC particle");
  }
  if (new_history.n_entries > 0 and not new_history.q_start.empty() and
      new_history.q_start.size() != n) {
    throw std::invalid_argument(
        "ICC history: 'q_start' needs one entry per ICC particle");
  }
  if (new_history.n_entries == 0) {
    new_history = icc_history{};
  }
  // every rank holds the full arrays
  new_history.local_now.assign(n, new_history.n_entries >= 1 ? 1 : 0);
  new_history.local_prev.assign(n, new_history.n_entries == 2 ? 1 : 0);
  history = std::move(new_history);
}

void icc_data::sanity_checks() const {
  if (n_icc <= 0)
    throw std::domain_error("Parameter 'n_icc' must be >= 1");
  if (convergence <= 0.)
    throw std::domain_error("Parameter 'convergence' must be > 0");
  if (relaxation < 0. or relaxation > 2.)
    throw std::domain_error("Parameter 'relaxation' must be >= 0 and <= 2");
  if (max_iterations <= 0)
    throw std::domain_error("Parameter 'max_iterations' must be > 0");
  if (iterations < 0)
    throw std::domain_error("Parameter 'iterations' must be >= 0");
  if (first_id < 0)
    throw std::domain_error("Parameter 'first_id' must be >= 0");
  if (eps_out <= 0.)
    throw std::domain_error("Parameter 'eps_out' must be > 0");
  if (areas.size() != static_cast<std::size_t>(n_icc))
    throw std::invalid_argument("Parameter 'areas' has incorrect shape");
  if (epsilons.size() != static_cast<std::size_t>(n_icc))
    throw std::invalid_argument("Parameter 'epsilons' has incorrect shape");
  if (sigmas.size() != static_cast<std::size_t>(n_icc))
    throw std::invalid_argument("Parameter 'sigmas' has incorrect shape");
  if (normals.size() != static_cast<std::size_t>(n_icc))
    throw std::invalid_argument("Parameter 'normals' has incorrect shape");
}

ICCStar::ICCStar(icc_data data) {
  data.sanity_checks();
  icc_cfg = std::move(data);
}

void ICCStar::on_activation() const {
  sanity_check();
  auto &system = get_system();
  system.on_particle_charge_change();
}

struct SanityChecksICC {
  template <typename T> void operator()(std::shared_ptr<T> const &) const {}
#ifdef ESPRESSO_P3M
#ifdef ESPRESSO_CUDA
  void operator()(std::shared_ptr<CoulombP3M> const &p) const {
    if (p->is_gpu()) {
      throw std::runtime_error("ICC does not work with P3M on GPU");
    }
  }
#endif // ESPRESSO_CUDA
  void
  operator()(std::shared_ptr<ElectrostaticLayerCorrection> const &actor) const {
    if (actor->elc.dielectric_contrast_on) {
      throw std::runtime_error("ICC conflicts with ELC dielectric contrast");
    }
    std::visit(*this, actor->base_solver);
  }
#endif // ESPRESSO_P3M
  [[noreturn]] void operator()(std::shared_ptr<DebyeHueckel> const &) const {
    throw std::runtime_error("ICC does not work with DebyeHueckel.");
  }
  [[noreturn]] void operator()(std::shared_ptr<ReactionField> const &) const {
    throw std::runtime_error("ICC does not work with ReactionField.");
  }
};

void ICCStar::sanity_check() const {
  sanity_checks_active_solver();
#ifdef ESPRESSO_NPT
  if (get_system().has_npt_enabled()) {
    throw std::runtime_error("ICC does not work in the NpT ensemble");
  }
#endif
}

void ICCStar::sanity_checks_active_solver() const {
  auto &system = get_system();
  if (system.coulomb.impl->solver) {
    std::visit(SanityChecksICC(), *system.coulomb.impl->solver);
  } else {
    throw std::runtime_error("An electrostatics solver is needed by ICC");
  }
}

bool System::System::has_icc_enabled() const {
  return coulomb.impl->extension and
         std::holds_alternative<std::shared_ptr<ICCStar>>(
             *coulomb.impl->extension);
}

void System::System::update_icc_particles() {
  if (coulomb.impl->extension) {
    if (auto icc = std::get_if<std::shared_ptr<ICCStar>>(
            get_ptr(coulomb.impl->extension))) {
      (**icc).iteration();
    }
  }
}

#endif // ESPRESSO_ELECTROSTATICS
