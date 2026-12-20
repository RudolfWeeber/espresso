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

#pragma once

/**
 * @file
 *
 * ICC is a method that allows to take into account the influence
 * of arbitrarily shaped dielectric interfaces. The dielectric
 * properties of a dielectric medium in the bulk of the simulation
 * box are taken into account by reproducing the jump in the electric
 * field at the interface with charge surface segments. The charge
 * density of the surface segments have to be determined
 * self-consistently using an iterative scheme. It can at present
 * be used with P3M, ELCP3M and MMM1D. For details see: @cite tyagi10a
 *
 * To set up ICC, first the dielectric boundary has to be modeled
 * by ESPResSo particles n_0...n_0+n where n_0 and n have to be passed
 * as a parameter to ICC.
 *
 * For the determination of the induced charges, only the forces acting
 * on the induced charges have to be determined. As P3M and the other
 * Coulomb solvers calculate all mutual forces, the force calculation
 * was modified to avoid the calculation of the short-range part
 * of the source-source force calculation. For different particle
 * data organisation schemes, this is performed differently.
 */

#include "config/config.hpp"

#ifdef ESPRESSO_ELECTROSTATICS

#include "system/Leaf.hpp"

#include <utils/Vector.hpp>

#include <vector>

/** ICC data structure */
struct icc_data {
  /** First id of ICC particle */
  int n_icc;
  /** maximum number of iterations */
  int max_iterations;
  /** bulk dielectric constant */
  double eps_out;
  /** areas of the particles */
  std::vector<double> areas;
  /** dielectric constants of the particles */
  std::vector<double> epsilons;
  /** surface charge density of the particles */
  std::vector<double> sigmas;
  /** convergence criteria */
  double convergence;
  /** surface normal vectors */
  std::vector<Utils::Vector3d> normals;
  /** external electric field */
  Utils::Vector3d ext_field;
  /** relaxation parameter */
  double relaxation;
  /** last number of iterations */
  int citeration;
  /** first ICC particle id */
  int first_id;
  /** start a new MD step from the charges extrapolated linearly from the
   *  two previous steps (@ref ICCStar::iteration) */
  bool extrapolate = false;
  /** if > 0: this many iterations per call instead of the convergence test
   *  (with @ref extrapolate, only in calls that extrapolated) */
  int iterations = 0;

  void sanity_checks() const;
};

/**
 * @brief Induced charges of the two previous MD steps, for the extrapolation.
 *
 * Indexed by ICC particle (id - first_id). Each rank fills the entries of
 * its local ICC particles. @ref time_prev and @ref time_now hold the
 * simulation times of the entries @ref q_prev and @ref q_now; @ref n_entries
 * says how many of them are set (0, 1 or 2).
 *
 * @ref q_start holds the charges the call at @ref time_now started from and
 * @ref extrapolated whether that call extrapolated. A repeated call at
 * @ref time_now (the start of an integration, energy calculations) restarts
 * from them and replaces @ref q_now, so it reproduces the charges of the
 * step instead of iterating further from them. Without @ref q_start (a
 * history set without it), a repeated call starts from the present charges.
 *
 * @ref local_now and @ref local_prev mark the entries this rank holds (it
 * wrote them for its local ICC particles, or they were set on all ranks).
 * If an ICC particle changed rank, its new owner lacks the entries; the
 * calls then iterate until convergence until the history is complete again.
 */
struct icc_history {
  int n_entries = 0;
  double time_prev = 0.;
  double time_now = 0.;
  std::vector<double> q_prev;
  std::vector<double> q_now;
  std::vector<double> q_start;
  bool extrapolated = false;
  std::vector<char> local_prev;
  std::vector<char> local_now;
};

struct ICCStar : public System::Leaf<ICCStar> {
  /** ICC parameters */
  icc_data icc_cfg;
  /** induced charges of the previous MD steps (@ref icc_data::extrapolate) */
  icc_history history;

  ICCStar(icc_data data);

  /**
   * The main iterative scheme, where the surface element charges are calculated
   * self-consistently.
   */
  void iteration();

  /** @brief The history on the head node, gathered from all ranks: per ICC
   *  particle (id - first_id) the charges q_prev and q_now (collective). */
  icc_history gather_history() const;
  /** @brief Set the history on every rank (collective; the same values on
   *  all ranks, e.g. from a checkpoint). */
  void set_history(icc_history new_history);

  void on_activation() const;
  void sanity_checks_active_solver() const;
  void sanity_check() const;
};

#endif // ESPRESSO_ELECTROSTATICS
