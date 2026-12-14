/*
 * Copyright (C) 2010-2026 The ESPResSo project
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

#include <config/config.hpp>

#include "BondList.hpp"
#include "PropagationMode.hpp"
#include "particle_store/ParticleParameters.hpp"
#include "particle_store/ParticleStore.hpp"

#include <utils/Vector.hpp>
#include <utils/compact_vector.hpp>
#include <utils/math/quaternion.hpp>
#include <utils/quaternion.hpp>

#include <boost/serialization/is_bitwise_serializable.hpp>
#include <boost/serialization/level.hpp>

#include <cassert>
#include <cstddef>
#include <cstdint>

namespace detail {
constexpr inline bool get_nth_bit(uint8_t const bitfield,
                                  unsigned int const bit_idx) {
  return bitfield & (1u << bit_idx);
}
} // namespace detail

// The cold parameter PODs are defined in particle_store/ParticleParameters.hpp.

/** Force information on a particle. Forces of ghost particles are
 *  collected and added up to the force of the original particle.
 */
struct ParticleForce {
  ParticleForce() = default;
  ParticleForce(ParticleForce const &) = default;
  ParticleForce &operator=(ParticleForce const &) = default;
  ParticleForce(const Utils::Vector3d &f) : f(f) {}
#ifdef ESPRESSO_ROTATION
  ParticleForce(const Utils::Vector3d &f, const Utils::Vector3d &torque)
      : f(f), torque(torque) {}
#endif

  friend ParticleForce operator+(ParticleForce const &lhs,
                                 ParticleForce const &rhs) {
    ParticleForce result = lhs;
    result += rhs;
    return result;
  }

  ParticleForce &operator+=(ParticleForce const &rhs) {
    f += rhs.f;
#ifdef ESPRESSO_ROTATION
    torque += rhs.torque;
#endif
    return *this;
  }

  /** force. */
  Utils::Vector3d f = {0., 0., 0.};

#ifdef ESPRESSO_ROTATION
  /** torque in lab frame. */
  Utils::Vector3d torque = {0., 0., 0.};
#endif

  template <class Archive> void serialize(Archive &ar, long int /* version */) {
    ar & f;
#ifdef ESPRESSO_ROTATION
    ar & torque;
#endif
  }
};

/** @brief Non-owning view of one particle stored in a @ref ParticleStore.
 *
 *  A view is a store pointer and a row; all data lives in the store.
 *  A default-constructed view is unbound and must be attached before use.
 *  Copies alias the same row.
 */
struct Particle { // NOLINT(bugprone-exception-escape)
private:
  /** The store this view reads/writes; null while unbound. */
  ParticleStore *m_particle_store = nullptr;
  /** Row of this particle in @c m_particle_store; -1 while unbound. */
  int m_store_row = -1;

  /** Defaults returned by accessors of compiled-out features. */
#ifndef ESPRESSO_MASS
  static constexpr double mass_fallback{1.0};
#endif
#ifndef ESPRESSO_ROTATIONAL_INERTIA
  static constexpr Utils::Vector3d rinertia_fallback = {1., 1., 1.};
#endif
#ifndef ESPRESSO_ELECTROSTATICS
  static constexpr double q_fallback{0.0};
#endif

public:
  void attach_to_store(ParticleStore &store, int const row) {
    m_particle_store = &store;
    m_store_row = row;
  }
  auto store() const { return m_particle_store; }
  auto store_row() const { return m_store_row; }

  int const &id() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->id(m_store_row);
  }
  int &id() {
    assert(m_particle_store != nullptr);
    return m_particle_store->id(m_store_row);
  }
  int const &mol_id() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->mol_id(m_store_row);
  }
  int &mol_id() {
    assert(m_particle_store != nullptr);
    return m_particle_store->mol_id(m_store_row);
  }
  int const &type() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->type(m_store_row);
  }
  int &type() {
    assert(m_particle_store != nullptr);
    return m_particle_store->type(m_store_row);
  }

  int const &propagation() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->propagation(m_store_row);
  }
  int &propagation() {
    assert(m_particle_store != nullptr);
    return m_particle_store->propagation(m_store_row);
  }

  bool operator==(Particle const &rhs) const { return id() == rhs.id(); }

  bool operator!=(Particle const &rhs) const { return id() != rhs.id(); }

  BondList const &bonds() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->bonds_sidecar_reference(m_store_row);
  }
  BondList &bonds() {
    assert(m_particle_store != nullptr);
    return m_particle_store->bonds_sidecar_reference(m_store_row);
  }

  Utils::Vector3d pos() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_value(m_store_row);
  }
  VectorReference pos() {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_reference(m_store_row);
  }
  Utils::Vector3d v() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->velocity_value(m_store_row);
  }
  VectorReference v() {
    assert(m_particle_store != nullptr);
    return m_particle_store->velocity_reference(m_store_row);
  }
  VectorReference force() {
    assert(m_particle_store != nullptr);
    return m_particle_store->force_reference(m_store_row);
  }
  Utils::Vector3d force() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->force_value(m_store_row);
  }
  /** @brief Whether this is a ghost particle, i.e. its row is past the
   *  local rows of the store. */
  bool is_ghost() const {
    assert(m_particle_store != nullptr);
    return static_cast<std::size_t>(m_store_row) >=
           m_particle_store->number_of_local_particles();
  }
  VectorReference pos_at_last_verlet_update() {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_at_last_verlet_update_reference(
        m_store_row);
  }
  Utils::Vector3d pos_at_last_verlet_update() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_at_last_verlet_update_value(m_store_row);
  }
  Utils::Vector3i image_box() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->image_box_value(m_store_row);
  }
  IntegerVectorReference image_box() {
    assert(m_particle_store != nullptr);
    return m_particle_store->image_box_reference(m_store_row);
  }
  double lees_edwards_offset() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->lees_edwards_offset(m_store_row);
  }
  double &lees_edwards_offset() {
    assert(m_particle_store != nullptr);
    return m_particle_store->lees_edwards_offset(m_store_row);
  }
  short lees_edwards_flag() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->lees_edwards_flag(m_store_row);
  }
  short &lees_edwards_flag() {
    assert(m_particle_store != nullptr);
    return m_particle_store->lees_edwards_flag(m_store_row);
  }

#ifdef ESPRESSO_MASS
  double const &mass() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->mass(m_store_row);
  }
  double &mass() {
    assert(m_particle_store != nullptr);
    return m_particle_store->mass(m_store_row);
  }
#else
  constexpr auto &mass() const { return mass_fallback; }
#endif
#ifdef ESPRESSO_ROTATION
  std::uint8_t const &rotation() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->rotation(m_store_row);
  }
  std::uint8_t &rotation() {
    assert(m_particle_store != nullptr);
    return m_particle_store->rotation(m_store_row);
  }
  bool can_rotate() const { return static_cast<bool>(rotation()); }
  bool can_rotate_around(unsigned int const axis) const {
    assert(axis <= 2u);
    return detail::get_nth_bit(rotation(), axis);
  }
  void set_can_rotate_around(unsigned int const axis, bool const rot_flag) {
    assert(axis <= 2u);
    if (rot_flag) {
      rotation() |= static_cast<uint8_t>(1u << axis);
    } else {
      rotation() &= static_cast<uint8_t>(~(1u << axis));
    }
  }
  void set_can_rotate_all_axes() { rotation() = static_cast<uint8_t>(0b111u); }
  void set_cannot_rotate_all_axes() {
    rotation() = static_cast<uint8_t>(0b000u);
  }
  Utils::Quaternion<double> quat() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->quaternion_value(m_store_row);
  }
  QuaternionReference quat() {
    assert(m_particle_store != nullptr);
    return m_particle_store->quaternion_reference(m_store_row);
  }
  VectorReference torque() {
    assert(m_particle_store != nullptr);
    return m_particle_store->torque_reference(m_store_row);
  }
  Utils::Vector3d torque() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->torque_value(m_store_row);
  }
  Utils::Vector3d omega() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->angular_velocity_value(m_store_row);
  }
  VectorReference omega() {
    assert(m_particle_store != nullptr);
    return m_particle_store->angular_velocity_reference(m_store_row);
  }
#ifdef ESPRESSO_EXTERNAL_FORCES
  Utils::Vector3d ext_torque() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_torque_value(m_store_row);
  }
  VectorReference ext_torque() {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_torque_reference(m_store_row);
  }
#endif // ESPRESSO_EXTERNAL_FORCES
  auto calc_director() const {
    return Utils::convert_quaternion_to_director(quat());
  }
#else  // ESPRESSO_ROTATION
  constexpr auto can_rotate() const { return false; }
  constexpr auto can_rotate_around(unsigned int const) const { return false; }
#endif // ESPRESSO_ROTATION
#ifdef ESPRESSO_DIPOLES
  double const &dipm() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->dipm(m_store_row);
  }
  double &dipm() {
    assert(m_particle_store != nullptr);
    return m_particle_store->dipm(m_store_row);
  }
  auto calc_dip() const { return calc_director() * dipm(); }
#endif
#ifdef ESPRESSO_THERMAL_STONER_WOHLFARTH
  ThermalStonerWohlfarthParameters &magnetodynamics() {
    assert(m_particle_store != nullptr);
    return m_particle_store->magnetodynamics(m_store_row);
  }
  ThermalStonerWohlfarthParameters const &magnetodynamics() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->magnetodynamics(m_store_row);
  }
  auto const &stoner_wohlfarth_is_enabled() const {
    return magnetodynamics().is_enabled;
  }
  auto &stoner_wohlfarth_is_enabled() { return magnetodynamics().is_enabled; }
  auto const &stoner_wohlfarth_phi_0() const { return magnetodynamics().phi0; }
  auto &stoner_wohlfarth_phi_0() { return magnetodynamics().phi0; }
  auto const &saturation_magnetization() const {
    return magnetodynamics().sat_mag;
  }
  auto &saturation_magnetization() { return magnetodynamics().sat_mag; }
  auto const &magnetic_anisotropy_field_inv() const {
    return magnetodynamics().ani_fld_inv;
  }
  auto &magnetic_anisotropy_field_inv() {
    return magnetodynamics().ani_fld_inv;
  }
  auto const &magnetic_anisotropy_energy() const {
    return magnetodynamics().ani_energy;
  }
  auto &magnetic_anisotropy_energy() { return magnetodynamics().ani_energy; }
  auto const &stoner_wohlfarth_tau0_inv() const {
    return magnetodynamics().tau0_inv;
  }
  auto &stoner_wohlfarth_tau0_inv() { return magnetodynamics().tau0_inv; }
  auto const &stoner_wohlfarth_dt_incr() const {
    return magnetodynamics().dt_incr;
  }
  auto &stoner_wohlfarth_dt_incr() { return magnetodynamics().dt_incr; }
#endif // ESPRESSO_THERMAL_STONER_WOHLFARTH
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  Utils::Vector3d dip_fld() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->dip_fld_value(m_store_row);
  }
  VectorReference dip_fld() {
    assert(m_particle_store != nullptr);
    return m_particle_store->dip_fld_reference(m_store_row);
  }
#endif
#ifdef ESPRESSO_ROTATIONAL_INERTIA
  Utils::Vector3d rinertia() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->rinertia_value(m_store_row);
  }
  VectorReference rinertia() {
    assert(m_particle_store != nullptr);
    return m_particle_store->rinertia_reference(m_store_row);
  }
#else
  constexpr auto &rinertia() const { return rinertia_fallback; }
#endif
#ifdef ESPRESSO_ELECTROSTATICS
  double const &q() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->q(m_store_row);
  }
  double &q() {
    assert(m_particle_store != nullptr);
    return m_particle_store->q(m_store_row);
  }
#else
  constexpr auto &q() const { return q_fallback; }
#endif
#ifdef ESPRESSO_LB_ELECTROHYDRODYNAMICS
  Utils::Vector3d mu_E() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->mu_E_value(m_store_row);
  }
  VectorReference mu_E() {
    assert(m_particle_store != nullptr);
    return m_particle_store->mu_E_reference(m_store_row);
  }
#endif
#ifdef ESPRESSO_VIRTUAL_SITES
  auto is_virtual() const {
    return (propagation() & (PropagationMode::TRANS_VS_RELATIVE |
                             PropagationMode::TRANS_VS_CENTER_OF_MASS |
                             PropagationMode::ROT_VS_RELATIVE |
                             PropagationMode::ROT_VS_INDEPENDENT |
                             PropagationMode::TRANS_LB_TRACER)) != 0;
  }
#else
  constexpr auto is_virtual() const { return false; }
#endif // ESPRESSO_VIRTUAL_SITES
#ifdef ESPRESSO_VIRTUAL_SITES_RELATIVE
  VirtualSitesRelativeParameters &vs_relative() {
    assert(m_particle_store != nullptr);
    return m_particle_store->vs_relative(m_store_row);
  }
  VirtualSitesRelativeParameters const &vs_relative() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->vs_relative(m_store_row);
  }
#endif // ESPRESSO_VIRTUAL_SITES_RELATIVE
#ifdef ESPRESSO_THERMOSTAT_PER_PARTICLE
#ifdef ESPRESSO_PARTICLE_ANISOTROPY
  Utils::Vector3d gamma() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_value(m_store_row);
  }
  VectorReference gamma() {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_reference(m_store_row);
  }
#else
  double gamma() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_value(m_store_row);
  }
  double &gamma() {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_reference(m_store_row);
  }
#endif // ESPRESSO_PARTICLE_ANISOTROPY
#ifdef ESPRESSO_ROTATION
#ifdef ESPRESSO_PARTICLE_ANISOTROPY
  Utils::Vector3d gamma_rot() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_rot_value(m_store_row);
  }
  VectorReference gamma_rot() {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_rot_reference(m_store_row);
  }
#else
  double gamma_rot() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_rot_value(m_store_row);
  }
  double &gamma_rot() {
    assert(m_particle_store != nullptr);
    return m_particle_store->gamma_rot_reference(m_store_row);
  }
#endif // ESPRESSO_PARTICLE_ANISOTROPY
#endif // ESPRESSO_ROTATION
#endif // ESPRESSO_THERMOSTAT_PER_PARTICLE
#ifdef ESPRESSO_EXTERNAL_FORCES
  std::uint8_t const &fixed() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_flag(m_store_row);
  }
  std::uint8_t &fixed() {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_flag(m_store_row);
  }
  bool has_fixed_coordinates() const { return static_cast<bool>(fixed()); }
  /** @brief Fixed-coordinate bitfield; bit @c axis set means fixed. Lets hot
   *  loops read the column once instead of per axis. */
  std::uint8_t fixed_flags_byte() const { return fixed(); }
  bool is_fixed_along(unsigned int const axis) const {
    assert(axis <= 2u);
    return detail::get_nth_bit(fixed(), axis);
  }
  void set_fixed_along(unsigned int const axis, bool const fixed_flag) {
    // set new flag
    if (fixed_flag) {
      fixed() |= static_cast<uint8_t>(1u << axis);
    } else {
      fixed() &= static_cast<uint8_t>(~(1u << axis));
    }
  }
  Utils::Vector3d ext_force() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_force_value(m_store_row);
  }
  VectorReference ext_force() {
    assert(m_particle_store != nullptr);
    return m_particle_store->ext_force_reference(m_store_row);
  }
#else  // ESPRESSO_EXTERNAL_FORCES
  constexpr bool has_fixed_coordinates() const { return false; }
  constexpr std::uint8_t fixed_flags_byte() const {
    return static_cast<std::uint8_t>(0u);
  }
  constexpr bool is_fixed_along(unsigned int const) const { return false; }
#endif // ESPRESSO_EXTERNAL_FORCES
#ifdef ESPRESSO_ENGINE
  ParticleParametersSwimming &swimming() {
    assert(m_particle_store != nullptr);
    return m_particle_store->swimming(m_store_row);
  }
  ParticleParametersSwimming const &swimming() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->swimming(m_store_row);
  }
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
  Utils::Vector3d pos_last_time_step() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_last_time_step_value(m_store_row);
  }
  VectorReference pos_last_time_step() {
    assert(m_particle_store != nullptr);
    return m_particle_store->position_last_time_step_reference(m_store_row);
  }
  // Per-iteration RATTLE scratch; not serialized.
  VectorReference rattle_correction() {
    assert(m_particle_store != nullptr);
    return m_particle_store->rattle_correction_reference(m_store_row);
  }
  Utils::Vector3d rattle_correction() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->rattle_correction_value(m_store_row);
  }
#endif

#ifdef ESPRESSO_EXCLUSIONS
  Utils::compact_vector<int> &exclusions() {
    assert(m_particle_store != nullptr);
    return m_particle_store->exclusions_sidecar_reference(m_store_row);
  }
  Utils::compact_vector<int> const &exclusions() const {
    assert(m_particle_store != nullptr);
    return m_particle_store->exclusions_sidecar_reference(m_store_row);
  }
  bool has_exclusion(int pid) const {
    return std::ranges::find(exclusions(), pid) != exclusions().end();
  }
#endif
  /** @brief Force and, with rotation, torque. */
  ParticleForce force_and_torque() const {
#ifdef ESPRESSO_ROTATION
    return {force(), torque()};
#else
    return {force()};
#endif
  }
  /** @brief Set the force and, with rotation, the torque. */
  void set_force_and_torque(ParticleForce const &value) {
    force() = value.f;
#ifdef ESPRESSO_ROTATION
    torque() = value.torque;
#endif
  }
  /** @brief Add to the force and, with rotation, to the torque. */
  void add_force_and_torque(ParticleForce const &value) {
    force() += value.f;
#ifdef ESPRESSO_ROTATION
    torque() += value.torque;
#endif
  }
};

// Particle is a view; it must not grow data members.
static_assert(sizeof(Particle) <= 2u * sizeof(void *),
              "Particle must be a two-word view (store pointer + row)");

BOOST_CLASS_IMPLEMENTATION(ParticleForce, object_serializable)
#ifdef ESPRESSO_ENGINE
BOOST_CLASS_IMPLEMENTATION(ParticleParametersSwimming, object_serializable)
#endif
#ifdef ESPRESSO_THERMAL_STONER_WOHLFARTH
BOOST_CLASS_IMPLEMENTATION(ThermalStonerWohlfarthParameters,
                           object_serializable)
#endif
#ifdef ESPRESSO_VIRTUAL_SITES_RELATIVE
BOOST_CLASS_IMPLEMENTATION(VirtualSitesRelativeParameters, object_serializable)
#endif

#ifdef ESPRESSO_ENGINE
BOOST_IS_BITWISE_SERIALIZABLE(ParticleParametersSwimming)
#endif
#ifdef ESPRESSO_THERMAL_STONER_WOHLFARTH
BOOST_IS_BITWISE_SERIALIZABLE(ThermalStonerWohlfarthParameters)
#endif
BOOST_IS_BITWISE_SERIALIZABLE(ParticleForce)
#ifdef ESPRESSO_VIRTUAL_SITES_RELATIVE
BOOST_IS_BITWISE_SERIALIZABLE(VirtualSitesRelativeParameters)
#endif
