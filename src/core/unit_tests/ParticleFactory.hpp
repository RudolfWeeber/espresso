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

#pragma once

#include "BondList.hpp"
#include "Particle.hpp"
#include "cell_system/CellStructure.hpp"
#include "particle_node.hpp"
#include "particle_store/VectorReference.hpp"
#include "system/System.hpp"

#include <utils/Vector.hpp>

#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>

namespace detail {
/** Plain value type of a @ref Particle getter's return type. */
template <typename R> struct ParticlePropertyValue {
  using type = std::remove_cvref_t<R>;
};
template <class T, std::size_t N, class Value>
struct ParticlePropertyValue<StridedReference<T, N, Value>> {
  using type = Value;
};
} // namespace detail

/** Fixture to create particles during a test and remove them at the end. */
struct ParticleFactory {
  ParticleFactory() = default;

  ~ParticleFactory() { clear_particles(); }

  void create_particle(Utils::Vector3d const &pos, int p_id, int type) {
    ::make_new_particle(p_id, pos);
    set_particle_property(p_id, &Particle::type, type);
    particle_cache.emplace_back(p_id);
  }

  void set_particle_type(int p_id, int type) const {
    set_particle_property(p_id, &Particle::type, type);
  }

  void set_particle_v(int p_id, Utils::Vector3d const &vel) const {
    set_particle_property(p_id, &Particle::v, vel);
  }

  void insert_particle_bond(int p_id, int bond_id,
                            std::vector<int> const &partner_ids) const {
    auto p = local_particle(p_id);
    if (p and not p->is_ghost()) {
      p->bonds().insert(BondView(bond_id, partner_ids));
    }
    System::get_system().on_particle_change();
  }

  template <typename R>
  void set_particle_property(
      int p_id, R (Particle::*getter)(),
      typename detail::ParticlePropertyValue<R>::type const &value) const {
    if (auto p = local_particle(p_id)) {
      ((*p).*getter)() = value;
    }
  }

  template <typename R>
  auto get_particle_property(int p_id, R (Particle::*getter)()) const {
    using Value = typename detail::ParticlePropertyValue<R>::type;
    std::optional<Value> opt = std::nullopt;
    if (auto p = local_particle(p_id)) {
      opt = Value(((*p).*getter)());
    }
    return opt;
  }

  void clear_particles() {
    for (auto pid : particle_cache) {
      remove_particle(pid);
    }
    particle_cache.clear();
  }

private:
  std::vector<int> particle_cache;

  /** Resolve @p p_id on this rank; empty if the rank does not hold it. */
  static std::optional<Particle> local_particle(int p_id) {
    auto &cell_structure = *System::get_system().cell_structure;
    // get_local_particle needs a synchronized store.
    cell_structure.ensure_particle_store_synchronized();
    return cell_structure.get_local_particle(p_id);
  }
};
