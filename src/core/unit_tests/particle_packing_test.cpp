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

#include "BoxGeometry.hpp"
#include "ghosts.hpp"
#include "ghosts/particle_packing.hpp"

#include <utils/Vector.hpp>

using namespace GhostComm;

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
}
