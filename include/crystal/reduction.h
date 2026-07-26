/*Copyright (C) 2018-2022,2026 Marco M. Mosca

This file is part of crystal-structure.

crystal-structure is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

crystal-structure is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with crystal-structure. If not, see <https://www.gnu.org/licenses/>.
*/
#ifndef _UNITCELLREDUCTION_H
#define _UNITCELLREDUCTION_H

#include <crystal/logging.h>
#include <vector>
#include <Eigen/Dense>
#include <cmath>
#include <crystal/geom.h>
#include <queue>
#include <map>

/**
 * @brief Reduces the Unit Cell with Niggli's algorithm.
 * @param cell_parameters Unit cell parameters in the order
 *        `{||a||, ||b||, ||c||, alpha, beta, gamma}`.
 *        The first three values are edge lengths and the last three are their opposite angles (degrees).
 *        After the call they will be modified accordingly with the new parameters of the reduced unit cell
 * 
 * @param transform A non-initialized matrix. After the call it will be the transformation matrix the can be used to transform any point to the new Cartesian system.
 * @param total_reduced Non-initialized boolean. After the call it will store True if the unit cell needed reduction, otherwise False.
 * @return The new Cartesian system with vector bases as columns.
 */
Eigen::Matrix3d reduceUnitCell(std::vector<double> &cell_parameters, Eigen::Matrix3d &transform, bool &total_reduced);

#endif // !_UNITCELLREDUCTION_H
