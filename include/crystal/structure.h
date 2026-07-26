/**Copyright (C) 2018-2022,2026 Marco M. Mosca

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
#ifndef _CRYSTAL_STRUCTURE_H
#define _CRYSTAL_STRUCTURE_H

#include <stdio.h>
#include <Eigen/Dense>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <gemmi/smcif.hpp>
#include <crystal/geom.h>
#include <crystal/reduction.h>
#include <periodic_point_cloud/periodicpointcloud.h>
#include <crystal/chem.h>

namespace Crystal {

	/** 
	 * @brief Unit Cell of a 3D crystal.
	 */
	class UnitCell {
	public:
		/**
		 * @brief Unit cell parameters in the order
		 * 	`{||a||, ||b||, ||c||, alpha, beta, gamma}`.
		 * 	The first three values are edge lengths and the last three are
		 * 	their opposite angles (degrees).
		 */
		std::vector<double> cell_parameters;
		/**
		 * @brief The vector components of a unit cell.
		 */
		Eigen::Vector3d v_a, v_b, v_c;
		
		/**
		 * @brief Computes the volume of the unit cell.
		 * @return The volume in cubic Angstroms.
		 */
		double getVolume();
	};

	/** 
	 * @brief Represents the 3D underlying periodic structure of a crystal.
	 * 
	 * Allows the unit cell parameters reduction through Niggli's algorithm.
	 * 
	 * Example:
	 * ```
	 * Lattice lattice;
	 * int extension = 3;
	 * 
	 * lattice.setCellParameters({10, 10, 10, 90, 90, 90});
	 * lattice.updateParametersToReducedMode();
	 * ```
	 * If unit cell reduction is not needed use the following instead
	 * ```
	 * lattice.updateParametersToOriginalMode();
	 * ```
	 * Then span the 3D lattice by `extension` and retrieve the periodic points
	 * ```
	 * lattice.spanTheLattice(extension);
	 * std::vector<Eigen::Vector3d> pointcloud = ppc.getPointCloud();
	 * ```
	 */
	class Lattice : public PeriodicPointCloud, public UnitCell {
	private:	
		
		void updateCellParameters();
		bool updateReducedCellParameters();

	public:
		Lattice() : PeriodicPointCloud(3) {};

		/**
		 * @brief Gets the cell parameters that identify a lattice.
		 * @return The vector of cell parameters.
		 */
		std::vector<double> getCellParameters();

		/**
		 * @brief Sets the six cell parameters that identify the unit cell.
		 * @param cell_params: Unit cell parameters in the order
		 * 	`{||a||, ||b||, ||c||, alpha, beta, gamma}`.
		 * 	The first three values are edge lengths and the last three are
		 * 	their opposite angles (degrees).
		 */
		void setCellParameters(std::vector<double> cell_params);

		/**
		 * @brief Updates the vector components to the Reduced Unit Cell system.
		 */
		bool updateParametersToReducedMode();

		/**
		 * @brief Updates the vector components to the Unit Cell system.
		 */
		void updateParametersToOrginalMode();

		/**
		 * @brief Generates the point cloud of a Lattice around the origin.
		 * @param n: Extend the periodic point cloud of a lattice by `n`.
		 * @param positive: If True, the unit cell will be extended only towards positive directions
		 */
		void spanTheLattice(int n, bool positive = false);

		/**
		 * @brief Clear the instance of a Lattice.
		 */
		void clearTheLattice();
	};

	/** 
	 * @brief Represents the 3D periodic structure of a crystal.
	 * 
	 * Allows the unit cell parameters reduction through Niggli's algorithm.
	 * 
	 * Example:
	 * ```
	 * Motif motif;
	 * int extension = 3;
	 * 
	 * motif.setCellParameters({10, 10, 10, 90, 90, 90});
	 * motif.setCellMotif({{0.25,0.25,0.25}, {0.5,0.5,0.5}, {0.75,0.75,0.75}});
	 * motif.updateMotifToReducedMode();
	 * ```
	 * If unit cell reduction is not needed use the following instead
	 * ```
	 * motif.updateMotifToOrginalMode();
	 * ```
	 * Then span the 3D motif by `extension` and retrieve the periodic points
	 * ```
	 * motif.spanTheMotif(extension);
	 * std::vector<Eigen::Vector3d> pointcloud = motif.getPointCloud();
	 * ```
	 */
	class Motif : public PeriodicPointCloud, public UnitCell {
	private:
		/**
		 * @brief Mask vector to filter out specific atom types.
		 * Length equal to the number of particles in the main unit cell.
		 */
		std::vector<bool> removeatomtype_mask;
		void updateCellMotif();
		bool updateReducedCellMotif();

	public:
		Motif() : PeriodicPointCloud(3) {};
		/**
		 * @brief Transformation Matrix from fractional to Cartesian.
		 */
		Eigen::Matrix3d basis_matrix;
		/**
		 * @brief Typed Fractional coordinates of the motif.
		 */
		std::vector<gemmi::SmallStructure::Site> typed_cell_motif;
		/**
		 * @brief Fractional coordinates of the motif.
		 */
		std::vector<Eigen::Vector3d> cell_motif;
		/**
		 * @brief Cartesian coordinates of the motif.
		 */
		std::vector<Eigen::Vector3d> cell_motif_cart;	

		/**
		 * @brief Gets the cell parameters that identify the crystal unit cell.
		 * @return The vector of cell parameters.
		 */
		std::vector<double> getCellParameters();

		/**
		 * @brief Sets the six cell parameters that identify the unit cell.
		 * @param cell_params: Unit cell parameters in the order
		 * 	`{||a||, ||b||, ||c||, alpha, beta, gamma}`.
		 * 	The first three values are edge lengths and the last three are
		 * 	their opposite angles (degrees).
		 */
		void setCellParameters(std::vector<double> cell_params);

		/**
		 * @brief Assigns the motif points given by cell_particles to the internal data structure.
		 */
		void setCellMotif(std::vector<std::vector<double>> cell_particles);

		/**
		 * @brief Sets the list of particles with typed structures.
		 * @param atom_list: Vector of gemmi::SmallStructure::Site.
		 */
		void setTypedUnitcellMotif(std::vector<gemmi::SmallStructure::Site> atom_list);
		
		/**
		 * @brief Updates the unit cell vector components, the fractional and cartesian motif
		 * to the Niggli's reduced unit cell system.
		 */
		bool updateMotifToReducedMode();

		/**
		 * @brief Updates the unit cell vector components and the cartesian motif.
		 */
		void updateMotifToOrginalMode();

		/**
		 * @brief Generates the periodic point cloud of the Motif around the origin.
		 * @param n: Extend the periodic point cloud of a Motif by `n`.
		 * @param positive: If True, the unit cell will be extended only towards positive directions
		 */
		void repeatTheMotif(int n, bool positive = false);

		/**
		 * @brief Retrieves the unit cell index identified by the vector 'shift'.
		 * @param shift: Integer vector that identifies a repeated unit cell.
		 * @return The index 
		 */
		int getCellIndexByCellShift(Eigen::Vector3d shift);

		/**
		 * @brief Retrieves the unit cell particles by the vector 'shift'.
		 * @param shift: Integer vector that identifies a repeated unit cell.
		 * @return The particles coordinates from the unit cell identified by the 'shift'. 
		 */
		std::vector<Eigen::Vector3d> getMotifByCellShift(Eigen::Vector3d shift);

		/**
		 * @brief Writes to CSV file all the repeated unit cell particles.
		 * @param filename: Output filename.
		 */
		void writeExtendedMotifPointsToCSVFormatFile(const char* filename);
		/**
		 * @brief Writes to CSV file the main unit cell particles.
		 * @param filename: Output filename.
		 */
		void writeUnitCellMotifPointsToCSVFormatFile(const char* filename);
		/**
		 * @brief Writes to CSV file all the repeated unit cell particles in fractional coordinates.
		 * @param filename: Output filename.
		 */
		void writeFractUnitCellMotifPointsToCSVFormatFile(const char* filename);
	};
};
#endif // !_CRYSTAL_STRUCTURE_H
