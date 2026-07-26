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
#include <crystal/structure.h>

namespace Crystal {

	/*******************\
	|****  UNITCELL  ***|
	\*******************/

	double UnitCell::getVolume() {
		return abs((Eigen::Vector3d(this->v_a).cross(Eigen::Vector3d(this->v_b))).dot(this->v_c));
	}


	/**************************\
	|*******  LATTICE  ********|
	\**************************/

	std::vector<double> Lattice::getCellParameters() {
		return this->cell_parameters;
	}

	void Lattice::setCellParameters(std::vector<double> cell_params) {
		this->cell_parameters.assign(cell_params.begin(), cell_params.end());
	}

	void Lattice::updateCellParameters() {
		Eigen::Matrix3d axis;

		assert(this->cell_parameters.size() == 6);
		axis = getCartesianSystem(this->cell_parameters);
		this->v_a = axis.col(0);
		this->v_b = axis.col(1);
		this->v_c = axis.col(2);
	}

	bool Lattice::updateReducedCellParameters() {
		Eigen::Matrix3d fixedX_axis, reduced_transform, reduced_axis;
		bool total_reduced = false;
		
		assert(this->cell_parameters.size() == 6);
		reduced_axis = reduceUnitCell(this->cell_parameters, reduced_transform, total_reduced);
		// The following conversion is needed to fix A as X axis
		fixedX_axis = getCartesianSystem(this->cell_parameters);
		this->v_a = fixedX_axis.col(0);
		this->v_b = fixedX_axis.col(1);
		this->v_c = fixedX_axis.col(2);

		return total_reduced;
	}

	bool Lattice::updateParametersToReducedMode() {
		this->clearCombinations();
		return this->updateReducedCellParameters();

	}

	void Lattice::updateParametersToOrginalMode() {
		this->clearCombinations();
		this->updateCellParameters();
	}

	void Lattice::spanTheLattice(int n, bool positive) {
		//assert(n > 1);
		this->clearCombinations();
		this->addGenerator(this->v_a);
		this->addGenerator(this->v_b);
		this->addGenerator(this->v_c);
		if (positive) {
			this->updateCoefficientsForPositiveDirection(n);
		}
		else {
			// n = i * 2 + 1
			// i = (n-1)/2 = floor(n/2)
			// For n = 2, I want coefficients [-1,0,1]
			// n = 3, I want coefficients [-1,0,1,2]
			// n = 4, I want coefficients [-2,-1,0,1,2]
			// n = 5, [-2,-1,0,1,2,3]
			int k = n / 2;
			if (n % 2 == 0) {
				this->updateCoefficientsForEveryDirection(k);
			}
			else {
				this->updateCoefficientsFromRange(-k,k+1);
			}
		}
		this->updateCoefficientCombinations();
		this->updateGeneratorCombinations();
	}

	void Lattice::clearTheLattice() {
		this->clearCombinations();
		this->cell_parameters.clear();
		this->v_a.setZero();
		this->v_b.setZero();
		this->v_c.setZero();
	}

	/**************************\
	|********  MOTIF  *********|
	\**************************/

	void Motif::setCellMotif(std::vector<std::vector<double>> cell_particles) {
		assert(cell_particles.size() == 3);
		std::vector<double> v = cell_particles[0];
		int size = v.size();
		for (int p_i = 0; p_i < cell_particles.size(); p_i++) {
			Eigen::Vector3d c{cell_particles[p_i][0],cell_particles[p_i][1], cell_particles[p_i][2]};
			this->cell_motif.push_back(c);
		}

		this->removeatomtype_mask = std::vector<bool>(this->cell_motif.size(), false);
		this->cell_motif_cart = std::vector<Eigen::Vector3d>(this->cell_motif.size());
	}

	void Motif::setTypedUnitcellMotif(std::vector<gemmi::SmallStructure::Site> atom_list) {
		assert(atom_list.size() > 0);
		this->typed_cell_motif.assign(atom_list.begin(), atom_list.end());
	}

	std::vector<double> Motif::getCellParameters() {
		return this->cell_parameters;
	}

	void Motif::setCellParameters(std::vector<double> cell_params) {
		this->cell_parameters.assign(cell_params.begin(), cell_params.end());
	}

	void Motif::updateCellMotif() {
		Eigen::Matrix3d axis;

		assert(this->cell_parameters.size() == 6);
		axis = getCartesianSystem(this->cell_parameters);
		this->basis_matrix = axis;
		this->v_a = axis.col(0);
		this->v_b = axis.col(1);
		this->v_c = axis.col(2);
		// Compute cartesian values for motif points (only original cell) from fractional coordinates
		if (!(this->cell_motif.empty())) {
			for (int i = 0; i < this->cell_motif.size(); ++i) {
				// Convert the new fractional coordinates to the Cartesian ones
				this->cell_motif_cart[i] = axis * this->cell_motif[i];
			}
		}
	}

	void processNewFractionalCoordinates(Eigen::Vector3d fractional, Eigen::Vector3d& new_fractional) {
		double k = 0;
		for (int j = 0; j < new_fractional.size(); ++j) {
			// integer part of c(j): the old component
			k = 0;

			// Pick the integer part of the original point
			if (fractional(j) > 0.f) {
				k = floor(fractional(j));
			}
			else {
				if (fractional(j) < 0.f) {
					k = ceil(fractional(j));
				}
			}
			// Processing new fractional coordinates
			// If it is outside: subtract: integer part - original integer part
			// Ex: 1.30 original -> 3.30 new, fix new: 3.30 - (3 - 1) = 1.30
			// Ex (unchanged): 1.30 original -> 1.30 new, fix new: 1.30 - (1 - 1) = 1.30
			// Get particles closer to the unit cell
			if (new_fractional(j) > 1) {
				new_fractional(j) -= floor(new_fractional(j));
			}
			// If it is negative and outside (could be lower than -1), just add the absolute(floor) to consider a closer copy
			else {
				if (new_fractional(j) < 0) {
					new_fractional(j) += abs(floor(new_fractional(j)));
				}
			}
		}
	}

	bool Motif::updateReducedCellMotif() {
		std::vector<std::string> v;
		Eigen::Matrix3d old_axis, fixedX_axis, reduced_transform, reduced_axis;
		bool total_reduced = false;

		assert(this->cell_parameters.size() == 6);
		reduced_axis = reduceUnitCell(this->cell_parameters, reduced_transform, total_reduced);

		if (total_reduced) {
			// The following conversion is needed to fix A as X axis
			fixedX_axis = getCartesianSystem(this->cell_parameters);
			this->basis_matrix = fixedX_axis;
			this->v_a = fixedX_axis.col(0);
			this->v_b = fixedX_axis.col(1);
			this->v_c = fixedX_axis.col(2);

			if (!(this->cell_motif.empty())) {
				for (int i = 0; i < this->cell_motif.size(); ++i) {
					// fractional -> new fractional -> cartesian
					Eigen::Vector3d new_c = (this->cell_motif[i].transpose() * reduced_transform).transpose();
					// Fix fractional coordinate that go outside the unit cell			
					processNewFractionalCoordinates(this->cell_motif[i], new_c);
					this->cell_motif[i] = new_c;
					// Convert the new fractional coordinates to the Cartesian ones
					this->cell_motif_cart[i] = fixedX_axis * new_c;
				}
			}
		}
		else {
			this->updateCellMotif();
		}
		return total_reduced;
	}

	bool Motif::updateMotifToReducedMode() {
		this->clearCombinations();
		return this->updateReducedCellMotif();
	}

	void Motif::updateMotifToOrginalMode() {
		this->clearCombinations();
		this->updateCellMotif();
	}

	void Motif::repeatTheMotif(int n, bool positive) {
		assert(n > 0);
		this->clearCombinations();
		this->addGenerator(this->v_a);
		this->addGenerator(this->v_b);
		this->addGenerator(this->v_c);
		if (positive) {
			this->updateCoefficientsForPositiveDirection(n - 1);
		}
		else {
			// To generate motif point consider lattice point - 1 layer
			// otherwise motif goes outside
			// n = i * 2 + 1 or n = i * 2
			// For n = 2, I want coefficients [-1,0]
			// n = 3, I want coefficients [-1,0,1]
			// n = 4, I want coefficients [-2,-1,0,1]
			// n = 5, [-2,-1,0,1,2]
			int k = n / 2;
			if (n % 2 == 0) {
				this->updateCoefficientsFromRange(-k, k - 1);
			}
			else {
				this->updateCoefficientsForEveryDirection(k);
			}
		}
		this->updateCoefficientCombinations();
		std::vector<Eigen::VectorXd> vxd;
		vxd.reserve(cell_motif_cart.size());
		std::transform(cell_motif_cart.begin(), cell_motif_cart.end(),
			std::back_inserter(vxd),
			[](const Eigen::Vector3d& v) {
				return Eigen::VectorXd(v);
			}
		);
		this->updateGeneratorCombinationsForPoints(vxd);
	}

	int Motif::getCellIndexByCellShift(Eigen::Vector3d shift) {
		int cell_index = -1;
		// Retrieve the shift index (cell index)
		for (int i = 0; i < this->C_combinations.size(); ++i) {
			if ((this->C_combinations[i][0] == shift[0]) && (this->C_combinations[i][1] == shift[1]) && (this->C_combinations[i][2] == shift[2])) {
				cell_index = i;
				break;
			}
		}
		return cell_index;
	}

	std::vector<Eigen::Vector3d> Motif::getMotifByCellShift(Eigen::Vector3d shift) {
		int cell_index = this->getCellIndexByCellShift(shift), start, size;

		size = this->cell_motif.size();
		start = cell_index * size;

		return std::vector<Eigen::Vector3d>(this->cell_motif_cart.begin() + start, this->cell_motif_cart.begin() + start + size);
	}

	void Motif::writeExtendedMotifPointsToCSVFormatFile(const char* filename) {
		int motif_number = this->cell_motif.size();
		std::ofstream out_points;
		out_points.open(filename);
		out_points << "X,Y,Z" << std::endl;
		int relative_site_index;
		for (int i = 0; i < this->G_combinations.size(); ++i) {
			relative_site_index = i % motif_number;
			if (!this->removeatomtype_mask[relative_site_index]) {
				for (int j = 0; j < 3; ++j) {
					if (j == 2) {
						out_points << this->G_combinations[i][j];
					}
					else {
						out_points << this->G_combinations[i][j] << ",";
					}
				}
				out_points << std::endl;
			}
		}
		out_points.close();
	}

	void Motif::writeUnitCellMotifPointsToCSVFormatFile(const char* filename) {
		int motif_number = this->cell_motif_cart.size();
		std::ofstream out_points;
		out_points.open(filename);
		out_points << "X,Y,Z" << std::endl;
		int relative_site_index;
		for (int i = 0; i < motif_number; ++i) {
			if (!this->removeatomtype_mask[i]) {
				for (int j = 0; j < 3; ++j) {
					if (j == 2) {
						out_points << this->cell_motif_cart[i][j];
					}
					else {
						out_points << this->cell_motif_cart[i][j] << ",";
					}
				}
				out_points << std::endl;
			}
		}
		out_points.close();
	}

	void Motif::writeFractUnitCellMotifPointsToCSVFormatFile(const char* filename) {
		int motif_number = this->cell_motif.size();
		std::ofstream out_points;
		out_points.open(filename);
		out_points << "X,Y,Z" << std::endl;
		int relative_site_index;
		for (int i = 0; i < motif_number; ++i) {
			if (!this->removeatomtype_mask[i]) {
				for (int j = 0; j < 3; ++j) {
					if (j == 2) {
						out_points << this->cell_motif[i][j];
					}
					else {
						out_points << this->cell_motif[i][j] << ",";
					}
				}
				out_points << std::endl;
			}
		}
		out_points.close();
	}
}
