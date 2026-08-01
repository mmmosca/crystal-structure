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
#ifndef _CHEM_H
#define _CHEM_H

#include <utility>
#include <iostream>
#include <string>

#include <Eigen/Dense>

#include <gemmi/chemcomp.hpp>
#include <gemmi/smcif.hpp>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/depth_first_search.hpp>

struct AtomVertex {
	int id;
	std::string label;
	gemmi::Element element = gemmi::El::X;
};

struct BondEdge {
	gemmi::BondType type;
};

using UndirectedGraph = boost::adjacency_list<boost::vecS, boost::vecS,
	boost::undirectedS,
	AtomVertex, BondEdge>;

/**
 * @brief Helper class used for DFS algorithm to discover atom connections.
 * Each recursion of the DFS adds an atom id (unsigned int) in the private vector that 
 * represents a molecule. When the discovery returns for the first time the 
 * vector has been filled up with atoms of that specific molecule.
 *  
 */
class AtomVertexVisitor : public boost::default_dfs_visitor
{
public:
	AtomVertexVisitor() : current_molecule(new std::vector<unsigned int>()) {}

	void discover_vertex(unsigned int v, const UndirectedGraph& g)
	{
		current_molecule->push_back(g[v].id);
		// else keep going with searching
		return;
	}

	void clearCurrentMolecule() {
		current_molecule->clear();
	}

	std::vector<unsigned int> getMoleculeAtomIndexes() const {
		return *current_molecule;
	}

private:
	boost::shared_ptr<std::vector<unsigned int>> current_molecule;
};

namespace Crystal::Chem {
	class Atom {
	public:
		std::string label;
		std::string type_symbol;
		gemmi::Element element;
		Eigen::Vector3d fractionals;
		int charge = 0;
		double occ = 1.0;
		double u_iso = 0.0;
		gemmi::SMat33<double> aniso{0, 0, 0, 0, 0, 0};
		int disorder_group = 0;
	};

	/**
	 * @brief Extracts atom bonds as a pair of 2 atoms and their distance
	 * 	from gemmi::cif::Block into gemmi::Restraints::Bond
	 * @param block: Bonds block with atoms labels and their distances
	 * 	parsed by gemmi from a CIF file.
	 * @return A vector of gemmi::Restraints::Bond
	 */
	std::vector<gemmi::Restraints::Bond> getBondsFromBlock(gemmi::cif::Block& block);

	/**
	 * @brief Creates a graph with nodes as atom labels and bond details as edges.
	 * @param atoms: Collection of Crystal::Chem::Atom.
	 * @param bonds: A vector of gemmi::Restraints::Bond with atom labels and distances of the bonds (if any).
	 * @param mapAtomLabelToIndex: Map data structure that keeps the link between an atom label and its index
	 * 	in the crystal_structure.sites vector.
	 * 		atom label -> int
	 * @return An undirected graph of the crystal structure
	 */
	UndirectedGraph makeUndirectedGraphFromAtomicStructure(const std::vector<Crystal::Chem::Atom>& atoms, const std::vector<gemmi::Restraints::Bond>& bonds, std::map<std::string, unsigned int>& mapAtomLabelToIndex);

	/**
	 * @brief Discovers, through DFS, the molecules in the graph representing the crystal structure.
	 * 	The graph must have the correct bond connections.
	 * @param graph_compound: Undirected graph of the crystal structure.
	 * @return A collection of indexes for each molecule. Each indexes vector correspond to a molecule.
	 * 	Indexes in each vector are the positions in the crystal_structure.sites vector.
	 */
	std::vector<std::vector<unsigned int>> getMoleculesFromUndirectedGraphCompound(const UndirectedGraph& graph_compound);
};
#endif //_CHEM_H
