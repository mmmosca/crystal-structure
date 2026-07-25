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
#include <crystal/chem.h>

/*****************************************\
|**********  CHEMICAL STRUCTURE  *********|
\*****************************************/

std::vector<gemmi::Restraints::Bond> getBondsFromBlock(gemmi::cif::Block& block) {
	std::vector<gemmi::Restraints::Bond> bonds;

	for (auto row : block.find("_geom_bond_",
		{ "atom_site_label_1", "atom_site_label_2",              // 0, 1
		 "distance" })) {  // 2
		double dist = row.has(2) ? gemmi::cif::as_number(row[2]) : NAN;
		gemmi::Restraints::Bond b;
		b.id1 = { 1, row.str(0) };
		b.id2 = { 1, row.str(1) };
		b.value = dist;
		b.type = gemmi::BondType::Unspec;
		bonds.push_back(b);
	}

	return bonds;
}

UndirectedGraph makeUndirectedGraphFromAtomicStructure(const gemmi::SmallStructure& crystal_structure, const std::vector<gemmi::Restraints::Bond>& bonds, std::map<std::string, unsigned int>& mapAtomLabelToIndex) {
	int size = crystal_structure.sites.size();
	UndirectedGraph g(size);
	// Atoms in the graph have the same indexing of the original array where points are (crystal_structure.sites[i])
	for (int i = 0; i < size; ++i) {
		g[i].label = crystal_structure.sites[i].label;
		g[i].element = crystal_structure.sites[i].element;
		g[i].id = i;
		mapAtomLabelToIndex.insert(std::make_pair(crystal_structure.sites[i].label, i));
	}
	for (const gemmi::Restraints::Bond& bond : bonds) {
		int n1 = mapAtomLabelToIndex[bond.id1.atom];
		int n2 = mapAtomLabelToIndex[bond.id2.atom];
		boost::add_edge(n1, n2, BondEdge{ bond.type }, g);
	}
	return g;
}

std::vector<std::vector<unsigned int>> getMoleculesFromUndirectedGraphCompound(const UndirectedGraph& graph_compound) {
	std::vector<std::vector<unsigned int>> molecules_indexes;
	AtomVertexVisitor vis;
	
	auto indexmap = boost::get(boost::vertex_index, graph_compound);
	auto colormap = boost::make_vector_property_map<boost::default_color_type>(indexmap);
	
	UndirectedGraph::vertex_iterator it, itEnd;

	for (boost::tie(it, itEnd) = boost::vertices(graph_compound); it != itEnd; ++it) {
		boost::put(colormap, *it, boost::default_color_type::white_color);
		vis.initialize_vertex(*it, graph_compound);
	}

	for (boost::tie(it, itEnd) = boost::vertices(graph_compound); it != itEnd; it++)
	{
		if (colormap[*it] == boost::default_color_type::white_color) {
			boost::depth_first_visit(graph_compound, *it, vis, colormap);
			std::vector<unsigned int> mol_indexes = vis.getMoleculeAtomIndexes();
			molecules_indexes.push_back(mol_indexes);
			vis.clearCurrentMolecule();
		}
	}
	
	return molecules_indexes;
}
