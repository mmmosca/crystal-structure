# crystal-structure
C++ library that manages the atomic structure (motif) and the underlying periodic structure (lattice) of a crystal

## Installation
```
cmake -B build -S . -L -DCMAKE_INSTALL_PREFIX=install -DBUILD_CONFIG=Release
cmake --build build --target install --config Release
```

## Usage
### Periodic point cloud of a lattice
Set the cell parameters (`length of a`, `length of b`, `length of c`, `alpha`, `beta`, `gamma`)
```
Lattice lattice;
int extension = 3;
lattice.setCellParameters({10, 10, 10, 90, 90, 90});
```
The unit cell can be `Niggli reduced` with
```
lattice.updateParametersToReducedMode();
```
otherwise call the following
```
lattice.updateParametersToOrginalMode();
```
Then, extend the lattice points and get the entire point cloud in the following way
```
lattice.spanTheLattice(extension);
std::vector<Eigen::Vector3d> pointcloud = lattice.getPointCloud();
```
### Periodic point cloud of a motif
Set the cell parameters and add fractional coordinates and chemical info in `Crystal::Motif`.
The order of `fractionals` below must correspond to the `sites` order.
```
Crystal::Motif motif;
int extension = 3;
std::vector<std::vector<double>> fractionals{
    {0.25,0.25,0.25}
};
std::vector<gemmi::SmallStructure::Site> sites{
    gemmi::SmallStructure::Site{
        // label,type_symbol,frac
        "C1", "C", gemmi::Fractional{},
        // occ,u_iso,aniso,disorder_group,element,charge
        1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
    }
};

motif.setCellParameters({10, 10, 10, 90, 90, 90});
motif.setCellMotif(fractionals);
motif.setTypedUnitcellMotif(sites);
```
The unit cell can be `Niggli reduced` with
```
motif.updateMotifToReducedMode();
```
otherwise call the following
```
motif.updateMotifToOriginalMode();
```
Then, extend the motif points and get the entire point cloud
```
motif.repeatTheMotif(extension);
std::vector<Eigen::Vector3d> pointcloud = motif.getPointCloud();
```
### Graph of the atomic structure
Create the atomic structure from the `Sites` and `Bonds`.
```
UndirectedGraph compound_graph;
std::map<std::string, unsigned int> mapAtomLabelToIndex;
std::vector<gemmi::SmallStructure::Site> sites{
    // 0
    gemmi::SmallStructure::Site{
        "C1", "C", gemmi::Fractional{},
        1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
    },
    // 1
    gemmi::SmallStructure::Site{
        "C2", "C", gemmi::Fractional{},
        1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
    },
    // 2
    gemmi::SmallStructure::Site{
        "C3", "C", gemmi::Fractional{},
        1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
    },
    // 3
    gemmi::SmallStructure::Site{
        "C4", "C", gemmi::Fractional{},
        1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
    }
};
gemmi::SmallStructure crystal_structure{};
crystal_structure.sites = sites;
```
Retrieve the graph from it through defined `Bonds`
```
std::vector<gemmi::Restraints::Bond> bonds{
    { {0, "C1"}, {0, "C2"}, gemmi::BondType::Single, false, 1.54, 0.02 },
    { {0, "C3"}, {0, "C4"}, gemmi::BondType::Single, false, 1.54, 0.02 }
};
compound_graph = makeUndirectedGraphFromAtomicStructure(crystal_structure, bonds, mapAtomLabelToIndex);
```
Note: `mapAtomLabelToIndex` contains the map from an atom label (e.g. C1, C2) to its index in the arrays.

Get each molecule as a vector of indexes. Each index refers to the atom index in `crystal_structure.sites` or in
`motif.cell_motif` if you are using the class `Crystal::Motif`.
```
std::vector<std::vector<unsigned int>> molecules_ids = getMoleculesFromUndirectedGraphCompound(compound_graph);
// molecules_ids[0] first molecule -> {0, 1}
// molecules_ids[1] second molecule -> {2, 3}
```

## Tests
```
cmake -B build -S . -L -DCMAKE_INSTALL_PREFIX=install -DBUILD_TESTING=ON -DBUILD_CONFIG=Debug
cmake --build build --target install --config Debug
cd build
ctest --build-config Debug --build-target install
```
