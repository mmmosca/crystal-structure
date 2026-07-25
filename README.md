# crystal-structure
C++ library that manages the atomic structure (motif) and the underlying periodic structure (lattice) of a crystal

## Installation
```
cmake -B build -S . -L -DCMAKE_INSTALL_PREFIX=install -DBUILD_CONFIG=Release
cmake --build build --target install --config Release
```

## Usage
Set the cell parameters (`length of a`, `length of b`, `length of c`, `alpha`, `beta`, `gamma`)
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

## Tests
```
cmake -B build -S . -L -DCMAKE_INSTALL_PREFIX=install -DBUILD_CONFIG=Debug
cmake --build build --target install --config Debug
cd build
ctest --build-config Debug --build-target install
```
