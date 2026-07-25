#include <gtest/gtest.h>
#include <gemmi/smcif.hpp>
#include <crystal/chem.h>

struct ChemStructureTestCase
{
    std::vector<gemmi::SmallStructure::Site> sites;
    std::vector<gemmi::Restraints::Bond> bonds;
    unsigned int expected_vertices_count;
    unsigned int expected_edges_count;
    unsigned int expected_molecule_count;
};

class ChemStructureParameterizedTest :
    public ::testing::TestWithParam<ChemStructureTestCase>
{
};

INSTANTIATE_TEST_SUITE_P(
    ChemStructureTests,
    ChemStructureParameterizedTest,
    ::testing::Values(
        // Sites: label,type_symbol,frac
        //  occ,u_iso,aniso,disorder_group,element,charge
        // Bonds: id1, id2, type, aromatic, value, esd

        // 3 atoms, 2 bonds, 1 molecule
        ChemStructureTestCase{
            std::vector<gemmi::SmallStructure::Site> {
                gemmi::SmallStructure::Site{
                    "C1", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    "C2", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    "C3", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                }
            },
            std::vector<gemmi::Restraints::Bond> {
                { {0, "C1"}, {0, "C2"}, gemmi::BondType::Single, false, 1.54, 0.02 },
                { {0, "C2"}, {0, "C3"}, gemmi::BondType::Single, false, 1.54, 0.02 }
            },
            3, 2, 1
        },
        // 4 atoms, 2 bonds, 2 molecules
        ChemStructureTestCase{
            std::vector<gemmi::SmallStructure::Site> {
                gemmi::SmallStructure::Site{
                    "C1", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    "C2", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    "C3", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    "C4", "C", gemmi::Fractional{},
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                }
            },
            std::vector<gemmi::Restraints::Bond> {
                { {0, "C1"}, {0, "C2"}, gemmi::BondType::Single, false, 1.54, 0.02 },
                { {0, "C3"}, {0, "C4"}, gemmi::BondType::Single, false, 1.54, 0.02 }
            },
            4, 2, 2
        }
    )
);

TEST_P(ChemStructureParameterizedTest, AtomStructureGraph)
{
    UndirectedGraph compound_graph;
    std::map<std::string, unsigned int> mapAtomLabelToIndex; 
    gemmi::SmallStructure crystal_structure{};
    const auto& testCase = GetParam();
    
    crystal_structure.sites = std::move(testCase.sites);
    compound_graph = makeUndirectedGraphFromAtomicStructure(crystal_structure, testCase.bonds, mapAtomLabelToIndex);
    EXPECT_EQ(compound_graph.m_vertices.size(), testCase.expected_vertices_count);
    EXPECT_EQ(compound_graph.m_edges.size(), testCase.expected_edges_count);

    std::vector<std::vector<unsigned int>> molecules_ids = getMoleculesFromUndirectedGraphCompound(compound_graph);
    EXPECT_EQ(molecules_ids.size(), testCase.expected_molecule_count);
}
