#include <gtest/gtest.h>
#include <gemmi/smcif.hpp>
#include <crystal/structure.h>

struct MotifTestCase
{
    std::vector<double> cell_parameters;
    std::vector<std::vector<double>> cell_motif;
    std::vector<gemmi::SmallStructure::Site> typed_cell_motif;
    unsigned int extension;
    unsigned int expected_coefficients;
    unsigned int expected_c_permutations;
    unsigned int expected_generators;
    unsigned int expected_g_permutations;
};

class MotifParameterizedTest :
    public ::testing::TestWithParam<MotifTestCase>
{
};

INSTANTIATE_TEST_SUITE_P(
    MotifTests,
    MotifParameterizedTest,
    ::testing::Values(
        // No reduction, in-unitcell coordinates -> same coordinates
        MotifTestCase{
            std::vector<double> {10.0, 10.0, 10.0, 90.0, 90.0, 90.0},
            std::vector<std::vector<double>> {
                {0.25,0.25,0.25},
                {0.5,0.5,0.5},
                {0.75,0.75,0.75}
            },
            std::vector<gemmi::SmallStructure::Site> {
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                }
            },
            3, 3, 27, 3, 81
        },
        // After reduction, out-unitcell coordinates -> point moved closer
        MotifTestCase{
            // Z is not reduced with respect to X (acute angle)
            std::vector<double> {10, 10, 10*std::sqrt(2), 90, 45, 90},
            std::vector<std::vector<double>> {
                {0.25,0.25,0.25},
                {1.5,1.5,1.5},
                {0.75,0.75,0.75}
            },
            std::vector<gemmi::SmallStructure::Site> {
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                }
            },
            3, 3, 27, 3, 81
        },
        // After reduction, out-unitcell coordinates (negative) -> point moved closer
        MotifTestCase{
            // Z is not reduced with respect to X (obtuse angle)
            std::vector<double> {10, 10, 10*std::sqrt(2), 90, 135, 90},
            std::vector<std::vector<double>> {
                {0.25,0.25,0.25},
                {-0.5,-0.5,1.5},
                {0.75,0.75,0.75}
            },
            std::vector<gemmi::SmallStructure::Site> {
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                },
                gemmi::SmallStructure::Site{
                    // label,type_symbol,frac
                    "C1", "C", gemmi::Fractional{},
                    // occ,u_iso,aniso,disorder_group,element,charge
                    1.0, 0.0, {0,0,0,0,0,0}, 0, gemmi::Element("C"), 0
                }
            },
            3, 3, 27, 3, 81
        }
    )
);

TEST_P(MotifParameterizedTest, repeatTheMotif)
{
    const auto& testCase = GetParam();
    Crystal::Motif motif;
    
    motif.setCellParameters(testCase.cell_parameters);
    motif.setCellMotif(testCase.cell_motif);
	motif.setTypedUnitcellMotif(testCase.typed_cell_motif);
    motif.updateMotifToReducedMode();
    motif.repeatTheMotif(testCase.extension);

    EXPECT_EQ(motif.C.size(), testCase.expected_coefficients);
    EXPECT_EQ(motif.C_combinations.size(), testCase.expected_c_permutations);
    EXPECT_EQ(motif.G.size(), testCase.expected_generators);
    EXPECT_EQ(motif.G_combinations.size(), testCase.expected_g_permutations);
    for(auto& particle: motif.cell_motif) {
        for(int i=0; i<particle.size(); ++i) {
            EXPECT_GT(particle[i], -1.0);
            EXPECT_LT(particle[i], 2.0);
        }
    }
}
