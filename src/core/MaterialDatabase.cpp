#include "MaterialDatabase.hpp"
#include <unordered_map>
#include <algorithm>
#include <cctype>
#include <cmath>

double MaterialDatabase::get_default_overlap_scalar(LatticeType type) {
    switch(type) {
        case LatticeType::BCC: return 0.25;
        case LatticeType::FCC: return 0.25;
        case LatticeType::HCP: return 0.25;
        case LatticeType::DIAMOND: return 0.0;
        case LatticeType::AMORPHOUS: return 0.0;
        default: return 0.0;
    }
}

namespace {
    static const MaterialProperties FALLBACK_MATERIAL = {
        0, "X", "Unknown", "Unknown",
        LatticeType::AMORPHOUS, "Amorphous",
        50.0, 3.0, 0.0, 5.0, 0.06,
        25.0, 40.0, 50.0,
        -1.0, 0.30,
        0.15, 0.15, 0.80,
        1500.0, 4.0, 5000.0, 300.0, 9.32,
        0.0, 0.0, 0.0
    };

    static const std::unordered_map<int, MaterialProperties> DB_BY_Z = {
        {1, {
            1, "H", "Hydrogen", "Grp 1, Per 1",
            LatticeType::AMORPHOUS, "Gas",
            1.008, 0.0, 0.0, 8.99e-05, 5e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            14.0, 2.26, 1270.0, 110.0, 9.32,
            0.0
        }},
        {2, {
            2, "He", "Helium", "Grp 18, Per 1",
            LatticeType::AMORPHOUS, "Gas",
            4.003, 0.0, 0.0, 0.0001785, 3e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            0.95, 0.02, 970.0, 26.0, 9.32, // Tm = 0.95 K @ 2.5 MPa (no 1 atm solid phase; CRC 85th Ed. p. 4-121)
            0.0
        }},
        {3, {
            3, "Li", "Lithium", "Grp 1, Per 2",
            LatticeType::BCC, "BCC",
            6.94, 3.51, 0.0, 0.534, 0.04634,
            9.0, 19.0, 56.0,
            -1.0, 0.34,
            0.04, 0.04, 0.4,
            453.7, 1.63, 6000.0, 344.0, 4.43,
            0.25
        }},
        {4, {
            4, "Be", "Beryllium", "Grp 2, Per 2",
            LatticeType::HCP, "HCP",
            9.012, 2.286, 3.584, 1.848, 0.12349,
            15.0, 31.0, 68.0,
            -1.0, 0.46,
            0.18, 0.18, 0.85,
            1560.0, 3.32, 12890.0, 1440.0, 7.87,
            0.25
        }},
        {5, {
            5, "B", "Boron", "Grp 13, Per 2",
            LatticeType::AMORPHOUS, "Rhombohedral",
            10.81, 5.06, 0.0, 2.34, 0.13036,
            19.0, 46.0, 79.0,
            -1.0, 0.58,
            0.3, 0.3, 1.2,
            2349.0, 5.81, 16200.0, 1250.0, 10.72,
            0.0
        }},
        {6, {
            6, "C", "Carbon", "Grp 14, Per 2",
            LatticeType::DIAMOND, "Diamond",
            12.011, 3.567, 0.0, 3.515, 0.17624,
            25.0, 69.0, 97.0,
            -1.0, 0.71,
            1.4, 1.4, 1.8,
            3823.0, 7.37, 18350.0, 2230.0, 16.08,
            0.0
        }},
        {7, {
            7, "N", "Nitrogen", "Grp 15, Per 2",
            LatticeType::AMORPHOUS, "Gas",
            14.007, 0.0, 0.0, 0.00125, 5e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            63.2, 4.91, 350.0, 80.0, 9.32,
            0.0
        }},
        {8, {
            8, "O", "Oxygen", "Grp 16, Per 2",
            LatticeType::AMORPHOUS, "Gas",
            15.999, 0.0, 0.0, 0.00143, 5e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            54.4, 2.6, 330.0, 75.0, 9.32,
            0.0
        }},
        {9, {
            9, "F", "Fluorine", "Grp 17, Per 2",
            LatticeType::AMORPHOUS, "Gas",
            18.998, 0.0, 0.0, 0.0017, 5e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            53.5, 0.83, 310.0, 70.0, 9.32,
            0.0
        }},
        {10, {
            10, "Ne", "Neon", "Grp 18, Per 2",
            LatticeType::AMORPHOUS, "Gas",
            20.18, 0.0, 0.0, 0.0009, 3e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            24.6, 0.02, 430.0, 75.0, 9.32,
            0.0
        }},
        {11, {
            11, "Na", "Sodium", "Grp 1, Per 3",
            LatticeType::BCC, "BCC",
            22.99, 4.291, 0.0, 0.968, 0.02536,
            7.0, 17.0, 54.0,
            -1.0, 0.32,
            0.03, 0.03, 0.35,
            371.0, 1.11, 3200.0, 158.0, 3.96,
            0.25
        }},
        {12, {
            12, "Mg", "Magnesium", "Grp 2, Per 3",
            LatticeType::HCP, "HCP",
            24.305, 3.209, 5.211, 1.738, 0.04306,
            10.0, 20.0, 45.0,
            -1.0, 0.44,
            0.029, 0.029, 0.52,
            923.0, 1.51, 5770.0, 400.0, 5.08,
            0.25
        }},
        {13, {
            13, "Al", "Aluminum", "Grp 13, Per 3",
            LatticeType::FCC, "FCC",
            26.982, 4.049, 0.0, 2.7, 0.06026,
            16.0, 27.0, 61.0,
            -1.0, 0.44,
            0.11, 0.11, 0.61,
            933.5, 3.39, 6420.0, 428.0, 6.86,
            0.25
        }},
        {14, {
            14, "Si", "Silicon", "Grp 14, Per 3",
            LatticeType::DIAMOND, "Diamond",
            28.085, 5.431, 0.0, 2.329, 0.04994,
            12.5, 20.0, 40.0,
            -0.50, 0.97,
            0.90, 0.90, 0.45,
            1687.0, 4.63, 8430.0, 645.0, 2.00,
            0.0, 0.0, 0.0,
            BondingType::COVALENT_SEMICONDUCTOR, 0.520, 0.60
        }},
        {15, {
            15, "P", "Phosphorus", "Grp 15, Per 3",
            LatticeType::AMORPHOUS, "Orthorhombic",
            30.974, 3.314, 0.0, 1.823, 0.03544,
            10.0, 20.0, 58.0,
            -1.0, 0.36,
            0.15, 0.15, 0.6,
            317.3, 3.27, 2400.0, 250.0, 4.66,
            0.0
        }},
        {16, {
            16, "S", "Sulfur", "Grp 16, Per 3",
            LatticeType::AMORPHOUS, "Orthorhombic",
            32.06, 10.46, 0.0, 2.07, 0.03888,
            10.0, 20.0, 56.0,
            -1.0, 0.36,
            0.15, 0.15, 0.6,
            388.4, 2.93, 2200.0, 200.0, 4.66,
            0.0
        }},
        {17, {
            17, "Cl", "Chlorine", "Grp 17, Per 3",
            LatticeType::AMORPHOUS, "Gas",
            35.45, 0.0, 0.0, 0.0032, 5e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            171.6, 1.25, 200.0, 115.0, 9.32,
            0.0
        }},
        {18, {
            18, "Ar", "Argon", "Grp 18, Per 3",
            LatticeType::AMORPHOUS, "Gas",
            39.948, 0.0, 0.0, 0.00178, 3e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            83.8, 0.08, 320.0, 92.0, 9.32,
            0.0
        }},
        {19, {
            19, "K", "Potassium", "Grp 1, Per 4",
            LatticeType::BCC, "BCC",
            39.098, 5.328, 0.0, 0.862, 0.01328,
            7.0, 16.0, 49.0,
            -1.0, 0.33,
            0.03, 0.03, 0.3,
            336.5, 0.93, 2000.0, 91.0, 3.73,
            0.25
        }},
        {20, {
            20, "Ca", "Calcium", "Grp 2, Per 4",
            LatticeType::FCC, "FCC",
            40.078, 5.588, 0.0, 1.55, 0.02329,
            10.0, 23.0, 55.0,
            -1.0, 0.41,
            0.08, 0.08, 0.55,
            1115.0, 1.84, 3810.0, 230.0, 5.84,
            0.25
        }},
        {21, {
            21, "Sc", "Scandium", "Grp 3, Per 4",
            LatticeType::HCP, "HCP",
            44.956, 3.309, 5.273, 2.985, 0.03999,
            14.0, 33.0, 62.0,
            -1.0, 0.53,
            0.12, 0.12, 0.8,
            1814.0, 3.9, 6100.0, 360.0, 8.38,
            0.25
        }},
        {22, {
            22, "Ti", "Titanium", "Grp 4, Per 4",
            LatticeType::HCP, "HCP",
            47.867, 2.951, 4.684, 4.506, 0.05669,
            19.0, 30.0, 36.0,
            -0.56, 0.2427,
            0.15, 0.15, 0.48,
            1941.0, 4.85, 6070.0, 420.0, 7.62,
            0.25, 0.0152, 5.68
        }},
        {23, {
            23, "V", "Vanadium", "Grp 5, Per 4",
            LatticeType::BCC, "BCC",
            50.942, 3.027, 0.0, 6.11, 0.07223,
            26.0, 57.0, 111.0,
            -1.0, 0.51,
            0.03, 0.03, 0.50,
            2183.0, 5.31, 4560.0, 380.0, 13.28,
            0.25, 0.0015, 3.90
        }},
        {24, {
            24, "Cr", "Chromium", "Grp 6, Per 4",
            LatticeType::BCC, "BCC",
            52.0, 2.884, 0.0, 7.19, 0.08327,
            28.0, 40.0, 109.0,
            -1.0, 0.37,
            0.12, 0.03, 0.95,
            2180.0, 4.1, 5940.0, 630.0, 9.32,
            0.25
        }},
        {25, {
            25, "Mn", "Manganese", "Grp 7, Per 4",
            LatticeType::BCC, "BCC",
            54.938, 8.913, 0.0, 7.21, 0.07903,
            18.0, 33.0, 100.0,
            -1.0, 0.33,
            0.15, 0.04, 0.85,
            1519.0, 2.92, 5150.0, 410.0, 7.69,
            0.25
        }},
        {26, {
            26, "Fe", "Iron", "Grp 8, Per 4",
            LatticeType::BCC, "BCC",
            55.845, 2.866, 0.0, 7.874, 0.08491,
            17.0, 40.0, 129.0,
            -0.568, 0.286,
            0.34, 0.04, 0.67,
            1811.0, 4.28, 5950.0, 470.0, 9.32,
            0.25, 0.0050, 6.05
        }},
        {27, {
            27, "Co", "Cobalt", "Grp 9, Per 4",
            LatticeType::HCP, "HCP",
            58.933, 2.507, 4.069, 8.9, 0.09095,
            22.0, 36.0, 138.0,
            -1.0, 0.26,
            0.12, 0.12, 0.72,
            1768.0, 4.39, 4720.0, 445.0, 9.14,
            0.25
        }},
        {28, {
            28, "Ni", "Nickel", "Grp 10, Per 4",
            LatticeType::FCC, "FCC",
            58.693, 3.524, 0.0, 8.908, 0.0914,
            23.0, 33.0, 142.0,
            -1.0067, 0.2268,
            0.15, 0.15, 1.08,
            1728.0, 4.44, 6040.0, 450.0, 8.38,
            0.25, 0.0101, 5.44
        }},
        {29, {
            29, "Cu", "Copper", "Grp 11, Per 4",
            LatticeType::FCC, "FCC",
            63.546, 3.615, 0.0, 8.96, 0.08491,
            20.0, 30.0, 99.0,
            -0.548, 0.1177,
            0.12, 0.12, 0.71,
            1358.0, 3.49, 4760.0, 343.0, 7.62,
            0.25, 0.0091, 5.46
        }},
        {30, {
            30, "Zn", "Zinc", "Grp 12, Per 4",
            LatticeType::HCP, "HCP",
            65.38, 2.665, 4.947, 7.14, 0.06577,
            14.0, 29.0, 79.0,
            -1.0, 0.37,
            0.015, 0.015, 0.45,
            692.7, 1.35, 4210.0, 327.0, 7.37,
            0.25
        }},
        {31, {
            31, "Ga", "Gallium", "Grp 13, Per 4",
            LatticeType::AMORPHOUS, "Orthorhombic",
            69.723, 4.519, 0.0, 5.91, 0.05105,
            12.0, 23.0, 70.0,
            -1.0, 0.33,
            0.08, 0.08, 0.45,
            302.9, 2.81, 2740.0, 320.0, 5.36,
            0.0
        }},
        {32, {
            32, "Ge", "Germanium", "Grp 14, Per 4",
            LatticeType::DIAMOND, "Diamond",
            72.63, 5.658, 0.0, 5.323, 0.04414,
            15.0, 35.0, 80.0,
            -1.0, 0.43,
            0.15, 0.15, 0.4,
            1211.4, 3.85, 5400.0, 374.0, 8.15,
            0.0
        }},
        {33, {
            33, "As", "Arsenic", "Grp 15, Per 4",
            LatticeType::AMORPHOUS, "Rhombohedral",
            74.922, 3.76, 0.0, 5.776, 0.04643,
            15.0, 31.0, 76.0,
            -1.0, 0.4,
            0.12, 0.12, 0.6,
            1090.0, 2.96, 2800.0, 282.0, 7.22,
            0.0
        }},
        {34, {
            34, "Se", "Selenium", "Grp 16, Per 4",
            LatticeType::AMORPHOUS, "Hexagonal",
            78.971, 4.366, 4.954, 4.819, 0.03675,
            12.0, 23.0, 66.0,
            -1.0, 0.35,
            0.1, 0.1, 0.5,
            494.0, 2.46, 2100.0, 90.0, 5.36,
            0.0
        }},
        {35, {
            35, "Br", "Bromine", "Grp 17, Per 4",
            LatticeType::AMORPHOUS, "Orthorhombic",
            79.904, 6.67, 0.0, 3.12, 0.02351,
            9.0, 19.0, 60.0,
            -1.0, 0.31,
            0.05, 0.05, 0.3,
            265.8, 1.16, 1100.0, 85.0, 4.43,
            0.0
        }},
        {36, {
            36, "Kr", "Krypton", "Grp 18, Per 4",
            LatticeType::AMORPHOUS, "Gas",
            83.798, 0.0, 0.0, 0.00375, 3e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            115.8, 0.12, 220.0, 72.0, 9.32,
            0.0
        }},
        {37, {
            37, "Rb", "Rubidium", "Grp 1, Per 5",
            LatticeType::BCC, "BCC",
            85.468, 5.585, 0.0, 1.532, 0.01079,
            7.0, 17.0, 56.0,
            -1.0, 0.31,
            0.03, 0.03, 0.25,
            312.5, 0.85, 1300.0, 56.0, 3.96,
            0.25
        }},
        {38, {
            38, "Sr", "Strontium", "Grp 2, Per 5",
            LatticeType::FCC, "FCC",
            87.62, 6.085, 0.0, 2.64, 0.01814,
            10.0, 24.0, 63.0,
            -1.0, 0.38,
            0.07, 0.07, 0.5,
            1050.0, 1.72, 3000.0, 147.0, 6.1,
            0.25
        }},
        {39, {
            39, "Y", "Yttrium", "Grp 3, Per 5",
            LatticeType::HCP, "HCP",
            88.906, 3.648, 5.732, 4.472, 0.03029,
            15.0, 36.0, 71.0,
            -1.0, 0.5,
            0.12, 0.12, 0.85,
            1799.0, 4.37, 4100.0, 280.0, 9.14,
            0.25
        }},
        {40, {
            40, "Zr", "Zirconium", "Grp 4, Per 5",
            LatticeType::HCP, "HCP",
            91.224, 3.232, 5.147, 6.52, 0.04304,
            22.0, 40.0, 57.0,
            -1.0, 0.7,
            0.26, 0.26, 0.58,
            2128.0, 6.25, 4650.0, 291.0, 10.16,
            0.25
        }},
        {41, {
            41, "Nb", "Niobium", "Grp 5, Per 5",
            LatticeType::BCC, "BCC",
            92.906, 3.3, 0.0, 8.57, 0.05555,
            32.0, 78.0, 124.0,
            -1.0, 0.63,
            0.02, 0.02, 0.55,
            2750.0, 7.57, 3480.0, 275.0, 18.17,
            0.25
        }},
        {42, {
            42, "Mo", "Molybdenum", "Grp 6, Per 5",
            LatticeType::BCC, "BCC",
            95.95, 3.147, 0.0, 10.28, 0.06452,
            34.0, 65.0, 141.0,
            -1.0, 0.46,
            0.083, 0.02, 1.3,
            2896.0, 6.82, 6290.0, 450.0, 15.14,
            0.25, 0.0015, 7.94
        }},
        {43, {
            43, "Tc", "Technetium", "Grp 7, Per 5",
            LatticeType::HCP, "HCP",
            98.0, 2.735, 4.388, 11.5, 0.07067,
            32.0, 58.0, 123.0,
            -1.0, 0.47,
            0.15, 0.15, 1.2,
            2430.0, 6.85, 4900.0, 450.0, 14.73,
            0.25
        }},
        {44, {
            44, "Ru", "Ruthenium", "Grp 8, Per 5",
            LatticeType::HCP, "HCP",
            101.07, 2.706, 4.282, 12.45, 0.07418,
            34.0, 60.0, 128.0,
            -1.0, 0.47,
            0.16, 0.16, 1.3,
            2607.0, 6.74, 5970.0, 600.0, 15.24,
            0.25
        }},
        {45, {
            45, "Rh", "Rhodium", "Grp 9, Per 5",
            LatticeType::FCC, "FCC",
            102.91, 3.803, 0.0, 12.41, 0.07262,
            33.0, 51.0, 121.0,
            -1.0, 0.42,
            0.15, 0.15, 1.3,
            2237.0, 5.75, 4700.0, 480.0, 12.95,
            0.25
        }},
        {46, {
            46, "Pd", "Palladium", "Grp 10, Per 5",
            LatticeType::FCC, "FCC",
            106.42, 3.891, 0.0, 12.023, 0.06804,
            34.0, 41.0, 129.0,
            -0.8774, 0.1515,
            0.12, 0.12, 0.9,
            1828.0, 3.89, 3070.0, 274.0, 10.41,
            0.25
        }},
        {47, {
            47, "Ag", "Silver", "Grp 11, Per 5",
            LatticeType::FCC, "FCC",
            107.87, 4.085, 0.0, 10.49, 0.05856,
            25.0, 39.0, 124.0,
            -1.063, 0.2573,
            0.09, 0.09, 0.67,
            1234.9, 2.95, 3650.0, 225.0, 9.91,
            0.25
        }},
        {48, {
            48, "Cd", "Cadmium", "Grp 12, Per 5",
            LatticeType::HCP, "HCP",
            112.41, 2.979, 5.618, 8.65, 0.04634,
            19.0, 30.0, 67.0,
            -1.0, 0.45,
            0.05, 0.05, 0.38,
            594.2, 1.16, 2310.0, 209.0, 7.62,
            0.25
        }},
        {49, {
            49, "In", "Indium", "Grp 13, Per 5",
            LatticeType::AMORPHOUS, "Tetragonal",
            114.82, 4.598, 4.947, 7.31, 0.03834,
            10.0, 12.0, 52.0,
            -1.0, 0.23,
            0.05, 0.05, 0.35,
            429.8, 2.52, 1215.0, 112.0, 2.8,
            0.0
        }},
        {50, {
            50, "Sn", "Tin", "Grp 14, Per 5",
            LatticeType::AMORPHOUS, "Tetragonal",
            118.71, 5.832, 3.181, 7.31, 0.03708,
            22.0, 20.0, 28.0,
            -1.0, 0.7,
            0.06, 0.06, 0.45,
            505.1, 3.14, 3320.0, 200.0, 4.66,
            0.0
        }},
        {51, {
            51, "Sb", "Antimony", "Grp 15, Per 5",
            LatticeType::AMORPHOUS, "Rhombohedral",
            121.76, 4.307, 0.0, 6.697, 0.03312,
            18.0, 22.0, 54.0,
            -1.0, 0.4,
            0.08, 0.08, 0.5,
            903.8, 2.75, 3420.0, 211.0, 5.13,
            0.0
        }},
        {52, {
            52, "Te", "Tellurium", "Grp 16, Per 5",
            LatticeType::AMORPHOUS, "Hexagonal",
            127.6, 4.457, 5.929, 6.24, 0.02945,
            15.0, 20.0, 52.0,
            -1.0, 0.38,
            0.07, 0.07, 0.45,
            722.7, 2.19, 2610.0, 153.0, 4.66,
            0.0
        }},
        {53, {
            53, "I", "Iodine", "Grp 17, Per 5",
            LatticeType::AMORPHOUS, "Orthorhombic",
            126.9, 7.264, 0.0, 4.933, 0.02341,
            11.0, 16.0, 49.0,
            -1.0, 0.33,
            0.05, 0.05, 0.3,
            386.9, 1.11, 1150.0, 108.0, 3.73,
            0.0
        }},
        {54, {
            54, "Xe", "Xenon", "Grp 18, Per 5",
            LatticeType::AMORPHOUS, "Gas",
            131.29, 0.0, 0.0, 0.00589, 3e-05,
            25.0, 40.0, 50.0,
            -1.0, 0.3,
            0.0, 0.0, 0.0,
            161.4, 0.16, 180.0, 64.0, 9.32,
            0.0
        }},
        {55, {
            55, "Cs", "Cesium", "Grp 1, Per 6",
            LatticeType::BCC, "BCC",
            132.91, 6.14, 0.0, 1.93, 0.00874,
            7.0, 15.0, 48.0,
            -1.0, 0.32,
            0.03, 0.03, 0.25,
            301.6, 0.8, 1000.0, 38.0, 3.5,
            0.25
        }},
        {56, {
            56, "Ba", "Barium", "Grp 2, Per 6",
            LatticeType::BCC, "BCC",
            137.33, 5.02, 0.0, 3.51, 0.01539,
            11.0, 22.0, 55.0,
            -1.0, 0.4,
            0.06, 0.04, 0.45,
            1000.0, 1.9, 1620.0, 110.0, 5.13,
            0.25
        }},
        {57, {
            57, "La", "Lanthanum", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            138.91, 3.77, 12.159, 6.146, 0.02664,
            15.0, 29.0, 61.0,
            -1.0, 0.47,
            0.1, 0.1, 0.65,
            1193.0, 4.47, 2475.0, 142.0, 7.37,
            0.25
        }},
        {58, {
            58, "Ce", "Cerium", "Grp 3, Per 6",
            LatticeType::FCC, "FCC",
            140.12, 5.161, 0.0, 6.77, 0.0291,
            14.0, 28.0, 60.0,
            -1.0, 0.46,
            0.1, 0.1, 0.65,
            1068.0, 4.32, 2480.0, 140.0, 7.11,
            0.25
        }},
        {59, {
            59, "Pr", "Praseodymium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            140.91, 3.672, 11.835, 6.77, 0.02893,
            10.0, 27.0, 60.0,
            -1.0, 0.46,
            0.1, 0.1, 0.65,
            1208.0, 3.7, 2280.0, 152.0, 6.86,
            0.25
        }},
        {60, {
            60, "Nd", "Neodymium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            144.24, 3.658, 11.799, 7.01, 0.02927,
            9.0, 28.0, 61.0,
            -1.0, 0.46,
            0.1, 0.1, 0.7,
            1297.0, 3.4, 2330.0, 163.0, 7.11,
            0.25
        }},
        {61, {
            61, "Pm", "Promethium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            145.0, 3.65, 11.65, 7.26, 0.03015,
            13.0, 30.0, 65.0,
            -1.0, 0.47,
            0.1, 0.1, 0.7,
            1315.0, 3.5, 2350.0, 160.0, 7.62,
            0.25
        }},
        {62, {
            62, "Sm", "Samarium", "Grp 3, Per 6",
            LatticeType::AMORPHOUS, "Rhombohedral",
            150.36, 3.629, 26.207, 7.52, 0.03012,
            10.0, 27.0, 63.0,
            -1.0, 0.42,
            0.1, 0.1, 0.7,
            1345.0, 2.14, 2130.0, 169.0, 6.29,
            0.0
        }},
        {63, {
            63, "Eu", "Europium", "Grp 3, Per 6",
            LatticeType::BCC, "BCC",
            151.96, 4.581, 0.0, 5.244, 0.02078,
            8.0, 24.0, 61.0,
            -1.0, 0.4,
            0.08, 0.04, 0.55,
            1099.0, 1.86, 1750.0, 118.0, 5.59,
            0.25
        }},
        {64, {
            64, "Gd", "Gadolinium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            157.25, 3.636, 5.783, 7.901, 0.03026,
            14.0, 35.0, 71.0,
            -1.0, 0.49,
            0.12, 0.12, 0.8,
            1585.0, 4.14, 2680.0, 182.0, 8.89,
            0.25
        }},
        {65, {
            65, "Tb", "Terbium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            158.93, 3.601, 5.694, 8.23, 0.03118,
            15.0, 36.0, 73.0,
            -1.0, 0.49,
            0.12, 0.12, 0.8,
            1629.0, 4.05, 2620.0, 177.0, 9.14,
            0.25
        }},
        {66, {
            66, "Dy", "Dysprosium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            162.5, 3.593, 5.654, 8.551, 0.03169,
            15.0, 34.0, 74.0,
            -1.0, 0.46,
            0.12, 0.12, 0.8,
            1680.0, 3.04, 2710.0, 183.0, 8.64,
            0.25
        }},
        {67, {
            67, "Ho", "Holmium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            164.93, 3.577, 5.618, 8.795, 0.03211,
            15.0, 36.0, 77.0,
            -1.0, 0.46,
            0.12, 0.12, 0.85,
            1747.2, 3.14, 2760.0, 190.0, 9.14,
            0.25
        }},
        {68, {
            68, "Er", "Erbium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            167.26, 3.559, 5.588, 9.066, 0.03264,
            16.0, 37.0, 79.0,
            -1.0, 0.47,
            0.12, 0.12, 0.85,
            1802.0, 3.29, 2830.0, 190.0, 9.4,
            0.25
        }},
        {69, {
            69, "Tm", "Thulium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            168.93, 3.537, 5.554, 9.321, 0.03323,
            16.0, 36.0, 81.0,
            -1.0, 0.44,
            0.12, 0.12, 0.85,
            1818.0, 2.41, 2880.0, 200.0, 9.14,
            0.25
        }},
        {70, {
            70, "Yb", "Ytterbium", "Grp 3, Per 6",
            LatticeType::FCC, "FCC",
            173.05, 5.485, 0.0, 6.965, 0.02424,
            9.0, 27.0, 70.0,
            -1.0, 0.38,
            0.08, 0.08, 0.55,
            1097.0, 1.6, 1590.0, 118.0, 6.86,
            0.25
        }},
        {71, {
            71, "Lu", "Lutetium", "Grp 3, Per 6",
            LatticeType::HCP, "HCP",
            174.97, 3.505, 5.549, 9.841, 0.03387,
            17.0, 44.0, 88.0,
            -1.0, 0.5,
            0.12, 0.12, 0.9,
            1936.2, 4.43, 2900.0, 210.0, 11.18,
            0.25
        }},
        {72, {
            72, "Hf", "Hafnium", "Grp 4, Per 6",
            LatticeType::HCP, "HCP",
            178.49, 3.195, 5.051, 13.31, 0.04491,
            27.0, 61.0, 106.0,
            -1.0, 0.57,
            0.12, 0.12, 1.0,
            2506.0, 6.44, 3010.0, 252.0, 15.49,
            0.25
        }},
        {73, {
            73, "Ta", "Tantalum", "Grp 5, Per 6",
            LatticeType::BCC, "BCC",
            180.95, 3.301, 0.0, 16.69, 0.05555,
            32.0, 90.0, 125.0,
            -1.0, 0.72,
            0.02, 0.02, 0.70,
            3290.0, 8.1, 3390.0, 240.0, 20.97,
            0.25, 0.0016, 8.58
        }},
        {74, {
            74, "W", "Tungsten", "Grp 6, Per 6",
            LatticeType::BCC, "BCC",
            183.84, 3.165, 0.0, 19.25, 0.06306,
            41.0, 90.0, 150.0,
            -0.564, 0.119,
            0.054, 0.02, 1.78,
            3695.0, 8.9, 5220.0, 400.0, 20.97,
            0.25, 0.0023, 15.05
        }},
        {75, {
            75, "Re", "Rhenium", "Grp 7, Per 6",
            LatticeType::HCP, "HCP",
            186.21, 2.761, 4.458, 21.02, 0.06798,
            44.0, 60.0, 69.0,
            -1.0, 0.87,
            0.15, 0.15, 2.20,
            3459.0, 8.03, 4700.0, 430.0, 15.24,
            0.25
        }},
        {76, {
            76, "Os", "Osmium", "Grp 8, Per 6",
            LatticeType::HCP, "HCP",
            190.23, 2.734, 4.319, 22.59, 0.07151,
            46.0, 69.0, 111.0,
            -1.0, 0.62,
            0.16, 0.16, 1.4,
            3306.0, 8.17, 4940.0, 500.0, 17.53,
            0.25
        }},
        {77, {
            77, "Ir", "Iridium", "Grp 9, Per 6",
            LatticeType::FCC, "FCC",
            192.22, 3.839, 0.0, 22.56, 0.07068,
            46.0, 58.0, 117.0,
            -1.0, 0.5,
            0.18, 0.18, 1.4,
            2719.2, 6.94, 4650.0, 420.0, 14.73,
            0.25
        }},
        {78, {
            78, "Pt", "Platinum", "Grp 10, Per 6",
            LatticeType::FCC, "FCC",
            195.08, 3.924, 0.0, 21.45, 0.06622,
            34.0, 44.0, 123.0,
            -1.1216, 0.1116,
            0.06, 0.06, 1.35,
            2041.4, 5.84, 3260.0, 240.0, 11.18,
            0.25, 0.0024, 5.23
        }},
        {79, {
            79, "Au", "Gold", "Grp 11, Per 6",
            LatticeType::FCC, "FCC",
            196.97, 4.078, 0.0, 19.3, 0.05901,
            34.0, 43.0, 100.0,
            -0.789, 0.1304,
            0.01, 0.06, 0.71,
            1337.3, 3.81, 3240.0, 165.0, 10.92,
            0.25, 0.0027, 6.25
        }},
        {80, {
            80, "Hg", "Mercury", "Grp 12, Per 6",
            LatticeType::AMORPHOUS, "Rhombohedral",
            200.59, 3.465, 0.0, 13.534, 0.04063,
            14.0, 20.0, 71.0,
            -1.0, 0.28,
            0.03, 0.03, 0.2,
            234.3, 0.67, 1451.0, 71.0, 4.66,
            0.0
        }},
        {81, {
            81, "Tl", "Thallium", "Grp 13, Per 6",
            LatticeType::HCP, "HCP",
            204.38, 3.457, 5.525, 11.85, 0.03492,
            16.0, 24.0, 77.0,
            -1.0, 0.32,
            0.04, 0.04, 0.35,
            577.0, 1.88, 1180.0, 78.5, 6.1,
            0.25
        }},
        {82, {
            82, "Pb", "Lead", "Grp 14, Per 6",
            LatticeType::FCC, "FCC",
            207.2, 4.95, 0.0, 11.34, 0.03296,
            14.0, 25.0, 76.0,
            -1.0, 0.33,
            0.01, 0.01, 0.45,
            600.6, 2.03, 2160.0, 105.0, 6.35,
            0.25
        }},
        {83, {
            83, "Bi", "Bismuth", "Grp 15, Per 6",
            LatticeType::AMORPHOUS, "Rhombohedral",
            208.98, 4.546, 0.0, 9.78, 0.02818,
            13.0, 23.0, 74.0,
            -1.0, 0.31,
            0.05, 0.05, 0.4,
            544.7, 2.18, 2180.0, 119.0, 5.36,
            0.0
        }},
        {84, {
            84, "Po", "Polonium", "Grp 16, Per 6",
            LatticeType::AMORPHOUS, "Simple Cubic",
            209.0, 3.352, 0.0, 9.196, 0.0265,
            13.0, 22.0, 74.0,
            -1.0, 0.29,
            0.05, 0.05, 0.35,
            527.0, 1.5, 1600.0, 100.0, 5.13,
            0.0
        }},
        {85, {
            85, "At", "Astatine", "Grp 17, Per 6",
            LatticeType::AMORPHOUS, "Orthorhombic",
            210.0, 5.0, 0.0, 6.5, 0.01864,
            16.0, 22.0, 76.0,
            -1.0, 0.3,
            0.05, 0.05, 0.3,
            575.0, 1.3, 1200.0, 90.0, 5.13,
            0.0
        }},
        {87, {
            87, "Fr", "Francium", "Grp 1, Per 7",
            LatticeType::BCC, "BCC",
            223.0, 6.5, 0.0, 2.48, 0.0067,
            21.0, 34.0, 87.0,
            -1.0, 0.39,
            0.03, 0.03, 0.2,
            300.0, 0.7, 900.0, 30.0, 7.92,
            0.25
        }},
        {88, {
            88, "Ra", "Radium", "Grp 2, Per 7",
            LatticeType::BCC, "BCC",
            226.0, 5.15, 0.0, 5.5, 0.01466,
            14.0, 24.0, 78.0,
            -1.0, 0.31,
            0.05, 0.04, 0.4,
            973.0, 1.6, 1400.0, 90.0, 5.59,
            0.25
        }},
        {89, {
            89, "Ac", "Actinium", "Grp 3, Per 7",
            LatticeType::FCC, "FCC",
            227.0, 5.315, 0.0, 10.07, 0.02671,
            24.0, 33.0, 90.0,
            -1.0, 0.37,
            0.1, 0.1, 0.7,
            1323.0, 4.3, 2200.0, 150.0, 8.38,
            0.25
        }},
        {90, {
            90, "Th", "Thorium", "Grp 3, Per 7",
            LatticeType::FCC, "FCC",
            232.04, 5.084, 0.0, 11.72, 0.03042,
            35.0, 44.0, 106.0,
            -1.0, 0.42,
            0.12, 0.12, 1.0,
            2023.0, 6.24, 2490.0, 163.0, 11.18,
            0.25
        }},
        {91, {
            91, "Pa", "Protactinium", "Grp 3, Per 7",
            LatticeType::AMORPHOUS, "Tetragonal",
            231.04, 3.925, 3.238, 15.37, 0.04006,
            33.0, 43.0, 103.0,
            -1.0, 0.42,
            0.15, 0.15, 1.05,
            1841.0, 5.9, 2600.0, 180.0, 10.02,
            0.0
        }},
        {92, {
            92, "U", "Uranium", "Grp 3, Per 7",
            LatticeType::AMORPHOUS, "Orthorhombic",
            238.03, 2.854, 5.869, 19.05, 0.0482,
            36.0, 39.0, 100.0,
            -1.0, 0.39,
            0.2, 0.2, 1.1,
            1405.3, 5.55, 3155.0, 207.0, 9.09,
            0.0
        }},
    };

    static std::unordered_map<std::string, int> create_symbol_map() {
        std::unordered_map<std::string, int> m;
        for (const auto& pair : DB_BY_Z) {
            std::string sym = pair.second.symbol;
            std::transform(sym.begin(), sym.end(), sym.begin(), [](unsigned char c){ return std::toupper(c); });
            m[sym] = pair.first;
            
            std::string name = pair.second.name;
            std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c){ return std::toupper(c); });
            m[name] = pair.first;
        }
        return m;
    }

    static const std::unordered_map<std::string, int> SYMBOL_TO_Z = create_symbol_map();
}

const MaterialProperties& MaterialDatabase::get_properties(int Z) {
    auto it = DB_BY_Z.find(Z);
    if (it != DB_BY_Z.end()) {
        return it->second;
    }
    return FALLBACK_MATERIAL;
}

const MaterialProperties& MaterialDatabase::get_properties(const std::string& symbol) {
    std::string s = symbol;
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c){ return std::toupper(c); });
    auto it = SYMBOL_TO_Z.find(s);
    if (it != SYMBOL_TO_Z.end()) {
        return get_properties(it->second);
    }
    return FALLBACK_MATERIAL;
}

bool MaterialDatabase::has_element(int Z) {
    return DB_BY_Z.find(Z) != DB_BY_Z.end();
}

bool MaterialDatabase::has_element(const std::string& symbol) {
    std::string s = symbol;
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c){ return std::toupper(c); });
    return SYMBOL_TO_Z.find(s) != SYMBOL_TO_Z.end();
}

std::vector<MaterialProperties> MaterialDatabase::get_all_elements() {
    std::vector<MaterialProperties> res;
    res.reserve(DB_BY_Z.size());
    for (const auto& pair : DB_BY_Z) {
        res.push_back(pair.second);
    }
    std::sort(res.begin(), res.end(), [](const MaterialProperties& a, const MaterialProperties& b){
        return a.Z < b.Z;
    });
    return res;
}

double MaterialDatabase::get_stacking_fault_energy_mJ_m2(int Z) {
    switch (Z) {
        // FCC intrinsic stacking fault energies (mJ/m^2)
        // Refs: Su et al., J. Appl. Phys. 126 (2019) Table III; Jin et al., Scr. Mater. 64, 605 (2011)
        case 47: return 16.0;   // Ag
        case 79: return 32.0;   // Au
        case 82: return 48.0;   // Pb (Jin et al. 2011: 48 mJ/m^2)
        case 29: return 45.0;   // Cu
        case 28: return 152.0;  // Ni (Su et al. 2019 FM: 152.13 mJ/m^2)
        case 13: return 166.0;  // Al
        case 46: return 136.0;  // Pd (Su et al. 2019: 135.54 mJ/m^2)
        case 78: return 281.0;  // Pt (Su et al. 2019: 280.87 mJ/m^2)
        case 45: return 209.0;  // Rh (Su et al. 2019: 208.67 mJ/m^2)
        case 77: return 420.0;  // Ir
        // HCP I1 basal stacking fault energies (mJ/m^2)
        // Refs: Hu & Yang, Acta Mater. 61, 1136 (2013) Table 3; Yin et al., Acta Mater. 123, 223 (2017); Benoit et al. (2012)
        case 12: return 18.0;   // Mg
        case 27: return 25.0;   // Co (Korner & Karnthaler 1983 exp. I2 = 27 +/- 4 mJ/m^2)
        case 30: return 48.0;   // Zn (Yin et al. 2017 I1 = 48 mJ/m^2)
        case 40: return 135.0;  // Zr
        case 22: return 150.0;  // Ti (Benoit et al. 2012; Clouet et al. 2015)
        case 72: return 190.0;  // Hf (Hu & Yang 2013 PBE I1 = 190 mJ/m^2)
        case 4:  return 240.0;  // Be (Hu & Yang 2013 FP-APW+lo I1 = 240 mJ/m^2; I2 = 557-560 mJ/m^2)
        // Diamond-cubic semiconductors ({111} intrinsic SFE, mJ/m^2)
        case 14: return 55.0;   // Si (Gottschalk et al. 1978: ~50-60 mJ/m^2; Bartok et al. 2018: 47-52)
        case 32: return 60.0;   // Ge
        case 6:  return 280.0;  // Diamond C
        default: {
            const auto& props = get_properties(Z);
            if (props.type == LatticeType::FCC) {
                return 80.0; // FCC default fallback
            }
            if (props.type == LatticeType::HCP) {
                return 150.0; // HCP I1 basal fault fallback
            }
            if (props.type == LatticeType::DIAMOND) {
                return 55.0; // Diamond-cubic {111} fallback
            }
            return 1000.0; // BCC fallback
        }
    }
}

double MaterialDatabase::get_stacking_fault_energy_mJ_m2(const std::string& symbol) {
    const auto& props = get_properties(symbol);
    return get_stacking_fault_energy_mJ_m2(props.Z);
}

double MaterialDatabase::get_vacancy_formation_energy_eV(int Z) {
    // Experimental / DFT benchmark monovacancy formation energies Ef_V (eV)
    // References: Ehrhart et al. (Landolt-Bornstein III/25, 1991); Wolfer (2012/2020); Angsten et al.; Scotti (2016)
    switch (Z) {
        // BCC metals
        case 23: return 2.20; // V
        case 24: return 2.27; // Cr
        case 26: return 2.07; // alpha-Fe
        case 41: return 2.75; // Nb
        case 42: return 3.00; // Mo
        case 73: return 2.95; // Ta
        case 74: return 3.60; // W (LB III/25 Sec. 2.2 Table 0 exp. 3.60 eV; Derlet DFT 3.56 eV)
        // FCC metals
        case 13: return 0.67; // Al
        case 28: return 1.60; // Ni
        case 29: return 1.27; // Cu
        case 46: return 1.54; // Pd
        case 47: return 1.11; // Ag
        case 78: return 1.35; // Pt
        case 79: return 0.93; // Au
        case 82: return 0.58; // Pb
        // HCP metals
        case 4:  return 1.06; // Be
        case 12: return 0.79; // Mg
        case 22: return 1.97; // Ti (Scotti 2016 PBE-DFT 1.971-1.976 eV)
        case 27: return 1.93; // Co (Angsten et al. FM DFT 1.93 eV)
        case 30: return 0.54; // Zn
        case 40: return 2.05; // Zr
        case 72: return 2.20; // Hf
        // Diamond-cubic semiconductors (DFT / positron annihilation benchmarks)
        case 14: return 3.50; // Si (neutral monovacancy ~3.3-3.6 eV)
        case 32: return 2.60; // Ge
        case 6:  return 7.18; // Diamond C (Prentice 2017 static LDA 7.176 eV; 300 K anharmonic 8.172 eV)
        default: {
            const auto& props = get_properties(Z);
            return std::max(0.50, 0.36 * props.E_coh);
        }
    }
}

double MaterialDatabase::get_vacancy_formation_energy_eV(const std::string& symbol) {
    const auto& props = get_properties(symbol);
    return get_vacancy_formation_energy_eV(props.Z);
}

double MaterialDatabase::get_frenkel_pair_resistivity_uohm_cm_per_atpct(int Z) {
    // Specific Frenkel pair electrical resistivity rho_F (uOhm*cm / at% == uOhm*m / u.c.)
    // References: Ehrhart, Jung, Schultz & Ullmaier (Landolt-Bornstein III/25, 1991, Sec. 1.7.1 Table 5); Mason et al. PRM 5, 125407 (2021)
    switch (Z) {
        // BCC metals
        case 23: return 25.0; // V
        case 24: return 40.0; // Cr
        case 26: return 29.0; // alpha-Fe
        case 41: return 15.0; // Nb
        case 42: return 15.0; // Mo
        case 73: return 17.0; // Ta
        case 74: return 27.0; // W (LB III/25 85 D 3; adopted by Mason et al. PRM 5, 125407, 2021)
        // FCC metals
        case 13: return 4.0;  // Al
        case 28: return 7.1;  // Ni
        case 29: return 2.5;  // Cu (LB III/25 Table 5 recommended 86 e: 2.5 +/- 0.3)
        case 46: return 9.0;  // Pd
        case 47: return 2.1;  // Ag
        case 78: return 9.5;  // Pt
        case 79: return 2.5;  // Au
        case 82: return 1.0;  // Pb (LB III/25 Table 5: <= 1 [74 B 2]; alternative [75 L 1] = 20)
        // HCP metals
        case 4:  return 20.0; // Be
        case 12: return 2.0;  // Mg (LB III/25 Table 5 recommended 82 E 1: 2)
        case 22: return 18.0; // Ti (LB III/25 Table 5 recommended 72 S 1: 18; Sec. 2.4.2: 14-18)
        case 27: return 16.0; // Co
        case 30: return 15.0; // Zn
        case 40: return 40.0; // Zr
        case 72: return 35.0; // Hf (Zr-analog estimate; not listed in LB III/25 Table 5)
        default: {
            const auto& props = get_properties(Z);
            if (props.type == LatticeType::FCC) return 5.0;
            if (props.type == LatticeType::BCC) return 20.0;
            if (props.type == LatticeType::HCP) return 25.0;
            return 15.0;
        }
    }
}

double MaterialDatabase::get_frenkel_pair_resistivity_uohm_cm_per_atpct(const std::string& symbol) {
    const auto& props = get_properties(symbol);
    return get_frenkel_pair_resistivity_uohm_cm_per_atpct(props.Z);
}

double MaterialDatabase::get_atomic_volume_A3(const MaterialProperties& props) {
    double a0 = props.a0;
    if (props.type == LatticeType::FCC) {
        return (a0 * a0 * a0) / 4.0;
    }
    if (props.type == LatticeType::HCP) {
        double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
        return (std::sqrt(3.0) / 4.0) * a0 * a0 * c0;
    }
    if (props.type == LatticeType::DIAMOND) {
        return (a0 * a0 * a0) / 8.0;
    }
    return (a0 * a0 * a0) / 2.0;
}

double MaterialDatabase::get_nearest_neighbor_A(const MaterialProperties& props) {
    double a0 = props.a0;
    if (props.type == LatticeType::FCC) {
        return a0 / std::sqrt(2.0);
    }
    if (props.type == LatticeType::HCP) {
        return a0;
    }
    if (props.type == LatticeType::DIAMOND) {
        return 0.25 * std::sqrt(3.0) * a0;
    }
    return 0.5 * std::sqrt(3.0) * a0;
}

double MaterialDatabase::get_coordination_number(LatticeType type) {
    if (type == LatticeType::FCC || type == LatticeType::HCP) return 12.0;
    if (type == LatticeType::DIAMOND) return 4.0;
    return 8.0;
}

double MaterialDatabase::get_effective_length_scale_A(const MaterialProperties& props) {
    // Preserves bit-identical a0 scaling for BCC/FCC/HCP/AMORPHOUS; maps 8-atom DIAMOND cell to Omega^(1/3) = 0.5*a0
    if (props.type == LatticeType::DIAMOND) {
        return 0.5 * props.a0;
    }
    return props.a0;
}

double MaterialDatabase::get_shear_modulus_eV_A3(const MaterialProperties& props) {
    if (props.Z == 14) return 0.424; // Si isotropic Voigt-Reuss-Hill mu ~ 68 GPa
    if (props.Z == 32) return 0.350; // Ge ~ 56 GPa
    // Exact Voigt-Reuss-Hill (VRH) isotropic shear modulus from single-crystal C_ij for benchmarked metals
    if (props.Z == 74 || props.Z == 26 || props.Z == 29 || props.Z == 28 || props.Z == 22) {
        const ElasticConstantsGPa ec = get_elastic_constants_GPa(props.Z);
        double mu_vrh_gpa = ec.mu_easy_slip_GPa;
        if (props.Z == 22) {
            // Hexagonal (HCP) Voigt-Reuss-Hill shear modulus (Simmons & Wang)
            const double M = ec.C11 + ec.C12 + 2.0 * ec.C33 - 4.0 * ec.C13;
            const double C2 = (ec.C11 + ec.C12) * ec.C33 - 2.0 * ec.C13 * ec.C13;
            const double B_v = (2.0 * (ec.C11 + ec.C12) + 4.0 * ec.C13 + ec.C33) / 9.0;
            const double mu_v = (M + 12.0 * ec.C44 + 12.0 * ec.C66) / 30.0;
            const double mu_r = (2.5 * C2 * ec.C44 * ec.C66) / (3.0 * B_v * ec.C44 * ec.C66 + C2 * (ec.C44 + ec.C66));
            mu_vrh_gpa = 0.5 * (mu_v + mu_r); // ~43.4 GPa for Ti
        } else {
            // Cubic Voigt-Reuss-Hill shear modulus (W: 160.8, Fe: 81.4, Cu: 47.3, Ni: 86.6 GPa)
            const double dC = ec.C11 - ec.C12;
            const double mu_v = (dC + 3.0 * ec.C44) / 5.0;
            const double mu_r = (5.0 * dC * ec.C44) / (4.0 * ec.C44 + 3.0 * dC);
            mu_vrh_gpa = 0.5 * (mu_v + mu_r);
        }
        return mu_vrh_gpa / 160.2176634;
    }
    double omega = std::max(1.0, get_atomic_volume_A3(props));
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.28;
    double mu_coeff = (props.type == LatticeType::FCC) ? 0.26 :
                      (props.type == LatticeType::HCP) ? 0.27 :
                      (props.type == LatticeType::DIAMOND) ? 1.83 : 0.28;
    return mu_coeff * (E_coh / omega);
}

double MaterialDatabase::get_poisson_ratio(const MaterialProperties& props) {
    if (props.type == LatticeType::FCC) return 0.33;
    if (props.type == LatticeType::HCP) return 0.32;
    if (props.type == LatticeType::DIAMOND) return 0.22;
    return 0.29;
}

double MaterialDatabase::get_surface_energy_eV_A2(const MaterialProperties& props) {
    if (props.Z == 14) return 0.085; // Si (~1.36 J/m^2 orientation-averaged)
    double a_eff = std::max(1.0, get_effective_length_scale_A(props));
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.28;
    return E_coh / (3.2 * a_eff * a_eff);
}

HeliumMaterialParams MaterialDatabase::get_helium_params(int Z) {
    HeliumMaterialParams p;
    switch (Z) {
        case 14: // Si (van Wieringen & Warmoltz Physica 1956: Q_D=29 kcal/mol=1.26 eV, H_S=11 kcal/mol=0.48 eV, D_0=0.11 cm^2/s;
                 //     Estreicher PRB 1997: monovacancy repels He, nanocavity traps via flat H_S=0.48 eV, curv=0;
                 //     gamma_s=1.36 J/m^2 from Tran et al. Sci. Data 2016 / Si(100) exp.)
            p.he_em_eV = 1.26;
            p.he_d0_A2_s = 1.1e15;
            p.he_s0_ostwald = 2.0e-4; // Yields Pi_0 = D_0 * S_0 = 2.2e11 A^2/s matching VWW 1956 / Myers 1993
            p.he_esol_eV = 0.48;
            p.he_eb_hev1_eV = 0.48;   // Zero-curvature cavity solution enthalpy H_S (NOT monovacancy binding; curv = 0.0 eV)
            p.he_eb_he2_eV = 0.0;
            p.he_eb_cluster_eV = 0.0;
            p.he_tm_bulk = 0;
            p.he_tm_surf = 0;
            p.he_tm_gb = 0;
            p.he_gb_seg_eV = 0.30;
            p.he_gb_dihedral_ratio = 0.35;
            p.he_gamma_s_eV_A2 = 0.085; // 1.36 J/m^2
            p.he_cap_fracture_GPa = 7.0;
            p.he_zbl_screen_alpha = 1.00;
            p.he_elec_stop_scale = 1.12;
            return p;
        case 74: // W (BCC, Becquart & Domain PRL 2006 / NIMB 2007 / JNM 2009: E_m=0.06, E_sol=6.16, E_b(HeV1)=4.57, E_b(He2)=1.03;
                 //    Boisse JMR 2014 & Perez PRB 2014 bulk TM n~6; Hu Surf. Sci. 2014 & JAP 2015 near-surface TM n~3;
                 //    Yang et al. JAP 123 (2018) 225104 GB TM n=2; Zhou et al. NIMB 267 (2009) 3189 GB seg [2.20 eV effective polycrystal
                 //    avg between substitutional 1.37 eV & interstitial 2.53-2.86 eV]; Tyson & Miller 1977 0 K gamma_s=3.25 J/m^2)
            p.he_em_eV = 0.06;
            p.he_d0_A2_s = 5.0e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = 6.16;
            p.he_eb_hev1_eV = 4.57; // curv = 1.59 eV (Becquart 2007/2009 128-atom DFT)
            p.he_eb_he2_eV = 1.03;
            p.he_eb_cluster_eV = 1.45;
            p.he_tm_bulk = 6;
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = 2.20;
            p.he_gb_dihedral_ratio = 0.42;
            p.he_gamma_s_eV_A2 = 0.203; // 3.25 J/m^2 (Tyson & Miller 1977)
            p.he_cap_fracture_GPa = 12.0;
            p.he_zbl_screen_alpha = 0.90;
            p.he_elec_stop_scale = 1.05;
            return p;
        case 26: // Fe (BCC, Fu & Willaime PRB 2005 Table I-III & Fig. 4a: E_m=0.06, E_sol=4.37 VASP/4.39 SIESTA,
                 //     E_b(HeV1)=2.30 [detrap=2.36], E_b(He2)=0.43, E_b(He3)=0.95; Gao JNM 2011 & Deng JNM 2013
                 //     300 K bulk TM n>=5 & GB n=2; near-surface n=3 extrapolated from W/GB; Tyson & Miller 1977 gamma_s=2.42 J/m^2)
            p.he_em_eV = 0.06;
            p.he_d0_A2_s = 4.0e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = 4.37;
            p.he_eb_hev1_eV = 2.30; // curv = 2.07 eV (E_detrap = 2.30 + 0.06 = 2.36 eV matching Fu 2005 Table III)
            p.he_eb_he2_eV = 0.43;  // Fu 2005 Fig. 4a & Gao 2011
            p.he_eb_cluster_eV = 0.95; // Fu 2005 Fig. 4a (He_3=0.95, He_4=0.99 eV)
            p.he_tm_bulk = 5;
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = 1.60;
            p.he_gb_dihedral_ratio = 0.40;
            p.he_gamma_s_eV_A2 = 0.151; // 2.42 J/m^2 (Tyson & Miller 1977)
            p.he_cap_fracture_GPa = 6.5;
            p.he_zbl_screen_alpha = 0.92;
            p.he_elec_stop_scale = 1.08;
            return p;
        case 29: // Cu (FCC, Gonzalez & Iglesias JMS 2014 E_m=0.069-0.08; Gonzalez et al. MSMSE 2014 Tables 3 & 5:
                 //     E_sol=3.953, E_b(HeV1)=2.493, E_b(He2)=0.688, E_b(He3)=1.136; Li et al. NIMB 2020 bulk TM n>=3;
                 //     Tyson & Miller 1977 exp. gamma_s=1.80 J/m^2)
            p.he_em_eV = 0.08;
            p.he_d0_A2_s = 3.0e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = 3.95;
            p.he_eb_hev1_eV = 2.49; // curv = 1.46 eV (Gonzalez 2014 MSMSE Table 5: 2.493 eV)
            p.he_eb_he2_eV = 0.69;  // Gonzalez 2014 MSMSE Table 5: 0.688 eV
            p.he_eb_cluster_eV = 1.14; // Gonzalez 2014 MSMSE Table 5: 1.136 eV
            p.he_tm_bulk = 3;       // Li et al. NIMB 463 (2020) 30: rapid TM for n >= 3 in bulk Cu
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = 1.10;
            p.he_gb_dihedral_ratio = 0.36;
            p.he_gamma_s_eV_A2 = 0.112; // 1.80 J/m^2 (Tyson & Miller 1977)
            p.he_cap_fracture_GPa = 3.5;
            p.he_zbl_screen_alpha = 0.93;
            p.he_elec_stop_scale = 1.06;
            return p;
        case 28: // Ni (FCC, Landolt-Bornstein III/25 Sec. 3.3 Table 11 [83 W 1, Wilson et al.] & Adams & Wolfer JNM 1988:
                 //     E_m=0.14, E_sol=4.50, E_b(HeV1)=2.60, E_b(He2)=0.22 [He3=0.63, He4=0.97], E_b(cluster)=1.00;
                 //     gamma_s=2.38 J/m^2 at 0.5 Tm per Wolfer Table 2 / Tyson & Miller 1977)
            p.he_em_eV = 0.14;
            p.he_d0_A2_s = 3.0e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = 4.50;
            p.he_eb_hev1_eV = 2.60; // curv = 1.90 eV
            p.he_eb_he2_eV = 0.22;  // LB III/25 Table 11 (83 W 1): He2 -> He + He = 0.22 eV
            p.he_eb_cluster_eV = 1.00;
            p.he_tm_bulk = 6;
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = 1.50;
            p.he_gb_dihedral_ratio = 0.38;
            p.he_gamma_s_eV_A2 = 0.149; // 2.38 J/m^2 (0.5 Tm, Wolfer Table 2)
            p.he_cap_fracture_GPa = 5.5;
            p.he_zbl_screen_alpha = 0.92;
            p.he_elec_stop_scale = 1.08;
            return p;
        case 22: // Ti (HCP, Wang et al. JNM 402 (2010) 55 [PW91: E_sol=2.67, E_m=0.34, E_b(HeV1)=0.96, E_b(He2)=0.66];
                 //     Kuksin et al. PSS 55 (2013) 367 [PBE: E_sol=2.59, E_m=0.25-0.39]; Lu et al. arXiv:1306.1903 (2013) [E_m=0.262/0.358, E_b(He2)=0.67];
                 //     Bachurin et al. JNM 606 (2025) 155646 [PBE: E_sol=2.79, E_b(HeV1)=1.24]; Tyson & Miller 1977 0 K gamma_s=2.00 J/m^2)
            p.he_em_eV = 0.30;      // Consensus midpoint across Wang 2010 (0.34), Kuksin 2013 (0.25-0.39), Lu 2013 (0.262/0.358)
            p.he_d0_A2_s = 3.5e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = 2.67;    // Wang 2010 (2.67), Kuksin 2013 (2.59), Bachurin 2025 (2.79)
            p.he_eb_hev1_eV = 1.10; // Midpoint of Wang 2010 (0.96) & Bachurin 2025 (1.24); curv = 1.57 eV
            p.he_eb_he2_eV = 0.66;  // Wang 2010 (0.66) & Lu 2013 (0.67)
            p.he_eb_cluster_eV = 0.95;
            p.he_tm_bulk = 5;
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = 1.05;
            p.he_gb_dihedral_ratio = 0.38;
            p.he_gamma_s_eV_A2 = 0.125; // 2.00 J/m^2
            p.he_cap_fracture_GPa = 4.5;
            p.he_zbl_screen_alpha = 0.92;
            p.he_elec_stop_scale = 1.10;
            return p;
        default: {
            const auto& props = get_properties(Z);
            if (props.bonding == BondingType::COVALENT_SEMICONDUCTOR) {
                return get_helium_params(14);
            }
            double ecoh = (props.E_coh > 0.5) ? props.E_coh : 4.28;
            p.he_em_eV = (props.type == LatticeType::BCC) ? 0.08 :
                         (props.type == LatticeType::HCP) ? 0.15 : 0.10;
            p.he_d0_A2_s = 3.5e12;
            p.he_s0_ostwald = 0.02;
            p.he_esol_eV = std::clamp(0.85 * ecoh, 2.5, 6.5);
            p.he_eb_hev1_eV = std::clamp(0.60 * p.he_esol_eV, 1.5, 4.8);
            p.he_eb_he2_eV = std::clamp(0.15 * p.he_esol_eV, 0.35, 1.10);
            p.he_eb_cluster_eV = std::clamp(0.24 * p.he_esol_eV, 0.65, 1.50);
            p.he_tm_bulk = (props.type == LatticeType::HCP) ? 5 : 6;
            p.he_tm_surf = 3;
            p.he_tm_gb = 2;
            p.he_gb_seg_eV = std::clamp(0.35 * p.he_esol_eV, 0.80, 2.30);
            p.he_gb_dihedral_ratio = 0.38;
            p.he_gamma_s_eV_A2 = get_surface_energy_eV_A2(props);
            double mu_gpa = get_shear_modulus_eV_A3(props) * 160.2176634;
            p.he_cap_fracture_GPa = std::clamp(mu_gpa / 12.0, 2.5, 14.0);
            p.he_zbl_screen_alpha = 0.92;
            p.he_elec_stop_scale = 1.05;
            return p;
        }
    }
}

ElasticConstantsGPa MaterialDatabase::get_elastic_constants_GPa(int Z) {
    ElasticConstantsGPa ec;
    switch (Z) {
        case 74: // W (BCC, nearly isotropic A_Z = 1.00)
            ec.C11 = 523.0; ec.C12 = 202.0; ec.C44 = 161.0;
            ec.C33 = ec.C11; ec.C13 = ec.C12; ec.C66 = 0.5 * (ec.C11 - ec.C12);
            ec.zener_A = (2.0 * ec.C44) / (ec.C11 - ec.C12);
            ec.mu_easy_slip_GPa = (ec.C11 - ec.C12 + ec.C44) / 3.0; // ~160.7 GPa
            return ec;
        case 26: // Fe (BCC, A_Z = 2.42)
            ec.C11 = 231.0; ec.C12 = 135.0; ec.C44 = 116.0;
            ec.C33 = ec.C11; ec.C13 = ec.C12; ec.C66 = 0.5 * (ec.C11 - ec.C12);
            ec.zener_A = (2.0 * ec.C44) / (ec.C11 - ec.C12);
            ec.mu_easy_slip_GPa = (ec.C11 - ec.C12 + ec.C44) / 3.0; // ~70.7 GPa
            return ec;
        case 29: // Cu (FCC, strong anisotropy A_Z = 3.21)
            ec.C11 = 168.0; ec.C12 = 121.0; ec.C44 = 75.4;
            ec.C33 = ec.C11; ec.C13 = ec.C12; ec.C66 = 0.5 * (ec.C11 - ec.C12);
            ec.zener_A = (2.0 * ec.C44) / (ec.C11 - ec.C12);
            ec.mu_easy_slip_GPa = (ec.C11 - ec.C12 + ec.C44) / 3.0; // ~40.8 GPa
            return ec;
        case 28: // Ni (FCC, CRC 85th Ed. Sec. 12, 298 K: C11=248.1, C12=154.9, C44=124.2 GPa; A_Z = 2.66)
            ec.C11 = 248.1; ec.C12 = 154.9; ec.C44 = 124.2;
            ec.C33 = ec.C11; ec.C13 = ec.C12; ec.C66 = 0.5 * (ec.C11 - ec.C12);
            ec.zener_A = (2.0 * ec.C44) / (ec.C11 - ec.C12);
            ec.mu_easy_slip_GPa = (ec.C11 - ec.C12 + ec.C44) / 3.0; // ~72.5 GPa (VRH ~84.1 GPa)
            return ec;
        case 22: // Ti (HCP, prismatic {10-10}<11-20> softer than basal: C66 = 35 GPa < C44 = 47 GPa)
            ec.C11 = 162.0; ec.C12 = 92.0; ec.C13 = 69.0; ec.C33 = 181.0; ec.C44 = 47.0;
            ec.C66 = 0.5 * (ec.C11 - ec.C12); // 35.0 GPa
            ec.zener_A = ec.C44 / std::max(1.0, ec.C66);
            ec.mu_easy_slip_GPa = std::min(ec.C44, ec.C66); // 35.0 GPa (prismatic easy glide)
            return ec;
        case 14: // Si (Diamond cubic)
            ec.C11 = 166.0; ec.C12 = 64.0; ec.C44 = 79.6;
            ec.C33 = ec.C11; ec.C13 = ec.C12; ec.C66 = 0.5 * (ec.C11 - ec.C12);
            ec.zener_A = (2.0 * ec.C44) / (ec.C11 - ec.C12);
            ec.mu_easy_slip_GPa = 68.0;
            return ec;
        default: {
            const auto& props = get_properties(Z);
            double mu = get_shear_modulus_eV_A3(props) * 160.2176634;
            double nu = get_poisson_ratio(props);
            double lam = 2.0 * mu * nu / std::max(0.05, 1.0 - 2.0 * nu);
            ec.C11 = lam + 2.0 * mu;
            ec.C12 = lam;
            ec.C44 = mu;
            ec.C33 = ec.C11;
            ec.C13 = ec.C12;
            ec.C66 = mu;
            ec.zener_A = 1.0;
            ec.mu_easy_slip_GPa = mu;
            return ec;
        }
    }
}

double MaterialDatabase::get_thermal_diffusivity_cm2_s(const MaterialProperties& props, bool is_amorphous) {
    if (props.Z == 14) {
        // Amorphous Si thick-film upper bound (0.015 cm^2/s; nanoscale d<100 nm pure a-Si diffuson limit ~0.007 cm^2/s per Braun 2016)
        // vs crystalline Si (~0.88 cm^2/s, CRC 300 K)
        return is_amorphous ? 0.015 : 0.88;
    }
    if (is_amorphous) {
        // Disordered / molten spike thermal diffusivity: D_th ~ (1/3) * C_s * d_NN
        double cs_cm_s = (props.C_s > 100.0) ? (props.C_s * 100.0) : 3.5e5;
        double d_nn_cm = get_nearest_neighbor_A(props) * 1.0e-8;
        return std::clamp((1.0 / 3.0) * cs_cm_s * d_nn_cm, 0.005, 0.35);
    }
    switch (props.Z) {
        case 74: return 0.68; // W  (CRC 97th ed. Sec. 12, 300 K: 1.74 / (19.3 * 0.132) = 0.683 cm^2/s)
        case 26: return 0.23; // Fe (CRC 97th ed. Sec. 12, 300 K: 0.802 / (7.87 * 0.449) = 0.227 cm^2/s)
        case 29: return 1.17; // Cu (CRC 97th ed. Sec. 12, 300 K: 4.01 / (8.96 * 0.384) = 1.166 cm^2/s)
        case 28: return 0.23; // Ni
        case 22: return 0.09; // Ti
        case 13: return 0.97; // Al
        case 79: return 1.27; // Au
        case 42: return 0.54; // Mo
        case 47: return 1.74; // Ag
        case 32: return 0.36; // Ge
        default: {
            double cs_cm_s = (props.C_s > 100.0) ? (props.C_s * 100.0) : 3.5e5;
            double d_nn_cm = get_nearest_neighbor_A(props) * 1.0e-8;
            return std::clamp((5.0 / 3.0) * cs_cm_s * d_nn_cm, 0.05, 1.80);
        }
    }
}

double MaterialDatabase::get_default_spike_viscosity_Pa_s(const MaterialProperties& props) {
    if (props.bonding == BondingType::COVALENT_SEMICONDUCTOR) {
        // High-temperature quenched/viscoplastic a-Si spike zone (~1.0 Pa*s baseline if uncoupled from flux)
        return 1.0;
    }
    // Transient molten/fluidized metallic thermal-spike viscosity (liquid metal scale ~ 3e-3 - 1e-2 Pa*s)
    switch (props.Z) {
        case 29: return 4.0e-3; // Cu
        case 79: return 5.0e-3; // Au
        case 26: return 6.0e-3; // Fe (Assael et al. JPCRD 2006: 5.85 mPa*s at Tm)
        case 28: return 4.6e-3; // Ni (CRC 85th Ed. p. 6-192: 4.35 mPa*s at 1500 C, ~4.6 mPa*s at Tm=1455 C)
        case 22: return 4.5e-3; // Ti
        case 74: return 8.0e-3; // W (Ishikawa et al. JCT 2013: 8.5 +/- 0.9 mPa*s; Paradis 2005: 6.8 mPa*s)
        default: return 5.0e-3;
    }
}
