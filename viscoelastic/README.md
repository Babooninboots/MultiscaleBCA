# Viscoelastic Surface Transport & Noble-Gas Ablation Benchmark Package

This directory contains the benchmark scripts, aggregated multi-seed datasets, representative end-state 2D height fields, and publication figures accompanying:

> **Yang Zhang**, *Coupled Ballistic, Diffusive, and Viscoelastic Surface Transport under Low-Energy Noble-Gas Irradiation* (2026).

---

## Directory Layout

```text
viscoelastic/
├── scripts/
│   ├── run_publication_matrix.py          # Single-seed baseline sweep (Suite 1A/1B, 2A/2B, 3A/3B/3C)
│   ├── run_multiseed_ensemble.py          # 10-seed UQ ensemble (1,400 cumulative + 280 single-event + 30 Suite 3B N=4,096 runs; Figs. 1–4)
│   ├── run_fig1d2_ablation.py             # 4-target phase-gating ablation (G1/G2/Full Ungated, 720 runs; Fig. 1c & Fig. S1)
│   ├── run_high_fluence_1e17.py           # 5-seed 6.4x6.4 nm^2 high-fluence benchmark to 1e17 cm^-2 (Fig. 5)
│   └── run_high_fluence_configurable.py   # 40x40 nm^2 meso-scale 32x32 & 64x64 grid-convergence runs (Fig. 6 & Fig. S2)
├── data/
│   ├── csv_ensemble/                      # 10-seed aggregated & per-seed CSVs for Suites 1A–3C, Suite 3B (N=4,096), and Fig. S1 ablation
│   ├── csv_high_fluence/                  # 5-seed 6.4x6.4 nm^2 (1e17 cm^-2) summary, stats, and trajectory CSVs
│   ├── csv_hf_box400A_grid6p25A_phi1e17/  # 40x40 nm^2 refined 64x64 (Delta=6.25 A) summary & trajectory CSVs
│   ├── csv_hf_box400A_grid12p5A_phi1e17/  # 40x40 nm^2 coarse 32x32 (Delta=12.5 A) summary & trajectory CSVs
│   ├── heightfields_rep_seed2026/         # End-state 2D heightfields (seed 2026) for Fig. 5d–f, Fig. 6d–f, Fig. S2d–f
│   ├── ensemble_manifest.json             # 10-seed ensemble run manifest & conservation summary
│   └── matrix_manifest.json               # Baseline matrix manifest
└── figures/
    ├── Fig1_LowEnergy_Ablation_He_Ar.png
    ├── Fig2_Deborah_Phase_Diagram_2D.png
    ├── Fig3_Constitutive_Divergence_CJ_vs_OB.png
    ├── Fig4_CrossMaterial_Timescales_and_Mechanics.png
    ├── Fig5_HighFluence_1e17_Evolution.png
    ├── Fig6_HighFluence_box400A_grid6p25A_phi1e17.png
    ├── FigS1_He_Surface_Rheology_Ablation.png
    └── FigS2_HighFluence_box400A_grid12p5A_phi1e17.png
```

---

## Building the CLI Solver & Running Unit Tests

From the repository root (`BCA_v1.0/`):

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
# Run the 9 C++ unit test binaries from the repository root:
./build/Release/test_surface_viscoelastic
./build/Release/test_surface_heightfield
./build/Release/test_he_metals_bubbles
./build/Release/test_he_silicon_bubbles
./build/Release/test_silicon_diamond
./build/Release/test_high_temp_enhancements
./build/Release/test_milestone1
./build/Release/test_milestone2
./build/Release/test_milestone3
```

This builds `bca_simulator` and runs the full C++ regression suite (including `test_surface_viscoelastic`, `test_surface_heightfield`, `test_he_metals_bubbles`, `test_he_silicon_bubbles`, and `test_silicon_diamond`).

## Reproducing the Benchmarks

All scripts accept `--exe <path/to/bca_simulator>` and `--workers <N>`:

```bash
# 10-seed low-to-moderate fluence ensemble (Figs. 1–4)
python viscoelastic/scripts/run_multiseed_ensemble.py --exe build/Release/bca_simulator.exe --workers 10

# 4-target phase-gating ablation (Fig. 1c & Fig. S1)
python viscoelastic/scripts/run_fig1d2_ablation.py --exe build/Release/bca_simulator.exe --workers 10

# 5-seed 6.4x6.4 nm^2 high-fluence benchmark to 1e17 cm^-2 (Fig. 5)
python viscoelastic/scripts/run_high_fluence_1e17.py --exe build/Release/bca_simulator.exe --workers 10

# 40x40 nm^2 meso-scale grid convergence (Fig. 6 & Fig. S2)
python viscoelastic/scripts/run_high_fluence_configurable.py --exe build/Release/bca_simulator.exe --surface-grid 6.25 --log-interval 10
python viscoelastic/scripts/run_high_fluence_configurable.py --exe build/Release/bca_simulator.exe --surface-grid 12.5 --log-interval 10
```
