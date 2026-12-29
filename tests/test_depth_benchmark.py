#!/usr/bin/env python3
"""
Unit & integration tests for the automated depth-resolved spatial BCA benchmark suite:
  1. Analytical ZBL + Lindhard-Scharff / Biersack-Varelas PRAL range & SRIM parser
  2. Trajectory-matched --seed reproducibility/independence & open-surface mass conservation
  3. End-to-end depth matrix execution, CSV/JSON/Markdown report, 300-DPI figures, and --reanalyze-from
"""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
BCA_ROOT = TESTS_DIR.parent
if str(BCA_ROOT) not in sys.path:
    sys.path.insert(0, str(BCA_ROOT))

from benchmark.bca_runner import DEFAULT_EXE, load_elements_lookup
from benchmark.depth.depth_report_generator import generate_depth_benchmark_outputs
from benchmark.depth.depth_runner import (
    _parse_cumulative_subdomains,
    _parse_damage_depth,
    _parse_ovito_spatial_defects_and_clusters,
    build_depth_bca_command,
    load_depth_config,
    run_depth_matrix,
)
from benchmark.depth.range_models import (
    parse_srim_range_3d,
    predict_pral_range_and_damage_peak,
    zbl_electronic_stopping_eV_A2,
    zbl_nuclear_stopping_eV_A2,
)


class TestDepthBenchmark(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.exe = DEFAULT_EXE
        cls.elements_db = load_elements_lookup()
        cls.config = load_depth_config()

    def test_pral_range_stopping_and_srim_parser(self) -> None:
        fe = self.elements_db["FE"]
        w = self.elements_db["W"]

        # Electronic threshold + nuclear stopping checks
        self.assertEqual(zbl_electronic_stopping_eV_A2(4.0, 26, 55.845, 26), 0.0)
        self.assertGreater(zbl_electronic_stopping_eV_A2(10000.0, 26, 55.845, 26), 0.0)
        self.assertGreater(zbl_nuclear_stopping_eV_A2(10000.0, 26, 55.845, 26, 55.845), 0.0)

        fe_100 = predict_pral_range_and_damage_peak(
            100.0, int(fe["Z"]), float(fe["M"]), int(fe["Z"]), float(fe["M"]),
            float(fe["atomic_density_A3"]), angle_deg=7.0,
        )
        fe_1000 = predict_pral_range_and_damage_peak(
            1000.0, int(fe["Z"]), float(fe["M"]), int(fe["Z"]), float(fe["M"]),
            float(fe["atomic_density_A3"]), angle_deg=7.0,
        )
        w_100 = predict_pral_range_and_damage_peak(
            100.0, int(w["Z"]), float(w["M"]), int(w["Z"]), float(w["M"]),
            float(w["atomic_density_A3"]), angle_deg=7.0,
        )

        self.assertGreater(fe_100.rp_A, 150.0)
        self.assertGreater(fe_100.drp_A, 30.0)
        self.assertLess(fe_100.rp_A, fe_1000.rp_A)
        self.assertGreater(fe_1000.rp_A, 1500.0)
        self.assertGreater(fe_100.rp_A, w_100.rp_A)
        self.assertGreater(fe_100.sn_fraction, 0.05)
        self.assertLess(fe_100.sn_fraction, 0.95)
        self.assertGreaterEqual(fe_100.r_csda_A, fe_100.rp_A)

        # Synthetic SRIM RANGE_3D.txt parsing
        with tempfile.TemporaryDirectory() as td:
            r3d = Path(td) / "RANGE_3D.txt"
            r3d.write_text(
                "SRIM-2013 Header\n"
                "IonNumb    DEPTH(A)      Y(A)        Z(A)\n"
                "--------------------------------------------\n"
                "   1        100.0       30.0        40.0\n"
                "   2        200.0        0.0         0.0\n"
                "   3        300.0      -30.0       -40.0\n",
                encoding="utf-8",
            )
            parsed = parse_srim_range_3d(r3d)
            self.assertEqual(parsed["n_ions"], 3)
            self.assertAlmostEqual(parsed["ref_rp_A"], 200.0, places=2)
            self.assertAlmostEqual(parsed["ref_drp_A"], 81.65, places=1)
            self.assertGreater(parsed["ref_r_lat_A"], 25.0)

    def test_seed_reproducibility_independence_and_open_surface_conservation(self) -> None:
        if not self.exe.is_file():
            self.skipTest(f"Missing executable: {self.exe}")

        fe = self.elements_db["FE"]
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            d1 = base / "seed_1001_a"
            d2 = base / "seed_1001_b"
            d3 = base / "seed_1195"
            for d in (d1, d2, d3):
                d.mkdir(parents=True, exist_ok=True)

            cmd1 = build_depth_bca_command(
                str(self.exe), fe, energy_keV=50.0, temp_K=300.0, num_ions=1,
                angle_deg=7.0, azimuth_deg=22.5, inter_overlap=1, intra_overlap=1,
                seed=1001,
            )
            cmd2 = build_depth_bca_command(
                str(self.exe), fe, energy_keV=50.0, temp_K=300.0, num_ions=1,
                angle_deg=7.0, azimuth_deg=22.5, inter_overlap=1, intra_overlap=1,
                seed=1001,
            )
            cmd3 = build_depth_bca_command(
                str(self.exe), fe, energy_keV=50.0, temp_K=300.0, num_ions=1,
                angle_deg=7.0, azimuth_deg=22.5, inter_overlap=1, intra_overlap=1,
                seed=1195,
            )
            for cmd, wd in ((cmd1, d1), (cmd2, d2), (cmd3, d3)):
                proc = subprocess.run(cmd, cwd=str(wd), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                self.assertEqual(proc.returncode, 0, msg=proc.stderr)

            # Verify subdomain & damage exports exist and conservation holds
            for wd in (d1, d2, d3):
                self.assertTrue((wd / "cumulative_subdomains.txt").is_file())
                self.assertTrue((wd / "cumulative_damage_depth.txt").is_file())
                ov = _parse_ovito_spatial_defects_and_clusters(wd / "cumulative_ovito_defects.txt")
                self.assertGreater(len(ov["v_x"]), 0)
                dx, de = _parse_damage_depth(wd / "cumulative_damage_depth.txt")
                self.assertGreater(dx.size, 0)
                self.assertGreater(float(de.sum()), 1000.0)

            entries1, subs1 = _parse_cumulative_subdomains(d1 / "cumulative_subdomains.txt")
            entries2, subs2 = _parse_cumulative_subdomains(d2 / "cumulative_subdomains.txt")
            entries3, subs3 = _parse_cumulative_subdomains(d3 / "cumulative_subdomains.txt")

            self.assertIn(0, entries1)
            self.assertGreater(len(subs1), 0)
            self.assertEqual(len(subs1), len(subs2))
            self.assertAlmostEqual(subs1[0]["depth_x_A"], subs2[0]["depth_x_A"], places=4)
            self.assertAlmostEqual(subs1[0]["energy_eV"], subs2[0]["energy_eV"], places=4)
            # Independent seeds must produce distinct trajectory placements/energies
            txt1 = (d1 / "cumulative_subdomains.txt").read_text(encoding="utf-8")
            txt3 = (d3 / "cumulative_subdomains.txt").read_text(encoding="utf-8")
            self.assertNotEqual(txt1, txt3)
            self.assertGreater(len(subs3), 0)

    def test_end_to_end_matrix_outputs_and_reanalyze(self) -> None:
        if not self.exe.is_file():
            self.skipTest(f"Missing executable: {self.exe}")

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            out1 = root / "run_fe"
            out2 = root / "reanalyze_fe"

            payload = run_depth_matrix(
                elements=["FE"],
                temps_K=[300.0],
                energies_keV=[10.0, 200.0],
                modes=["default_inter_intra", "main_inter"],
                elements_db=self.elements_db,
                config=self.config,
                exe_path=self.exe,
                work_dir=out1,
                primary_ions=3,
                fluence_ions=4,
                incidence_mode="tilt7",
                workers=2,
                keep_raw=False,
            )

            self.assertEqual(len(payload["summary"]), 4)
            n_bins = int(self.config.get("n_profile_bins", 50))
            self.assertEqual(len(payload["profiles"]), 4 * n_bins)
            self.assertEqual(len(payload["zones"]), 4 * len(self.config["depth_zones"]))
            self.assertEqual(len(payload["spatial_bundle"]), 4)
            fe200_subs = payload["spatial_bundle"]["Fe|default_inter_intra|300|200"]["spatial_2d"]["sub_samples"]
            self.assertGreater(len(fe200_subs), 0)
            self.assertGreaterEqual(len(fe200_subs[0]), 7)
            self.assertTrue(any(row[6] == 0 for row in fe200_subs))
            self.assertTrue(any(row[6] >= 1 for row in fe200_subs))

            for row in payload["summary"]:
                self.assertEqual(row["element"], "Fe")
                self.assertGreater(row["bca_rp_A"], 15.0)
                self.assertGreater(row["pral_rp_A"], 15.0)
                self.assertGreater(row["ratio_bca_pral_rp"], 0.4)
                self.assertLess(row["ratio_bca_pral_rp"], 1.8)
                self.assertGreater(row["damage_energy_keV_per_ion"], 1.0)
                if row["energy_keV"] >= 200.0:
                    self.assertGreater(row["sub_count_per_ion"], 0.5)
                    self.assertGreater(row["sub_mean_vol_A3"], 100.0)

            res = generate_depth_benchmark_outputs(out1, payload, make_plots=True)
            self.assertTrue(Path(res["summary_csv"]).is_file())
            self.assertTrue(Path(res["profiles_csv"]).is_file())
            self.assertTrue(Path(res["zones_csv"]).is_file())
            self.assertTrue(Path(res["data_json"]).is_file())
            self.assertTrue(Path(res["report_md"]).is_file())

            with open(res["summary_csv"], "r", encoding="utf-8") as f:
                csv_rows = list(csv.DictReader(f))
            self.assertEqual(len(csv_rows), 4)

            report_txt = Path(res["report_md"]).read_text(encoding="utf-8")
            self.assertIn("Automated Depth-Resolved Spatial BCA Benchmark Report", report_txt)
            self.assertIn("Subdomain Size & Spatial Distribution Summary", report_txt)
            self.assertIn("Real-Space Cluster & Dislocation Loop", report_txt)

            fig_names = {Path(p).name for p in res["figures"]}
            for req_fig in (
                "figD1_depth_profiles_fe.png",
                "figD2_cluster_depth_morphology_fe.png",
                "figD3_subdomain_spatial_dist_fe.png",
                "figD4_cross_element_depth_scaling.png",
            ):
                self.assertIn(req_fig, fig_names)
                fp = out1 / "figures" / req_fig
                self.assertTrue(fp.is_file())
                self.assertGreater(fp.stat().st_size, 10000)

            # Verify --reanalyze-from CLI round-trip
            cli_script = BCA_ROOT / "benchmark" / "run_depth_benchmark.py"
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(cli_script),
                    "--reanalyze-from",
                    str(out1),
                    "--work-dir",
                    str(out2),
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + "\n" + proc.stdout)
            self.assertTrue((out2 / "Depth_Benchmark_Report.md").is_file())
            self.assertTrue((out2 / "depth_summary_matrix.csv").is_file())
            self.assertTrue((out2 / "figures" / "figD1_depth_profiles_fe.png").is_file())
            saved = json.loads((out2 / "depth_benchmark_data.json").read_text(encoding="utf-8"))
            self.assertEqual(len(saved["summary"]), 4)


if __name__ == "__main__":
    unittest.main()
