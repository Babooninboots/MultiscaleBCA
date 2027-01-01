#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit & end-to-end tests for BCA_v0.2/benchmark/:
  1. NRT-1975, Lindhard-Robinson partition up to 1 MeV, and Arc-dpa analytical models
  2. Published empirical MD fit evaluation (Bacon 2000, Setyawan 2015 two-regime W)
  3. Manual MD CSV/JSON CRUD, schema validation, and E_PKA / T_dam matching
  4. Command construction guard (--energy-kev 1000 vs --energy 1000 trap)
  5. End-to-end C++ benchmark matrix + manual MD re-analysis round-trip up to 1 MeV
"""

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

BCA_ROOT = Path(__file__).resolve().parents[1]
if str(BCA_ROOT) not in sys.path:
    sys.path.insert(0, str(BCA_ROOT))

from benchmark.bca_runner import (
    DEFAULT_EXE,
    build_bca_command,
    load_elements_lookup,
    run_fp_matrix,
)
from benchmark.md_registry import (
    DEFAULT_PUBLISHED_JSON,
    MDDatapoint,
    load_combined_md_registry,
    load_manual_file,
    load_published_bundle,
    remove_manual_datapoint,
    upsert_manual_datapoint,
)
from benchmark.nrt_models import (
    calc_arcdpa_fp,
    calc_arcdpa_xi,
    calc_nrt_fp,
    evaluate_element_md_fits,
    lindhard_robinson_damage_energy,
)
from benchmark.report_generator import generate_benchmark_outputs


class TestFPBenchmark(unittest.TestCase):
    def test_nrt_lindhard_and_arcdpa_math(self):
        # Threshold regimes
        self.assertEqual(calc_nrt_fp(30.0, 40.0), 0.0)
        self.assertEqual(calc_nrt_fp(60.0, 40.0), 1.0)
        self.assertAlmostEqual(calc_nrt_fp(10000.0, 40.0), 100.0, places=6)

        # Arc-dpa efficiency bounds & 1 MeV Fe Lindhard partition
        xi_hi = calc_arcdpa_xi(400000.0, 40.0, -0.568, 0.286)
        self.assertGreater(xi_hi, 0.286)
        self.assertLess(xi_hi, 0.35)
        n_arc = calc_arcdpa_fp(400000.0, 40.0, -0.568, 0.286)
        self.assertAlmostEqual(n_arc, calc_nrt_fp(400000.0, 40.0) * xi_hi, places=6)

        td_1mev_fe = lindhard_robinson_damage_energy(1.0e6, 26, 55.845, 26, 55.845)
        self.assertGreater(td_1mev_fe, 2.0e5)
        self.assertLess(td_1mev_fe, 7.0e5)

    def test_literature_md_fits(self):
        pts, fits = load_published_bundle(DEFAULT_PUBLISHED_JSON)
        self.assertGreaterEqual(len(pts), 4)
        self.assertGreaterEqual(len(fits), 6)

        # Bacon 2000 Ti @ 10 keV Td: 6.01 * 10^0.80
        res_ti = evaluate_element_md_fits("Ti", fits, e_pka_keV=15.0, td_keV=10.0)
        self.assertEqual(len(res_ti), 1)
        self.assertAlmostEqual(res_ti[0]["value_fp"], 6.01 * (10.0 ** 0.80), places=4)

        # Setyawan 2015 two-regime W across 35 keV transition (E_MD == T_dam)
        res_w_lo = evaluate_element_md_fits("W", fits, e_pka_keV=20.0, td_keV=15.0)
        res_w_hi = evaluate_element_md_fits("W", fits, e_pka_keV=100.0, td_keV=80.0)
        self.assertAlmostEqual(res_w_lo[0]["value_fp"], 0.49 * ((15000.0 / 128.0) ** 0.74), places=4)
        self.assertAlmostEqual(res_w_hi[0]["value_fp"], 0.02 * ((80000.0 / 128.0) ** 1.30), places=4)

    def test_manual_md_crud_and_validation(self):
        with self.assertRaises(ValueError):
            MDDatapoint.from_dict({"element": "Fe", "temp_K": -10, "energy_keV": 50, "md_fp_mean": 100})
        with self.assertRaises(ValueError):
            MDDatapoint.from_dict({"element": "Fe", "temp_K": 300, "energy_keV": 50, "energy_kind": "BAD", "md_fp_mean": 100})

        with tempfile.TemporaryDirectory() as td:
            csv_path = Path(td) / "manual.csv"
            dp1 = MDDatapoint.from_dict({
                "id": "man_fe_600K_100keV",
                "element": "Fe",
                "temp_K": 600.0,
                "energy_keV": 100.0,
                "energy_kind": "E_PKA",
                "md_fp_mean": 185.0,
                "md_fp_std": 25.0,
                "reference": "Custom Paper 2026",
            })
            upsert_manual_datapoint(dp1, csv_path=csv_path)
            loaded = load_manual_file(csv_path)
            self.assertEqual(len(loaded), 1)
            self.assertEqual(loaded[0].md_fp_mean, 185.0)

            # Update existing ID cleanly
            dp1_upd = MDDatapoint.from_dict({
                "id": "man_fe_600K_100keV",
                "element": "Fe",
                "temp_K": 600.0,
                "energy_keV": 100.0,
                "energy_kind": "E_PKA",
                "md_fp_mean": 192.0,
                "reference": "Custom Paper 2026 Rev",
            })
            upsert_manual_datapoint(dp1_upd, csv_path=csv_path)
            pts_merged, _ = load_combined_md_registry(manual_csv=csv_path, include_published=True)
            hit = [p for p in pts_merged if p.id == "man_fe_600K_100keV"]
            self.assertEqual(len(hit), 1)
            self.assertEqual(hit[0].md_fp_mean, 192.0)

            removed, rem = remove_manual_datapoint("man_fe_600K_100keV", csv_path=csv_path)
            self.assertTrue(removed)
            self.assertEqual(len(rem), 0)

    def test_1mev_command_uses_energy_kev(self):
        db = load_elements_lookup()
        cmd = build_bca_command(
            exe_path="bca_simulator.exe",
            el=db["TI"],
            energy_keV=1000.0,
            temp_K=600.0,
            num_ions=8,
            angle_deg=32.31,
            azimuth_deg=71.57,
            origin_A=(50000.0, 0.0, 0.0),
            inter_overlap=1,
            intra_overlap=0,
        )
        self.assertIn("--energy-kev", cmd)
        self.assertNotIn("--energy", cmd)
        self.assertEqual(cmd[cmd.index("--energy-kev") + 1], "1000")
        self.assertEqual(cmd[cmd.index("--r-glide") + 1], "5.68")
        self.assertEqual(cmd[cmd.index("--temp") + 1], "600")

    def test_end_to_end_1mev_matrix_and_manual_reanalysis(self):
        if not DEFAULT_EXE.is_file():
            self.skipTest("bca_simulator.exe not built")

        db = load_elements_lookup()
        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td) / "fp_smoke"
            raw_rows = run_fp_matrix(
                elements=["Fe"],
                temps_K=[300.0, 600.0],
                energies_keV=[10.0, 100.0, 1000.0],
                modes=["default_inter_intra", "main_inter"],
                elements_db=db,
                exe_path=DEFAULT_EXE,
                work_dir=out_dir,
                fixed_ions=4,
                morph_cascades=1,
                workers=2,
                keep_raw=False,
            )
            self.assertEqual(len(raw_rows), 12)
            row_1mev = [r for r in raw_rows if r["energy_keV"] == 1000.0 and r["mode"] == "main_inter"][0]
            self.assertGreater(row_1mev["fp_mean"], 300.0)
            self.assertGreater(row_1mev["nrt_td_bca"], 1000.0)
            self.assertGreater(row_1mev["tot_int_clusters_mean"], 0.0)
            self.assertGreaterEqual(row_1mev["large_int_clusters_gt6_mean"], 0.0)
            self.assertGreaterEqual(row_1mev["cumul_max_vac_cluster_mean"], 2.0)
            self.assertGreaterEqual(row_1mev["cumul_max_int_cluster_mean"], 2.0)
            self.assertGreaterEqual(row_1mev["int_loops_mean"], 0.0)
            self.assertIn("int_loops_gt6_mean", row_1mev)
            self.assertIn("int_loops_4to6_mean", row_1mev)
            self.assertIn("sub_nd_lt6_frac", row_1mev)
            self.assertNotIn("max_sia_cluster_mean", row_1mev)
            self.assertNotIn("mode1_tot_int_clusters_mean", row_1mev)

            manual_csv = Path(td) / "user_md.csv"
            dp_man = MDDatapoint.from_dict({
                "id": "user_fe_600K_1MeV",
                "element": "Fe",
                "temp_K": 600.0,
                "energy_keV": 1000.0,
                "energy_kind": "E_PKA",
                "md_fp_mean": 1100.0,
                "md_fp_std": 150.0,
                "reference": "Manual Test MD 1 MeV",
            })
            upsert_manual_datapoint(dp_man, csv_path=manual_csv)
            pts, fits = load_combined_md_registry(manual_csv=manual_csv, include_published=True)

            res = generate_benchmark_outputs(
                out_dir=out_dir,
                raw_rows=raw_rows,
                elements_db=db,
                md_points=pts,
                md_fits=fits,
                make_plots=True,
            )
            self.assertTrue(Path(res["matrix_csv"]).is_file())
            self.assertTrue(Path(res["md_comparison_csv"]).is_file())
            self.assertTrue(Path(res["cluster_csv"]).is_file())
            self.assertTrue(Path(res["report_md"]).is_file())
            with open(res["cluster_csv"], "r", encoding="utf-8") as cf:
                c_headers = csv.DictReader(cf).fieldnames or []
            self.assertIn("int_loops_gt6_mean", c_headers)
            self.assertIn("sub_nd_lt6_frac", c_headers)
            self.assertNotIn("max_sia_cluster_mean", c_headers)
            self.assertNotIn("mode1_max_int_global", c_headers)
            self.assertGreaterEqual(len(res["figures"]), 6)
            self.assertTrue((out_dir / "figures" / "fig4_clusters_and_loops_fe.png").is_file())
            self.assertTrue((out_dir / "figures" / "fig5_cross_element_clusters_loops.png").is_file())
            self.assertTrue((out_dir / "subdomain_snapshots" / "Fe_default_inter_intra_300K_100keV" / "ion_defects.txt").is_file())
            self.assertTrue((out_dir / "figures" / "fig6_subdomain_spatial_fe_100keV.png").is_file())
            report_text = Path(res["report_md"]).read_text(encoding="utf-8")
            self.assertIn("## 5. Primary Defect Cluster & Dislocation Loop Statistics", report_text)
            self.assertIn("Large SIA Loops ($n>6$)", report_text)
            self.assertIn("## 6. Subdomain Spatial Anatomy", report_text)
            for fp in res["figures"]:
                self.assertTrue(Path(fp).is_file())

            with open(res["md_comparison_csv"], "r", encoding="utf-8") as f:
                comp_rows = list(csv.DictReader(f))
            man_hits = [c for c in comp_rows if c["md_id"] == "user_fe_600K_1MeV"]
            self.assertEqual(len(man_hits), 2)

            # Fixed single-temperature (300 K) campaign should cross-compare against 100 K MD points too
            rows_300_only = [r for r in raw_rows if float(r["temp_K"]) == 300.0]
            res_300 = generate_benchmark_outputs(
                out_dir=out_dir / "single_t",
                raw_rows=rows_300_only,
                elements_db=db,
                md_points=pts,
                md_fits=fits,
                make_plots=True,
            )
            with open(res_300["md_comparison_csv"], "r", encoding="utf-8") as f:
                comp_300 = list(csv.DictReader(f))
            hits_100k = [c for c in comp_300 if c["md_id"] == "pub_fe_stoller_eff_100K_10"]
            self.assertEqual(len(hits_100k), 2)
            self.assertEqual(float(hits_100k[0]["bca_temp_K"]), 300.0)
            self.assertEqual(float(hits_100k[0]["temp_diff_K"]), 200.0)


if __name__ == "__main__":
    unittest.main()
