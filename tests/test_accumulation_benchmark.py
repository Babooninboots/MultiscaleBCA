#!/usr/bin/env python3
"""
Unit & integration tests for the Automated Damage Accumulation BCA Benchmark suite:
  1. Analytical Schilling-Nakagawa & power-law fits, D_max/20 density unit math, dual-T schedule,
     external reference CSV loader, and OVITO milestone frame selector
  2. End-to-end 20-frame Fe single-crystal + polycrystal (300 K & 2/3 Tm) matrix, conservation audits,
     CSV/JSON/Markdown/300-DPI figures (figA1..figA6), full GUI-ported OVITO 3D visualization pipeline
     (VTK/LAMMPS/Burgers export + ovitos.exe visualization.ovito & ovito_preview.png on milestone frames
     4/10/15/20 persisted under BCA_v0.2/tests/ovito_test_outputs/fe_accum_ovito/), and --reanalyze-from round-trip
"""

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

TESTS_DIR = Path(__file__).resolve().parent
BCA_ROOT = TESTS_DIR.parent
if str(BCA_ROOT) not in sys.path:
    sys.path.insert(0, str(BCA_ROOT))

from benchmark.accumulation.accum_models import (
    compute_areal_density_cm2,
    compute_dislocation_line_density_m2,
    compute_volumetric_density_m3,
    fit_cluster_tail_exponent,
    fit_power_law,
    fit_schilling_nakagawa,
    load_accum_reference_file,
    resolve_temperature_schedule,
)
from benchmark.accumulation.accum_ovito import (
    locate_ovitos_exe,
    resolve_ovito_frame_indices,
)
from benchmark.accumulation.accum_report_generator import generate_accumulation_outputs
from benchmark.accumulation.accum_runner import load_accum_config, run_accumulation_matrix
from benchmark.bca_runner import DEFAULT_EXE, load_elements_lookup

DEFAULT_PERSISTENT_OVITO_OUT = TESTS_DIR / "ovito_test_outputs" / "fe_accum_ovito"


class TestAccumulationBenchmark(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.exe = DEFAULT_EXE
        cls.elements_db = load_elements_lookup()
        cls.config = load_accum_config()

    def test_models_densities_temps_and_ref_loader(self) -> None:
        # 1. Schilling-Nakagawa recovery + unsaturated linear & annealed guards
        xs = np.linspace(0.002, 0.08, 40)
        ys = 12.5 * (1.0 - np.exp(-150.0 * xs))
        sn = fit_schilling_nakagawa(xs, ys)
        self.assertEqual(sn["regime"], "saturated")
        self.assertAlmostEqual(sn["y_sat"], 12.5, places=1)
        self.assertAlmostEqual(sn["k_rate"], 150.0, delta=3.0)
        self.assertGreater(sn["r2"], 0.999)

        sn_lin = fit_schilling_nakagawa(xs, 280.0 * xs)
        self.assertEqual(sn_lin["regime"], "linear_unsat")
        self.assertEqual(sn_lin["y_sat"], 0.0)
        self.assertGreater(sn_lin["slope_per_dpa"], 250.0)

        ys_ann = np.where(xs < 0.02, 0.4, 0.0)
        sn_ann = fit_schilling_nakagawa(xs, ys_ann)
        self.assertEqual(sn_ann["regime"], "annealed")
        self.assertEqual(sn_ann["y_sat"], 0.0)

        # Noisy steady-state / burst fluctuations must be rejected by R^2 >= 0.60 gate
        rng = np.random.default_rng(7)
        ys_noise_low = 0.03 + 0.015 * rng.normal(size=xs.size)
        sn_low = fit_schilling_nakagawa(xs, np.clip(ys_noise_low, 0.0, None))
        self.assertEqual(sn_low["regime"], "annealed")
        self.assertEqual(sn_low["k_rate"], 0.0)

        ys_burst = 2.5 + 1.1 * np.sin(180.0 * xs)
        sn_bad = fit_schilling_nakagawa(xs, ys_burst)
        self.assertEqual(sn_bad["regime"], "non_sn")
        self.assertEqual(sn_bad["y_sat"], 0.0)
        self.assertEqual(sn_bad["k_rate"], 0.0)

        # 2. Power-law recovery
        xp = np.geomspace(0.01, 1.0, 20)
        yp = 2.5 * (xp ** 0.65)
        pl = fit_power_law(xp, yp)
        self.assertAlmostEqual(pl["prefactor"], 2.5, places=2)
        self.assertAlmostEqual(pl["exponent"], 0.65, places=3)
        self.assertGreater(pl["r2"], 0.999)

        # 3. Density unit conversions (200x200 A^2 = 4e-12 cm^2, slab_len = 50 A -> V = 2e6 A^3 = 2e-24 m^3)
        self.assertAlmostEqual(compute_volumetric_density_m3(20.0, 40000.0, 50.0), 1.0e25, delta=1e21)
        self.assertAlmostEqual(compute_areal_density_cm2(40.0, 40000.0), 1.0e13, delta=1e9)
        rho_d = compute_dislocation_line_density_m2([10.0], 40000.0, 50.0)
        self.assertAlmostEqual(rho_d, (2.0 * np.pi * 10.0e-10) / 2.0e-24, delta=1e11)

        # 4. Tail exponent sanity
        self.assertGreater(fit_cluster_tail_exponent([2] * 30 + [3] * 12 + [5] * 6 + [10] * 3 + [25]), 1.2)

        # 5. Multi-temperature schedule (300 K Mode 1 & 0.50/0.55/0.60/0.70 Tm Mode 2)
        expected_fracs = (0.50, 0.55, 0.60, 0.70)
        for sym in ("FE", "W", "CU", "NI", "TI"):
            el = self.elements_db[sym]
            sched = resolve_temperature_schedule(el, self.config["temperature_regimes"])
            self.assertEqual(len(sched), 5)
            self.assertEqual(sched[0]["temp_K"], 300.0)
            self.assertEqual(sched[0]["evol_mode"], 1)
            for idx_f, frac in enumerate(expected_fracs, start=1):
                self.assertEqual(sched[idx_f]["temp_K"], float(round(float(el["Tm"]) * frac)))
                self.assertEqual(sched[idx_f]["evol_mode"], 2)

        # 6. External reference CSV parser
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "ref.csv"
            p.write_text(
                "element,temp_K,microstructure,dpa,fluence_ions_cm2,delta_rho_uohm_cm,loop_density_m3,loop_diam_nm,line_density_m2,source\n"
                "Fe,300,single,0.1,1e14,1.25,2.5e22,3.4,1.8e14,TestTEM\n",
                encoding="utf-8",
            )
            refs = load_accum_reference_file(p)
            self.assertEqual(len(refs), 1)
            self.assertEqual(refs[0]["element"], "FE")
            self.assertAlmostEqual(refs[0]["delta_rho_uohm_cm"], 1.25)
            self.assertAlmostEqual(refs[0]["loop_density_m3"], 2.5e22)

        # 7. OVITO milestone frame selector
        self.assertEqual(resolve_ovito_frame_indices(20, None), [4, 10, 15, 20])
        self.assertEqual(resolve_ovito_frame_indices(20, "key"), [4, 10, 15, 20])
        self.assertEqual(resolve_ovito_frame_indices(20, "end"), [20])
        self.assertEqual(resolve_ovito_frame_indices(20, "all"), list(range(1, 21)))
        self.assertEqual(resolve_ovito_frame_indices(20, "4,10,15,20"), [4, 10, 15, 20])

    def test_end_to_end_single_and_poly_20frames_and_ovito_pipeline(self) -> None:
        if not self.exe.is_file():
            self.skipTest(f"Missing executable: {self.exe}")

        out_override = os.environ.get("BCA_TEST_OVITO_OUT", "").strip()
        out1 = Path(out_override).resolve() if out_override else DEFAULT_PERSISTENT_OVITO_OUT
        if out1.exists():
            shutil.rmtree(out1, ignore_errors=True)
        out1.mkdir(parents=True, exist_ok=True)

        # Fast 50 keV Fe single + poly (40 ions on 200x200 A^2 -> 20 exact frames via --evo-interval 2)
        # Export & render GUI OVITO pipeline on key milestone frames [4, 10, 15, 20] persistently.
        cfg_fast = json.loads(json.dumps(self.config))
        cfg_fast["polycrystal"]["tile_x_by_element"]["Fe"] = 3
        cfg_fast["temperature_regimes"] = [
            cfg_fast["temperature_regimes"][0],
            cfg_fast["temperature_regimes"][-1],
        ]
        milestone_frames = [4, 10, 15, 20]

        payload = run_accumulation_matrix(
            elements=["Fe"],
            poly_elements=["Fe"],
            modes=["default_inter_intra"],
            elements_db=self.elements_db,
            config=cfg_fast,
            exe_path=self.exe,
            work_dir=out1,
            energy_keV=50.0,
            flux_ions_cm2_s=1.0e13,
            max_fluence_ions_cm2=1.0e13,
            control_box_A=[200.0, 200.0],
            evo_frames=20,
            workers=4,
            keep_raw=False,
            export_ovito_vtk=True,
            render_ovito_preview=True,
            ovito_frames=milestone_frames,
        )

        self.assertEqual(len(payload["summary"]), 4)
        self.assertEqual(len(payload["frames"]), 4 * 20)
        self.assertEqual(len(payload["end_slabs"]), 4 * 20)

        for r in payload["summary"]:
            self.assertEqual(r["element"], "Fe")
            self.assertEqual(r["evo_frames"], 20)
            self.assertTrue(r["audit_all_pass"], msg=f"Audit failed on {r}")
            self.assertAlmostEqual(r["slab_len_A"], round(r["d_max_A"] / 20.0, 2), places=1)
            self.assertGreater(r["edam_nrt_dpa_avg_end"], 0.0)
            if r["temp_tag"] == "300K":
                self.assertGreater(r["vac_vol_density_avg_m3"], 0.0)
                self.assertGreater(r["vac_areal_density_cm2"], 0.0)
            else:
                # At 2/3 Tm (Stage V + thermal-equilibrium self-diffusion climb), complete
                # thermal recovery to zero surviving bulk vacancies is physically valid.
                self.assertGreaterEqual(r["vac_vol_density_avg_m3"], 0.0)
                self.assertGreaterEqual(r["vac_areal_density_cm2"], 0.0)
            if r["microstructure"] == "poly":
                self.assertGreater(r["active_grains_end"], 0)
                self.assertGreaterEqual(r["gb_i_abs_end"], 0)

        # Verify GUI-ported OVITO visualization pipeline artifacts (4 cells x 4 milestone frames = 16 scenes)
        ovito_info = payload.get("ovito", {})
        self.assertTrue(ovito_info.get("enabled"), msg="OVITO pipeline was not enabled in payload")
        self.assertEqual(ovito_info.get("total_staged"), 4 * len(milestone_frames))
        self.assertEqual(ovito_info.get("exported_count"), 4 * len(milestone_frames))
        self.assertTrue(ovito_info.get("all_exported"), msg=f"OVITO VTK export incomplete: {ovito_info}")

        idx_path = Path(ovito_info["index_json"])
        self.assertTrue(idx_path.is_file())
        idx_data = json.loads(idx_path.read_text(encoding="utf-8"))
        self.assertEqual(len(idx_data["records"]), 16)

        ovitos_found = bool(locate_ovitos_exe())
        if ovitos_found:
            self.assertTrue(
                ovito_info.get("all_rendered"),
                msg=f"ovitos.exe was found ({ovito_info.get('ovitos_exe')}) but rendering failed: {ovito_info.get('render_note')}",
            )
            self.assertEqual(ovito_info.get("rendered_count"), 16)

        frames_by_cell = {}
        for rec in ovito_info["records"]:
            frames_by_cell.setdefault(rec["cell_tag"], []).append(int(rec["frame_idx"]))
            slice_dir = Path(rec["slice_dir"])
            data_dir = Path(rec["data_dir"])
            ov_dir = Path(rec["ovito_dir"])

            # Staged raw inputs & GUI-compatible metadata.json
            self.assertTrue((slice_dir / "metadata.json").is_file())
            self.assertTrue((data_dir / "cumulative_ovito_defects.txt").is_file())
            self.assertTrue((data_dir / "cumulative_dose_evolution.txt").is_file())

            # Stage 1 OVITO VTK / LAMMPS bond / Burgers vector exports
            self.assertTrue((ov_dir / "ovito_scene_manifest.json").is_file())
            self.assertTrue((ov_dir / "ovito_defects_and_loops.data").is_file())
            self.assertTrue((ov_dir / "ovito_loop_burgers.dump").is_file())
            self.assertTrue((ov_dir / "ovito_loop_centers.json").is_file())
            self.assertGreater((ov_dir / "ovito_defects_and_loops.data").stat().st_size, 100)

            if rec["microstructure"] == "poly":
                self.assertTrue(rec["has_poly"])
                self.assertTrue((ov_dir / "ovito_gb_patches.dump").is_file())
                self.assertTrue((ov_dir / "evolved_grains.vtk").is_file())
                self.assertTrue((ov_dir / "ovito_gb_surface.vtk").is_file())
                self.assertGreater(len(list(ov_dir.glob("ovito_gb_bin_*.vtk"))), 0)
            else:
                self.assertFalse(rec["has_poly"])
                self.assertTrue((ov_dir / "ovito_control_box.vtk").is_file())
                self.assertTrue((ov_dir / "ovito_defects_and_loops.vtk").is_file())

            # Stage 2 OVITO session & 1280x960 preview PNG
            if ovitos_found:
                scene_p = ov_dir / "visualization.ovito"
                prev_p = ov_dir / "ovito_preview.png"
                self.assertTrue(scene_p.is_file(), msg=f"Missing {scene_p}")
                self.assertGreater(scene_p.stat().st_size, 1000)
                self.assertTrue(prev_p.is_file(), msg=f"Missing {prev_p}")
                self.assertGreater(prev_p.stat().st_size, 10000)
                self.assertEqual(prev_p.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

        self.assertEqual(len(frames_by_cell), 4)
        for ctag, f_list in frames_by_cell.items():
            self.assertEqual(sorted(f_list), milestone_frames, msg=f"Unexpected milestone frames for {ctag}")

        res = generate_accumulation_outputs(out1, payload, make_plots=True)
        self.assertTrue(res["scorecard"]["all_audits_pass"])
        self.assertEqual(res["scorecard"]["ovito_exported_frames"], 16)
        if ovitos_found:
            self.assertEqual(res["scorecard"]["ovito_rendered_frames"], 16)

        for key in ("summary_csv", "frames_csv", "continuous_csv", "slabs_csv", "data_json", "report_md"):
            self.assertTrue(Path(res[key]).is_file())

        with open(res["summary_csv"], "r", encoding="utf-8") as f:
            self.assertEqual(len(list(csv.DictReader(f))), 4)

        rep_txt = Path(res["report_md"]).read_text(encoding="utf-8")
        self.assertIn("Automated Damage Accumulation BCA Benchmark Report", rep_txt)
        self.assertIn("Polycrystal Grain Boundary vs. Single-Crystal Comparison", rep_txt)
        self.assertIn("D_{\\max}/20", rep_txt)
        self.assertIn("OVITO 3D Microstructure & Dislocation Loop Visualizations", rep_txt)
        self.assertIn("ovito/ovito_index.json", rep_txt)
        if ovitos_found:
            self.assertIn("ovito_preview.png", rep_txt)
            self.assertIn("visualization.ovito", rep_txt)

        fig_names = {Path(p).name for p in res["figures"]}
        for req in (
            "figA1_defect_kinetics_fe.png",
            "figA2_cluster_evolution_fe.png",
            "figA3_loop_kinetics_fe.png",
            "figA4_endstate_20slabs_fe.png",
            "figA5_cross_metal_accumulation.png",
            "figA6_poly_vs_single_fe_w.png",
        ):
            self.assertIn(req, fig_names)
            fp = out1 / "figures" / req
            self.assertTrue(fp.is_file())
            self.assertGreater(fp.stat().st_size, 10000)

        # Verify --reanalyze-from round-trip in a clean temporary directory (keeps persistent out1 intact)
        with tempfile.TemporaryDirectory() as td:
            out2 = Path(td) / "reanalyze_fe"
            cli_script = BCA_ROOT / "benchmark" / "run_accumulation_benchmark.py"
            proc = subprocess.run(
                [sys.executable, "-B", str(cli_script), "--reanalyze-from", str(out1), "--work-dir", str(out2)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + "\n" + proc.stdout)
            self.assertTrue((out2 / "Accumulation_Benchmark_Report.md").is_file())
            self.assertTrue((out2 / "figures" / "figA6_poly_vs_single_fe_w.png").is_file())
            rep2 = (out2 / "Accumulation_Benchmark_Report.md").read_text(encoding="utf-8")
            self.assertIn("OVITO 3D Microstructure & Dislocation Loop Visualizations", rep2)


if __name__ == "__main__":
    unittest.main()
