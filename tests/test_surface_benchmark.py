"""
Unit and fast end-to-end integration tests for benchmark.surface.
"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bca_analysis import load_dose_evolution
from benchmark.bca_runner import DEFAULT_EXE, load_elements_lookup
from benchmark.surface.surface_models import (
    compute_surface_volume_balance,
    fit_roughening_exponent,
    parse_surface_heightfield_txt,
    resolve_element_energy_keV,
    resolve_element_temp_schedule,
)
from benchmark.surface.surface_report_generator import generate_surface_benchmark_outputs
from benchmark.surface.surface_runner import (
    build_surface_bca_command,
    build_surface_task_specs,
    compute_surface_ion_plan,
    load_surface_config,
    run_surface_benchmark_matrix,
)


def build_cryo_multiflux_surface_config(evo_frames: int = 15) -> dict:
    """Build config for the 84-cell 150*Ed cryo-to-high-T multi-flux 300x300 surface matrix."""
    cfg = load_surface_config()
    temp_sched = [
        {"tag": "10K", "label": "10 K", "mode": "fixed", "value_K": 10.0, "evol_mode": 2},
        {"tag": "80K", "label": "80 K", "mode": "fixed", "value_K": 80.0, "evol_mode": 2},
        {"tag": "150K", "label": "150 K", "mode": "fixed", "value_K": 150.0, "evol_mode": 2},
        {"tag": "300K", "label": "300 K", "mode": "fixed", "value_K": 300.0, "evol_mode": 2},
        {"tag": "450K", "label": "450 K", "mode": "fixed", "value_K": 450.0, "evol_mode": 2},
        {"tag": "0.50Tm", "label": "0.50 Tm", "mode": "fraction_Tm", "fraction": 0.50, "evol_mode": 2},
        {"tag": "0.70Tm", "label": "0.70 Tm", "mode": "fraction_Tm", "fraction": 0.70, "evol_mode": 2},
    ]
    cfg.update({
        "benchmark_name": "Cryo_to_HighT_MultiFlux_150Ed_Surface_Benchmark",
        "elements_core": ["Fe", "W"],
        "poly_elements": ["Fe", "W"],
        "energy_ed_multiplier": 150.0,
        "flux_ions_cm2_s": 1.0e15,
        "flux_schedule_ions_cm2_s": [1.0e13, 1.0e15, 1.0e19],
        "max_fluence_ions_cm2": 2.5e13,
        "control_box_A": [300.0, 300.0],
        "evo_frames": int(evo_frames),
        "modes": ["default_inter_intra"],
        "temperature_schedule_by_element": {
            "Fe": list(temp_sched),
            "W": list(temp_sched),
        },
    })
    poly = dict(cfg.get("polycrystal", {}))
    poly["poly_scale_factor"] = -300.0
    poly["tile_x_by_element"] = {"Fe": 1, "W": 1, "default": 1}
    cfg["polycrystal"] = poly
    return cfg


class TestSurfaceBenchmark(unittest.TestCase):
    def test_config_and_energy_temperature_schedules(self) -> None:
        cfg = load_surface_config()
        els = load_elements_lookup()
        fe = els["FE"]
        w = els["W"]

        # 150 * Ed_avg: Fe = 6.0 keV (150 * 40 eV), W = 13.5 keV (150 * 90 eV)
        self.assertAlmostEqual(resolve_element_energy_keV(fe, cfg), 6.0, places=5)
        self.assertAlmostEqual(resolve_element_energy_keV(w, cfg), 13.5, places=5)

        fe_temps = resolve_element_temp_schedule(fe, cfg)
        w_temps = resolve_element_temp_schedule(w, cfg)
        self.assertEqual([t["tag"] for t in fe_temps], ["300K", "0.55Tm", "0.70Tm"])
        self.assertEqual([t["tag"] for t in w_temps], ["300K", "0.50Tm", "0.70Tm"])
        self.assertEqual(round(fe_temps[1]["temp_K"]), 996)
        self.assertEqual(round(w_temps[1]["temp_K"]), 1848)

    def test_command_builder_and_volume_balance(self) -> None:
        cfg = load_surface_config()
        els = load_elements_lookup()
        cmd = build_surface_bca_command(
            exe_path=str(DEFAULT_EXE),
            el=els["FE"],
            energy_keV=6.0,
            temp_K=996.0,
            evol_mode=2,
            num_ions=1000,
            flux_ions_cm2_s=1.0e13,
            control_box_A=[100.0, 100.0],
            evo_interval=50,
            angle_deg=7.0,
            azimuth_deg=22.5,
            hkl="1,0,0",
            inter_overlap=1,
            intra_overlap=1,
            poly_cfg={
                "seed_file_abs": str(ROOT / "Testing/CumulativeBenchmark/Poly.seed"),
                "euler_file_abs": str(ROOT / "Testing/CumulativeBenchmark/Poly.euler"),
                "poly_scale_factor": -100.0,
                "tile_x": 2,
                "poly_tile_shuffle": True,
            },
            surf_cfg=cfg["dynamic_surface"],
        )
        self.assertIn("--dynamic-surface", cmd)
        self.assertIn("--poly-scale", cmd)
        self.assertIn("-100", cmd)

        # Exact volume audit: 247 surface V - 346 surface I = -99 atoms
        rho_fe = 0.08491
        net_vol = -99.0 / rho_fe
        bal = compute_surface_volume_balance(
            net_vol_A3=net_vol,
            atomic_density_A3=rho_fe,
            n_sputtered=113,
            n_i_surf=346,
            n_v_surf=247,
        )
        self.assertTrue(bal["surface_vol_pass"])
        self.assertAlmostEqual(bal["atom_residual"], 0.0, places=2)

    def test_roughening_exponent_and_heightfield_parser(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="test_hf_parse_"))
        try:
            hf_path = tmp / "cumulative_surface_heightfield.txt"
            lines = [
                "# META Nv=4 Nw=4 Lv_A=40.0 Lw_A=40.0 dv_A=10.0 dw_A=10.0 mean_h_A=0.250000 rms_Rq_A=0.250000 peak_valley_Rz_A=0.500000 max_slope=0.050000 net_vol_A3=400.000000",
                "iv iw v_A w_A h_A x_A y_A z_A nx ny nz",
            ]
            for iv in range(4):
                vc = -15.0 + iv * 10.0
                for iw in range(4):
                    wc = -15.0 + iw * 10.0
                    h = 0.5 if iv < 2 else 0.0
                    lines.append(f"{iv} {iw} {vc} {wc} {h} {h} {vc} {wc} 1 0 0")
            hf_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

            parsed = parse_surface_heightfield_txt(hf_path)
            self.assertEqual(parsed["Nv"], 4)
            self.assertEqual(parsed["Nw"], 4)
            self.assertAlmostEqual(parsed["mean_h_A"], 0.25, places=5)
            self.assertEqual(parsed["h_grid"].shape, (4, 4))

            fit = fit_roughening_exponent([1e13, 2e13, 4e13, 8e13], [0.1, 0.1414, 0.2, 0.2828])
            self.assertAlmostEqual(fit["beta_R"], 0.5, places=2)
            self.assertGreater(fit["r2"], 0.99)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_cryo_multiflux_84cell_matrix_plan(self) -> None:
        cfg = build_cryo_multiflux_surface_config(evo_frames=15)
        els = load_elements_lookup()
        specs, tasks, flux_sched = build_surface_task_specs(
            elements=cfg["elements_core"],
            poly_elements=cfg["poly_elements"],
            modes=cfg["modes"],
            elements_db=els,
            config=cfg,
            exe_path=DEFAULT_EXE,
            work_dir=Path("."),
        )
        # 2 elements (Fe/W) x 2 microstructures (single/poly) x 1 mode x 7 temps x 3 fluxes = 84 cells
        self.assertEqual(len(specs), 84)
        self.assertEqual(len(tasks), 84)
        self.assertEqual(flux_sched, [1.0e13, 1.0e15, 1.0e19])
        self.assertEqual(len({s["cell_tag"] for s in specs}), 84)

        fe_specs = [s for s in specs if s["element"] == "Fe"]
        w_specs = [s for s in specs if s["element"] == "W"]
        self.assertEqual(len(fe_specs), 42)
        self.assertEqual(len(w_specs), 42)
        self.assertAlmostEqual(fe_specs[0]["energy_keV"], 6.0, places=5)
        self.assertAlmostEqual(w_specs[0]["energy_keV"], 13.5, places=5)

        # 2.5e13 cm^-2 on 300x300 A^2 (= 9e-12 cm^2) = exact 225 ions (15 frames x 15 interval)
        area_A2, raw_ions, evo_int, num_ions, achieved_flu = compute_surface_ion_plan([300.0, 300.0], 2.5e13, 15)
        self.assertAlmostEqual(area_A2, 90000.0, places=3)
        self.assertEqual(raw_ions, 225)
        self.assertEqual(evo_int, 15)
        self.assertEqual(num_ions, 225)
        self.assertAlmostEqual(achieved_flu / 2.5e13, 1.0, places=6)

        self.assertEqual(
            sorted({s["temp_K"] for s in fe_specs}),
            [10.0, 80.0, 150.0, 300.0, 450.0, 906.0, 1268.0],
        )
        self.assertEqual(
            sorted({s["temp_K"] for s in w_specs}),
            [10.0, 80.0, 150.0, 300.0, 450.0, 1848.0, 2586.0],
        )
        self.assertTrue(all(s["evol_mode"] == 2 for s in specs))
        self.assertTrue(all(s["num_ions"] == 225 for s in specs))
        self.assertEqual(sorted({s["flux_tag"] for s in specs}), ["1e13", "1e15", "1e19"])

        for s in specs:
            cmd = s["cmd"]
            self.assertIn("--control-box", cmd)
            self.assertEqual(cmd[cmd.index("--control-box") + 1], "300,300")
            self.assertEqual(cmd[cmd.index("--ions") + 1], "225")
            self.assertEqual(cmd[cmd.index("--evo-interval") + 1], "15")
            self.assertEqual(cmd[cmd.index("--evol-mode") + 1], "2")
            self.assertEqual(cmd[cmd.index("--surface-funnel-radius") + 1], "1.5")
            self.assertEqual(cmd[cmd.index("--surface-ballistic-smooth") + 1], "0.5")
            self.assertEqual(cmd[cmd.index("--surface-es-strength") + 1], "0.06")
            if s["microstructure"] == "poly":
                self.assertEqual(cmd[cmd.index("--poly-scale") + 1], "-300")
                self.assertEqual(cmd[cmd.index("--poly-tile-x") + 1], "1")
            else:
                self.assertNotIn("--poly-scale", cmd)

    @unittest.skipUnless(DEFAULT_EXE.is_file(), "Compiled bca_simulator.exe required")
    def test_mini_end_to_end_smoke(self) -> None:
        # Fast cryo + high-T smoke on the 300x300 box: Fe single/poly, 10 K & 0.50 Tm (906 K), 3 frames x 10 ions
        cfg_mini = build_cryo_multiflux_surface_config(evo_frames=3)
        cfg_mini["temperature_schedule_by_element"] = {
            "Fe": [
                {"tag": "10K", "label": "10 K", "mode": "fixed", "value_K": 10.0, "evol_mode": 2},
                {"tag": "0.50Tm", "label": "0.50 Tm", "mode": "fraction_Tm", "fraction": 0.50, "evol_mode": 2},
            ]
        }
        cfg_mini.pop("flux_schedule_ions_cm2_s", None)
        cfg_mini["flux_ions_cm2_s"] = 1.0e15
        els = load_elements_lookup()
        out_dir = Path(tempfile.mkdtemp(prefix="test_surf_e2e_"))
        try:
            payload = run_surface_benchmark_matrix(
                elements=["Fe"],
                poly_elements=["Fe"],
                modes=["default_inter_intra"],
                elements_db=els,
                config=cfg_mini,
                work_dir=out_dir,
                max_fluence_ions_cm2=3.333333e12,  # 30 ions on 300x300 A^2 (3 frames x 10 interval)
                evo_frames=3,
                workers=2,
            )
            res = generate_surface_benchmark_outputs(out_dir=out_dir, payload=payload, make_plots=True)
            self.assertTrue(res["scorecard"]["all_audits_pass"])
            self.assertEqual(res["scorecard"]["total_cells"], 4)
            self.assertEqual(res["scorecard"]["total_frames"], 12)
            self.assertEqual({s["temp_tag"] for s in payload["summary"]}, {"10K", "0.50Tm"})
            self.assertTrue(all(s["num_ions"] == 30 for s in payload["summary"]))
            self.assertTrue(Path(res["surface_report_md"]).is_file())
            self.assertTrue(Path(res["surface_summary_csv"]).is_file())
            pngs = list((out_dir / "surface_frames").rglob("surf_F*.png"))
            self.assertEqual(len(pngs), 12)
            self.assertTrue((out_dir / "figures" / "figS1_surface_morphology_evolution.png").is_file())
            self.assertEqual(len(list((out_dir / "figures").glob("figS2_*.png"))), 4)
        finally:
            shutil.rmtree(out_dir, ignore_errors=True)

    @unittest.skipUnless(DEFAULT_EXE.is_file(), "Compiled bca_simulator.exe required")
    def test_multiflux_cryo_execution_smoke(self) -> None:
        # Verify multi-flux execution keeps unique cell tags, PNG dirs, and volume balance (80 K, 1e13 vs 1e19)
        cfg_flux = build_cryo_multiflux_surface_config(evo_frames=2)
        cfg_flux["temperature_schedule_by_element"] = {
            "Fe": [{"tag": "80K", "label": "80 K", "mode": "fixed", "value_K": 80.0, "evol_mode": 2}]
        }
        els = load_elements_lookup()
        out_dir = Path(tempfile.mkdtemp(prefix="test_surf_flux_"))
        try:
            payload = run_surface_benchmark_matrix(
                elements=["Fe"],
                poly_elements=[],
                modes=["default_inter_intra"],
                elements_db=els,
                config=cfg_flux,
                work_dir=out_dir,
                flux_schedule=[1.0e13, 1.0e19],
                max_fluence_ions_cm2=2.222222e12,  # 20 ions on 300x300 A^2 (2 frames x 10 interval)
                evo_frames=2,
                workers=2,
            )
            self.assertEqual(len(payload["summary"]), 2)
            self.assertEqual(
                [s["cell_tag"] for s in payload["summary"]],
                ["Fe_single_default_inter_intra_80K_F1e13", "Fe_single_default_inter_intra_80K_F1e19"],
            )
            self.assertTrue(all(s["audit_all_pass"] and s["surf_vol_all_pass"] for s in payload["summary"]))
            for s in payload["summary"]:
                pngs = list((out_dir / s["surf_frames_dir"]).glob("surf_F*.png"))
                self.assertEqual(len(pngs), 2)
        finally:
            shutil.rmtree(out_dir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
