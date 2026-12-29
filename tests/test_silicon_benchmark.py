"""
Unit and fast end-to-end integration tests for benchmark.silicon (Phase 4).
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

from benchmark.bca_runner import DEFAULT_EXE
from benchmark.silicon.silicon_models import (
    SI_OMEGA_A3,
    compute_silicon_surface_volume_balance,
    extract_tc_by_flux,
    parse_amorphous_depth_txt,
    parse_depths_txt,
    parse_he_bubbles_txt,
    parse_he_depth_txt,
    parse_he_tds_txt,
    parse_stdout_silicon_summary,
)
from benchmark.silicon.silicon_report_generator import generate_silicon_benchmark_outputs
from benchmark.silicon.silicon_runner import (
    build_channeling_command,
    build_he_bubble_command,
    build_si_surface_command,
    build_tc_command,
    load_silicon_config,
    run_silicon_benchmark,
)


class TestSiliconBenchmark(unittest.TestCase):
    def test_parsers_and_extended_volume_balance(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="test_si_parse_"))
        try:
            d_path = tmp / "depths.txt"
            d_path.write_text("350.0\n380.0\n410.0\n", encoding="utf-8")
            dp = parse_depths_txt(d_path)
            self.assertEqual(dp["count"], 3)
            self.assertAlmostEqual(dp["Rp_A"], 380.0, places=6)

            am_path = tmp / "cumulative_amorphous_depth.txt"
            am_path.write_text(
                "# META du_A=5.4310 mean_aSi_thickness_A=12.5000 swelling_vol_A3=2500.0 am_abs_V=20 am_abs_I=28 net_excess_I=8\n"
                "# depth_A mean_fa am_area_frac abs_V abs_I net_I\n"
                "2.716 0.950000 1.000000 10 14 4\n"
                "8.146 0.450000 0.250000 10 14 4\n",
                encoding="utf-8",
            )
            am = parse_amorphous_depth_txt(am_path)
            self.assertAlmostEqual(am["mean_aSi_thickness_A"], 12.5, places=4)
            self.assertAlmostEqual(am["swelling_vol_A3"], 2500.0, places=4)
            self.assertEqual(am["am_abs_V"], 20)
            self.assertEqual(am["am_abs_I"], 28)
            self.assertEqual(am["net_excess_I"], 8)
            self.assertAlmostEqual(am["peak_mean_fa"], 0.95, places=6)

            # Extended volume balance: Int(h dA) == (surf_V - surf_I)*Omega_Si - V_am_swell
            area = 1000.0
            v_expected = (10 - 3) * SI_OMEGA_A3 - 2500.0
            mean_h = v_expected / area
            bal = compute_silicon_surface_volume_balance(mean_h, area, 10, 3, 2500.0)
            self.assertLess(bal["abs_err_A3"], 1e-10)

            sample_stdout = (
                "Surviving Vacancies: 4\n"
                "Surviving Interstitials: 32\n"
                "Interstitial Clusters (3D / {311} Rods / 1/3<111> Frank / 1/2<110> Perfect): 2 / 3 / 1 / 0\n"
                "GB Absorbed (V / I): 12 / 15\n"
                "Open-Surface Ledger: Sputtered=18 | SurfSink(I=5, V=22) | Implanted=40 | Backscattered=0\n"
                "Host Conservation (V_tot - I_tot = 1 vs RHS = 1): PASS\n"
                "Dynamic Surface Morphology: <h>=-0.50 A | Rq=0.25 A | Rz=1.10 A | MaxSlope=0.12\n"
                "Surface Volume Balance: Int(h dA)=-500.0 A^3 vs (N_V_surf - N_I_surf)*Omega - V_am_swell=-500.0 A^3 (|err|=1.14e-13 A^3)\n"
            )
            st = parse_stdout_silicon_summary(sample_stdout)
            self.assertTrue(st["host_conservation_pass"])
            self.assertEqual(st["rods_311"], 3)
            self.assertEqual(st["frank_i"], 1)
            self.assertEqual(st["sputtered"], 18)
            self.assertAlmostEqual(st["surface_vol_err_A3"], 1.14e-13, places=18)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_tc_arrhenius_extraction(self) -> None:
        # Synthetic clean flux-shifted Tc(Phi_dot): 1e12 -> 350K, 1e14 -> 415K, 1e16 -> 500K
        rows = [
            {"flux_ions_cm2_s": 1e12, "temp_K": 300.0, "peak_mean_fa": 1.0},
            {"flux_ions_cm2_s": 1e12, "temp_K": 400.0, "peak_mean_fa": 0.0},
            {"flux_ions_cm2_s": 1e14, "temp_K": 380.0, "peak_mean_fa": 0.85},
            {"flux_ions_cm2_s": 1e14, "temp_K": 450.0, "peak_mean_fa": 0.15},
            {"flux_ions_cm2_s": 1e16, "temp_K": 460.0, "peak_mean_fa": 0.90},
            {"flux_ions_cm2_s": 1e16, "temp_K": 540.0, "peak_mean_fa": 0.10},
        ]
        curve, fit = extract_tc_by_flux(rows, threshold_fa=0.50)
        self.assertEqual(len(curve), 3)
        self.assertAlmostEqual(curve[0]["Tc_K"], 350.0, places=3)
        self.assertAlmostEqual(curve[1]["Tc_K"], 415.0, places=3)
        self.assertAlmostEqual(curve[2]["Tc_K"], 500.0, places=3)
        self.assertGreater(fit["E_eff_eV"], 0.70)
        self.assertLess(fit["E_eff_eV"], 1.20)
        self.assertGreater(fit["r2"], 0.99)

    def test_command_builders(self) -> None:
        cfg = load_silicon_config()
        cmd_ch = build_channeling_command(DEFAULT_EXE, cfg["channeling_suite"]["srim_cases"][0], 100, 42)
        self.assertIn("--target-z", cmd_ch)
        self.assertIn("14", cmd_ch)
        self.assertIn("--ion-z", cmd_ch)
        self.assertNotIn("--elec-z1-scale", cmd_ch)  # auto (-1.0) omits override

        cmd_ls = build_channeling_command(DEFAULT_EXE, cfg["channeling_suite"]["srim_cases"][1], 100, 42)
        self.assertIn("--elec-z1-scale", cmd_ls)

        cmd_tc = build_tc_command(DEFAULT_EXE, cfg["tc_phase_suite"], 380.0, 1e14, 99)
        self.assertIn("--enable-amorphization", cmd_tc)
        self.assertIn("--cumulative", cmd_tc)

        cmd_surf = build_si_surface_command(DEFAULT_EXE, cfg["surface_suite"], cfg["surface_suite"]["cases"][0], 77)
        self.assertIn("--dynamic-surface", cmd_surf)
        self.assertIn("--am-rad-visc-eta-flux", cmd_surf)

    def test_mini_end_to_end_smoke(self) -> None:
        if not DEFAULT_EXE.exists():
            self.skipTest(f"Missing binary: {DEFAULT_EXE}")
        cfg = load_silicon_config()
        # Trim to minimal fast smoke cells across all 3 suites
        cfg["channeling_suite"]["num_ions_amorphous"] = 40
        cfg["channeling_suite"]["num_ions_channeling"] = 40
        cfg["channeling_suite"]["srim_cases"] = cfg["channeling_suite"]["srim_cases"][:2]
        cfg["channeling_suite"]["channeling_cases"] = cfg["channeling_suite"]["channeling_cases"][:2]
        cfg["tc_phase_suite"]["num_ions"] = 25
        cfg["tc_phase_suite"]["temperatures_K"] = [300.0, 500.0]
        cfg["tc_phase_suite"]["fluxes_ions_cm2_s"] = [1.0e12, 1.0e15]
        cfg["surface_suite"]["num_ions"] = 20
        cfg["surface_suite"]["control_box_A"] = [54.31, 54.31]
        cfg["surface_suite"]["cases"] = [cfg["surface_suite"]["cases"][0], cfg["surface_suite"]["cases"][6]]

        tmp = Path(tempfile.mkdtemp(prefix="test_si_smoke_"))
        try:
            payload = run_silicon_benchmark(
                config=cfg,
                exe_path=DEFAULT_EXE,
                work_dir=tmp,
                suites=("channeling", "tc_phase", "surface"),
                workers=4,
                keep_raw=False,
            )
            deliv = generate_silicon_benchmark_outputs(tmp, payload, make_plots=True)
            self.assertTrue(deliv["report_md"].exists())
            self.assertTrue(deliv["fig1"].exists())
            self.assertTrue(deliv["fig2"].exists())
            self.assertTrue(deliv["fig3"].exists())
            self.assertTrue(all(r["host_conservation_pass"] for r in payload["tc_results"]))
            self.assertTrue(all(r["host_conservation_pass"] for r in payload["surface_results"]))
            for r in payload["surface_results"]:
                self.assertLess(r["stdout_vol_err_A3"], 1e-6)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_he_bubbles_parsers_and_command_builder(self) -> None:
        cfg = load_silicon_config()
        he_cfg = cfg["he_bubbles_suite"]
        cmd_sh = build_he_bubble_command(DEFAULT_EXE, he_cfg, he_cfg["shallow_blister_cases"][0], 77)
        self.assertIn("--enable-he-bubbles", cmd_sh)
        self.assertIn("--dynamic-surface", cmd_sh)
        self.assertIn("--ion-z", cmd_sh)
        self.assertIn("2", cmd_sh)

        cmd_tds = build_he_bubble_command(DEFAULT_EXE, he_cfg, he_cfg["nanocavity_anneal_cases"][-1], 88)
        self.assertIn("--post-anneal-temp", cmd_tds)
        self.assertIn("--post-anneal-ramp", cmd_tds)
        self.assertIn("--post-anneal-time", cmd_tds)

        tmp = Path(tempfile.mkdtemp(prefix="test_he_parse_"))
        try:
            bub_p = tmp / "cumulative_he_bubbles.txt"
            bub_p.write_text(
                "# META T_K=650.00 total_he_ions=250 he_mobile=0 he_in_bubbles=182 he_outgassed=31 "
                "he_backscattered=22 num_bubbles=2 num_empty_cavities=0 loop_punches=1 punched_sias=81 "
                "burst_bubbles=0 bubble_el_swell_A3=41.4472\n"
                "# id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity\n"
                "0 232.0 27.0 -32.3 232.4 65 55 6.77 0.85 1.03 2.72 0.17 1.63 0\n"
                "3 1129.9 17.9 31.2 1130.2 82 127 7.32 1.55 5.19 7.47 0.55 1.26 0\n",
                encoding="utf-8",
            )
            bp = parse_he_bubbles_txt(bub_p)
            self.assertEqual(bp["num_bubbles"], 2)
            self.assertAlmostEqual(bp["max_pressure_GPa"], 5.19, places=2)
            self.assertAlmostEqual(bp["bubble_el_swell_A3"], 41.4472, places=4)

            tds_p = tmp / "cumulative_he_tds.txt"
            tds_p.write_text(
                "# time_s temp_K he_outgassed_cumul outgas_rate_s he_in_bubbles he_mobile he_in_amorph\n"
                "100.0 500.0 1 0.01 90 0 0\n"
                "300.0 900.0 55 4.50 36 0 0\n"
                "450.0 1200.0 91 0.10 0 0 0\n",
                encoding="utf-8",
            )
            tp = parse_he_tds_txt(tds_p)
            self.assertEqual(len(tp["rows"]), 3)
            self.assertAlmostEqual(tp["peak_temp_K"], 900.0, places=2)
            self.assertAlmostEqual(tp["final_retained_frac"], 0.0, places=6)

            dep_p = tmp / "cumulative_he_depth.txt"
            dep_p.write_text("# depth_A he_bubbles he_mobile he_amorph\n50.0 20 2 5\n", encoding="utf-8")
            dp = parse_he_depth_txt(dep_p)
            self.assertEqual(dp["he_bubbles"], [20])

            he_stdout = (
                "Host Conservation (V_tot - I_tot = -5 vs RHS = -5): PASS\n"
                "Helium Bubble Ledger: Ions=250 | Mobile=0 | InBubbles=182 (N_bub=2, N_empty_cav=0) | "
                "InAmorph=15 | Outgassed=31 | Backscattered=22 | LoopPunches=1 (SIAs=81) | Bursts=0 | He Conservation: PASS\n"
                "Surface Volume Balance: Int(h dA)=-2044.55 A^3 vs (N_V_surf - N_I_surf)*Omega - V_am_swell - V_bub_el=-2044.55 A^3 (|err|=7.23e-09 A^3)\n"
            )
            st = parse_stdout_silicon_summary(he_stdout)
            self.assertTrue(st["host_conservation_pass"])
            self.assertTrue(st["he_conservation_pass"])
            self.assertEqual(st["he_in_bubbles"], 182)
            self.assertEqual(st["he_punched_sias"], 81)
            bal = compute_silicon_surface_volume_balance(-2044.55 / 6400.0, 6400.0, 33, 17, 2323.48, SI_OMEGA_A3, 41.45)
            self.assertLess(bal["abs_err_A3"], 1.0)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
