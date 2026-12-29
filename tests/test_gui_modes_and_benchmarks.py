"""Automated offscreen unit & integration tests for the 3-mode BCA GUI & Benchmark Suite (Phase G5)."""

from __future__ import annotations

import inspect
import os
import re
import shutil
import sys
import tempfile
import threading
import unittest
from pathlib import Path

os.environ["QT_QPA_PLATFORM"] = "offscreen"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
from PyQt6.QtCore import QEventLoop, QTimer
from PyQt6.QtWidgets import QApplication

import bca_analysis
from BCA_GUI import BCAGUI
from benchmark import bca_runner
from benchmark.accumulation import accum_runner
from benchmark.depth import depth_runner
from benchmark.silicon import silicon_runner
from benchmark.surface import surface_runner
from gui import reference_overlays
from gui.common import ModeSwitcherBar
from gui.mode_profiles import (
    MODE_CUMULATIVE_METAL,
    MODE_CUMULATIVE_SEMICONDUCTOR,
    MODE_CUMULATIVE_TDS,
    MODE_PROFILES,
    MODE_SINGLE_ION,
    ModeProfile,
    infer_mode_from_directory,
    register_mode_profile,
)


def _ensure_qapp() -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv[:1])
    return app


class TestGUIModeArchitectureAndBenchmarks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = _ensure_qapp()

    def setUp(self):
        self.win = BCAGUI()

    def tearDown(self):
        self.win.close()
        self.win.deleteLater()
        self.app.processEvents()

    # ------------------------------------------------------------------
    # 1. Engineering Constraints & Extensible Mode Registry
    # ------------------------------------------------------------------
    def test_main_shell_line_limit_and_registry_extensibility(self):
        gui_lines = len((REPO_ROOT / "BCA_GUI.py").read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(gui_lines, 800, f"BCA_GUI.py exceeded 800-line cap: {gui_lines}")

        self.assertIn(MODE_SINGLE_ION, MODE_PROFILES)
        self.assertIn(MODE_CUMULATIVE_METAL, MODE_PROFILES)
        self.assertIn(MODE_CUMULATIVE_SEMICONDUCTOR, MODE_PROFILES)
        self.assertIn(MODE_CUMULATIVE_TDS, MODE_PROFILES)

        pmi_id = "noble_gas_pmi_ext_test"
        register_mode_profile(
            ModeProfile(
                mode_id=pmi_id,
                order=40,
                label="4. Noble Gas (PMI)",
                short_label="PMI",
                icon_text="◎",
                accent_color="#0891b2",
                description="Dynamic 4th mode extensibility check",
                is_cumulative=True,
                visible_cards=frozenset({"card_1a", "card_1b", "card_2a", "card_2d", "card_5a", "card_5c"}),
                emit_flag_groups=frozenset({"beam_target", "cumulative", "dynamic_surface", "output_tally"}),
                preferred_default_material="Tungsten (W)",
                right_tab_ids=("cumul_overview", "cumul_surface"),
            )
        )
        try:
            bar = ModeSwitcherBar()
            self.assertIn(pmi_id, bar._buttons)
            bar.deleteLater()

            win2 = BCAGUI()
            try:
                self.assertIn(pmi_id, win2.mode_switcher._buttons)
                win2.set_active_mode(pmi_id)
                self.assertEqual(win2.active_mode_id, pmi_id)
                self.assertFalse(win2.params.cards["card_2d"].isHidden())
                self.assertTrue(win2.params.cards["card_2e"].isHidden())
            finally:
                win2.close()
                win2.deleteLater()
        finally:
            MODE_PROFILES.pop(pmi_id, None)

    # ------------------------------------------------------------------
    # 2. 129/129 src/main.cpp CLI Coverage & Bidirectional Round-Trip
    # ------------------------------------------------------------------
    def test_all_main_cpp_cli_flags_covered_and_round_trip(self):
        main_s = (REPO_ROOT / "src" / "main.cpp").read_text(encoding="utf-8", errors="replace")
        body = main_s[main_s.find('if (arg == "--cumulative")') : main_s.find("if (has_target_z_kw")]
        cpp_flags = sorted(set(re.findall(r'"(--[a-z0-9-]+)"', body)))
        self.assertEqual(len(cpp_flags), 160, f"Expected 160 flags in main.cpp, got {len(cpp_flags)}")

        gui_files = [REPO_ROOT / "BCA_GUI.py"] + sorted((REPO_ROOT / "gui").glob("*.py"))
        gui_corpus = "\n".join(f.read_text(encoding="utf-8", errors="replace") for f in gui_files)
        gui_flags = set(re.findall(r'"(--[a-z0-9-]+)"', gui_corpus))
        missing = sorted(set(cpp_flags) - gui_flags)
        self.assertEqual(missing, [], f"Missing main.cpp CLI flags in GUI: {missing}")

        exe = str(REPO_ROOT / "build" / "Release" / "bca_simulator.exe")

        # 2a) Semiconductor + Dynamic Surface + Foreign Ion + Precision Stopping + Kinetics overrides
        sample_semi_cmd = [
            exe,
            "--energy-kev", "15",
            "--mode", "1",
            "--angle", "7",
            "--azimuth", "15",
            "--temp", "350",
            "--elec-stop", "1",
            "--ion-z", "33",
            "--ion-m", "74.922",
            "--seed", "12345",
            "--target-z", "14",
            "--target-m", "28.085",
            "--target-rho", "2.329",
            "--target-a0", "5.431",
            "--elec-z1-scale", "1.15",
            "--or-alpha", "0.35",
            "--elec-local-weight", "0.45",
            "--planar-emission",
            "--planar-length", "120",
            "--point-origin", "0,0,0",
            "--hkl", "1,0,0",
            "--no-record-traj",
            "--ions", "5",
            "--cumulative",
            "--flux", "1e13",
            "--control-box", "120,120",
            "--evol-mode", "2",
            "--em-i", "0.95",
            "--em-v", "0.42",
            "--rho-fp", "18.5",
            "--surface-binding-ev", "4.7",
            "--dynamic-surface",
            "--surface-grid", "6",
            "--surface-sigma", "4.5",
            "--surface-ballistic-smooth", "0.6",
            "--surface-funnel-radius", "1.8",
            "--surface-funnel-strength", "1.4",
            "--surface-qs-ratio", "0.4",
            "--surface-qs-ev", "1.85",
            "--surface-bh-amp", "1.2",
            "--surface-es-strength", "0.08",
            "--surface-es-barrier", "0.19",
            "--surface-es-slope-sat", "0.7",
            "--surface-gb-groove", "0.15",
            "--surface-diff-sputter", "0.2",
            "--surface-rheology", "corotational_jeffreys",
            "--visc-lambda1", "1e-11",
            "--visc-beta", "0.15",
            "--visc-de-target", "5.0",
            "--visc-eta0", "1.5",
            "--visc-film-thickness", "32.0",
            "--spike-dth", "0.015",
            "--spike-envelope", "gauss",
            "--spike-substeps", "20",
            "--enable-amorphization",
            "--am-voxel-a0", "1.2",
            "--am-crit-ev-a3", "0.58",
            "--am-het-gain", "1.6",
            "--am-rec-emin", "0.88",
            "--am-rec-epocket", "1.65",
            "--am-swelling-strain", "0.02",
            "--am-rad-visc-eta-flux", "2e23",
            "--thermal-spike-eta-eph", "0.62",
            "--srv-radius", "0.82",
            "--export-subdomains",
            "--export-ovito",
        ]
        self.win.apply_run_config_to_gui({"command": sample_semi_cmd})
        self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_SEMICONDUCTOR)
        rebuilt_semi, errs_rs = self.win.build_cli_command()
        self.assertEqual(errs_rs, [])
        for flag in (
            "--ion-z", "--ion-m", "--seed", "--elec-z1-scale", "--or-alpha", "--elec-local-weight",
            "--em-i", "--em-v", "--rho-fp", "--surface-binding-ev",
            "--dynamic-surface", "--surface-grid", "--surface-sigma", "--surface-ballistic-smooth",
            "--surface-funnel-radius", "--surface-funnel-strength", "--surface-qs-ratio", "--surface-qs-ev",
            "--surface-bh-amp", "--surface-es-strength", "--surface-es-barrier", "--surface-es-slope-sat",
            "--surface-gb-groove", "--surface-diff-sputter",
            "--surface-rheology", "--visc-lambda1", "--visc-beta", "--visc-de-target",
            "--visc-eta0", "--visc-film-thickness", "--spike-dth", "--spike-envelope", "--spike-substeps",
            "--enable-amorphization", "--am-voxel-a0", "--am-crit-ev-a3", "--am-het-gain",
            "--am-rec-emin", "--am-rec-epocket", "--am-swelling-strain", "--am-rad-visc-eta-flux",
            "--thermal-spike-eta-eph", "--srv-radius", "--export-subdomains",
        ):
            self.assertIn(flag, rebuilt_semi, f"Flag {flag} lost in round-trip")

        # 2b) Heavy Metal HCP + --auto-r-glide + --no-dynamic-surface + --no-export-subdomains
        sample_hcp_cmd = [
            exe,
            "--energy-kev", "20",
            "--target-z", "40",
            "--ions", "5",
            "--cumulative",
            "--flux", "1e13",
            "--no-dynamic-surface",
            "--auto-r-glide",
            "--hcp-vloop-beta0", "0.45",
            "--hcp-vloop-min-size", "16",
            "--hcp-vloop-c-ratio", "0.25",
            "--no-export-subdomains",
        ]
        self.win.apply_run_config_to_gui({"command": sample_hcp_cmd})
        self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_METAL)
        rebuilt_hcp, errs_rh = self.win.build_cli_command()
        self.assertEqual(errs_rh, [])
        for flag in (
            "--no-dynamic-surface", "--auto-r-glide", "--hcp-vloop-beta0",
            "--hcp-vloop-min-size", "--hcp-vloop-c-ratio", "--no-export-subdomains",
        ):
            self.assertIn(flag, rebuilt_hcp, f"HCP flag {flag} lost in round-trip")

        # 2c) Cumulative: TDS (He -> Si + Linear-Ramp TDS + all 12 He/post-anneal flags)
        sample_tds_cmd = [
            exe,
            "--energy-kev", "10",
            "--target-z", "14",
            "--ion-z", "2",
            "--ion-m", "4.0026",
            "--mode", "1",
            "--ions", "150",
            "--cumulative",
            "--flux", "1e15",
            "--control-box", "80,80",
            "--evol-mode", "2",
            "--enable-he-bubbles",
            "--he-em-ev", "0.64",
            "--he-esol-ev", "1.22",
            "--he-d0-a2-s", "1.2e13",
            "--he-cap-fracture-gpa", "6.8",
            "--he-elastic-swelling",
            "--post-anneal-temp", "300",
            "--post-anneal-time", "450",
            "--post-anneal-ramp", "2.0",
            "--post-anneal-steps", "45",
        ]
        self.win.apply_run_config_to_gui({"command": sample_tds_cmd})
        self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_TDS)
        rebuilt_tds, errs_tds = self.win.build_cli_command()
        self.assertEqual(errs_tds, [])
        for flag in (
            "--enable-he-bubbles", "--he-em-ev", "--he-esol-ev", "--he-d0-a2-s",
            "--he-cap-fracture-gpa", "--he-elastic-swelling",
            "--post-anneal-temp", "--post-anneal-time", "--post-anneal-ramp", "--post-anneal-steps",
        ):
            self.assertIn(flag, rebuilt_tds, f"TDS flag {flag} lost in round-trip")

        # Also verify --no-he-bubbles, --no-he-elastic-swelling & Isochronal Step Anneal toggles
        self.win.params.he_elastic_swelling_check.setChecked(False)
        rebuilt_no_el, _ = self.win.build_cli_command()
        self.assertIn("--no-he-elastic-swelling", rebuilt_no_el)
        self.win.params.he_self_trapping_check.setChecked(False)
        self.win.params.he_aniso_lp_check.setChecked(False)
        self.win.params.he_tm_bulk_input.setText("6")
        self.win.params.he_gb_seg_ev_input.setText("2.2")
        self.win.params.he_gb_dihedral_ratio_input.setText("-0.15")
        rebuilt_m_flags, errs_m = self.win.build_cli_command()
        self.assertEqual(errs_m, [])
        for fl in ("--no-he-self-trapping", "--no-he-aniso-lp", "--he-tm-bulk", "--he-gb-seg-ev", "--he-gb-dihedral-ratio", "-0.15"):
            self.assertIn(fl, rebuilt_m_flags)
        self.win.apply_run_config_to_gui({"command": rebuilt_m_flags})
        self.assertEqual(self.win.params.he_gb_dihedral_ratio_input.text(), "-0.15")
        self.win.params.enable_he_bubbles_check.setChecked(False)
        rebuilt_no_he, _ = self.win.build_cli_command()
        self.assertIn("--no-he-bubbles", rebuilt_no_he)

        self.win.params.post_anneal_mode_combo.setCurrentIndex(3)
        self.win.params.post_anneal_temp_input.setText("40")
        self.win.params.post_anneal_end_temp_input.setText("900")
        self.win.params.post_anneal_time_input.setText("600")
        self.win.params.post_anneal_steps_input.setText("20")
        rebuilt_iso, errs_iso = self.win.build_cli_command()
        self.assertEqual(errs_iso, [])
        self.assertIn("--post-anneal-isochronal", rebuilt_iso)
        self.assertIn("--post-anneal-end-temp", rebuilt_iso)
        self.assertIn("900", rebuilt_iso)

    # ------------------------------------------------------------------
    # 3. Mode Card Hiding, Si Channeling Filter & Snapshot Isolation
    # ------------------------------------------------------------------
    def test_three_mode_card_hiding_si_filter_and_snapshot_isolation(self):
        p = self.win.params

        # Mode 1: Single Ion
        self.win.set_active_mode(MODE_SINGLE_ION)
        self.assertTrue(p.cards["card_2b"].isHidden())
        self.assertTrue(p.cards["card_2d"].isHidden())
        self.assertTrue(p.cards["card_2e"].isHidden())
        self.assertTrue(p.cards["card_4b"].isHidden())
        self.assertFalse(p.cards["card_3b"].isHidden())
        self.assertFalse(p.cards["card_3d"].isHidden())

        # Decision 2: Si Channeling suite conditional visibility in Single Ion
        p.preset_combo.setCurrentText("Iron (Fe)")
        self.assertTrue(p.card_benchmark_matrix.suite_checks["si_channeling"].isHidden())
        p.preset_combo.setCurrentText("Silicon (Si)")
        self.assertFalse(p.card_benchmark_matrix.suite_checks["si_channeling"].isHidden())
        p.preset_combo.setCurrentText("Iron (Fe)")

        # Edit Mode 1 energy to test snapshot isolation
        p.ion_energy_input.setText("33.5")
        p.seed_enable_check.setChecked(True)
        p.seed_input.setText("777")

        # Mode 2: Cumulative Heavy Metal
        self.win.set_active_mode(MODE_CUMULATIVE_METAL)
        self.assertFalse(p.cards["card_2d"].isHidden())
        self.assertTrue(p.cards["card_2e"].isHidden())
        self.assertTrue(p.cards["card_1c"].isHidden())
        cmd_m, err_m = self.win.build_cli_command()
        self.assertEqual(err_m, [])
        self.assertIn("--cumulative", cmd_m)
        self.assertFalse(any(t.startswith("--am-") or t == "--enable-amorphization" for t in cmd_m))
        p.ion_energy_input.setText("250")

        # Mode 3: Cumulative Semiconductor
        self.win.set_active_mode(MODE_CUMULATIVE_SEMICONDUCTOR)
        self.assertFalse(p.cards["card_2e"].isHidden())
        self.assertFalse(p.cards["card_1c"].isHidden())
        self.assertTrue(p.cards["card_3b"].isHidden())
        self.assertTrue(p.cards["card_3c"].isHidden())
        self.assertTrue(p.cards["card_3d"].isHidden())
        self.assertFalse(p.cards["card_3e"].isHidden())
        self.assertEqual(len(p.card_benchmark_matrix.suite_checks), 3)

        # Return to Mode 1 & Mode 2 -> verify independent snapshots restored
        self.win.set_active_mode(MODE_SINGLE_ION)
        self.assertEqual(p.ion_energy_input.text().strip(), "33.5")
        self.assertTrue(p.seed_enable_check.isChecked())
        self.assertEqual(p.seed_input.text().strip(), "777")
        self.win.set_active_mode(MODE_CUMULATIVE_METAL)
        self.assertEqual(p.ion_energy_input.text().strip(), "250")

    # ------------------------------------------------------------------
    # 4. Working Directory Quick Row Color-Coding
    # ------------------------------------------------------------------
    def test_working_dir_quick_bar_color_states(self):
        tmp = Path(tempfile.mkdtemp(prefix="bca_wdir_test_"))
        try:
            empty_dir = tmp / "empty_sub"
            empty_dir.mkdir()
            non_empty_dir = tmp / "non_empty_sub"
            non_empty_dir.mkdir()
            regular_file = non_empty_dir / "marker.txt"
            regular_file.write_text("hi", encoding="utf-8")

            # Empty -> green (#16a34a)
            self.win.exec_work_dir_input.setText(str(empty_dir))
            self.win._on_exec_work_dir_edited(str(empty_dir))
            self.assertIn("#16a34a", self.win.exec_work_dir_btn.styleSheet())
            self.assertIn("Empty", self.win.exec_work_dir_btn.text())

            # Non-empty -> amber (#d97706)
            self.win.params.work_dir_input.setText(str(non_empty_dir))
            self.win.update_work_dir_status()
            self.assertEqual(self.win.exec_work_dir_input.text(), str(non_empty_dir))
            self.assertIn("#d97706", self.win.exec_work_dir_btn.styleSheet())
            self.assertIn("Non-Empty: 1", self.win.exec_work_dir_btn.text())

            # Regular file -> red (#dc2626)
            self.win.params.work_dir_input.setText(str(regular_file))
            self.win.update_work_dir_status()
            self.assertIn("#dc2626", self.win.exec_work_dir_btn.styleSheet())
            self.assertIn("Invalid", self.win.exec_work_dir_btn.text())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # ------------------------------------------------------------------
    # 5. Surface, Silicon & HCP/DIAMOND Catalog Analysis
    # ------------------------------------------------------------------
    def test_hcp_diamond_catalog_and_silicon_showcase_tabs(self):
        tmp = Path(tempfile.mkdtemp(prefix="bca_cat_test_"))
        try:
            hcp_file = tmp / "hcp_ovito.txt"
            hcp_file.write_text(
                "META lattice_type HCP a0 3.232 c0 5.147 active_V 50 active_I 40\n"
                "DEFECTS 2\n"
                "0 0 10.0 0.0 0.0 -1 -1 0.1\n"
                "1 1 12.0 0.0 0.0 -1 -1 0.1\n"
                "CLUSTERS 4\n"
                "0 0 20 15.0 0.0 0.0 5.0 1 0 3.232 0.0 0.0 0 0 -1\n"
                "1 0 25 25.0 0.0 0.0 6.0 1 0 0.0 0.0 2.573 0 1 -1\n"
                "2 1 18 30.0 0.0 0.0 4.5 1 1 3.232 0.0 0.0 0 0 -1\n"
                "3 1 14 35.0 0.0 0.0 4.0 1 0 0.0 0.0 2.573 0 1 -1\n",
                encoding="utf-8",
            )
            res_hcp = bca_analysis.analyze_defect_catalog(hcp_file)
            self.assertEqual(res_hcp["lattice"], "HCP")
            self.assertEqual(res_hcp["v_loops_a"], 1)
            self.assertEqual(res_hcp["v_loops_c"], 1)
            self.assertEqual(res_hcp["sia_loops_a"], 1)
            self.assertEqual(res_hcp["sia_loops_c"], 1)
            self.assertAlmostEqual(res_hcp["f_c_hcp"], 0.5, places=6)

            dia_file = tmp / "dia_ovito.txt"
            dia_file.write_text(
                "META lattice_type DIAMOND a0 5.431 active_V 30 active_I 80 has_amorph 1\n"
                "DEFECTS 0\n"
                "CLUSTERS 4\n"
                "0 1 24 85.0 1.0 2.0 8.0 0 0 0 0 0 0 0 -1 1 0 1 -1 28.5 0.12\n"
                "1 1 32 92.0 -2.0 3.0 9.5 0 0 0 0 0 0 0 -1 1 0 1 1 41.5 0.08\n"
                "2 1 40 105.0 0.0 0.0 11.0 1 0 1.81 1.81 1.81 0 1 -1 0 0 0 0 0 0.05\n"
                "3 1 36 112.0 0.0 0.0 10.0 1 1 2.715 2.715 0.0 0 0 -1 0 0 0 0 0 0.04\n",
                encoding="utf-8",
            )
            res_dia = bca_analysis.analyze_defect_catalog(dia_file)
            self.assertEqual(res_dia["lattice"], "DIAMOND")
            self.assertEqual(res_dia["rods_311"], 2)
            self.assertAlmostEqual(res_dia["mean_rod_length_A"], 35.0, places=6)
            self.assertEqual(res_dia["eor_frank_loops"], 1)
            self.assertEqual(res_dia["eor_perfect_loops"], 1)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        # Real Silicon showcase verification (if present)
        case_a = REPO_ROOT / "benchmark" / "silicon_runs" / "viz_showcase" / "caseA_Si10keV_300K"
        if case_a.is_dir():
            self.win.load_results_dir(str(case_a))
            self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_SEMICONDUCTOR)
            self.assertIn("PASS", self.win.viz.cumul_cons_badge.text())
            self.assertIn("PASS", self.win.viz.cumul_surf_vol_badge.text())
            self.assertIn("PASS", self.win.viz.silicon_amorph_tab.ext_mass_badge.text())
            self.assertIn("PASS", self.win.viz.surface_tab.surf_vol_badge.text())
            self.assertGreaterEqual(self.win.viz.silicon_amorph_tab.table.rowCount(), 2)

        case_c = REPO_ROOT / "benchmark" / "silicon_runs" / "viz_showcase" / "caseC_Ar2keV_Surf"
        if case_c.is_dir():
            self.win.load_results_dir(str(case_c))
            self.assertIn("PASS", self.win.viz.surface_tab.surf_vol_badge.text())

    # ------------------------------------------------------------------
    # 6. Single-Ion & Cumulative Reference Overlays (Phase G3)
    # ------------------------------------------------------------------
    def test_reference_overlays_models(self):
        # 10 keV Fe -> Fe yield & PRAL reference
        y_ref = reference_overlays.compute_single_ion_yield_reference(26, 55.845, 26, 55.845, 10.0, 300.0)
        self.assertGreater(y_ref["nrt_fp"], y_ref["arcdpa_fp"])
        self.assertGreater(y_ref["arcdpa_fp"], 5.0)

        r_fe = reference_overlays.compute_range_and_srim_reference(26, 55.845, 26, 55.845, 10.0, 0.0849, 0.0)
        self.assertGreater(r_fe["pral_rp_A"], 20.0)
        self.assertIsNone(r_fe["srim_rp_A"])

        # 10 keV As -> Si SRIM-2013 lookup
        r_si = reference_overlays.compute_range_and_srim_reference(33, 74.922, 14, 28.085, 10.0, 0.04995, 0.0)
        self.assertIsNotNone(r_si["srim_rp_A"])
        self.assertAlmostEqual(r_si["srim_rp_A"], 126.0, delta=2.0)

        # Schilling-Nakagawa saturation fit
        dpa = np.linspace(0.01, 0.5, 20)
        drho = 12.0 * (1.0 - np.exp(-8.0 * dpa))
        sn = reference_overlays.compute_sn_saturation_fit({
            "dose_full": {
                "dpa_nom": dpa,
                "delta_rho_uohm_cm": drho,
                "fluence_ions_cm2": dpa * 1e14,
                "ion": np.arange(1, 21),
            }
        })
        self.assertEqual(sn["regime"], "saturated")
        self.assertGreater(sn.get("r2", 0.0), 0.99)

    # ------------------------------------------------------------------
    # 7. Benchmark Runner Hooks, Bundle Detection, Report Tab & Live Run
    # ------------------------------------------------------------------
    def test_benchmark_hooks_bundles_and_live_worker(self):
        for fn in (
            bca_runner.run_fp_matrix,
            depth_runner.run_depth_matrix,
            accum_runner.run_accumulation_matrix,
            surface_runner.run_surface_benchmark_matrix,
            silicon_runner.run_silicon_benchmark,
        ):
            sig = inspect.signature(fn)
            self.assertIn("progress_cb", sig.parameters)
            self.assertIsNone(sig.parameters["progress_cb"].default)
            self.assertIn("cancel_event", sig.parameters)
            self.assertIsNone(sig.parameters["cancel_event"].default)

        tmp = Path(tempfile.mkdtemp(prefix="bca_bench_test_"))
        try:
            fp_dir = tmp / "fp_bundle"
            (fp_dir / "figures").mkdir(parents=True)
            (fp_dir / "FP_Benchmark_Report.md").write_text("# FP Report\nSummary ok.", encoding="utf-8")
            (fp_dir / "fp_benchmark_matrix.csv").write_text("element,energy_keV,fp_mean\nFe,10,25.2\n", encoding="utf-8")
            b_fp = bca_analysis.detect_benchmark_bundle(fp_dir)
            self.assertIsNotNone(b_fp)
            self.assertEqual(b_fp["suite_type"], "fp")

            depth_dir = tmp / "depth_bundle"
            (depth_dir / "figures").mkdir(parents=True)
            (depth_dir / "Depth_Benchmark_Report.md").write_text("# Depth Report\nSummary ok.", encoding="utf-8")
            (depth_dir / "depth_summary_matrix.csv").write_text("element,energy_keV,Rp_A\nFe,10,77.3\n", encoding="utf-8")
            b_dep = bca_analysis.detect_benchmark_bundle(depth_dir)
            self.assertIsNotNone(b_dep)
            self.assertEqual(b_dep["suite_type"], "depth")

            exe_path = REPO_ROOT / "build" / "Release" / "bca_simulator.exe"
            if exe_path.is_file():
                live_dir = tmp / "live_fp"
                self.win.set_active_mode(MODE_SINGLE_ION)
                self.win.set_execution_tier("benchmark_matrix")
                card = self.win.params.card_benchmark_matrix
                for sid, cb in card.suite_checks.items():
                    cb.setChecked(sid == "fp")
                card._json_override = {"modes": ["default_inter_intra"], "fixed_ions": 3, "morph_cascades": 0}
                card.elements_input.setText("Fe")
                card.energies_input.setText("1")
                card.temps_input.setText("300")
                card.workers_input.setText("1")
                card.keep_raw_check.setChecked(False)
                self.win.params.work_dir_input.setText(str(live_dir))

                finished = {}
                prog = []
                loop = QEventLoop()
                self.win.run_benchmark_matrix()
                self.assertIsNotNone(self.win.bench_worker)
                self.win.bench_worker.progress_signal.connect(lambda d, t, m: prog.append((d, t, m)))
                self.win.bench_worker.finished_signal.connect(lambda r: (finished.update(r), loop.quit()))
                timer = QTimer()
                timer.setSingleShot(True)
                timer.timeout.connect(loop.quit)
                timer.start(60_000)
                loop.exec()
                timer.stop()

                self.assertTrue(finished.get("ok"), f"Live FP benchmark failed: {finished}")
                self.assertGreaterEqual(len(prog), 2)
                self.assertTrue((live_dir / "FP_Benchmark_Report.md").is_file())
                self.assertIs(self.win.viz.tabs.currentWidget(), self.win.viz.benchmark_tab)
                self.assertGreaterEqual(self.win.viz.benchmark_tab.csv_table.rowCount(), 1)

                ev = threading.Event()
                ev.set()
                rows = bca_runner.run_fp_matrix(
                    elements=["Fe"],
                    temps_K=[300.0],
                    energies_keV=[1.0, 5.0],
                    modes=["default_inter_intra"],
                    elements_db=bca_runner.load_elements_lookup(),
                    exe_path=exe_path,
                    work_dir=tmp / "cancel_fp",
                    fixed_ions=3,
                    workers=1,
                    keep_raw=False,
                    morph_cascades=0,
                    cancel_event=ev,
                )
                self.assertEqual(len(rows), 0)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        surf_hist = REPO_ROOT / "benchmark" / "surface_runs" / "cryo_multiflux_150Ed_Fe_W_300A"
        if surf_hist.is_dir():
            self.win.load_results_dir(str(surf_hist))
            btab = self.win.viz.benchmark_tab
            self.assertIn("surface", btab.suite_badge.text().lower())
            btab.fig_filter_combo.setCurrentIndex(2)
            self.assertGreaterEqual(btab.fig_list.count(), 1)
            btab.fig_filter_combo.setCurrentIndex(0)

    def test_cumulative_tds_mode_cards_tabs_and_data_loading(self):
        p = self.win.params

        # Card 2F hidden in Modes 1-3, visible in Mode 4 (Cumulative: TDS)
        for m_id in (MODE_SINGLE_ION, MODE_CUMULATIVE_METAL, MODE_CUMULATIVE_SEMICONDUCTOR):
            self.win.set_active_mode(m_id)
            self.assertTrue(p.cards["card_2f"].isHidden(), f"card_2f should be hidden in {m_id}")

        self.win.set_active_mode(MODE_CUMULATIVE_TDS)
        self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_TDS)
        self.assertEqual(MODE_PROFILES[MODE_CUMULATIVE_TDS].label, "4. Cumulative - Anneal (TDS / Resistivity)")
        self.assertFalse(p.cards["card_2f"].isHidden())
        self.assertIs(self.win.viz.tabs.currentWidget(), self.win.viz.tds_tab)
        self.assertIn("silicon_he_bubbles", p.card_benchmark_matrix.suite_checks)
        self.assertEqual(p.projectile_preset_combo.currentText(), "He (Z=2, M=4.0026)")

        # Synthetic He-Si + TDS + Isochronal Resistivity Recovery directory loading & rendering
        tmp = Path(tempfile.mkdtemp(prefix="test_gui_tds_"))
        try:
            (tmp / "cumulative_dose_evolution.txt").write_text(
                "ion dpa_nom vacancies interstitials clusters max_cluster_size delta_rho_uohm_cm "
                "fluence_ions_cm2 gb_absorbed_V gb_absorbed_I n_sputtered n_i_surf n_v_surf "
                "n_implanted n_backscattered active_depth_A surf_mean_u_A surf_Rq_A surf_Rz_A\n"
                "150 0.12 40 50 4 18 0.5 2.3e15 0 0 4 6 10 140 10 1100.0 -0.25 0.12 0.80\n",
                encoding="utf-8",
            )
            (tmp / "cumulative_he_bubbles.txt").write_text(
                "# META T_K=650.00 total_he_ions=150 he_mobile=0 he_in_bubbles=95 he_outgassed=45 "
                "he_backscattered=10 num_bubbles=2 num_empty_cavities=0 loop_punches=4 punched_sias=32 "
                "burst_bubbles=0 bubble_el_swell_A3=28.5\n"
                "# id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity\n"
                "0 980.0 10.0 -5.0 980.2 35 45 5.51 1.29 3.85 5.60 0.42 1.38 0\n"
                "1 1120.0 -8.0 12.0 1120.2 42 50 5.86 1.19 2.90 4.80 0.35 1.45 0\n",
                encoding="utf-8",
            )
            (tmp / "cumulative_he_depth.txt").write_text(
                "# depth_A he_bubbles he_mobile he_amorph\n"
                "980.0 45 0 0\n"
                "1120.0 50 0 0\n",
                encoding="utf-8",
            )
            (tmp / "cumulative_he_tds.txt").write_text(
                "# time_s temp_K he_outgassed_cumul outgas_rate_s he_in_bubbles he_mobile he_in_amorph num_bubbles num_empty_cavities mean_R_A mean_P_GPa\n"
                "0.0 300.0 0 0.0 140 0 0 2 0 5.6 3.5\n"
                "260.0 820.0 45 2.4 95 0 0 2 0 5.7 3.4\n",
                encoding="utf-8",
            )
            (tmp / "cumulative_anneal_recovery.txt").write_text(
                "# META schedule=isochronal target_Z=26 ion_Z=26 T_imp_K=20.00 T_start_K=40.00 T_end_K=900.00 rho_fp_uohm_cm_atpct=29.0000 ref_depth_A=120.00 drho0_uohm_cm=1.000000e+00 V0=100 I0=100 dt_hold_s=3.000000e+01\n"
                "# step time_s dt_step_s temp_K vacancies interstitials clusters max_cluster c_F delta_rho_uohm_cm drho_norm recovery_frac neg_ddrho_dT am_aSi_thickness_A am_abs_V am_abs_I he_in_bubbles he_outgassed\n"
                "0 0.0 0.0 20.00 100 100 4 4 3.4e-4 1.000000 1.000000 0.000000 0.0 0.0 0 0 0 0\n"
                "1 30.0 30.0 120.00 55 55 3 4 1.9e-4 0.550000 0.550000 0.450000 4.5e-3 0.0 0 0 0 0\n"
                "2 60.0 30.0 900.00 10 10 1 6 3.4e-5 0.100000 0.100000 0.900000 5.8e-4 0.0 0 0 0 0\n",
                encoding="utf-8",
            )
            self.assertEqual(infer_mode_from_directory(str(tmp)), MODE_CUMULATIVE_TDS)
            self.win.load_results_dir(str(tmp))
            self.assertEqual(self.win.active_mode_id, MODE_CUMULATIVE_TDS)
            ttab = self.win.viz.tds_tab
            self.assertIn("PASS", ttab.he_cons_badge.text())
            self.assertEqual(ttab.peak_t_box.text(), "820 K")
            self.assertEqual(ttab.rho_rec_box.text(), "90.0%")
            self.assertEqual(ttab.peak_t_rec_box.text(), "120 K")
            self.assertEqual(ttab.table.rowCount(), 3)
            ttab.table_source_combo.setCurrentIndex(1)
            self.assertEqual(ttab.table.rowCount(), 2)
            ttab.view_combo.setCurrentIndex(1)
            ttab.view_combo.setCurrentIndex(2)
            ttab.view_combo.setCurrentIndex(0)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        # Synthetic 22-column He -> Poly Fe (GB lenticular + interstitial clusters + GB He) conservation & GUI render
        tmp_m = Path(tempfile.mkdtemp(prefix="test_gui_he_metals_"))
        try:
            (tmp_m / "cumulative_dose_evolution.txt").write_text(
                "ion dpa_nom vacancies interstitials clusters max_cluster_size delta_rho_uohm_cm "
                "fluence_ions_cm2 gb_absorbed_V gb_absorbed_I n_sputtered n_i_surf n_v_surf "
                "n_implanted n_backscattered active_depth_A surf_mean_u_A surf_Rq_A surf_Rz_A\n"
                "300 0.08 30 30 3 16 0.4 1.0e18 10 10 0 0 0 180 120 45.0 0.0 0.0 0.0\n",
                encoding="utf-8",
            )
            (tmp_m / "cumulative_he_bubbles.txt").write_text(
                "# META T_K=550.00 total_he_ions=300 he_mobile=4 he_int_clusters=11 he_in_gb=15 "
                "he_in_bubbles=90 he_outgassed=60 he_backscattered=120 num_bubbles=2 num_gb_bubbles=1 "
                "num_empty_cavities=0 trap_mutations=6 loop_punches=8 punched_sias=24 "
                "surf_escaped_punched_sias=4 gb_core_punched_sias=6 gb_vac_fed=14 gb_bubble_coverage=0.0125 "
                "burst_bubbles=0 bubble_el_swell_A3=19.2\n"
                "# id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity "
                "is_gb_bubble gb_patch_id lens_a_A lens_c_A dihedral_deg gb_nx gb_ny gb_nz\n"
                "0 25.0 3.0 -2.0 25.0 16 40 4.30 2.50 18.5 8.1 1.15 2.40 0 0 -1 4.30 4.30 90.0 0.0 0.0 0.0\n"
                "1 32.0 -4.0 5.0 32.0 20 50 4.65 2.50 16.2 7.4 1.02 2.55 0 1 7 5.20 4.16 78.5 0.0 1.0 0.0\n",
                encoding="utf-8",
            )
            (tmp_m / "cumulative_anneal_recovery.txt").write_text(
                "# META schedule=linear_ramp target_Z=26 ion_Z=2 T_imp_K=550.00 T_start_K=550.00 T_end_K=1400.00 rho_fp_uohm_cm_atpct=29.0000 ref_depth_A=50.00 drho0_uohm_cm=4.000000e-01 V0=30 I0=30 dt_hold_s=1.000000e+01\n"
                "# step time_s dt_step_s temp_K vacancies interstitials clusters max_cluster c_F delta_rho_uohm_cm drho_norm recovery_frac neg_ddrho_dT am_aSi_thickness_A am_abs_V am_abs_I he_in_bubbles he_outgassed\n"
                "0 0.0 0.0 550.00 30 30 3 16 1.0e-4 0.400000 1.000000 0.000000 0.0 0.0 0 0 90 60\n"
                "1 100.0 100.0 1400.00 10 10 1 20 3.3e-5 0.120000 0.300000 0.700000 8.2e-4 0.0 0 0 20 130\n",
                encoding="utf-8",
            )
            parsed_m = bca_analysis.analyze_he_bubbles_and_tds(tmp_m)
            self.assertTrue(parsed_m["he_conserved"], "22-col He->Metals ledger including int_clusters & gb must conserve")
            self.assertEqual(parsed_m["he_int_clusters"], 11)
            self.assertEqual(parsed_m["he_in_gb"], 15)
            self.assertEqual(parsed_m["num_gb_bubbles"], 1)
            self.assertAlmostEqual(parsed_m["gb_bubble_coverage"], 0.0125, places=6)
            self.assertTrue(parsed_m["bubbles"][1]["is_gb_bubble"])
            self.assertAlmostEqual(parsed_m["bubbles"][1]["aspect_c_over_a"], 4.16 / 5.20, places=4)

            self.win.load_results_dir(str(tmp_m))
            ttab = self.win.viz.tds_tab
            self.assertIn("PASS", ttab.he_cons_badge.text())
            self.assertIn("GB=1", ttab.he_cons_badge.text())
            self.assertIn("GB:1", ttab.nbub_box.text())
            ttab.table_source_combo.setCurrentIndex(1)
            self.assertEqual(ttab.table.rowCount(), 2)
            states = [ttab.table.item(r, 10).text() for r in range(ttab.table.rowCount())]
            self.assertTrue(any("GB Lens" in st for st in states), f"Expected GB Lens state in {states}")

            # Verify Mode 4 quick scenarios include He -> W and He -> Poly Fe
            sc_names = [sc["name"] for sc in MODE_PROFILES[MODE_CUMULATIVE_TDS].quick_scenarios]
            self.assertTrue(any("He -> W" in n for n in sc_names))
            self.assertTrue(any("He -> Poly Fe" in n for n in sc_names))
        finally:
            shutil.rmtree(tmp_m, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
