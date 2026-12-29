#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit & regression test suite for BCA_v0.2/automation/:
  1. Potential style detection + ZBL header hardening rules (0.4~1.0 vs 0.7~1.5)
  2. BCC, FCC, and HCP ({0001}, {10-10}, {10-11}) orthogonal/minimal-tilt geometry,
     exact c/a preservation, Atom ID 1 at origin, and zero close-contact overlap
  3. Regression fit verification against historical KiCalculation/rcs_data outputs
  4. Multi-plane HCP statistical aggregation
  5. Gated 4-file database updater round-trip in isolated temporary workspace
"""

import json
import math
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

BCA_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = BCA_ROOT.parent
if str(BCA_ROOT) not in sys.path:
    sys.path.insert(0, str(BCA_ROOT))

from automation.crystal_geometry import build_plane_geometry, get_planes_for_structure, write_lammps_data_file
from automation.db_updater import apply_database_updates, format_calibration_preview
from automation.lammps_templates import run_lammps_command
from automation.potential_adapter import build_lammps_pair_block, resolve_potential
from automation.ws_extractor import (
    aggregate_hcp_planes,
    calculate_ed_anisotropy,
    fit_ki_and_glide,
    get_element_from_json,
)


class TestRCSAutomation(unittest.TestCase):
    def test_zbl_header_detection_and_styles(self):
        ki_dir = REPO_ROOT / "KiCalculation"
        w_pot = ki_dir / "W_Juslin2010_AT_mod.eam.fs"
        v_pot = ki_dir / "V.eam.fs"
        zhou_pot = ki_dir / "CuAgAuNiPdPtAlPbFeMoTaWMgCoTiZr_Zhou04.eam.alloy"
        fe_pot = ki_dir / "FeCuHe.eam.alloy"

        if w_pot.is_file():
            spec_w = resolve_potential(str(w_pot), "W")
            self.assertEqual(spec_w.pot_style, "eam/fs")
            self.assertTrue(spec_w.zbl_hardened)
            self.assertEqual((spec_w.zbl_inner_A, spec_w.zbl_outer_A), (0.4, 1.0))

        if v_pot.is_file():
            spec_v = resolve_potential(str(v_pot), "V")
            self.assertEqual(spec_v.pot_style, "eam/fs")
            self.assertTrue(spec_v.zbl_hardened)
            self.assertEqual((spec_v.zbl_inner_A, spec_v.zbl_outer_A), (0.4, 1.0))

        if zhou_pot.is_file():
            spec_ti = resolve_potential(str(zhou_pot), "Ti")
            self.assertEqual(spec_ti.pot_style, "eam/alloy")
            self.assertFalse(spec_ti.zbl_hardened)
            self.assertEqual((spec_ti.zbl_inner_A, spec_ti.zbl_outer_A), (0.7, 1.5))
            block = build_lammps_pair_block(spec_ti, "Ti", 22)
            self.assertIn("hybrid/overlay zbl 0.7 1.5 eam/alloy", block)
            self.assertIn("Ti", block)

            with self.assertRaises(ValueError):
                resolve_potential(str(zhou_pot), "Si")

        if fe_pot.is_file():
            spec_fe = resolve_potential(str(fe_pot), "Fe")
            self.assertFalse(spec_fe.zbl_hardened)
            self.assertEqual((spec_fe.zbl_inner_A, spec_fe.zbl_outer_A), (0.7, 1.5))

    def test_synthetic_pace_detection(self):
        with tempfile.TemporaryDirectory() as td:
            yace = Path(td) / "Ti_custom.yace"
            yace.write_text("# Unhardened ML-PACE\nelements: [Ti]\n", encoding="utf-8")
            spec = resolve_potential(str(yace), "Ti")
            self.assertEqual(spec.pot_style, "pace")
            self.assertFalse(spec.zbl_hardened)
            self.assertEqual((spec.zbl_inner_A, spec.zbl_outer_A), (0.7, 1.5))

            yace_h = Path(td) / "Fe_zbl.yace"
            yace_h.write_text("# Fitted with ZBL core repulsion\nelements: [Fe]\n", encoding="utf-8")
            spec_h = resolve_potential(str(yace_h), "Fe")
            self.assertTrue(spec_h.zbl_hardened)
            self.assertEqual((spec_h.zbl_inner_A, spec_h.zbl_outer_A), (0.4, 1.0))

    def test_crystal_geometries_and_hcp_ca_ratio(self):
        # 1. BCC & FCC
        for struct, plane, a0, c0 in [
            ("BCC", "BCC_0-11", 2.866, 0.0),
            ("FCC", "FCC_0-11", 3.615, 0.0),
        ]:
            spec, pts = build_plane_geometry(struct, plane, a0, c0)
            self.assertTrue(np.allclose(pts[0], [0.0, 0.0, 0.0]))
            # Verify no atom overlaps with Atom 0
            dists = np.linalg.norm(pts[1:] - pts[0], axis=1)
            self.assertGreater(float(np.min(dists)), 0.65 * a0)

        # 2. HCP 3-plane geometries across non-ideal c/a ratios (Ti 1.5873, Zn 1.8563)
        for sym in ("Ti", "Zr", "Zn"):
            el = get_element_from_json(sym)
            planes = get_planes_for_structure(el["crystal_structure"])
            self.assertEqual(planes, ["HCP_0001", "HCP_10-10", "HCP_10-11"])

            expected_dnn = min(el["a0"], math.sqrt((el["a0"] ** 2) / 3.0 + (el["c0"] ** 2) / 4.0))
            for pname in planes:
                spec, pts = build_plane_geometry("HCP", pname, el["a0"], el["c0"])
                self.assertTrue(np.allclose(pts[0], [0.0, 0.0, 0.0]))
                # Verify nearest neighbor distance around origin matches true c/a crystal distance!
                dists = np.linalg.norm(pts[1:] - pts[0], axis=1)
                self.assertAlmostEqual(float(np.min(dists)), expected_dnn, places=4)

                # Verify plane basis orthogonality (R^T R = I)
                r = spec.rot_sample_to_crystal
                self.assertTrue(np.allclose(r.T @ r, np.eye(3), atol=1e-10))

                # Verify write_lammps_data_file succeeds
                with tempfile.TemporaryDirectory() as td:
                    dp = Path(td) / "slice.data"
                    write_lammps_data_file(str(dp), pts, spec, el["M"])
                    self.assertTrue(dp.is_file())

    def test_historical_ki_regression(self):
        """Verify fit_ki_and_glide reproduces existing 9-metal calibrated benchmarks from KiCalculation/rcs_data."""
        rcs_dir = REPO_ROOT / "KiCalculation" / "rcs_data"
        if not rcs_dir.is_dir():
            self.skipTest("KiCalculation/rcs_data not present")

        for sym in ("Fe", "W", "Mo", "V", "Ta", "Cu", "Pt", "Ni", "Au"):
            jpath = rcs_dir / sym / f"rcs_ki_summary_{sym.lower()}.json"
            if not jpath.is_file():
                continue
            hist = json.loads(jpath.read_text(encoding="utf-8"))
            el = get_element_from_json(sym)
            fit_compat = fit_ki_and_glide(
                hist["angles"],
                hist["sep_distances_WS"],
                hist["vac_counts"],
                hist["sia_counts"],
                el,
                allow_multi_fp=True,
            )
            self.assertAlmostEqual(fit_compat["ki_fitted_1d"], hist["ki_fitted_1d"], delta=2e-4, msg=sym)
            self.assertAlmostEqual(fit_compat["delta_R_glide_A"], hist["delta_R_glide_A"], delta=0.05, msg=sym)

            fit_strict = fit_ki_and_glide(
                hist["angles"],
                hist["sep_distances_WS"],
                hist["vac_counts"],
                hist["sia_counts"],
                el,
                allow_multi_fp=False,
            )
            if sym in ("V", "Au"):
                self.assertGreater(fit_strict["n_multi_fp"], 0, msg=sym)
            else:
                self.assertEqual(fit_strict["n_multi_fp"], 0, msg=sym)
                self.assertAlmostEqual(fit_strict["delta_R_glide_A"], hist["delta_R_glide_A"], delta=0.05, msg=sym)

    def test_hcp_3plane_aggregation_and_db_updater(self):
        el = get_element_from_json("Ti")
        planes = []
        for pname, peak_dr in [("HCP_0001", 8.0), ("HCP_10-10", 5.0), ("HCP_10-11", 4.0)]:
            spec, _ = build_plane_geometry("HCP", pname, el["a0"], el["c0"])
            ang = spec.default_angles_fast
            sep = [10.0 + (peak_dr if abs(a) < 1e-3 else 1.0) for a in ang]
            vac = [1 for _ in ang]
            sia = [1 for _ in ang]
            fit = fit_ki_and_glide(ang, sep, vac, sia, el, rot_sample_to_crystal=spec.rot_sample_to_crystal)
            planes.append({
                "element": "Ti",
                "structure": "HCP",
                "plane": pname,
                "plane_label": spec.label,
                "a0": el["a0"],
                "c0": el["c0"],
                "Ed_min": el["Ed_min"],
                "Ed_avg": el["Ed_avg"],
                "Em_1D": el["E_m_1D"],
                "Em_3D": el["E_m"],
                "ki_fitted_1d": fit["ki_fitted_1d"],
                "ki_fitted_3d": fit["ki_fitted_3d"],
                "delta_R_glide_A": fit["delta_R_glide_A"],
                "peak_L_sep_A": fit["peak_L_sep_A"],
                "peak_delta_R_A": fit["peak_delta_R_A"],
                "peak_theta_deg": fit["peak_theta_deg"],
                "L_baseline_A": fit["L_baseline_A"],
                "n_single_fp": fit["n_single_fp"],
                "n_multi_fp": fit["n_multi_fp"],
                "n_fit_points": fit["n_fit_points"],
                "n_boundary_hits": 0,
                "angles": list(ang),
                "sep_distances_WS": list(sep),
                "statuses": ["single_fp" for _ in ang],
                "geom_term_1d": fit["geom_term_1d"],
                "delta_R_array": fit["delta_R_array"],
                "active_fit_mask": fit["active_fit_mask"],
            })

        with tempfile.TemporaryDirectory() as td:
            agg = aggregate_hcp_planes(planes, el, td, make_plot=True)
            self.assertGreater(agg["delta_R_glide_A"], 0.0)
            self.assertGreater(agg["ki_fitted_1d"], 0.0)
            self.assertTrue(os.path.isfile(agg["plot_path"]))

            # Test isolated 4-file database updater round-trip (no real repo files touched)
            tmp = Path(td)
            j_copy = tmp / "elements_database.json"
            md_copy = tmp / "element_properties_library.md"
            py_copy = tmp / "elements_db.py"
            cpp_copy = tmp / "MaterialDatabase.cpp"
            shutil.copy2(BCA_ROOT / "src" / "core" / "elements_database.json", j_copy)
            shutil.copy2(BCA_ROOT / "SUPPORT" / "data_tables" / "element_properties_library.md", md_copy)
            shutil.copy2(BCA_ROOT / "elements_db.py", py_copy)
            shutil.copy2(BCA_ROOT / "src" / "core" / "MaterialDatabase.cpp", cpp_copy)

            res = apply_database_updates(
                summary=agg,
                pot_name="Zhou04.eam.alloy",
                json_path=j_copy,
                md_path=md_copy,
                py_path=py_copy,
                cpp_path=cpp_copy,
                backup=False,
                rebuild_cpp=False,
            )
            new_ki = res["preview"]["new_ki_default"]
            new_dr = res["preview"]["new_delta_R_glide_default"]

            updated_db = json.loads(j_copy.read_text(encoding="utf-8"))
            self.assertAlmostEqual(updated_db["22"]["ki_default"], new_ki, places=4)
            self.assertAlmostEqual(updated_db["22"]["delta_R_glide_default"], new_dr, places=2)

            md_txt = md_copy.read_text(encoding="utf-8")
            self.assertIn("| **Ti** | HCP |", md_txt)
            self.assertIn("Zhou04.eam.alloy", md_txt)

            py_txt = py_copy.read_text(encoding="utf-8")
            self.assertIn(f"ki_default={new_ki:.4f}, delta_R_glide_default={new_dr:.2f}", py_txt)

            cpp_txt = cpp_copy.read_text(encoding="utf-8")
            self.assertIn(f"0.25, {new_ki:.4f}, {new_dr:.2f}", cpp_txt)

    def test_recoil_candidate_ranking_prefers_peak_focusing(self):
        # Verify selector tuple (n_single, above_base, max_sep, -e_try) chooses focused 34.2 eV over defocused 72.2 eV
        l_base = 5.8
        cands = [
            (34.2, 2, 27.97, False),
            (45.6, 2, 23.41, False),
            (57.0, 2, 19.10, False),
            (72.2, 1, 11.57, False),
        ]
        chosen = max(cands, key=lambda c: (c[1], c[2] > l_base + 0.5, c[2], -c[0]))
        self.assertEqual(chosen[0], 34.2)

        # And on stiff BCC W-like behavior where higher energy extends crowdion reach without multi-FP:
        cands_w = [
            (73.8, 1, 15.0, False),
            (98.4, 2, 35.0, False),
            (123.0, 2, 54.0, False),
            (140.0, 2, 63.0, False),
        ]
        chosen_w = max(cands_w, key=lambda c: (c[1], c[2] > l_base + 0.5, c[2], -c[0]))
        self.assertEqual(chosen_w[0], 140.0)

    def test_lammps_runner_backend_fallback(self):
        calls = []

        class DummyProc:
            def __init__(self, rc):
                self.returncode = rc

        def fake_run(cmd, **kwargs):
            calls.append(cmd)
            if "-sf" in cmd and "gpu" in cmd:
                return DummyProc(1)
            if "-sf" in cmd and "omp" in cmd:
                return DummyProc(0)
            return DummyProc(0)

        with tempfile.TemporaryDirectory() as td:
            log_file = str(Path(td) / "test.log")
            with patch("automation.lammps_templates.subprocess.run", side_effect=fake_run):
                rc = run_lammps_command("lmp.exe", "in.lmp", log_file, td, omp_threads=4, accel="gpu")
            self.assertEqual(rc, 0)
            self.assertEqual(len(calls), 2)
            self.assertIn("gpu", calls[0])
            self.assertIn("omp", calls[1])

            with self.assertRaises(ValueError):
                run_lammps_command("lmp.exe", "in.lmp", log_file, td, omp_threads=2, accel="bad_mode")


if __name__ == "__main__":
    unittest.main()
