#!/usr/bin/env python3
"""
Unit & end-to-end verification tests for Silicon 3D Decoupled Visualization:
  - Gate V1: Legacy metallic 8/15-column OVITO backward compatibility
  - Gate V2: 3D cumulative_amorphous_field.vtk depth & exact "+1" net_excess_I parity
  - Gate V3: Marching-Cubes isosurface anti-Z-fighting surface clamp, f_a < 0.5 filtering,
             Takeda {311} 1D dual-rail ribbons, dual-isosurface core, & PyVista 2x2 headless render
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pyvista as pv

REPO_ROOT = Path(__file__).resolve().parent.parent
BCA_EXE = REPO_ROOT / "build" / "Release" / "bca_simulator.exe"
EXPORT_SCRIPT = REPO_ROOT / "scripts" / "export_ovito_pipeline.py"
RENDER_SCRIPT = REPO_ROOT / "scripts" / "render_silicon_3d.py"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
from export_ovito_pipeline import _parse_surface_heightfield_grid, _eval_surface_height_vw


class TestSiliconVisualization(unittest.TestCase):
    def test_01_legacy_metallic_backward_compat(self):
        """Legacy BCC Fe 8-col DEFECTS / 15-col CLUSTERS without amorphous field must export cleanly."""
        with tempfile.TemporaryDirectory() as td:
            def_path = Path(td) / "cumulative_ovito_defects.txt"
            def_path.write_text(
                "META lattice_type BCC a0 2.866000 active_V 2 active_I 1 num_clusters 1 "
                "sputtered 0 surf_I 0 surf_V 0 implanted 1 backscattered 0\n"
                "U_AXIS 1.000000 0.000000 0.000000\n"
                "DEFECTS 3\n"
                "0 0 12.0 1.0 2.0 -1 -1 0.01\n"
                "1 0 15.0 -2.0 3.0 -1 -1 0.02\n"
                "2 1 18.0 0.0 0.0 0 -1 0.02\n"
                "CLUSTERS 1\n"
                "0 1 12 20.0 0.0 0.0 6.5 1 1 1.433 1.433 1.433 0 0 -1\n",
                encoding="utf-8",
            )
            proc = subprocess.run(
                [sys.executable, str(EXPORT_SCRIPT), "--work-dir", td],
                capture_output=True, text=True, check=True,
            )
            manifest = json.loads((Path(td) / "ovito_scene_manifest.json").read_text(encoding="utf-8"))
            self.assertFalse(manifest["has_amorph"])
            self.assertEqual(manifest["num_filtered_iso_defects"], 0)
            self.assertEqual(manifest["num_kept_iso_V"], 2)
            self.assertEqual(manifest["num_loops"], 1)
            self.assertTrue((Path(td) / "ovito_defects_and_loops.data").is_file())

    def test_02_real_silicon_3d_vtk_isosurface_and_headless_render(self):
        """Run a real 10 keV Si -> Si cumulative simulation and verify VTK parity, clamp, filter & 2x2 PNG."""
        if not BCA_EXE.is_file():
            self.skipTest(f"Missing Release binary: {BCA_EXE}")

        with tempfile.TemporaryDirectory() as td:
            cmd = [
                str(BCA_EXE),
                "--energy-kev", "10.0",
                "--target-z", "14",
                "--ion-z", "14", "--ion-m", "28.085",
                "--mode", "1",
                "--ions", "120",
                "--angle", "7.0", "--azimuth", "22.5",
                "--temp", "300",
                "--cumulative",
                "--flux", "1e15",
                "--control-box", "110,110",
                "--evol-mode", "2",
                "--enable-amorphization",
                "--dynamic-surface",
                "--surface-grid", "5.0",
                "--export-ovito",
                "--seed", "42",
            ]
            proc = subprocess.run(cmd, cwd=td, capture_output=True, text=True, check=True)

            am_vtk = Path(td) / "cumulative_amorphous_field.vtk"
            am_depth = Path(td) / "cumulative_amorphous_depth.txt"
            surf_vtk = Path(td) / "cumulative_surface_heightfield.vtk"
            def_txt = Path(td) / "cumulative_ovito_defects.txt"

            self.assertTrue(am_vtk.is_file(), "cumulative_amorphous_field.vtk not exported")
            self.assertTrue(surf_vtk.is_file(), "cumulative_surface_heightfield.vtk not exported")
            self.assertTrue(def_txt.is_file(), "cumulative_ovito_defects.txt not exported")

            # Gate V2: Check exact thickness & "+1" net_excess_I parity between 3D VTK and 1D depth profile
            meta_line = am_depth.read_text(encoding="utf-8").splitlines()[0]
            meta_kv = {}
            for tok in meta_line.split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    meta_kv[k] = float(v)

            grid = pv.read(str(am_vtk))
            self.assertIn("f_a", grid.point_data)
            self.assertIn("net_excess_I", grid.point_data)
            self.assertIn("in_solid", grid.point_data)

            Nu, Nv, Nw = grid.dimensions
            fa_3d = np.asarray(grid.point_data["f_a"], dtype=float).reshape((Nu, Nv, Nw), order="F")
            net_i_3d = np.asarray(grid.point_data["net_excess_I"], dtype=int).reshape((Nu, Nv, Nw), order="F")
            du = float(grid.spacing[0])
            vtk_thick_085 = float(np.sum(fa_3d >= 0.85) / (Nv * Nw) * du)
            self.assertAlmostEqual(vtk_thick_085, meta_kv["mean_aSi_thickness_A"], places=2)
            self.assertEqual(int(np.sum(net_i_3d)), int(round(meta_kv["net_excess_I"])))

            # Gate V3: Run export_ovito_pipeline.py with --dual-isosurface and verify geometry & filtering
            subprocess.run(
                [sys.executable, str(EXPORT_SCRIPT), "--work-dir", td, "--dual-isosurface"],
                capture_output=True, text=True, check=True,
            )
            manifest = json.loads((Path(td) / "ovito_scene_manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(manifest["has_amorph"])
            self.assertGreater(manifest["amorphous_iso_triangles"], 20)
            self.assertGreater(manifest["surface_num_triangles"], 20)

            iso_mesh = pv.read(str(Path(td) / manifest["amorphous_isosurface_vtk"]))
            pts = np.asarray(iso_mesh.points, dtype=float)
            self.assertFalse(np.isnan(pts).any(), "NaN vertices in amorphous isosurface")

            # Verify zero top-surface protrusion (every vertex u >= h(v,w) + 0.55 A)
            surf_info = _parse_surface_heightfield_grid(td)
            h_at_pts = _eval_surface_height_vw(surf_info, pts[:, 1], pts[:, 2])
            min_clearance = float(np.min(pts[:, 0] - h_at_pts))
            self.assertGreaterEqual(min_clearance, 0.55, f"Isosurface protrudes into surface: clearance={min_clearance}")

            # Verify PyVista headless 2x2 publication figure renders cleanly
            out_png = Path(td) / "silicon_3d_panel.png"
            subprocess.run(
                [sys.executable, str(RENDER_SCRIPT), "--work-dir", td, "--headless", "--out", str(out_png)],
                capture_output=True, text=True, check=True,
            )
            self.assertTrue(out_png.is_file())
            self.assertGreater(out_png.stat().st_size, 40_000)

    def test_03_takeda_311_ribbons_eor_filtering_and_implanted_layer(self):
        """Verify {311} 1D dual-rail ribbons, f_a < 0.5 defect filtering, EOR protection, and implanted Atom Type 12."""
        with tempfile.TemporaryDirectory() as td:
            # Create synthetic 3D amorphous slab (u in [0, 40 A] amorphous f_a=0.95, below crystalline f_a=0.0)
            Nu, Nv, Nw = 16, 12, 12
            du = dv = dw = 5.431
            grid = pv.ImageData(dimensions=(Nu, Nv, Nw), spacing=(du, dv, dw), origin=(-2.7155, -30.0, -30.0))
            fa = np.zeros((Nu, Nv, Nw), dtype=float)
            fa[1:8, :, :] = 0.95
            fa[8, :, :] = 0.55  # Transition interface shell
            in_solid = np.ones((Nu, Nv, Nw), dtype=int)
            in_solid[0, :, :] = 0
            grid.point_data["f_a"] = fa.ravel(order="F")
            grid.point_data["net_excess_I"] = np.zeros(Nu * Nv * Nw, dtype=int)
            grid.point_data["in_solid"] = in_solid.ravel(order="F")
            grid.save(str(Path(td) / "cumulative_amorphous_field.vtk"), binary=False)

            # Extended cumulative_ovito_defects.txt with:
            #  - 1 isolated V inside transition zone (f_a=0.65 -> MUST be filtered!)
            #  - 2 isolated defects in c-Si (f_a=0.05 -> MUST be kept!)
            #  - 1 Takeda {311} rod just below a/c interface (f_a=0.55 < eor_cutoff 0.65 -> MUST be kept!)
            #  - 1 {111} Frank loop in c-Si (f_a=0.02 -> MUST be kept!)
            #  - 2 implanted B ions (MUST be exported as Atom Type 12!)
            (Path(td) / "cumulative_ovito_defects.txt").write_text(
                "META lattice_type DIAMOND a0 5.431000 active_V 2 active_I 1 num_clusters 2 "
                "sputtered 0 surf_I 0 surf_V 0 implanted 2 backscattered 0 has_amorph 1\n"
                "U_AXIS 1.0 0.0 0.0\n"
                "DEFECTS 3\n"
                "0 0 38.0 0.0 0.0 -1 -1 0.10 0.6500\n"
                "1 0 55.0 4.0 -3.0 -1 -1 0.05 0.0500\n"
                "2 1 58.0 -5.0 6.0 -1 -1 0.05 0.0200\n"
                "CLUSTERS 2\n"
                "10 1 28 45.0 0.0 0.0 18.0 1 0 0.228 0.228 1.368 0 0 -1 1 0.0 0.7071 0.7071 32.0 0.5500\n"
                "11 1 35 56.0 8.0 -8.0 11.0 1 0 1.810 1.810 1.810 0 1 -1 0 0.0 0.0 0.0 0.0 0.0200\n"
                "IMPLANTED 2\n"
                "0 5 25.0 2.0 -1.0 25.0 0.9500\n"
                "1 5 48.0 -3.0 4.0 48.0 0.1200\n",
                encoding="utf-8",
            )

            subprocess.run(
                [sys.executable, str(EXPORT_SCRIPT), "--work-dir", td, "--dual-isosurface"],
                capture_output=True, text=True, check=True,
            )
            manifest = json.loads((Path(td) / "ovito_scene_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["num_filtered_iso_defects"], 1)
            self.assertEqual(manifest["num_kept_iso_V"], 1)
            self.assertEqual(manifest["num_kept_iso_I"], 1)
            self.assertEqual(manifest["num_rods_311"], 1)
            self.assertEqual(manifest["num_eor_loops"], 1)
            self.assertEqual(manifest["num_implanted_exported"], 2)
            self.assertTrue((Path(td) / "ovito_rod311_ribbons.vtk").is_file())
            self.assertTrue((Path(td) / "ovito_amorphous_core.vtk").is_file())

            # Check Atom Type 11 ({311}), Atom Type 12 (Implanted), Bond Type 8 ({311} ribbon) present
            lmp = (Path(td) / "ovito_defects_and_loops.data").read_text(encoding="utf-8")
            self.assertIn("12 atom types", lmp)
            self.assertIn("8 bond types", lmp)
            atom_lines = lmp.split("Atoms # bond")[1].split("Bonds")[0].strip().splitlines()
            atom_types = {int(ln.split()[2]) for ln in atom_lines if ln.strip()}
            self.assertIn(11, atom_types)
            self.assertIn(12, atom_types)
            bond_lines = lmp.split("Bonds")[1].strip().splitlines()
            bond_types = {int(ln.split()[1]) for ln in bond_lines if ln.strip()}
            self.assertIn(8, bond_types)

            # Render PyVista 2x2 showcase PNG on the synthetic EOR fixture
            out_png = Path(td) / "eor_panel.png"
            subprocess.run(
                [sys.executable, str(RENDER_SCRIPT), "--work-dir", td, "--headless", "--dual-isosurface", "--out", str(out_png)],
                capture_output=True, text=True, check=True,
            )
            self.assertTrue(out_png.is_file())
            self.assertGreater(out_png.stat().st_size, 40_000)

    def test_04_he_bubbles_vtk_export_and_3d_render(self):
        """Verify pressure-colored 3D He bubble & empty nanocavity VTK meshes and PyVista 2x2 render."""
        with tempfile.TemporaryDirectory() as td:
            Nu, Nv, Nw = 14, 10, 10
            du = dv = dw = 5.431
            grid = pv.ImageData(dimensions=(Nu, Nv, Nw), spacing=(du, dv, dw), origin=(-2.7155, -25.0, -25.0))
            fa = np.zeros((Nu, Nv, Nw), dtype=float)
            fa[1:3, :, :] = 0.75
            in_solid = np.ones((Nu, Nv, Nw), dtype=int)
            in_solid[0, :, :] = 0
            grid.point_data["f_a"] = fa.ravel(order="F")
            grid.point_data["net_excess_I"] = np.zeros(Nu * Nv * Nw, dtype=int)
            grid.point_data["in_solid"] = in_solid.ravel(order="F")
            grid.save(str(Path(td) / "cumulative_amorphous_field.vtk"), binary=False)

            # 23-column CLUSTERS rows with he_atoms & bubble_pressure_GPa:
            #  - Cluster 1: Overpressurized He bubble (n=30, m=55, P=8.5 GPa)
            #  - Cluster 2: Equilibrium He bubble (n=25, m=22, P=1.2 GPa)
            #  - Cluster 3: Empty nanocavity (n=40, m=0, P=0.0 GPa)
            (Path(td) / "cumulative_ovito_defects.txt").write_text(
                "META lattice_type DIAMOND a0 5.431000 active_V 95 active_I 10 num_clusters 3 "
                "sputtered 0 surf_I 0 surf_V 0 implanted 77 backscattered 0 has_amorph 1\n"
                "U_AXIS 1.0 0.0 0.0\n"
                "DEFECTS 0\n"
                "CLUSTERS 3\n"
                "1 0 30 35.0 5.0 -4.0 5.23 0 0 0.0 0.0 0.0 0 0 -1 0 0.0 0.0 0.0 0.0 0.0500 55 8.5000\n"
                "2 0 25 48.0 -6.0 7.0 4.92 0 0 0.0 0.0 0.0 0 0 -1 0 0.0 0.0 0.0 0.0 0.0200 22 1.2000\n"
                "3 0 40 58.0 2.0 1.0 5.76 0 0 0.0 0.0 0.0 0 0 -1 0 0.0 0.0 0.0 0.0 0.0100 0 0.0000\n"
                "IMPLANTED 2\n"
                "0 2 35.0 5.0 -4.0 35.0 0.0500\n"
                "1 2 48.0 -6.0 7.0 48.0 0.0200\n",
                encoding="utf-8",
            )

            subprocess.run(
                [sys.executable, str(EXPORT_SCRIPT), "--work-dir", td],
                capture_output=True, text=True, check=True,
            )
            manifest = json.loads((Path(td) / "ovito_scene_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["num_he_bubbles"], 2)
            self.assertEqual(manifest["num_empty_cavities"], 1)
            self.assertTrue((Path(td) / "ovito_he_bubbles.vtk").is_file())
            self.assertTrue((Path(td) / "ovito_he_bub_over.vtk").is_file())
            self.assertTrue((Path(td) / "ovito_he_bub_eq.vtk").is_file())
            self.assertTrue((Path(td) / "ovito_he_bub_empty.vtk").is_file())

            bub_mesh = pv.read(str(Path(td) / "ovito_he_bubbles.vtk"))
            self.assertIn("Pressure_GPa", bub_mesh.cell_data)
            self.assertAlmostEqual(float(np.max(bub_mesh.cell_data["Pressure_GPa"])), 8.5, places=2)

            out_png = Path(td) / "he_bubble_panel.png"
            subprocess.run(
                [sys.executable, str(RENDER_SCRIPT), "--work-dir", td, "--headless", "--out", str(out_png)],
                capture_output=True, text=True, check=True,
            )
            self.assertTrue(out_png.is_file())
            self.assertGreater(out_png.stat().st_size, 40_000)

    def test_05_he_gb_lenticular_vtk_mesh(self):
        """Verify 22-column GB lenticular He bubble exports as an oriented oblate spheroid along (gb_nx, gb_ny, gb_nz)."""
        with tempfile.TemporaryDirectory() as td:
            (Path(td) / "cumulative_ovito_defects.txt").write_text(
                "META lattice_type BCC a0 2.866000 active_V 36 active_I 10 num_clusters 2 "
                "sputtered 0 surf_I 0 surf_V 0 implanted 90 backscattered 0\n"
                "U_AXIS 1.0 0.0 0.0\n"
                "DEFECTS 0\n"
                "CLUSTERS 0\n",
                encoding="utf-8",
            )
            # One bulk spherical bubble + one GB lenticular bubble with normal along +Y (0, 1, 0), a=6.0 A, c=3.6 A (c/a=0.60)
            (Path(td) / "cumulative_he_bubbles.txt").write_text(
                "# META T_K=550.00 total_he_ions=90 he_mobile=0 he_int_clusters=0 he_in_gb=0 he_in_bubbles=90 "
                "he_outgassed=0 he_backscattered=0 num_bubbles=2 num_gb_bubbles=1 num_empty_cavities=0 "
                "trap_mutations=2 loop_punches=0 punched_sias=0 surf_escaped_punched_sias=0 gb_core_punched_sias=0 "
                "gb_vac_fed=12 gb_bubble_coverage=0.02 burst_bubbles=0 bubble_el_swell_A3=5.0\n"
                "# id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity "
                "is_gb_bubble gb_patch_id lens_a_A lens_c_A dihedral_deg gb_nx gb_ny gb_nz\n"
                "0 20.0 0.0 0.0 20.0 16 40 4.00 2.50 15.0 7.0 1.0 2.5 0 0 -1 4.00 4.00 90.0 0.0 0.0 0.0\n"
                "1 50.0 10.0 -5.0 50.0 20 50 5.00 2.50 12.0 6.5 0.9 2.6 0 1 4 6.00 3.60 72.0 0.0 1.0 0.0\n",
                encoding="utf-8",
            )
            subprocess.run(
                [sys.executable, str(EXPORT_SCRIPT), "--work-dir", td],
                capture_output=True, text=True, check=True,
            )
            manifest = json.loads((Path(td) / "ovito_scene_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["num_he_bubbles"], 2)
            self.assertEqual(manifest["num_gb_bubbles"], 1)
            self.assertEqual(manifest["he_bub_gb_vtk"], "ovito_he_bub_gb.vtk")
            self.assertTrue((Path(td) / "ovito_he_bub_gb.vtk").is_file())

            merged = pv.read(str(Path(td) / "ovito_he_bubbles.vtk"))
            self.assertIn("Is_GB_Bubble", merged.cell_data)
            self.assertIn("Aspect_c_over_a", merged.cell_data)
            self.assertEqual(int(np.max(merged.cell_data["Is_GB_Bubble"])), 1)
            self.assertAlmostEqual(float(np.min(merged.cell_data["Aspect_c_over_a"])), 0.60, places=3)

            # Verify GB lenticular mesh bounds are flattened along GB normal (+Y: half-span=3.6 A) and wide in GB plane (X,Z: half-span=6.0 A)
            gb_mesh = pv.read(str(Path(td) / "ovito_he_bub_gb.vtk"))
            xmin, xmax, ymin, ymax, zmin, zmax = gb_mesh.bounds
            self.assertAlmostEqual(0.5 * (xmax - xmin), 6.0, delta=0.25)
            self.assertAlmostEqual(0.5 * (ymax - ymin), 3.6, delta=0.25)
            self.assertAlmostEqual(0.5 * (zmax - zmin), 6.0, delta=0.25)


if __name__ == "__main__":
    unittest.main(verbosity=2)
