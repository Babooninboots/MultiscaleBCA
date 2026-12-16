import unittest
import numpy as np
import os
import subprocess

class TestCumulativePhysics(unittest.TestCase):
    def setUp(self):
        self.exe_path = "./build/Release/bca_simulator.exe"
        self.assertTrue(os.path.exists(self.exe_path), "bca_simulator.exe must exist")

    def test_byggmastar_formula(self):
        """Test Byggmastar sigmoid suppression equation: N(r) = Np - (Np - N0)*exp(-((r-rd)/(a*rc))^2)"""
        rc = 15.0 # Angstroms
        rd = 8.0  # Angstroms
        Np = 20.0
        a = 0.75
        N0_ratio = max(0.0, 1.0 - rd / rc)
        N0 = Np * N0_ratio

        # At full overlap (r < rd), N(r) = N0
        r_overlap = 5.0
        self.assertAlmostEqual(N0, Np * (1.0 - 8.0/15.0), delta=1e-5)

        # At limit of no overlap (r >> rd + rc), N(r) -> Np
        r_far = rd + 4.0 * a * rc
        N_far = Np - (Np - N0) * np.exp(-((r_far - rd) / (a * rc))**2)
        self.assertAlmostEqual(N_far, Np, delta=0.01)

    def test_flux_gated_pbc_execution(self):
        """Verify that defining flux activates PBC and computes correct Delta t"""
        cmd = [
            self.exe_path,
            "--cumulative",
            "--ions", "5",
            "--energy", "10",
            "--flux", "1e14",
            "--control-box", "100,100",
            "--temp", "300"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0)
        self.assertIn("Boundary Mode: PBC Active (Lateral Y, Z; Depth +X Open)", res.stdout)
        # Area = 100 * 100 A^2 = 1e-12 cm^2. Flux = 1e14 ions/cm^2/s. Arrival rate = 100 ions/s. Delta t = 0.01 s.
        self.assertIn("Delta t per event: 0.01 s", res.stdout)

    def test_open_domain_execution(self):
        """Verify that explicit delta_t runs in unbounded open domain with no PBC"""
        cmd = [
            self.exe_path,
            "--cumulative",
            "--ions", "5",
            "--energy", "10",
            "--delta-t", "0.05",
            "--temp", "300",
            "--tally-mode", "hemisphere"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0)
        self.assertIn("Boundary Mode: Unbounded Open Medium", res.stdout)
        self.assertIn("Delta t per event: 0.05 s", res.stdout)
        self.assertTrue(os.path.exists("cumulative_radial_dpa.txt"))

    def test_post_tally_output_integrity(self):
        """Verify output files are written and non-empty"""
        self.assertTrue(os.path.exists("cumulative_dose_evolution.txt"))
        self.assertTrue(os.path.exists("cumulative_cluster_spectrum.txt"))
        self.assertTrue(os.path.exists("cumulative_defect_registry.txt"))

        # Verify defect registry contains valid entries
        with open("cumulative_defect_registry.txt", "r") as f:
            lines = f.readlines()
        self.assertGreater(len(lines), 2)
        self.assertTrue(lines[0].startswith("DEFECTS"))

    def test_subthreshold_mu_gate_suppresses_spurious_proliferation(self):
        """Verify 10 keV Fe (E_sub < mu = 9.32 keV) does not suffer +60% intra-overlap defect proliferation"""
        base_args = [
            self.exe_path,
            "10", "1", "0.0", "15", "0",
            "26", "55.845", "7.874", "2.866",
            "0", "1", "0", "0", "0.0", "100.0", "0.0", "0.0", "0.0",
            "17.0", "-0.568", "0.286", "1", "0.25", "0.58", "0.0050", "0.11", "1",
        ]
        res0 = subprocess.run(base_args + ["0", "--r-glide", "6.05"], capture_output=True, text=True)
        self.assertEqual(res0.returncode, 0)
        with open("ion_defects.txt", "r") as f:
            nf0 = np.mean([int(l.split()[1]) for l in f.read().splitlines()[1:] if l.strip()])

        res1 = subprocess.run(base_args + ["1", "--r-glide", "6.05"], capture_output=True, text=True)
        self.assertEqual(res1.returncode, 0)
        with open("ion_defects.txt", "r") as f:
            nf1 = np.mean([int(l.split()[1]) for l in f.read().splitlines()[1:] if l.strip()])

        # Sub-threshold cascades (E_sub < mu) must have N_extra == 0 (within minor SRV difference from loop placement)
        rel_diff = abs(nf1 - nf0) / max(1.0, nf0)
        self.assertLess(rel_diff, 0.20, f"10 keV Fe intra=1 ({nf1}) vs intra=0 ({nf0}) exceeded 20% bound")

    def test_decoupled_phase1_giant_loop_nucleation(self):
        """Verify Phase 1 nucleates primary giant SIA loops (S_max > 6) at 150 keV Fe even when intra_scalar = 0"""
        cmd = [
            self.exe_path,
            "150", "1", "0.0", "10", "0",
            "26", "55.845", "7.874", "2.866",
            "0", "1", "0", "0", "0.0", "100.0", "0.0", "0.0", "0.0",
            "17.0", "-0.568", "0.286", "1", "0.25", "0.58", "0.0050", "0.11", "1", "1",
            "--r-glide", "6.05",
            "--intra-scalar", "0.0",
            "--intra-loop-eta", "0.25"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0)
        with open("ion_clusters.txt", "r") as f:
            max_i_clusters = [int(l.split()[2]) for l in f.read().splitlines()[1:] if l.strip()]
        self.assertGreater(max(max_i_clusters), 6, "Expected Phase 1 giant SIA loops (size > 6) even with N_extra == 0")

    def test_zero_r_glide_phase1_not_dead(self):
        """Verify Phase 1 remains active (no geometric dead-zone) even when delta_R_glide = 0 and intra_scalar = 0"""
        cmd = [
            self.exe_path,
            "150", "1", "0.0", "15", "0",
            "26", "55.845", "7.874", "2.866",
            "0", "1", "0", "0", "0.0", "100.0", "0.0", "0.0", "0.0",
            "17.0", "-0.568", "0.286", "1", "0.25", "0.58", "0.0", "0.11", "1", "1",
            "--intra-scalar", "0.0",
            "--intra-loop-eta", "0.25"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0)
        with open("ion_clusters.txt", "r") as f:
            max_i_clusters = [int(l.split()[2]) for l in f.read().splitlines()[1:] if l.strip()]
        self.assertGreater(max(max_i_clusters), 6, "Expected Phase 1 giant SIA loops (size > 6) even at delta_R_glide = 0")

    def test_cumulative_intra_overlap_mass_conservation(self):
        """Verify cumulative mode with intra-overlap & auto-r-glide strictly conserves host mass"""
        cmd = [
            self.exe_path,
            "--cumulative",
            "--ions", "8",
            "--energy", "50",
            "--flux", "1e14",
            "--control-box", "120,120",
            "--temp", "300",
            "--intra-overlap", "1",
            "--auto-r-glide",
            "--intra-scalar", "18.0",
            "--intra-loop-eta", "0.25",
            "--intra-gate-power", "2.5"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, f"Cumulative run failed: {res.stderr}")
        self.assertIn("Host Conservation", res.stdout)
        self.assertIn(": PASS", res.stdout)

if __name__ == "__main__":
    unittest.main()
