#!/usr/bin/env python3
"""
Fig. 1d2 Ablation: He -> Si, Cu, Fe, W (0.1 - 2.0 keV, 7 deg, 300 K, N=300, 10 seeds)
Compares 4 modes across all 4 targets:
  0) Pure BCA (1 - R_N)               [loaded from stats_suite1b_he_targets.csv]
  1) Group 1: Pure Diffusion/Bubbles  (--evol-mode 2 --no-dynamic-surface, He bubbles ON)
  2) Group 2: Phase-Gated Surface     (--evol-mode 2 --dynamic-surface --surface-rheology corotational_jeffreys --visc-de-target 2 --visc-amorph-only)
  3) Full Coupled (suite1b baseline)  [loaded from stats_suite1b_he_targets.csv]
"""
from __future__ import annotations

import concurrent.futures
import csv
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, r"g:\Files\Projects\BCA_Simulator\viscoelastic")

from run_publication_matrix import DEFAULT_EXE, IONS, OUT_ROOT, TARGETS, parse_cumulative_outputs, save_fig_dual, write_csv
from run_multiseed_ensemble import ALL_SEEDS, T_CRIT_DF9_95

ENERGIES = (0.1, 0.3, 0.5, 1.0, 1.5, 2.0)
TARGET_LIST = ("Si", "Cu", "Fe", "W")


def run_ablation_job(job: Dict[str, Any]) -> Dict[str, Any]:
    exe = Path(job["exe"])
    wdir = Path(job["work_dir"])
    wdir.mkdir(parents=True, exist_ok=True)
    tp = TARGETS[job["target"]]
    ip = IONS["He"]
    num_ions = 300
    box_A = 64.0

    cmd = [
        str(exe),
        "--energy-kev", f"{float(job['energy_kev']):g}",
        "--mode", "1",
        "--angle", "7",
        "--azimuth", "22.5",
        "--temp", "300",
        "--target-z", str(tp["Z"]),
        "--target-m", f"{tp['M']}",
        "--target-rho", f"{tp['rho']}",
        "--target-a0", f"{tp['a0']}",
        "--ion-z", str(ip["Z"]),
        "--ion-m", f"{ip['M']}",
        "--planar-emission",
        "--planar-length", f"{box_A:g}",
        "--hkl", "1,0,0",
        "--no-record-traj",
        "--ions", str(num_ions),
        "--cumulative",
        "--flux", "1e16",
        "--control-box", f"{box_A:g},{box_A:g}",
        "--seed", str(int(job["seed"])),
        "--no-export-ovito",
        "--evol-mode", "2",
    ]

    if job["group"] == "diff_bubble_only":
        cmd.append("--no-dynamic-surface")
    elif job["group"] == "phase_gated_visc":
        cmd.extend([
            "--dynamic-surface",
            "--surface-grid", "4",
            "--surface-rheology", "corotational_jeffreys",
            "--visc-beta", "0.1",
            "--spike-envelope", "exp",
            "--spike-substeps", "16",
            "--visc-de-target", "2",
            "--visc-amorph-only",
        ])
    elif job["group"] == "full_ungated":
        cmd.extend([
            "--dynamic-surface",
            "--surface-grid", "4",
            "--surface-rheology", "corotational_jeffreys",
            "--visc-beta", "0.1",
            "--spike-envelope", "exp",
            "--spike-substeps", "16",
            "--visc-de-target", "2",
        ])
    else:
        raise ValueError(f"Unknown group: {job['group']}")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    proc = subprocess.run(cmd, cwd=str(wdir), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
    (wdir / "stdout.log").write_text(proc.stdout, encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        raise RuntimeError(f"Job {job['tag']} seed={job['seed']} failed:\n{proc.stdout[-600:]}")

    metrics = parse_cumulative_outputs(wdir, num_ions, box_A, proc.stdout)
    res = {
        "group": job["group"],
        "tag": job["tag"],
        "target": job["target"],
        "energy_kev": float(job["energy_kev"]),
        "seed": int(job["seed"]),
    }
    res.update(metrics)
    return res


def main() -> int:
    exe = DEFAULT_EXE.resolve()
    assert exe.exists(), f"Missing executable: {exe}"

    raw_root = OUT_ROOT / "raw_runs_fig1d2_ablation"
    ens_dir = OUT_ROOT / "csv_ensemble"
    fig_dir = OUT_ROOT / "figures"
    fig_dir_paper = OUT_ROOT / "viscoelastic" / "figures"

    jobs: List[Dict[str, Any]] = []
    for grp in ("diff_bubble_only", "phase_gated_visc", "full_ungated"):
        for tgt in TARGET_LIST:
            for ek in ENERGIES:
                tag = f"fig1d2_{grp}_He_{tgt}_{ek:g}keV"
                for seed in ALL_SEEDS:
                    jobs.append({
                        "exe": str(exe),
                        "work_dir": str(raw_root / f"seed_{seed}" / tag),
                        "group": grp,
                        "tag": tag,
                        "target": tgt,
                        "energy_kev": ek,
                        "seed": seed,
                    })

    t0 = time.perf_counter()
    print(f"Launching {len(jobs)} ablation runs (G1 + G2 + Full Ungated, 10 seeds) on {exe.name}...", flush=True)
    rows: List[Dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=10) as pool:
        futs = [pool.submit(run_ablation_job, j) for j in jobs]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            rows.append(fut.result())
            done += 1
            if done % 80 == 0 or done == len(jobs):
                print(f"  Completed {done:3d}/{len(jobs)} | elapsed={time.perf_counter()-t0:.1f}s", flush=True)

    host_ok = sum(int(r["host_cons_pass"]) for r in rows)
    he_ok = sum(int(r["he_cons_pass"]) for r in rows)
    print(f"Conservation audit: host={host_ok}/{len(rows)} | he={he_ok}/{len(rows)}", flush=True)
    assert host_ok == len(rows) and he_ok == len(rows), "Conservation failure!"

    # Load existing suite1b pure BCA & full coupled per-seed rows
    all_1b: Dict[tuple, float] = {}
    all_1b_rq: Dict[tuple, float] = {}
    with (ens_dir / "all_seeds_cumulative.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["suite"] == "suite1b_he_targets":
                k = (r["mode"], r["target"], float(r["energy_kev"]), int(r["seed"]))
                all_1b[k] = float(r["gas_retention_frac"])
                all_1b_rq[k] = float(r["Rq_A"])

    # Index new groups
    new_ret: Dict[tuple, float] = {}
    new_rq: Dict[tuple, float] = {}
    for r in rows:
        k = (r["group"], r["target"], float(r["energy_kev"]), int(r["seed"]))
        new_ret[k] = float(r["gas_retention_frac"])
        new_rq[k] = float(r["Rq_A"])

    # Aggregate stats CSV & print comparison table
    stats_out: List[Dict[str, Any]] = []
    print("\n=== FIG. 1d2 10-SEED RETENTION COMPARISON (mean +- SD) ===")
    print("Tgt E(keV) | Pure BCA       | G1: Diff+Bub    | G2: PhaseGated  | Full Coupled    | G1-Full (pp)  | G2-Full (pp)  | Rq(G2 vs Full)")
    for tgt in TARGET_LIST:
        for ek in ENERGIES:
            bca = np.array([all_1b[("decoupled_bca", tgt, ek, s)] for s in ALL_SEEDS])
            g1  = np.array([new_ret[("diff_bubble_only", tgt, ek, s)] for s in ALL_SEEDS])
            g2  = np.array([new_ret[("phase_gated_visc", tgt, ek, s)] for s in ALL_SEEDS])
            ful = np.array([new_ret[("full_ungated", tgt, ek, s)] for s in ALL_SEEDS])
            rq_g2 = np.array([new_rq[("phase_gated_visc", tgt, ek, s)] for s in ALL_SEEDS])
            rq_fl = np.array([new_rq[("full_ungated", tgt, ek, s)] for s in ALL_SEEDS])

            d_g1 = (g1 - ful) * 100.0
            d_g2 = (g2 - ful) * 100.0
            print(
                f"{tgt:2s}  {ek:4.1f}   | "
                f"{bca.mean():.3f}+-{bca.std(ddof=1):.3f} | "
                f"{g1.mean():.3f}+-{g1.std(ddof=1):.3f} | "
                f"{g2.mean():.3f}+-{g2.std(ddof=1):.3f} | "
                f"{ful.mean():.3f}+-{ful.std(ddof=1):.3f} | "
                f"{d_g1.mean():+5.1f}+-{d_g1.std(ddof=1):4.1f}  | "
                f"{d_g2.mean():+5.1f}+-{d_g2.std(ddof=1):4.1f}  | "
                f"{rq_g2.mean():.3f} vs {rq_fl.mean():.3f}"
            )
            stats_out.append({
                "target": tgt,
                "energy_kev": ek,
                "bca_mean": bca.mean(), "bca_sd": bca.std(ddof=1),
                "g1_diff_bub_mean": g1.mean(), "g1_diff_bub_sd": g1.std(ddof=1),
                "g2_phase_gated_mean": g2.mean(), "g2_phase_gated_sd": g2.std(ddof=1),
                "full_coupled_mean": ful.mean(), "full_coupled_sd": ful.std(ddof=1),
                "diff_g1_minus_full_pp_mean": d_g1.mean(), "diff_g1_minus_full_pp_sd": d_g1.std(ddof=1),
                "diff_g2_minus_full_pp_mean": d_g2.mean(), "diff_g2_minus_full_pp_sd": d_g2.std(ddof=1),
                "rq_g2_mean": rq_g2.mean(), "rq_g2_sd": rq_g2.std(ddof=1),
                "rq_full_mean": rq_fl.mean(), "rq_full_sd": rq_fl.std(ddof=1),
            })

    write_csv(ens_dir / "stats_fig1d2_he_ablation.csv", stats_out)
    write_csv(ens_dir / "all_seeds_fig1d2_he_ablation.csv", rows)

    # Plot Fig. 1d2: 2x2 per-material ablation comparing all 4 modes cleanly
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.6,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.2), dpi=300, sharex=True, sharey=True)
    panel_labels = ["(a)", "(b)", "(c)", "(d)"]
    xs = np.array(ENERGIES, dtype=float)

    for idx, (ax, tgt) in enumerate(zip(axes.flat, TARGET_LIST)):
        sub = [r for r in stats_out if r["target"] == tgt]
        y_bca = np.array([r["bca_mean"] for r in sub])
        s_bca = np.array([r["bca_sd"] for r in sub])
        y_g1  = np.array([r["g1_diff_bub_mean"] for r in sub])
        s_g1  = np.array([r["g1_diff_bub_sd"] for r in sub])
        y_g2  = np.array([r["g2_phase_gated_mean"] for r in sub])
        s_g2  = np.array([r["g2_phase_gated_sd"] for r in sub])
        y_fl  = np.array([r["full_coupled_mean"] for r in sub])
        s_fl  = np.array([r["full_coupled_sd"] for r in sub])

        def clip_err(y, s):
            return np.vstack([np.minimum(y, s), s])

        ax.errorbar(xs, y_bca, yerr=clip_err(y_bca, s_bca), color="#555555", ls="--", marker="s", ms=4.8, lw=1.4, capsize=2.6, label=r"Pure BCA ($1 - R_N$)")
        ax.errorbar(xs - 0.018, y_g1, yerr=clip_err(y_g1, s_g1), color="#1f77b4", ls="-", marker="o", ms=5.0, lw=1.8, capsize=2.8, label="G1: Diffusive + Bubbles (No Dyn. Surf.)")
        ax.errorbar(xs, y_g2, yerr=clip_err(y_g2, s_g2), color="#2ca02c", ls="-.", marker="^", ms=5.4, lw=1.8, capsize=2.8, label="G2: Phase-Gated Surface (Fig. 1d Main)")
        ax.errorbar(xs + 0.018, y_fl, yerr=clip_err(y_fl, s_fl), color="#d62728", ls=":", marker="D", ms=4.6, lw=1.9, capsize=2.8, label="Full Ungated (Win I CJ $De=2$, Counterexample)")

        ax.set_title(rf"{panel_labels[idx]} $\mathrm{{He \to {tgt}}}$ ($7^\circ$, 300 K, $N=300$, $N_{{\mathrm{{seed}}}}=10$)")
        ax.set_ylim(-0.04, 1.08)
        ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_xlim(0.0, 2.12)
        if idx >= 2:
            ax.set_xlabel("Incident Energy (keV)")
        if idx % 2 == 0:
            ax.set_ylabel("Retained Fraction of Incident Beam")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="upper center", ncol=2,
        bbox_to_anchor=(0.5, 0.995),
        fontsize=9.2, frameon=True, framealpha=0.95,
        columnspacing=1.8, handlelength=2.4,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.915])
    save_fig_dual(fig, fig_dir, "FigS1_He_Surface_Rheology_Ablation")
    if fig_dir_paper.exists():
        fig.savefig(fig_dir_paper / "FigS1_He_Surface_Rheology_Ablation.png", dpi=300, bbox_inches="tight")
    print(f"\nSaved FigS1_He_Surface_Rheology_Ablation in {time.perf_counter()-t0:.1f}s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
