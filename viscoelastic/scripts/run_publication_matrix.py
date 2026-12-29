#!/usr/bin/env python3
"""
Publication-Grade Simulation Matrix for Open Transport Short Letter
===================================================================
Covers:
  - Ar -> Si (0.25 - 2.0 keV): Viscoelastic amorphous surface rheology (Orchard vs
    Corotational Jeffreys vs Convected Jeffreys / Oldroyd-B), 2D (De, theta) phase
    diagram, envelope sensitivity, and high-fluence steep-ripple trajectories.
  - He -> Si, Cu, Fe, W (0.1 - 1.0 keV): Low-energy light noble-gas ballistic-
    diffusive-surface transport ablation, single-event backscatter purity audit,
    and cross-material timescale / viscoelastic contrast.

Outputs saved to: G:/Files/Projects/BCA_Simulator/viscoelastic/
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


OUT_ROOT = Path(__file__).resolve().parent
REPO_ROOT = OUT_ROOT.parent / "BCA_working"
DEFAULT_EXE = REPO_ROOT / "build" / "Release" / "bca_simulator.exe"

TARGETS: Dict[str, Dict[str, Any]] = {
    "Si": {"Z": 14, "M": 28.085, "rho": 2.329, "a0": 5.431, "lattice": "Diamond"},
    "Cu": {"Z": 29, "M": 63.546, "rho": 8.960, "a0": 3.615, "lattice": "FCC"},
    "Fe": {"Z": 26, "M": 55.845, "rho": 7.874, "a0": 2.866, "lattice": "BCC"},
    "W":  {"Z": 74, "M": 183.84, "rho": 19.25, "a0": 3.165, "lattice": "BCC"},
}

IONS: Dict[str, Dict[str, Any]] = {
    "He": {"Z": 2,  "M": 4.0026},
    "Ar": {"Z": 18, "M": 39.948},
}


def get_git_commit() -> str:
    try:
        res = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False,
        )
        return res.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def run_cumulative_job(job: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.perf_counter()
    exe = Path(job["exe"])
    work_dir = Path(job["work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)

    tp = TARGETS[job["target"]]
    ip = IONS[job["ion"]]
    num_ions = int(job["num_ions"])
    box_A = float(job["box_A"])
    flux = float(job["flux"])
    temp_K = float(job["temp_K"])

    cmd = [
        str(exe),
        "--energy-kev", f"{float(job['energy_kev']):g}",
        "--mode", "1",
        "--angle", f"{float(job['angle_deg']):g}",
        "--azimuth", "22.5",
        "--temp", f"{temp_K:g}",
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
        "--flux", f"{flux:g}",
        "--control-box", f"{box_A:g},{box_A:g}",
        "--seed", str(int(job.get("seed", 2026))),
        "--no-export-ovito",
    ]

    if job["coupled"]:
        cmd.extend([
            "--evol-mode", "2",
            "--dynamic-surface",
            "--surface-grid", f"{float(job.get('surface_grid_A', 4.0)):g}",
            "--surface-rheology", str(job.get("rheology", "newtonian")),
            "--visc-beta", f"{float(job.get('visc_beta', 0.10)):g}",
            "--spike-envelope", str(job.get("spike_envelope", "exp")),
            "--spike-substeps", str(int(job.get("spike_substeps", 16))),
        ])
        de_t = job.get("de_target")
        if de_t is not None and float(de_t) > 0.0:
            cmd.extend(["--visc-de-target", f"{float(de_t):g}"])
        if job.get("visc_amorph_only"):
            cmd.append("--visc-amorph-only")
        if job.get("bh_amp") is not None:
            cmd.extend(["--surface-bh-amp", f"{float(job['bh_amp']):g}"])
    else:
        cmd.extend([
            "--evol-mode", "0",
            "--no-dynamic-surface",
            "--no-he-bubbles",
        ])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    proc = subprocess.run(
        cmd,
        cwd=str(work_dir),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    (work_dir / "stdout.log").write_text(proc.stdout, encoding="utf-8", errors="replace")
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"Job {job['tag']} failed (rc={proc.returncode}):\n{proc.stdout[-800:]}")

    metrics = parse_cumulative_outputs(work_dir, num_ions, box_A, proc.stdout)
    res = {k: v for k, v in job.items() if k not in ("exe", "work_dir")}
    res.update(metrics)
    res["elapsed_s"] = round(elapsed, 3)
    res["fluence_cm2"] = num_ions / (box_A * box_A * 1.0e-16)
    return res


def parse_cumulative_outputs(work_dir: Path, num_ions: int, box_A: float, stdout_text: str) -> Dict[str, Any]:
    out: Dict[str, Any] = {
        "host_cons_pass": 1 if "Host Conservation" in stdout_text and ": PASS" in stdout_text else 0,
        "he_cons_pass": 1 if ("He Conservation: PASS" in stdout_text or "Helium Bubble Ledger" not in stdout_text) else 0,
        "surf_vol_err_A3": 0.0,
        "n_implanted": 0,
        "n_backscattered": 0,
        "R_N": 0.0,
        "sputter_yield": 0.0,
        "Rp_mean_A": 0.0,
        "dRp_A": 0.0,
        "vacancies_end": 0,
        "interstitials_end": 0,
        "surf_mean_u_A": 0.0,
        "Rq_A": 0.0,
        "Rz_A": 0.0,
        "max_slope": 0.0,
        "am_thickness_A": 0.0,
        "am_swelling_A3": 0.0,
        "he_in_bubbles": 0,
        "he_outgassed": 0,
        "he_trap_mutations": 0,
        "he_loop_punches": 0,
        "gas_retention_frac": 0.0,
        "outgas_of_implanted_frac": 0.0,
        "t_ballistic_s": 0.0,
        "t_spike_s": 0.0,
        "dt_flux_s": 0.0,
        "De_spike": 0.0,
        "De_flux": 0.0,
        "h_eff_A": 0.0,
        "eta0_Pa_s": 0.0,
        "eta_eff_mean_Pa_s": 0.0,
        "eta_eff_ratio": 1.0,
        "tau_rms_peak_GPa": 0.0,
        "tau_rms_mean_GPa": 0.0,
        "N1_rms_peak_GPa": 0.0,
        "N2_rms_peak_GPa": 0.0,
        "N2_over_N1": 0.0,
        "elastic_rebound_mean_A": 0.0,
        "elastic_rebound_peak_A": 0.0,
        "max_wi": 0.0,
        "stress_diverged": 0,
    }

    for ln in stdout_text.splitlines():
        if "Surface Volume Balance:" in ln and "|err|=" in ln:
            try:
                seg = ln.split("|err|=", 1)[1].split()[0]
                out["surf_vol_err_A3"] = float(seg)
            except Exception:
                pass

    dose_file = work_dir / "cumulative_dose_evolution.txt"
    if dose_file.exists():
        lines = [ln.strip() for ln in dose_file.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
        if len(lines) >= 2:
            cols = lines[-1].split()
            if len(cols) >= 19:
                out["vacancies_end"] = int(float(cols[2]))
                out["interstitials_end"] = int(float(cols[3]))
                n_sput = int(float(cols[10]))
                n_imp = int(float(cols[13]))
                n_bs = int(float(cols[14]))
                out["n_implanted"] = n_imp
                out["n_backscattered"] = n_bs
                out["R_N"] = n_bs / max(1.0, float(num_ions))
                out["sputter_yield"] = n_sput / max(1.0, float(num_ions))
                out["surf_mean_u_A"] = float(cols[16])
                out["Rq_A"] = float(cols[17])
                out["Rz_A"] = float(cols[18])

    reg_file = work_dir / "cumulative_defect_registry.txt"
    if reg_file.exists():
        in_imp = False
        depths: List[float] = []
        for ln in reg_file.read_text(encoding="utf-8", errors="replace").splitlines():
            s = ln.strip()
            if s.startswith("IMPLANTED"):
                in_imp = True
                continue
            if in_imp and s and not s.startswith("#"):
                parts = s.split()
                if len(parts) >= 7:
                    try:
                        depths.append(float(parts[6]))
                    except ValueError:
                        pass
        if depths:
            arr = np.array(depths, dtype=float)
            out["Rp_mean_A"] = float(np.mean(arr))
            out["dRp_A"] = float(np.std(arr))

    hf_file = work_dir / "cumulative_surface_heightfield.txt"
    if hf_file.exists():
        first = hf_file.read_text(encoding="utf-8", errors="replace").splitlines()[0]
        for tok in first.split():
            if tok.startswith("max_slope="):
                out["max_slope"] = float(tok.split("=", 1)[1])

    am_file = work_dir / "cumulative_amorphous_depth.txt"
    if am_file.exists():
        first = am_file.read_text(encoding="utf-8", errors="replace").splitlines()[0]
        for tok in first.split():
            if tok.startswith("mean_aSi_thickness_A="):
                out["am_thickness_A"] = float(tok.split("=", 1)[1])
            elif tok.startswith("swelling_vol_A3="):
                out["am_swelling_A3"] = float(tok.split("=", 1)[1])

    he_file = work_dir / "cumulative_he_bubbles.txt"
    if he_file.exists():
        first = he_file.read_text(encoding="utf-8", errors="replace").splitlines()[0]
        meta: Dict[str, float] = {}
        for tok in first.split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                try:
                    meta[k] = float(v)
                except ValueError:
                    pass
        he_bs = meta.get("he_backscattered", meta.get("backscattered", float(out["n_backscattered"])))
        he_out = meta.get("he_outgassed", meta.get("outgassed_surface", 0.0))
        he_bub = meta.get("he_in_bubbles", meta.get("in_bubbles", 0.0))
        he_imp = max(0.0, float(num_ions) - he_bs)
        out["he_in_bubbles"] = int(he_bub)
        out["he_outgassed"] = int(he_out)
        out["he_trap_mutations"] = int(meta.get("trap_mutations", 0.0))
        out["he_loop_punches"] = int(meta.get("loop_punches", 0.0))
        out["gas_retention_frac"] = max(0.0, min(1.0, (he_imp - he_out) / max(1.0, float(num_ions))))
        out["outgas_of_implanted_frac"] = (he_out / he_imp) if he_imp > 0.0 else 0.0
    else:
        out["gas_retention_frac"] = float(out["n_implanted"]) / max(1.0, float(num_ions))

    rheo_file = work_dir / "cumulative_surface_rheology.txt"
    if rheo_file.exists():
        lines = [ln.strip() for ln in rheo_file.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
        if len(lines) >= 2:
            headers = lines[0].split()
            rows = [ln.split() for ln in lines[1:]]
            idx = {h: i for i, h in enumerate(headers)}
            def col(name: str) -> np.ndarray:
                j = idx.get(name, -1)
                if j < 0:
                    return np.array([0.0])
                vals = [float(r[j]) for r in rows if len(r) > j]
                return np.array(vals if vals else [0.0], dtype=float)

            out["t_ballistic_s"] = float(np.mean(col("t_ballistic_s")))
            out["t_spike_s"] = float(np.mean(col("t_spike_s")))
            out["dt_flux_s"] = float(col("dt_flux_s")[-1])
            out["De_spike"] = float(col("De_spike")[-1])
            out["De_flux"] = float(col("De_flux")[-1])
            out["h_eff_A"] = float(col("h_eff_A")[-1])
            eta0 = float(col("eta0_Pa_s")[-1])
            eta_eff = float(np.mean(col("eta_eff_mean_Pa_s")))
            out["eta0_Pa_s"] = eta0
            out["eta_eff_mean_Pa_s"] = eta_eff
            out["eta_eff_ratio"] = (eta_eff / eta0) if eta0 > 0.0 else 1.0
            tau_arr = col("tau_rms_GPa")
            n1_arr = col("N1_rms_GPa")
            n2_arr = col("N2_rms_GPa")
            reb_arr = col("elastic_rebound_A")
            out["tau_rms_peak_GPa"] = float(np.max(tau_arr))
            out["tau_rms_mean_GPa"] = float(np.mean(tau_arr))
            out["N1_rms_peak_GPa"] = float(np.max(n1_arr))
            out["N2_rms_peak_GPa"] = float(np.max(n2_arr))
            out["N2_over_N1"] = (out["N2_rms_peak_GPa"] / out["N1_rms_peak_GPa"]) if out["N1_rms_peak_GPa"] > 1e-12 else 0.0
            out["elastic_rebound_mean_A"] = float(np.mean(reb_arr))
            out["elastic_rebound_peak_A"] = float(np.max(reb_arr))
            out["max_wi"] = float(np.max(col("max_wi")))
            out["stress_diverged"] = int(np.max(col("stress_diverged")))

    return out


def run_single_event_purity_audit(exe: Path, raw_dir: Path, num_ions: int = 2000) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    cases = [
        ("Ar", "Si", 0.25, 55.0), ("Ar", "Si", 0.5, 55.0), ("Ar", "Si", 1.0, 55.0), ("Ar", "Si", 2.0, 55.0),
        ("He", "Si", 0.1, 7.0), ("He", "Si", 0.3, 7.0), ("He", "Si", 0.5, 7.0), ("He", "Si", 1.0, 7.0),
        ("He", "Cu", 0.1, 7.0), ("He", "Cu", 0.3, 7.0), ("He", "Cu", 0.5, 7.0), ("He", "Cu", 1.0, 7.0),
        ("He", "Fe", 0.1, 7.0), ("He", "Fe", 0.3, 7.0), ("He", "Fe", 0.5, 7.0), ("He", "Fe", 1.0, 7.0),
        ("He", "W",  0.1, 7.0), ("He", "W",  0.3, 7.0), ("He", "W",  0.5, 7.0), ("He", "W",  1.0, 7.0),
    ]
    for ion, target, e_kev, ang in cases:
        tag = f"single_{ion}_{target}_{e_kev:g}keV"
        wdir = raw_dir / "single_audit" / tag
        wdir.mkdir(parents=True, exist_ok=True)
        tp = TARGETS[target]
        ip = IONS[ion]
        cmd = [
            str(exe),
            "--energy-kev", f"{e_kev:g}",
            "--mode", "1",
            "--angle", f"{ang:g}",
            "--azimuth", "22.5",
            "--temp", "300",
            "--target-z", str(tp["Z"]),
            "--target-m", f"{tp['M']}",
            "--target-rho", f"{tp['rho']}",
            "--target-a0", f"{tp['a0']}",
            "--ion-z", str(ip["Z"]),
            "--ion-m", f"{ip['M']}",
            "--hkl", "1,0,0",
            "--no-record-traj",
            "--ions", str(num_ions),
            "--seed", "2026",
        ]
        proc = subprocess.run(cmd, cwd=str(wdir), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"Single audit {tag} failed:\n{proc.stdout[-500:]}")
        depths_path = wdir / "depths.txt"
        depths = [float(x) for x in depths_path.read_text(encoding="utf-8").splitlines() if x.strip()]
        arr = np.array(depths, dtype=float) if depths else np.array([], dtype=float)
        n_imp = len(depths)
        n_bs = max(0, num_ions - n_imp)
        min_d = float(np.min(arr)) if n_imp > 0 else 0.0
        rows.append({
            "tag": tag,
            "ion": ion,
            "target": target,
            "energy_kev": e_kev,
            "angle_deg": ang,
            "num_ions": num_ions,
            "implanted": n_imp,
            "backscattered": n_bs,
            "R_N": n_bs / float(num_ions),
            "Rp_A": float(np.mean(arr)) if n_imp > 0 else 0.0,
            "dRp_A": float(np.std(arr)) if n_imp > 0 else 0.0,
            "min_depth_A": min_d,
            "backscatter_clean": 1 if (n_imp == 0 or min_d > 0.0) else 0,
        })
    return rows


def write_csv(path: Path, rows: List[Dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: List[str] = []
    seen = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                fieldnames.append(k)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def load_heightfield_grid(hf_path: Path) -> Tuple[np.ndarray, float, float]:
    lines = [ln.strip() for ln in hf_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    meta: Dict[str, float] = {}
    for tok in lines[0].split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                meta[k] = float(v)
            except ValueError:
                pass
    nv = int(meta.get("Nv", 16))
    nw = int(meta.get("Nw", 16))
    lv = float(meta.get("Lv_A", 80.0))
    lw = float(meta.get("Lw_A", 80.0))
    grid = np.zeros((nv, nw), dtype=float)
    for ln in lines[2:]:
        p = ln.split()
        if len(p) >= 5:
            grid[int(p[0]), int(p[1])] = float(p[4])
    return grid, lv, lw


def save_fig_dual(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def generate_figures(
    fig_dir: Path,
    raw_dir: Path,
    ar_si_rows: List[Dict[str, Any]],
    he_rows: List[Dict[str, Any]],
    de_rows: List[Dict[str, Any]],
    env_rows: List[Dict[str, Any]],
    const_rows: List[Dict[str, Any]],
    cross_rows: List[Dict[str, Any]],
) -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    # ------------------------------------------------------------------
    # Fig 1: Low-Energy Ablation (Ar->Si & He->Si, Cu, Fe, W)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=300)

    # (a) Ar -> Si Projected Range & Roughness Ablation
    energies_ar = sorted(set(float(r["energy_kev"]) for r in ar_si_rows))
    styles_ar = [
        ("decoupled_bca", "Pure BCA (Decoupled)", "#555555", "s", "--"),
        ("coupled_newtonian", "Coupled: Orchard Newtonian", "#1f77b4", "o", "-"),
        ("coupled_corot_jeffreys", "Coupled: Corotational Jeffreys (De=5)", "#d62728", "^", "-"),
    ]
    for mode, lbl, col, mk, ls in styles_ar:
        xs, y_rp, y_rq = [], [], []
        for e in energies_ar:
            hit = [r for r in ar_si_rows if abs(float(r["energy_kev"]) - e) < 1e-9 and r["mode"] == mode]
            if hit:
                xs.append(e)
                y_rp.append(float(hit[0]["Rp_mean_A"]))
                y_rq.append(float(hit[0]["Rq_A"]))
        axes[0, 0].plot(xs, y_rp, color=col, marker=mk, ls=ls, lw=1.8, label=lbl)
        axes[0, 1].plot(xs, y_rq, color=col, marker=mk, ls=ls, lw=1.8, label=lbl)
    axes[0, 0].set_title(r"(a) $\mathrm{Ar \to Si}$ ($55^\circ$, 300 K): Mean Projected Range $R_p$")
    axes[0, 0].set_xlabel("Incident Energy (keV)")
    axes[0, 0].set_ylabel(r"Mean Projected Range $R_p$ ($\mathrm{\AA}$)")
    axes[0, 0].legend(loc="upper left")

    axes[0, 1].set_title(r"(b) $\mathrm{Ar \to Si}$ ($55^\circ$, 300 K): RMS Surface Roughness $R_q$")
    axes[0, 1].set_xlabel("Incident Energy (keV)")
    axes[0, 1].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)")
    axes[0, 1].set_ylim(-0.008, 0.125)
    axes[0, 1].legend(loc="lower left", bbox_to_anchor=(0.02, 0.09), framealpha=0.92)

    # (c) He -> Si, Cu, Fe, W: Coupled vs Decoupled Projected Range
    tgt_colors = {"Si": "#1f77b4", "Cu": "#ff7f0e", "Fe": "#2ca02c", "W": "#9467bd"}
    for tgt in ("Si", "Cu", "Fe", "W"):
        col = tgt_colors[tgt]
        dec = sorted([r for r in he_rows if r["target"] == tgt and r["mode"] == "decoupled_bca"], key=lambda x: float(x["energy_kev"]))
        cpl = sorted([r for r in he_rows if r["target"] == tgt and r["mode"] == "coupled_transport"], key=lambda x: float(x["energy_kev"]))
        if dec:
            axes[1, 0].plot([float(r["energy_kev"]) for r in dec], [float(r["Rp_mean_A"]) for r in dec],
                            color=col, ls="--", marker="s", ms=4.5, alpha=0.65, lw=1.3, label=f"He->{tgt} Pure BCA")
            axes[1, 1].plot([float(r["energy_kev"]) for r in dec], [float(r["gas_retention_frac"]) for r in dec],
                            color=col, ls="--", marker="s", ms=4.5, alpha=0.65, lw=1.3, label=f"He->{tgt} Pure BCA ($1-R_N$)")
        if cpl:
            axes[1, 0].plot([float(r["energy_kev"]) for r in cpl], [float(r["Rp_mean_A"]) for r in cpl],
                            color=col, ls="-", marker="o", ms=5.5, lw=1.9, label=f"He->{tgt} Coupled")
            axes[1, 1].plot([float(r["energy_kev"]) for r in cpl], [float(r["gas_retention_frac"]) for r in cpl],
                            color=col, ls="-", marker="o", ms=5.5, lw=1.9, label=f"He->{tgt} Coupled Ret.")

    axes[1, 0].set_title(r"(c) Low-Energy $\mathrm{He \to Si, Cu, Fe, W}$: Projected Range $R_p$")
    axes[1, 0].set_xlabel("Incident Energy (keV)")
    axes[1, 0].set_ylabel(r"Mean Projected Range $R_p$ ($\mathrm{\AA}$)")
    axes[1, 0].legend(ncol=2, fontsize=7.0, loc="upper left")

    axes[1, 1].set_title(r"(d) Low-Energy $\mathrm{He \to Si, Cu, Fe, W}$: Net Beam Retention Fraction")
    axes[1, 1].set_xlabel("Incident Energy (keV)")
    axes[1, 1].set_ylabel("Retained Fraction of Incident Beam")
    axes[1, 1].set_ylim(-0.02, 1.05)
    axes[1, 1].legend(ncol=2, fontsize=7.0, loc="lower right")

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig1_LowEnergy_Ablation_He_Ar")

    # ------------------------------------------------------------------
    # Fig 2: 2D Deborah Number Phase Diagram (1 keV Ar -> Si, 300 K)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3), dpi=300)
    cj_de = [r for r in de_rows if r["rheology"] == "corotational_jeffreys"]
    newt_de = {float(r["angle_deg"]): r for r in de_rows if r["rheology"] == "newtonian"}
    angles_de = sorted(set(float(r["angle_deg"]) for r in cj_de))
    des_unique = sorted(set(float(r["de_target"]) for r in cj_de))

    # Panel (a): Normalized Rq / Rq_Newt vs De across 3 angles
    ang_styles = {0.0: ("#1f77b4", "o", r"$\theta = 0^\circ$ (Normal)"),
                  55.0: ("#d62728", "^", r"$\theta = 55^\circ$ (Oblique Ripple)"),
                  70.0: ("#2ca02c", "s", r"$\theta = 70^\circ$ (Grazing)")}
    for ang in angles_de:
        col, mk, lbl = ang_styles.get(ang, ("#333", "o", f"{ang} deg"))
        sub = sorted([r for r in cj_de if abs(float(r["angle_deg"]) - ang) < 1e-6], key=lambda x: float(x["de_target"]))
        rq_ref = max(1e-6, float(newt_de[ang]["Rq_A"])) if ang in newt_de else 1.0
        xs = [float(r["de_target"]) for r in sub]
        axes[0].semilogx(xs, [float(r["Rq_A"]) / rq_ref for r in sub], color=col, marker=mk, lw=1.9, label=lbl)
        axes[1].loglog(xs, [max(1e-8, float(r["elastic_rebound_mean_A"])) for r in sub], color=col, marker=mk, lw=1.9, label=lbl)
        axes[2].loglog(xs, [max(1e-4, float(r["tau_rms_peak_GPa"])) for r in sub], color=col, marker=mk, lw=1.9, label=lbl)

    for ax in axes:
        ax.axvline(1.0, color="#666666", ls=":", lw=1.2)
    axes[0].axhline(1.0, color="#999999", ls="--", lw=1.0)
    axes[0].set_title(r"(a) Normalized Roughness $R_q / R_{q,\mathrm{Newt}}$")
    axes[0].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$")
    axes[0].set_ylabel(r"$R_q / R_{q,\mathrm{Newt}}$")
    axes[0].legend(loc="lower left")

    axes[1].set_title(r"(b) Post-Spike Elastic Rebound Amplitude")
    axes[1].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$")
    axes[1].set_ylabel(r"Mean Elastic Rebound ($\mathrm{\AA}$)")
    axes[1].legend(loc="upper left")

    axes[2].set_title(r"(c) Peak Transient Polymeric Stress $\tau_{\mathrm{rms}}$")
    axes[2].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$")
    axes[2].set_ylabel(r"Peak $\tau_{\mathrm{rms}}$ (GPa)")
    axes[2].legend(loc="lower left")

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig2_Deborah_Phase_Diagram_2D")

    # ------------------------------------------------------------------
    # Fig 3: Constitutive Divergence (Newtonian vs Corotational vs Convected)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3), dpi=300)
    sub_1k = [r for r in const_rows if abs(float(r["energy_kev"]) - 1.0) < 1e-6 and r["suite"] == "suite3a_angle_sweep"]
    sub_2k = [r for r in const_rows if abs(float(r["energy_kev"]) - 2.0) < 1e-6 and r["suite"] == "suite3a_angle_sweep"]

    model_styles = [
        ("newtonian", "Newtonian (Orchard)", "#1f77b4", "o"),
        ("corotational_jeffreys", "Corotational Jeffreys", "#2ca02c", "^"),
        ("convected_jeffreys", "Convected Jeffreys (Oldroyd-B)", "#d62728", "s"),
    ]
    for model, lbl, col, mk in model_styles:
        s1 = sorted([r for r in sub_1k if r["rheology"] == model], key=lambda x: float(x["angle_deg"]))
        s2 = sorted([r for r in sub_2k if r["rheology"] == model], key=lambda x: float(x["angle_deg"]))
        if s1:
            axes[0].plot([float(r["angle_deg"]) for r in s1], [float(r["Rq_A"]) for r in s1],
                         color=col, marker=mk, lw=1.9, label=f"{lbl} (1 keV)")
        if s2:
            axes[0].plot([float(r["angle_deg"]) for r in s2], [float(r["Rq_A"]) for r in s2],
                         color=col, marker=mk, ls="--", lw=1.4, alpha=0.8, label=f"{lbl} (2 keV)")
            axes[1].semilogy([float(r["angle_deg"]) for r in s2], [max(1e-5, float(r["tau_rms_peak_GPa"])) for r in s2],
                             color=col, marker=mk, lw=1.9, label=lbl)
            if model != "newtonian":
                axes[2].plot([float(r["angle_deg"]) for r in s2], [float(r["N2_over_N1"]) for r in s2],
                             color=col, marker=mk, lw=1.9, label=lbl)

    sub_3b = [r for r in const_rows if r["suite"] == "suite3b_high_fluence_afm"]
    for model, lbl, col, mk in model_styles:
        s3b = [r for r in sub_3b if r["rheology"] == model]
        if s3b and model != "newtonian":
            r3 = s3b[0]
            axes[1].scatter([65.0], [max(1e-5, float(r3["tau_rms_peak_GPa"]))], color=col, marker="*", s=140, zorder=6,
                            edgecolors="black", linewidths=0.6, label=f"{lbl} (De=25, 600 ions)")
            axes[2].scatter([65.0], [float(r3["N2_over_N1"])], color=col, marker="*", s=140, zorder=6,
                            edgecolors="black", linewidths=0.6, label=f"{lbl} (De=25, 600 ions)")

    axes[0].set_title(r"(a) Oblique Roughening $R_q(\theta)$ ($\mathrm{Ar \to Si}$, $De=10$)")
    axes[0].set_xlabel("Incidence Angle (deg)")
    axes[0].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)")
    axes[0].legend(fontsize=6.8, loc="upper left")

    axes[1].set_title(r"(b) Peak Polymeric Stress $\tau_{\mathrm{rms}}(\theta)$ (2 keV)")
    axes[1].set_xlabel("Incidence Angle (deg)")
    axes[1].set_ylabel(r"Peak $\tau_{\mathrm{rms}}$ (GPa)")
    axes[1].legend(fontsize=6.8, loc="lower right")

    axes[2].axhline(0.5, color="#2ca02c", ls=":", lw=1.3, label=r"Jaumann Exact $|N_2|/N_1 = 0.5$")
    axes[2].set_title(r"(c) Normal Stress Difference Ratio $|N_2|/N_1$")
    axes[2].set_xlabel("Incidence Angle (deg)")
    axes[2].set_ylabel(r"$|N_2|_{\mathrm{rms}} / N_{1,\mathrm{rms}}$")
    axes[2].set_ylim(-0.02, 0.65)
    axes[2].legend(fontsize=6.8, loc="center left")

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig3_Constitutive_Divergence_CJ_vs_OB")

    # ------------------------------------------------------------------
    # Fig 4: Cross-Material Timescale Separation & Viscoelastic Contrast
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    # Collect 1 keV CJ runs across Ar->Si and He->Si, Cu, Fe, W
    systems_order = [("Ar", "Si"), ("He", "Si"), ("He", "Cu"), ("He", "Fe"), ("He", "W")]
    labels_sys, t_bals, t_spks, rqs_newt, rqs_cj, taus_sys = [], [], [], [], [], []
    for ion, tgt in systems_order:
        if ion == "Ar":
            cj_m = [r for r in ar_si_rows if abs(float(r["energy_kev"]) - 1.0) < 1e-6 and r["mode"] == "coupled_corot_jeffreys"]
            nw_m = [r for r in ar_si_rows if abs(float(r["energy_kev"]) - 1.0) < 1e-6 and r["mode"] == "coupled_newtonian"]
        else:
            cj_m = [r for r in cross_rows if r["ion"] == ion and r["target"] == tgt and r["rheology"] == "corotational_jeffreys"]
            nw_m = [r for r in cross_rows if r["ion"] == ion and r["target"] == tgt and r["rheology"] == "newtonian"]
        if cj_m and nw_m:
            labels_sys.append(f"{ion}->{tgt}")
            t_bals.append(float(cj_m[0]["t_ballistic_s"]) * 1e12)  # ps
            t_spks.append(float(cj_m[0]["t_spike_s"]) * 1e12)      # ps
            rqs_newt.append(float(nw_m[0]["Rq_A"]))
            rqs_cj.append(float(cj_m[0]["Rq_A"]))
            taus_sys.append(float(cj_m[0]["tau_rms_peak_GPa"]))

    x = np.arange(len(labels_sys))
    w = 0.36
    axes[0].bar(x - w/2, t_bals, width=w, color="#1f77b4", label=r"$t_{\mathrm{ballistic}}$ (ps)")
    axes[0].bar(x + w/2, t_spks, width=w, color="#ff7f0e", label=r"$t_{\mathrm{spike}}$ (ps)")
    axes[0].set_yscale("log")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels_sys)
    axes[0].set_ylabel("Characteristic Timescale (ps)")
    axes[0].set_title(r"(a) Microscopic Cascade Timescales (1 keV, $55^\circ$, 300 K)")
    axes[0].legend()

    axes[1].bar(x - w/2, rqs_newt, width=w, color="#1f77b4", label=r"$R_q$ Newtonian ($\mathrm{\AA}$)")
    axes[1].bar(x + w/2, rqs_cj, width=w, color="#d62728", label=r"$R_q$ Corot. Jeffreys ($\mathrm{\AA}$)")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels_sys)
    axes[1].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)")
    axes[1].set_title(r"(b) Surface Viscoelastic Response: Heavy $\mathrm{Ar \to Si}$ vs Light $\mathrm{He}$")
    axes[1].legend()

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig4_CrossMaterial_Timescales_and_Mechanics")

    # ------------------------------------------------------------------
    # Fig 5: 2D AFM Heightfield Maps (2 keV Ar -> Si, 65 deg high-fluence)
    # ------------------------------------------------------------------
    hf_tags = [
        ("suite3b_2keV_Ar_Si_65deg_newtonian", "Newtonian (Orchard)"),
        ("suite3b_2keV_Ar_Si_65deg_corotational_jeffreys", "Corotational Jeffreys (De=25)"),
        ("suite3b_2keV_Ar_Si_65deg_convected_jeffreys", "Convected Jeffreys / Oldroyd-B (De=25)"),
    ]
    loaded = []
    for tag, title in hf_tags:
        p = raw_dir / tag / "cumulative_surface_heightfield.txt"
        if p.exists():
            loaded.append((title, *load_heightfield_grid(p)))
    if loaded:
        fig, axes = plt.subplots(1, len(loaded), figsize=(4.5 * len(loaded), 4.0), dpi=300)
        if len(loaded) == 1:
            axes = [axes]
        vmax = max(float(np.max(np.abs(g - np.mean(g)))) for _, g, _, _ in loaded)
        vmax = max(vmax, 0.1)
        for ax, (title, g, lv, lw) in zip(axes, loaded):
            g_rel = g - np.mean(g)
            im = ax.imshow(
                g_rel.T, origin="lower", cmap="coolwarm", vmin=-vmax, vmax=vmax,
                extent=[-0.5*lv, 0.5*lv, -0.5*lw, 0.5*lw], aspect="equal",
            )
            rq = float(np.std(g))
            ax.set_title(f"{title}\n($R_q = {rq:.2f}$ A)")
            ax.set_xlabel(r"$v$ ($\mathrm{\AA}$)")
            ax.set_ylabel(r"$w$ ($\mathrm{\AA}$)")
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$)")
        fig.tight_layout()
        save_fig_dual(fig, fig_dir, "Fig5_2D_AFM_Morphology_Comparison")


def write_summary_report(
    out_root: Path,
    git_rev: str,
    total_elapsed: float,
    purity_rows: List[Dict[str, Any]],
    ar_si_rows: List[Dict[str, Any]],
    he_rows: List[Dict[str, Any]],
    de_rows: List[Dict[str, Any]],
    env_rows: List[Dict[str, Any]],
    const_rows: List[Dict[str, Any]],
    cross_rows: List[Dict[str, Any]],
) -> None:
    all_cumul = ar_si_rows + he_rows + de_rows + env_rows + const_rows + cross_rows
    n_tot = len(all_cumul)
    n_host_ok = sum(int(r["host_cons_pass"]) for r in all_cumul)
    n_he_ok = sum(int(r["he_cons_pass"]) for r in all_cumul)
    max_vol_err = max((float(r["surf_vol_err_A3"]) for r in all_cumul), default=0.0)
    n_purity_ok = sum(int(r["backscatter_clean"]) for r in purity_rows)

    lines: List[str] = [
        "# Open Transport Short Letter — 发表级算例矩阵验收报告",
        "",
        f"- **生成时间**：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"- **求解器版本**：`BCA_working` (git `{git_rev}`), Release C++20",
        f"- **总计算规模**：{n_tot} 个累积耦合单元 + {len(purity_rows)} 个单事件 2000-ion 背散射纯度基准（总耗时 {total_elapsed:.1f} s）",
        f"- **守恒与洁净度审计**：宿体质量守恒 `{n_host_ok}/{n_tot} PASS` | 氦物种守恒 `{n_he_ok}/{n_tot} PASS` | 表面体积守恒最大误差 `{max_vol_err:.2e} Å³` | 单事件 `depths.txt` 零背散射污染 `{n_purity_ok}/{len(purity_rows)} PASS`",
        "",
        "---",
        "",
        r"## Suite 1A：`Ar → Si` 低能耦合消融（$55^\circ$, 300 K, $N=400$, $\Phi = 6.25\times 10^{15}\,\mathrm{cm}^{-2}$）",
        "",
        "| E (keV) | Mode | $R_p$ (Å) | $\\Delta R_p$ (Å) | $R_N$ | Sputter $Y$ | $h_a$ (Å) | $R_q$ (Å) | $\\max|\\nabla h|$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in ar_si_rows:
        lines.append(
            f"| {float(r['energy_kev']):g} | {r['mode']} | {float(r['Rp_mean_A']):.2f} | {float(r['dRp_A']):.2f} | "
            f"{float(r['R_N']):.3f} | {float(r['sputter_yield']):.3f} | {float(r['am_thickness_A']):.2f} | "
            f"{float(r['Rq_A']):.3f} | {float(r['max_slope']):.3f} | {float(r['tau_rms_peak_GPa']):.3e} |"
        )

    lines += [
        "",
        r"## Suite 1B：`He → Si, Cu, Fe, W` 低能轻气体输运消融（$7^\circ$, 300 K, $N=300$, $\Phi = 7.32\times 10^{15}\,\mathrm{cm}^{-2}$）",
        "",
        "| Target | E (keV) | Mode | $R_p$ (Å) | $R_N$ | Sputter $Y$ | $R_q$ (Å) | He in Bubbles | He Outgassed | Net Retention |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in he_rows:
        lines.append(
            f"| {r['target']} | {float(r['energy_kev']):g} | {r['mode']} | {float(r['Rp_mean_A']):.2f} | "
            f"{float(r['R_N']):.3f} | {float(r['sputter_yield']):.3f} | {float(r['Rq_A']):.3f} | "
            f"{int(r['he_in_bubbles'])} | {int(r['he_outgassed'])} | {float(r['gas_retention_frac']):.3f} |"
        )

    lines += [
        "",
        r"## Suite 2：`1 keV Ar → Si` 2D Deborah 数相图摘要（$55^\circ$ 剖面，300 K, $N=400$）",
        "",
        "| $De_{\\mathrm{target}}$ | $t_{\\mathrm{bal}}$ (s) | $t_{\\mathrm{spike}}$ (s) | $R_q$ (Å) | $R_q/R_{q,\\mathrm{Newt}}$ | $\\max|\\nabla h|$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) | $|N_2|/N_1$ | Mean Rebound (Å) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    newt55 = [r for r in de_rows if r["rheology"] == "newtonian" and abs(float(r["angle_deg"]) - 55.0) < 1e-6]
    rq_n55 = float(newt55[0]["Rq_A"]) if newt55 else 1.0
    for r in sorted([x for x in de_rows if x["rheology"] == "corotational_jeffreys" and abs(float(x["angle_deg"]) - 55.0) < 1e-6], key=lambda z: float(z["de_target"])):
        lines.append(
            f"| {float(r['de_target']):g} | {float(r['t_ballistic_s']):.2e} | {float(r['t_spike_s']):.2e} | "
            f"{float(r['Rq_A']):.3f} | {float(r['Rq_A'])/max(1e-6, rq_n55):.3f} | {float(r['max_slope']):.3f} | "
            f"{float(r['tau_rms_peak_GPa']):.3e} | {float(r['N2_over_N1']):.3f} | {float(r['elastic_rebound_mean_A']):.3e} |"
        )

    lines += [
        "",
        r"## Suite 2B：时间包络形状敏感性检验（`1 keV Ar → Si`, $55^\circ$, $De=5$）",
        "",
        "| Envelope | $R_q$ (Å) | $\\max|\\nabla h|$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) | Mean Rebound (Å) |",
        "|---|---:|---:|---:|---:|",
    ]
    for r in env_rows:
        lines.append(
            f"| `{r['spike_envelope']}` | {float(r['Rq_A']):.3f} | {float(r['max_slope']):.3f} | "
            f"{float(r['tau_rms_peak_GPa']):.3e} | {float(r['elastic_rebound_mean_A']):.3e} |"
        )

    lines += [
        "",
        "## Suite 3：斜入射本构分化（Newtonian vs. Corotational Jeffreys vs. Convected Jeffreys）",
        "",
        "| Suite | E (keV) | Angle (°) | Rheology | $De$ | $R_q$ (Å) | $\\max|\\nabla h|$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) | $|N_2|/N_1$ | Diverged |",
        "|---|---:|---:|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in const_rows:
        lines.append(
            f"| {r['suite']} | {float(r['energy_kev']):g} | {float(r['angle_deg']):g} | {r['rheology']} | "
            f"{float(r.get('de_target') or 0.0):g} | {float(r['Rq_A']):.3f} | {float(r['max_slope']):.3f} | "
            f"{float(r['tau_rms_peak_GPa']):.3e} | {float(r['N2_over_N1']):.3f} | {int(r['stress_diverged'])} |"
        )

    lines += [
        "",
        r"## Suite 3C：跨材料 1 keV 粘弹性对比（`He → Si, Cu, Fe, W` @ $55^\circ$, 300 K）",
        "",
        "| Ion→Target | Rheology | $t_{\\mathrm{bal}}$ (s) | $t_{\\mathrm{spike}}$ (s) | $h_{\\mathrm{eff}}$ (Å) | $R_q$ (Å) | Peak $\\tau_{\\mathrm{rms}}$ (GPa) |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in cross_rows:
        lines.append(
            f"| {r['ion']}->{r['target']} | {r['rheology']} | {float(r['t_ballistic_s']):.2e} | "
            f"{float(r['t_spike_s']):.2e} | {float(r['h_eff_A']):.2f} | {float(r['Rq_A']):.3f} | {float(r['tau_rms_peak_GPa']):.3e} |"
        )

    lines += [
        "",
        "## 输出文件清单",
        "- 数据表：`csv/suite1_ablation_ar_si.csv`, `csv/suite1_ablation_he_targets.csv`, `csv/suite1_single_event_purity_audit.csv`, `csv/suite2_de_phase_diagram.csv`, `csv/suite2_envelope_sensitivity.csv`, `csv/suite3_constitutive_divergence.csv`, `csv/suite3_cross_material_viscoelastic.csv`",
        "- 发表级图表（300 DPI PNG + 矢量 PDF）：`figures/Fig1_LowEnergy_Ablation_He_Ar.{png,pdf}` 至 `figures/Fig5_2D_AFM_Morphology_Comparison.{png,pdf}`",
        "- 原始模拟轨迹与遥测：`raw_runs/<tag>/`",
    ]

    (out_root / "Publication_Matrix_Report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description="Execute Open Transport publication-grade simulation matrix")
    ap.add_argument("--exe", type=Path, default=DEFAULT_EXE)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    exe = args.exe.resolve()
    if not exe.exists():
        print(f"ERROR: executable not found: {exe}", file=sys.stderr)
        return 1

    raw_dir = OUT_ROOT / "raw_runs"
    csv_dir = OUT_ROOT / "csv"
    fig_dir = OUT_ROOT / "figures"
    raw_dir.mkdir(parents=True, exist_ok=True)
    csv_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    git_rev = get_git_commit()
    print(f"=== Open Transport Publication Matrix | git={git_rev} | workers={args.workers} ===", flush=True)

    # Build full job queue
    jobs: List[Dict[str, Any]] = []

    # Suite 1A: Ar -> Si Ablation (4 energies x 3 coupling levels = 12 cells)
    for e_kev in (0.25, 0.5, 1.0, 2.0):
        for mode, coupled, rheo, de_t in (
            ("decoupled_bca", False, "newtonian", None),
            ("coupled_newtonian", True, "newtonian", 0.0),
            ("coupled_corot_jeffreys", True, "corotational_jeffreys", 5.0),
        ):
            tag = f"suite1a_Ar_Si_{e_kev:g}keV_{mode}"
            jobs.append({
                "suite": "suite1a_ar_si", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
                "ion": "Ar", "target": "Si", "energy_kev": e_kev, "angle_deg": 55.0,
                "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                "coupled": coupled, "mode": mode, "rheology": rheo, "de_target": de_t,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
            })

    # Suite 1B: He -> Si, Cu, Fe, W Ablation (4 targets x 4 energies x 2 coupling levels = 32 cells)
    for tgt in ("Si", "Cu", "Fe", "W"):
        for e_kev in (0.1, 0.3, 0.5, 1.0):
            for mode, coupled, rheo, de_t in (
                ("decoupled_bca", False, "newtonian", None),
                ("coupled_transport", True, "corotational_jeffreys", 2.0),
            ):
                tag = f"suite1b_He_{tgt}_{e_kev:g}keV_{mode}"
                jobs.append({
                    "suite": "suite1b_he_targets", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
                    "ion": "He", "target": tgt, "energy_kev": e_kev, "angle_deg": 7.0,
                    "num_ions": 300, "flux": 1.0e16, "box_A": 64.0, "temp_K": 300.0,
                    "coupled": coupled, "mode": mode, "rheology": rheo, "de_target": de_t,
                    "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
                })

    # Suite 2A: 2D (De, theta) Phase Diagram on 1 keV Ar -> Si (3 angles x [1 Newt + 11 CJ] = 36 cells)
    de_grid = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]
    for ang in (0.0, 55.0, 70.0):
        tag_n = f"suite2a_Ar_Si_1keV_ang{int(ang)}_newtonian"
        jobs.append({
            "suite": "suite2a_de_phase", "tag": tag_n, "exe": str(exe), "work_dir": str(raw_dir / tag_n),
            "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": ang,
            "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
            "coupled": True, "mode": "newtonian", "rheology": "newtonian", "de_target": 0.0,
            "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
        })
        for de_v in de_grid:
            tag_d = f"suite2a_Ar_Si_1keV_ang{int(ang)}_De{de_v:g}"
            jobs.append({
                "suite": "suite2a_de_phase", "tag": tag_d, "exe": str(exe), "work_dir": str(raw_dir / tag_d),
                "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": ang,
                "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                "coupled": True, "mode": "corotational_jeffreys", "rheology": "corotational_jeffreys", "de_target": de_v,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
            })

    # Suite 2B: Temporal Envelope Shape Sensitivity (exp vs gauss vs step = 3 cells)
    for env_shape in ("exp", "gauss", "step"):
        tag = f"suite2b_envelope_{env_shape}"
        jobs.append({
            "suite": "suite2b_envelope", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
            "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": 55.0,
            "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
            "coupled": True, "mode": f"env_{env_shape}", "rheology": "corotational_jeffreys", "de_target": 5.0,
            "visc_beta": 0.10, "spike_envelope": env_shape, "spike_substeps": 16, "seed": 2026,
        })

    # Suite 3A: Oblique Constitutive Divergence (2 energies x 5 angles x 3 models = 30 cells)
    for e_kev in (1.0, 2.0):
        for ang in (0.0, 45.0, 55.0, 65.0, 75.0):
            for rheo in ("newtonian", "corotational_jeffreys", "convected_jeffreys"):
                tag = f"suite3a_{e_kev:g}keV_ang{int(ang)}_{rheo}"
                jobs.append({
                    "suite": "suite3a_angle_sweep", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
                    "ion": "Ar", "target": "Si", "energy_kev": e_kev, "angle_deg": ang,
                    "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                    "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 10.0,
                    "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
                })

    # Suite 3B: High-Fluence Steep-Ripple Benchmark for 2D AFM Maps (600 ions, 64x64 A, 65 deg, De=25, 3 cells)
    for rheo in ("newtonian", "corotational_jeffreys", "convected_jeffreys"):
        tag = f"suite3b_2keV_Ar_Si_65deg_{rheo}"
        jobs.append({
            "suite": "suite3b_high_fluence_afm", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
            "ion": "Ar", "target": "Si", "energy_kev": 2.0, "angle_deg": 65.0,
            "num_ions": 600, "flux": 1.0e15, "box_A": 64.0, "temp_K": 300.0,
            "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 25.0,
            "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 20, "seed": 2026,
        })

    # Suite 3C: Cross-Material 1 keV He -> Si, Cu, Fe, W @ 55 deg Newtonian vs Corotational Jeffreys (8 cells)
    for tgt in ("Si", "Cu", "Fe", "W"):
        for rheo in ("newtonian", "corotational_jeffreys"):
            tag = f"suite3c_1keV_He_{tgt}_55deg_{rheo}"
            jobs.append({
                "suite": "suite3c_cross_material", "tag": tag, "exe": str(exe), "work_dir": str(raw_dir / tag),
                "ion": "He", "target": tgt, "energy_kev": 1.0, "angle_deg": 55.0,
                "num_ions": 300, "flux": 1.0e16, "box_A": 64.0, "temp_K": 300.0,
                "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 5.0,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": 2026,
            })

    # Write manifest
    manifest = {
        "created_at": datetime.now().isoformat(),
        "git_commit": git_rev,
        "executable": str(exe),
        "total_cumulative_cells": len(jobs),
        "suites": {
            "suite1a_ar_si": 12,
            "suite1b_he_targets": 32,
            "suite2a_de_phase": 36,
            "suite2b_envelope": 3,
            "suite3a_angle_sweep": 30,
            "suite3b_high_fluence_afm": 3,
            "suite3c_cross_material": 8,
        },
    }
    (OUT_ROOT / "matrix_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # 1. Single-event purity audit (20 x 2000 ions, OpenMP multithreaded)
    print("Step 1/3: Running 20-case x 2000-ion single-event backscatter purity audit...", flush=True)
    purity_rows = run_single_event_purity_audit(exe, raw_dir, num_ions=2000)
    write_csv(csv_dir / "suite1_single_event_purity_audit.csv", purity_rows)
    print(f"  Purity audit complete: {sum(r['backscatter_clean'] for r in purity_rows)}/{len(purity_rows)} clean.", flush=True)

    # 2. Execute all cumulative jobs in parallel
    print(f"Step 2/3: Executing {len(jobs)} publication-grade cumulative cells across {args.workers} workers...", flush=True)
    results_by_tag: Dict[str, Dict[str, Any]] = {}
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(run_cumulative_job, j): j["tag"] for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            tag = futs[fut]
            res = fut.result()
            results_by_tag[tag] = res
            done += 1
            if done % 10 == 0 or done == len(jobs):
                elapsed = time.perf_counter() - t_start
                print(
                    f"  [{done:3d}/{len(jobs)}] {tag:44s} | Rq={res['Rq_A']:.3f} A | "
                    f"tau={res['tau_rms_peak_GPa']:.2e} GPa | t={elapsed:.1f}s",
                    flush=True,
                )

    ordered = [results_by_tag[j["tag"]] for j in jobs]
    ar_si_rows = [r for r in ordered if r["suite"] == "suite1a_ar_si"]
    he_rows = [r for r in ordered if r["suite"] == "suite1b_he_targets"]
    de_rows = [r for r in ordered if r["suite"] == "suite2a_de_phase"]
    env_rows = [r for r in ordered if r["suite"] == "suite2b_envelope"]
    const_rows = [r for r in ordered if r["suite"] in ("suite3a_angle_sweep", "suite3b_high_fluence_afm")]
    cross_rows = [r for r in ordered if r["suite"] == "suite3c_cross_material"]

    write_csv(csv_dir / "suite1_ablation_ar_si.csv", ar_si_rows)
    write_csv(csv_dir / "suite1_ablation_he_targets.csv", he_rows)
    write_csv(csv_dir / "suite2_de_phase_diagram.csv", de_rows)
    write_csv(csv_dir / "suite2_envelope_sensitivity.csv", env_rows)
    write_csv(csv_dir / "suite3_constitutive_divergence.csv", const_rows)
    write_csv(csv_dir / "suite3_cross_material_viscoelastic.csv", cross_rows)

    # 3. Generate publication figures & summary report
    print("Step 3/3: Generating 300-DPI PNG/PDF figures and Publication_Matrix_Report.md...", flush=True)
    generate_figures(fig_dir, raw_dir, ar_si_rows, he_rows, de_rows, env_rows, const_rows, cross_rows)
    total_elapsed = time.perf_counter() - t_start
    write_summary_report(
        OUT_ROOT, git_rev, total_elapsed, purity_rows,
        ar_si_rows, he_rows, de_rows, env_rows, const_rows, cross_rows,
    )
    print(f"ALL DONE in {total_elapsed:.1f} s! Saved to: {OUT_ROOT}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
