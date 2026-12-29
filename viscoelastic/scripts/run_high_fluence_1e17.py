#!/usr/bin/env python3
"""
High-Fluence (1.0e17 cm^-2) 5-Seed Ensemble Benchmark for Open Transport Letter
===============================================================================
Executes 2 keV Ar -> Si at 65 deg, 300 K, flux = 1e15 cm^-2 s^-1, 64x64 A^2 box,
N = 40,960 ions (exact fluence = 1.000e17 cm^-2) across 3 constitutive closures:
  - Newtonian (Orchard)
  - Corotational Jeffreys (Jaumann, De = 25)
  - Convected Jeffreys (Oldroyd-B, De = 25)
replicated across 5 independent random seeds [2026, 2027, 3037, 4049, 5059]
(15 simulations total). Extracts continuous fluence trajectories from 1e14 to
1e17 cm^-2, computes 5-seed ensemble statistics (mean +/- SD, Student-t 95% CI,
median, min-max), writes CSVs, and generates Fig6_HighFluence_1e17_Evolution.{png,pdf}.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_ROOT = Path(__file__).resolve().parent
DEFAULT_EXE = OUT_ROOT.parent / "build" / "Release" / "bca_simulator.exe"

SEEDS = [2026, 2027, 3037, 4049, 5059]
MODELS = ["newtonian", "corotational_jeffreys", "convected_jeffreys"]
NUM_IONS = 40960
BOX_A = 64.0
AREA_CM2 = BOX_A * BOX_A * 1.0e-16  # 4.096e-13 cm^2 -> 40960 / AREA = 1.000e17 cm^-2
# Exact two-sided Student-t critical value for df = 4 (N_seed = 5), alpha = 0.05
T_CRIT_DF4_95 = 2.7764451051977987

# Log-spaced checkpoint ions from ~1e14 cm^-2 (ion 41) up to 1.0e17 cm^-2 (ion 40960)
CHECKPOINT_IONS = sorted(set(
    [int(round(v)) for v in np.geomspace(41, NUM_IONS, 55)] + [410, 600, 1024, 2048, 4096, 10240, 20480, 30720, NUM_IONS]
))


def get_git_commit() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(OUT_ROOT.parent),
            stderr=subprocess.DEVNULL,
            text=True,
        )
        return out.strip()
    except Exception:
        return "unknown"


def write_csv(path: Path, rows: List[Dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def save_fig_dual(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def load_heightfield_grid(path: Path) -> Tuple[np.ndarray, float, float]:
    nv = nw = 0
    lv = lw = 64.0
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    data_start = 0
    for idx, ln in enumerate(lines):
        if ln.startswith("# META"):
            m_nv = re.search(r"Nv=(\d+)", ln)
            m_nw = re.search(r"Nw=(\d+)", ln)
            m_lv = re.search(r"Lv_A=([0-9.eE+-]+)", ln)
            m_lw = re.search(r"Lw_A=([0-9.eE+-]+)", ln)
            if m_nv:
                nv = int(m_nv.group(1))
            if m_nw:
                nw = int(m_nw.group(1))
            if m_lv:
                lv = float(m_lv.group(1))
            if m_lw:
                lw = float(m_lw.group(1))
        elif ln.startswith("iv "):
            data_start = idx + 1
            break
    grid = np.zeros((nv, nw), dtype=float)
    for ln in lines[data_start:]:
        parts = ln.split()
        if len(parts) >= 5:
            iv = int(parts[0])
            iw = int(parts[1])
            grid[iv, iw] = float(parts[4])
    return grid, lv, lw


def parse_cumulative_outputs(work_dir: Path, num_ions: int, box_A: float, stdout: str) -> Dict[str, Any]:
    dose_path = work_dir / "cumulative_dose_evolution.txt"
    rheo_path = work_dir / "cumulative_surface_rheology.txt"
    am_path = work_dir / "cumulative_amorphous_depth.txt"

    dose_lines = [ln.split() for ln in dose_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    last_dose = dose_lines[-1]
    n_sputtered = float(last_dose[10])
    n_backscattered = float(last_dose[14])
    surf_mean_u_A = float(last_dose[16])
    rq_A = float(last_dose[17])
    rz_A = float(last_dose[18])

    rheo_lines = [ln.split() for ln in rheo_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    rh = {k: i for i, k in enumerate(rheo_lines[0])}
    rheo_rows = rheo_lines[1:]
    last_r = rheo_rows[-1]

    i_tau = rh["tau_rms_GPa"]
    i_n1 = rh["N1_rms_GPa"]
    i_n2 = rh["N2_rms_GPa"]
    i_wi = rh["max_wi"]
    i_div = rh["stress_diverged"]
    i_slope = rh["max_slope"]

    tau_peak = max(float(r[i_tau]) for r in rheo_rows)
    max_wi = max(float(r[i_wi]) for r in rheo_rows)
    stress_diverged = int(any(int(float(r[i_div])) > 0 for r in rheo_rows))
    max_slope = float(last_r[i_slope])
    n1_last = float(last_r[i_n1])
    n2_last = float(last_r[i_n2])
    n2_over_n1 = (abs(n2_last) / n1_last) if n1_last > 1e-12 else 0.0

    am_thickness_A = 0.0
    if am_path.exists():
        for ln in am_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("# META"):
                m = re.search(r"mean_aSi_thickness_A=([0-9.eE+-]+)", ln)
                if m:
                    am_thickness_A = float(m.group(1))
                break

    host_cons_pass = 1 if ("Host Conservation" in stdout and ": PASS" in stdout) else 0
    surf_vol_err_A3 = 0.0
    m_err = re.search(r"\|err\|=([0-9.eE+-]+)\s*A\^3", stdout)
    if m_err:
        surf_vol_err_A3 = float(m_err.group(1))

    return {
        "surf_mean_u_A": surf_mean_u_A,
        "Rq_A": rq_A,
        "Rz_A": rz_A,
        "max_slope": max_slope,
        "am_thickness_A": am_thickness_A,
        "sputter_yield": n_sputtered / max(1, num_ions),
        "R_N": n_backscattered / max(1, num_ions),
        "tau_rms_peak_GPa": tau_peak,
        "N2_over_N1": n2_over_n1,
        "max_wi": max_wi,
        "stress_diverged": stress_diverged,
        "host_cons_pass": host_cons_pass,
        "surf_vol_err_A3": surf_vol_err_A3,
    }


def summarize_5(vals: Iterable[float]) -> Dict[str, float]:
    arr = np.asarray(list(vals), dtype=float)
    n = len(arr)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    sem = sd / math.sqrt(n) if n > 0 else 0.0
    ci95 = (T_CRIT_DF4_95 if n == 5 else 1.96) * sem
    return {
        "mean": mean,
        "sd": sd,
        "sem": sem,
        "ci95": ci95,
        "median": float(np.median(arr)),
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


def extract_trajectory(work_dir: Path, rheo: str) -> Dict[str, Any]:
    dose_path = work_dir / "cumulative_dose_evolution.txt"
    rheo_path = work_dir / "cumulative_surface_rheology.txt"

    dose_lines = [ln.split() for ln in dose_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    dose_rows = dose_lines[1:]

    rheo_lines = [ln.split() for ln in rheo_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    rh = {k: i for i, k in enumerate(rheo_lines[0])}
    rheo_rows = rheo_lines[1:]

    n_rows = min(len(dose_rows), len(rheo_rows))
    tau_arr = np.zeros(n_rows, dtype=float)
    n1_arr = np.zeros(n_rows, dtype=float)
    n2_arr = np.zeros(n_rows, dtype=float)
    wi_arr = np.zeros(n_rows, dtype=float)
    div_arr = np.zeros(n_rows, dtype=int)
    rq_arr = np.zeros(n_rows, dtype=float)
    rz_arr = np.zeros(n_rows, dtype=float)
    u_arr = np.zeros(n_rows, dtype=float)
    slope_arr = np.zeros(n_rows, dtype=float)
    sput_arr = np.zeros(n_rows, dtype=float)
    rn_arr = np.zeros(n_rows, dtype=float)

    i_tau = rh["tau_rms_GPa"]
    i_n1 = rh["N1_rms_GPa"]
    i_n2 = rh["N2_rms_GPa"]
    i_wi = rh["max_wi"]
    i_div = rh["stress_diverged"]
    i_slope = rh["max_slope"]

    for i in range(n_rows):
        dr = dose_rows[i]
        rr = rheo_rows[i]
        ion_idx = i + 1
        sput_arr[i] = float(dr[10]) / ion_idx
        rn_arr[i] = float(dr[14]) / ion_idx
        u_arr[i] = float(dr[16])
        rq_arr[i] = float(dr[17])
        rz_arr[i] = float(dr[18])
        tau_arr[i] = float(rr[i_tau])
        n1_arr[i] = float(rr[i_n1])
        n2_arr[i] = float(rr[i_n2])
        wi_arr[i] = float(rr[i_wi])
        div_arr[i] = int(float(rr[i_div]))
        slope_arr[i] = float(rr[i_slope])

    # Running cumulative stats
    tau_cummax = np.maximum.accumulate(tau_arr)
    wi_cummax = np.maximum.accumulate(wi_arr)
    div_cumcount = np.cumsum(div_arr)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_arr = np.where(n1_arr > 1e-12, np.abs(n2_arr) / n1_arr, np.nan)
    ratio_valid = np.where(np.isnan(ratio_arr), 1.0, ratio_arr)
    ratio_cummin = np.minimum.accumulate(ratio_valid)
    if rheo == "newtonian":
        ratio_cummin[:] = 0.0

    div_indices = np.where(div_arr > 0)[0]
    first_div_ion = int(div_indices[0] + 1) if len(div_indices) > 0 else 0
    first_div_fluence = (first_div_ion / AREA_CM2) if first_div_ion > 0 else 0.0
    total_div_events = int(div_cumcount[-1]) if n_rows > 0 else 0

    half_idx = max(0, n_rows // 2)
    rq_steady_mean = float(np.mean(rq_arr[half_idx:]))
    rq_steady_sd = float(np.std(rq_arr[half_idx:]))
    slope_max_all = float(np.max(slope_arr))

    traj_pts = []
    for ion_c in CHECKPOINT_IONS:
        idx = min(n_rows - 1, ion_c - 1)
        w_lo = max(0, idx - max(10, idx // 20))
        traj_pts.append({
            "ion": ion_c,
            "fluence_cm2": ion_c / AREA_CM2,
            "surf_mean_u_A": float(u_arr[idx]),
            "Rq_A": float(rq_arr[idx]),
            "Rq_win_mean_A": float(np.mean(rq_arr[w_lo:idx + 1])),
            "Rz_A": float(rz_arr[idx]),
            "max_slope": float(slope_arr[idx]),
            "tau_cummax_GPa": float(tau_cummax[idx]),
            "wi_cummax": float(wi_cummax[idx]),
            "N2_over_N1_cummin": float(ratio_cummin[idx]),
            "div_cumcount": int(div_cumcount[idx]),
            "sputter_yield": float(sput_arr[idx]),
            "R_N": float(rn_arr[idx]),
        })

    return {
        "first_div_ion": first_div_ion,
        "first_div_fluence_cm2": first_div_fluence,
        "total_div_events": total_div_events,
        "rq_steady_mean_A": rq_steady_mean,
        "rq_steady_sd_A": rq_steady_sd,
        "max_slope_all_ions": slope_max_all,
        "N2_over_N1_global_min": float(ratio_cummin[-1]) if n_rows > 0 else 0.0,
        "trajectory": traj_pts,
    }


def run_one_job(job: Dict[str, Any]) -> Dict[str, Any]:
    exe = Path(job["exe"])
    wdir = Path(job["work_dir"])
    rheo = job["rheology"]
    seed = int(job["seed"])
    wdir.mkdir(parents=True, exist_ok=True)

    done_marker = wdir / "job_summary.json"
    if done_marker.exists() and (wdir / "cumulative_surface_heightfield.txt").exists():
        return json.loads(done_marker.read_text(encoding="utf-8"))

    cmd = [
        str(exe),
        "--energy-kev", "2",
        "--mode", "1",
        "--angle", "65",
        "--azimuth", "22.5",
        "--temp", "300",
        "--target-z", "14",
        "--target-m", "28.085",
        "--target-rho", "2.329",
        "--target-a0", "5.431",
        "--ion-z", "18",
        "--ion-m", "39.948",
        "--planar-emission",
        "--planar-length", f"{BOX_A:g}",
        "--hkl", "1,0,0",
        "--no-record-traj",
        "--ions", str(NUM_IONS),
        "--cumulative",
        "--flux", "1e15",
        "--control-box", f"{BOX_A:g},{BOX_A:g}",
        "--seed", str(seed),
        "--no-export-ovito",
        "--evol-mode", "2",
        "--dynamic-surface",
        "--surface-grid", "4",
        "--surface-rheology", rheo,
        "--visc-beta", "0.10",
        "--visc-de-target", "25",
        "--spike-envelope", "exp",
        "--spike-substeps", "20",
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=str(wdir), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
    elapsed = time.perf_counter() - t0
    (wdir / "stdout.log").write_text(proc.stdout, encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        raise RuntimeError(f"High-fluence job {rheo} seed={seed} failed (rc={proc.returncode}):\n{proc.stdout[-800:]}")

    base = parse_cumulative_outputs(wdir, NUM_IONS, BOX_A, proc.stdout)
    traj_info = extract_trajectory(wdir, rheo)
    rec: Dict[str, Any] = {
        "rheology": rheo,
        "seed": seed,
        "num_ions": NUM_IONS,
        "box_A": BOX_A,
        "fluence_cm2": NUM_IONS / AREA_CM2,
        "elapsed_s": round(elapsed, 2),
        "ms_per_ion": round(elapsed / NUM_IONS * 1000.0, 3),
    }
    rec.update(base)
    rec.update({k: v for k, v in traj_info.items() if k != "trajectory"})
    out_obj = {"summary": rec, "trajectory": traj_info["trajectory"]}
    done_marker.write_text(json.dumps(out_obj), encoding="utf-8")
    return out_obj


def generate_fig6(
    fig_dir: Path,
    raw_dir: Path,
    all_summaries: List[Dict[str, Any]],
    traj_stats: Dict[str, List[Dict[str, Any]]],
    model_stats: Dict[str, Dict[str, Any]],
) -> None:
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.6,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.2), dpi=300)

    styles = [
        ("newtonian", "Newtonian (Orchard)", "#1f77b4", "-"),
        ("corotational_jeffreys", "Corotational Jeffreys (De=25)", "#2ca02c", "-"),
        ("convected_jeffreys", "Convected Jeffreys / Oldroyd-B (De=25)", "#d62728", "--"),
    ]

    for rheo, lbl, col, ls in styles:
        pts = traj_stats[rheo]
        xs = np.array([p["fluence_cm2"] for p in pts])
        ym = np.array([p["Rq_win_mean_A_mean"] for p in pts])
        ys = np.array([p["Rq_win_mean_A_sd"] for p in pts])
        axes[0, 0].semilogx(xs, ym, color=col, ls=ls, lw=2.0, label=lbl)
        axes[0, 0].fill_between(xs, np.maximum(0.0, ym - ys), ym + ys, color=col, alpha=0.16)
    axes[0, 0].set_ylim(-0.02, 0.55)
    axes[0, 0].set_title(r"(a) High-Fluence Roughness $R_q(\Phi)$ ($N_{\mathrm{seed}}=5$)")
    axes[0, 0].set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
    axes[0, 0].set_ylabel(r"Window-Averaged $R_q$ ($\mathrm{\AA}$)")
    axes[0, 0].legend(loc="upper left")

    y_min_b = math.inf
    y_max_b = -math.inf
    for rheo, lbl, col, ls in styles[1:]:
        pts = traj_stats[rheo]
        xs = np.array([p["fluence_cm2"] for p in pts])
        ymed = np.array([max(1e-5, p["tau_cummax_GPa_median"]) for p in pts])
        ymin = np.array([max(1e-5, p["tau_cummax_GPa_min"]) for p in pts])
        ymax = np.array([max(1e-5, p["tau_cummax_GPa_max"]) for p in pts])
        y_min_b = min(y_min_b, float(np.min(ymin)))
        y_max_b = max(y_max_b, float(np.max(ymax)))
        axes[0, 1].loglog(xs, ymed, color=col, ls=ls, lw=2.0, label=f"{lbl} (med., min-max)")
        axes[0, 1].fill_between(xs, ymin, ymax, color=col, alpha=0.18)

        if rheo == "convected_jeffreys":
            trip_phis: List[float] = []
            for seed in SEEDS:
                rheo_log = raw_dir / f"{rheo}_seed{seed}" / "cumulative_surface_rheology.txt"
                if rheo_log.exists():
                    with rheo_log.open("r", encoding="utf-8", errors="replace") as fh:
                        hdr = next(fh, "").split()
                        if "stress_diverged" in hdr:
                            idiv = hdr.index("stress_diverged")
                            for ln in fh:
                                parts = ln.split()
                                if len(parts) > idiv and int(float(parts[idiv])) > 0:
                                    trip_phis.append(int(parts[0]) / AREA_CM2)
            if trip_phis:
                tx = np.clip(np.asarray(sorted(trip_phis), dtype=float), xs[0], xs[-1])
                ty = 10.0 ** np.interp(np.log10(tx), np.log10(xs), np.log10(ymed))
                div_seed_cnt = int(model_stats[rheo]["stress_diverged_count"])
                axes[0, 1].plot(
                    tx, ty,
                    linestyle="None", marker="x", color="#8b0000",
                    markersize=5.8, markeredgewidth=1.5, zorder=5,
                    label=f"Oldroyd-B fuse trips (n={len(trip_phis)} across {div_seed_cnt}/{len(SEEDS)} seeds)",
                )
    axes[0, 1].set_ylim(max(1.0e-4, 0.25 * y_min_b), max(y_max_b * 4.5, y_min_b * 30.0))
    axes[0, 1].set_title(r"(b) Running Peak Stress $\max\,\tau_{\mathrm{rms}}(\Phi)$")
    axes[0, 1].set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
    axes[0, 1].set_ylabel(r"Cumulative Peak $\tau_{\mathrm{rms}}$ (GPa)")
    axes[0, 1].legend(loc="upper left", fontsize=6.7, frameon=False)

    ax_c = axes[0, 2]
    ax_c2 = ax_c.twinx()
    for rheo, lbl, col, ls in styles[1:]:
        pts = traj_stats[rheo]
        xs = np.array([p["fluence_cm2"] for p in pts])
        ym = np.array([p["N2_over_N1_cummin_mean"] for p in pts])
        ys = np.array([p["N2_over_N1_cummin_sd"] for p in pts])
        short_lbl = "Corot. Jeffreys" if rheo == "corotational_jeffreys" else "Oldroyd-B"
        ax_c.semilogx(xs, ym, color=col, ls=ls, lw=2.0, label=f"{short_lbl}: min $|N_2|/N_1$")
        ax_c.fill_between(xs, np.maximum(0.0, ym - ys), np.minimum(0.505, ym + ys), color=col, alpha=0.15)
        if rheo == "convected_jeffreys":
            dm = np.array([p["div_cumcount_mean"] for p in pts])
            ds = np.array([p["div_cumcount_sd"] for p in pts])
            ax_c2.semilogx(xs, dm, color="#8b0000", ls=":", lw=1.9, label="OB trips/seed (mean±SD, R)")
            ax_c2.fill_between(xs, np.maximum(0.0, dm - ds), dm + ds, color="#8b0000", alpha=0.12)
    ax_c.axhline(0.5, color="#2ca02c", ls=":", lw=1.1, alpha=0.65, label=r"Planar sym. ($\tau_{11}+\tau_{22}=0$)")
    ax_c.set_ylim(-0.02, 0.56)
    ax_c.set_title(r"(c) Normal-Stress Symmetry & Fuse Trips")
    ax_c.set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
    ax_c.set_ylabel(r"Running Min $|N_2|/N_1$")
    ax_c2.set_ylabel("Mean Fuse Trips / Seed", color="#8b0000")
    ax_c2.tick_params(axis="y", labelcolor="#8b0000")
    ax_c2.grid(False)
    lines1, labels1 = ax_c.get_legend_handles_labels()
    lines2, labels2 = ax_c2.get_legend_handles_labels()
    leg_c = ax_c2.legend(lines1 + lines2, labels1 + labels2, loc="lower left", bbox_to_anchor=(0.01, 0.08), fontsize=6.4, frameon=False)
    leg_c.set_zorder(10)

    afm_titles = [
        ("newtonian", "Newtonian (Orchard)"),
        ("corotational_jeffreys", "Corotational Jeffreys (De=25)"),
        ("convected_jeffreys", "Convected Jeffreys / Oldroyd-B (De=25)"),
    ]
    loaded = []
    for rheo, title in afm_titles:
        p = raw_dir / f"{rheo}_seed2026" / "cumulative_surface_heightfield.txt"
        if p.exists():
            loaded.append((rheo, title, *load_heightfield_grid(p)))
    vmax_newt = max((float(np.max(np.abs(g - np.mean(g)))) for rheo, _, g, _, _ in loaded if rheo == "newtonian"), default=0.1)
    vmax_visc = max((float(np.max(np.abs(g - np.mean(g)))) for rheo, _, g, _, _ in loaded if rheo != "newtonian"), default=0.05)
    vmax_newt = max(vmax_newt, 0.1)
    vmax_visc = max(vmax_visc, 0.02)
    panel_tags = ["(d)", "(e)", "(f)"]
    for idx_p, (ax, ptag, (rheo, title, g, lv, lw)) in enumerate(zip(axes[1], panel_tags, loaded)):
        g_rel = g - np.mean(g)
        vmax_panel = vmax_newt if rheo == "newtonian" else vmax_visc
        im = ax.imshow(
            g_rel.T, origin="lower", cmap="coolwarm", vmin=-vmax_panel, vmax=vmax_panel,
            extent=[-0.5 * lv, 0.5 * lv, -0.5 * lw, 0.5 * lw], aspect="equal",
        )
        st = model_stats[rheo]
        total_trips_all = int(round(st["total_div_events_mean"] * len(SEEDS)))
        div_cnt = int(st["stress_diverged_count"])
        trip_word = "trip" if total_trips_all == 1 else "trips"
        div_lbl = f"div={div_cnt}/{len(SEEDS)}" if total_trips_all == 0 else f"div={div_cnt}/{len(SEEDS)} ({total_trips_all} {trip_word})"
        scale_note = "" if rheo == "newtonian" else f" | {vmax_newt/vmax_visc:.0f}x scale"
        ax.set_title(
            f"{ptag} {title} (rep. seed=2026) @ $10^{{17}}\\;\\mathrm{{cm}}^{{-2}}$\n"
            f"(steady $R_q={st['rq_steady_mean_A_mean']:.4f}\\pm{st['rq_steady_mean_A_sd']:.4f}$ A | {div_lbl}{scale_note})",
            fontsize=7.7,
        )
        ax.set_xlabel(r"$v$ ($\mathrm{\AA}$)")
        ax.set_ylabel(r"$w$ ($\mathrm{\AA}$)")
        if rheo == "newtonian":
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$)")
        elif idx_p == len(loaded) - 1:
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$, shared zoomed)")

    fig.tight_layout(w_pad=2.2, h_pad=1.6)
    save_fig_dual(fig, fig_dir, "Fig5_HighFluence_1e17_Evolution")


def main() -> int:
    ap = argparse.ArgumentParser(description="Execute 1.0e17 cm^-2 5-seed high-fluence comparison")
    ap.add_argument("--exe", type=Path, default=DEFAULT_EXE)
    ap.add_argument("--workers", type=int, default=10)
    args = ap.parse_args()

    exe = args.exe.resolve()
    raw_dir = OUT_ROOT / "raw_runs_high_fluence_1e17"
    csv_dir = OUT_ROOT / "csv_high_fluence"
    fig_dir = OUT_ROOT / "figures"
    for d in (raw_dir, csv_dir, fig_dir):
        d.mkdir(parents=True, exist_ok=True)

    git_rev = get_git_commit()
    t0 = time.perf_counter()
    print(f"=== High-Fluence 1.0e17 cm^-2 5-Seed Study | git={git_rev} | workers={args.workers} ===", flush=True)

    jobs: List[Dict[str, Any]] = []
    for seed in SEEDS:
        for rheo in MODELS:
            jobs.append({
                "exe": str(exe),
                "work_dir": str(raw_dir / f"{rheo}_seed{seed}"),
                "rheology": rheo,
                "seed": seed,
            })

    results: Dict[Tuple[str, int], Dict[str, Any]] = {}
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(run_one_job, j): (j["rheology"], j["seed"]) for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            rheo, seed = futs[fut]
            obj = fut.result()
            results[(rheo, seed)] = obj
            done += 1
            s = obj["summary"]
            print(
                f"  [{done:2d}/{len(jobs)}] {rheo:22s} seed={seed} | t={s['elapsed_s']:5.1f}s | "
                f"u={s['surf_mean_u_A']:5.1f} A | Rq={s['Rq_A']:.3f} A | tau_pk={s['tau_rms_peak_GPa']:.2e} GPa | "
                f"div={s['total_div_events']:3d} (1st@{s['first_div_fluence_cm2']:.2e}) | host_ok={s['host_cons_pass']}",
                flush=True,
            )

    all_summaries = [results[(rheo, seed)]["summary"] for rheo in MODELS for seed in SEEDS]
    write_csv(csv_dir / "high_fluence_1e17_all_runs.csv", all_summaries)

    metrics_agg = [
        "elapsed_s", "surf_mean_u_A", "Rq_A", "rq_steady_mean_A", "Rz_A",
        "max_slope", "max_slope_all_ions", "am_thickness_A", "sputter_yield", "R_N",
        "tau_rms_peak_GPa", "N2_over_N1", "N2_over_N1_global_min", "max_wi",
        "total_div_events", "first_div_fluence_cm2", "surf_vol_err_A3",
    ]
    model_stats_list: List[Dict[str, Any]] = []
    model_stats_map: Dict[str, Dict[str, Any]] = {}
    for rheo in MODELS:
        grp = [results[(rheo, seed)]["summary"] for seed in SEEDS]
        rec: Dict[str, Any] = {
            "rheology": rheo,
            "n_seeds": len(grp),
            "num_ions": NUM_IONS,
            "fluence_cm2": NUM_IONS / AREA_CM2,
            "host_cons_pass_count": sum(int(x["host_cons_pass"]) for x in grp),
            "stress_diverged_count": sum(int(x["stress_diverged"]) for x in grp),
            "surf_vol_err_max_A3": max(float(x["surf_vol_err_A3"]) for x in grp),
        }
        for m in metrics_agg:
            st = summarize_5(float(x[m]) for x in grp)
            for k, v in st.items():
                rec[f"{m}_{k}"] = v
        model_stats_list.append(rec)
        model_stats_map[rheo] = rec
    write_csv(csv_dir / "high_fluence_1e17_stats.csv", model_stats_list)

    traj_rows: List[Dict[str, Any]] = []
    traj_stats_map: Dict[str, List[Dict[str, Any]]] = {}
    traj_metrics = [
        "surf_mean_u_A", "Rq_A", "Rq_win_mean_A", "Rz_A", "max_slope",
        "tau_cummax_GPa", "wi_cummax", "N2_over_N1_cummin", "div_cumcount",
        "sputter_yield", "R_N",
    ]
    for rheo in MODELS:
        tlist: List[Dict[str, Any]] = []
        for c_idx, ion_c in enumerate(CHECKPOINT_IONS):
            pt: Dict[str, Any] = {"rheology": rheo, "ion": ion_c, "fluence_cm2": ion_c / AREA_CM2}
            for tm in traj_metrics:
                vals = [float(results[(rheo, seed)]["trajectory"][c_idx][tm]) for seed in SEEDS]
                st = summarize_5(vals)
                for k, v in st.items():
                    pt[f"{tm}_{k}"] = v
            tlist.append(pt)
            traj_rows.append(pt)
        traj_stats_map[rheo] = tlist
    write_csv(csv_dir / "high_fluence_1e17_trajectories.csv", traj_rows)

    total_elapsed = time.perf_counter() - t0
    manifest = {
        "created_at": datetime.now().isoformat(),
        "git_commit": git_rev,
        "seeds": SEEDS,
        "models": MODELS,
        "num_ions": NUM_IONS,
        "box_A": BOX_A,
        "fluence_cm2": NUM_IONS / AREA_CM2,
        "total_runs": len(all_summaries),
        "host_cons_pass_total": sum(int(x["host_cons_pass"]) for x in all_summaries),
        "max_surf_vol_err_A3": max(float(x["surf_vol_err_A3"]) for x in all_summaries),
        "elapsed_s": round(total_elapsed, 2),
    }
    (csv_dir / "high_fluence_1e17_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print("Generating Fig6_HighFluence_1e17_Evolution.{png,pdf}...", flush=True)
    generate_fig6(fig_dir, raw_dir, all_summaries, traj_stats_map, model_stats_map)
    print(f"ALL HIGH-FLUENCE 1e17 WORK DONE in {total_elapsed:.1f} s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
