#!/usr/bin/env python3
"""
Configurable High-Fluence Ensemble Benchmark for Open Transport Letter
======================================================================
Runs 2 keV Ar -> Si (65 deg, 300 K) across Newtonian, Corotational Jeffreys,
and Convected Jeffreys (Oldroyd-B) closures with streaming trajectory parsing,
isolated tag-based output dirs, LPT job scheduling, lossless --log-interval
telemetry aggregation, and dynamic box/grid/seed support.

Self-contained (no external run_publication_matrix dependency).
Defaults to 40x40 nm^2 (400 A), 6.25 A (64x64) grid, 1.0e17 cm^-2
(1,600,000 ions), 1 seed, 8 workers (AMD Ryzen 9 7940HS 8C/16T).
"""

from __future__ import annotations

from array import array
from collections import deque
import argparse
import concurrent.futures
import csv
import json
import math
import os
import re
import subprocess
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_ROOT = Path(__file__).resolve().parent
DEFAULT_EXE = OUT_ROOT.parent / "build" / "Release" / "bca_simulator.exe"

ALL_MODELS = ["newtonian", "corotational_jeffreys", "convected_jeffreys"]
_MODEL_COST_ORDER = {
    "corotational_jeffreys": 0,
    "convected_jeffreys": 1,
    "newtonian": 2,
}

# Exact/standard two-sided Student-t critical values (alpha = 0.05) for small df
_T_CRIT_95_TABLE = {
    1: 12.7062,
    2: 4.3027,
    3: 3.1824,
    4: 2.7764451051977987,
    5: 2.5706,
    6: 2.4469,
    7: 2.3646,
    8: 2.3060,
    9: 2.2622,
    10: 2.2281,
}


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


def _nonempty_token_iter(path: Path) -> Iterator[List[str]]:
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip():
                yield line.split()


def parse_cumulative_outputs(work_dir: Path, num_ions: int, box_A: float, stdout: str) -> Dict[str, Any]:
    dose_path = work_dir / "cumulative_dose_evolution.txt"
    rheo_path = work_dir / "cumulative_surface_rheology.txt"
    am_path = work_dir / "cumulative_amorphous_depth.txt"

    dose_it = _nonempty_token_iter(dose_path)
    dose_header = next(dose_it, None)
    if not dose_header:
        raise RuntimeError(f"Empty dose header in {work_dir}")
    last_dose = None
    for row in dose_it:
        last_dose = row
    if last_dose is None:
        raise RuntimeError(f"No dose rows in {work_dir}")

    n_sputtered = float(last_dose[10])
    n_backscattered = float(last_dose[14])
    surf_mean_u_A = float(last_dose[16])
    rq_A = float(last_dose[17])
    rz_A = float(last_dose[18])

    rheo_it = _nonempty_token_iter(rheo_path)
    rheo_header = next(rheo_it, None)
    if not rheo_header:
        raise RuntimeError(f"Empty rheology header in {work_dir}")
    rh = {k: i for i, k in enumerate(rheo_header)}

    i_tau = rh["tau_rms_GPa"]
    i_n1 = rh["N1_rms_GPa"]
    i_n2 = rh["N2_rms_GPa"]
    i_wi = rh["max_wi"]
    i_div = rh["stress_diverged"]
    i_slope = rh["max_slope"]

    tau_peak = 0.0
    max_wi = 0.0
    stress_diverged = 0
    last_r = None
    for r in rheo_it:
        t = float(r[i_tau])
        w = float(r[i_wi])
        if t > tau_peak:
            tau_peak = t
        if w > max_wi:
            max_wi = w
        if int(float(r[i_div])) > 0:
            stress_diverged = 1
        last_r = r
    if last_r is None:
        raise RuntimeError(f"No rheology rows in {work_dir}")

    max_slope = float(last_r[i_slope])
    n1_last = float(last_r[i_n1])
    n2_last = float(last_r[i_n2])
    n2_over_n1 = (abs(n2_last) / n1_last) if n1_last > 1e-12 else 0.0

    am_thickness_A = 0.0
    if am_path.exists():
        with am_path.open("r", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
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


def _t_crit_95(n: int) -> float:
    df = n - 1
    if df <= 0:
        return 0.0
    if df in _T_CRIT_95_TABLE:
        return _T_CRIT_95_TABLE[df]
    try:
        from scipy.stats import t as _student_t  # type: ignore
        return float(_student_t.ppf(0.975, df))
    except Exception:
        return 1.959963984540054


def summarize_n(vals: Iterable[float]) -> Dict[str, float]:
    arr = np.asarray(list(vals), dtype=float)
    n = len(arr)
    if n == 0:
        return {k: 0.0 for k in ("mean", "sd", "sem", "ci95", "median", "min", "max")}
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    sem = sd / math.sqrt(n) if n > 1 else 0.0
    ci95 = _t_crit_95(n) * sem if n > 1 else 0.0
    return {
        "mean": mean,
        "sd": sd,
        "sem": sem,
        "ci95": ci95,
        "median": float(np.median(arr)),
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


def _fmt_num_tag(val: float) -> str:
    return f"{val:g}".replace(".", "p").replace("+", "")


def _fmt_fluence_tag(fluence: float) -> str:
    exp = int(math.floor(math.log10(fluence)))
    mant = fluence / (10.0 ** exp)
    if math.isclose(mant, 1.0, rel_tol=1e-3, abs_tol=1e-3):
        return f"1e{exp}"
    return f"{mant:.2g}e{exp}".replace(".", "p")


def _fmt_fluence_tex(fluence: float) -> str:
    exp = int(math.floor(math.log10(fluence)))
    mant = fluence / (10.0 ** exp)
    if math.isclose(mant, 1.0, rel_tol=1e-3, abs_tol=1e-3):
        return f"10^{{{exp}}}"
    return f"{mant:.2g}\\times 10^{{{exp}}}"


def make_checkpoints(num_ions: int, area_cm2: float, n_pts: int = 60) -> List[int]:
    target_fluence = num_ions / area_cm2
    start_ion = max(1, int(round(1.0e14 * area_cm2)))
    if start_ion >= num_ions:
        start_ion = max(1, num_ions // 1000)
    log_pts = [int(round(v)) for v in np.geomspace(start_ion, num_ions, n_pts)]
    canonical_fluences = (1e14, 3e14, 1e15, 3e15, 1e16, 2e16, 5e16, 7.5e16, target_fluence)
    canon_pts = [int(round(f * area_cm2)) for f in canonical_fluences]
    pts = sorted({c for c in (log_pts + canon_pts + [num_ions]) if 1 <= c <= num_ions})
    return pts


def extract_trajectory(
    work_dir: Path,
    rheo: str,
    area_cm2: float,
    num_ions: int,
    checkpoint_ions: List[int],
) -> Dict[str, Any]:
    dose_path = work_dir / "cumulative_dose_evolution.txt"
    rheo_path = work_dir / "cumulative_surface_rheology.txt"

    dose_it = _nonempty_token_iter(dose_path)
    rheo_it = _nonempty_token_iter(rheo_path)

    dose_header = next(dose_it, None)
    rheo_header = next(rheo_it, None)
    if not dose_header or not rheo_header:
        raise RuntimeError(f"Empty dose/rheology header in {work_dir}")

    rh = {k: i for i, k in enumerate(rheo_header)}
    i_tau = rh["tau_rms_GPa"]
    i_n1 = rh["N1_rms_GPa"]
    i_n2 = rh["N2_rms_GPa"]
    i_wi = rh["max_wi"]
    i_div = rh["stress_diverged"]
    i_slope = rh["max_slope"]

    n_rows = 0
    tau_cummax = -math.inf
    wi_cummax = -math.inf
    slope_max_all = -math.inf
    div_cumcount = 0
    ratio_cummin = 1.0
    first_div_ion = 0

    # Windowed Rq averaged over the last ~5% of ion index (invariant to --log-interval)
    win_deque: deque[Tuple[int, float]] = deque()
    win_rq_sum = 0.0
    half_ion = max(1, num_ions // 2)
    rq_tail = array("d")

    traj_pts: List[Dict[str, Any]] = []
    next_cp_i = 0
    n_cp = len(checkpoint_ions)
    last_state: Optional[Dict[str, Any]] = None

    for dr, rr in zip(dose_it, rheo_it):
        ion_idx = int(dr[0])
        n_rows += 1

        sput_val = float(dr[10]) / max(1, ion_idx)
        rn_val = float(dr[14]) / max(1, ion_idx)
        u_val = float(dr[16])
        rq_val = float(dr[17])
        rz_val = float(dr[18])

        tau_val = float(rr[i_tau])
        n1_val = float(rr[i_n1])
        n2_val = float(rr[i_n2])
        wi_val = float(rr[i_wi])
        div_val = int(float(rr[i_div]))
        slope_val = float(rr[i_slope])

        if tau_val > tau_cummax:
            tau_cummax = tau_val
        if wi_val > wi_cummax:
            wi_cummax = wi_val
        if slope_val > slope_max_all:
            slope_max_all = slope_val
        if div_val > 0 and first_div_ion == 0:
            first_div_ion = ion_idx
        div_cumcount += div_val

        if rheo == "newtonian":
            ratio_out = 0.0
        else:
            if n1_val > 1e-12:
                r = abs(n2_val) / n1_val
                if r < ratio_cummin:
                    ratio_cummin = r
            ratio_out = ratio_cummin

        if ion_idx >= half_ion:
            rq_tail.append(rq_val)
        win_deque.append((ion_idx, rq_val))
        win_lo_ion = max(1, ion_idx - max(10, ion_idx // 20))
        while len(win_deque) > 1 and win_deque[0][0] < win_lo_ion:
            _, old_rq = win_deque.popleft()
            win_rq_sum -= old_rq
        win_rq_sum += rq_val

        if next_cp_i < n_cp and ion_idx >= checkpoint_ions[next_cp_i]:
            rq_win = win_rq_sum / len(win_deque)
            while next_cp_i < n_cp and ion_idx >= checkpoint_ions[next_cp_i]:
                ion_c = checkpoint_ions[next_cp_i]
                traj_pts.append({
                    "ion": ion_c,
                    "fluence_cm2": ion_c / area_cm2,
                    "surf_mean_u_A": u_val,
                    "Rq_A": rq_val,
                    "Rq_win_mean_A": rq_win,
                    "Rz_A": rz_val,
                    "max_slope": slope_val,
                    "tau_cummax_GPa": tau_cummax,
                    "wi_cummax": wi_cummax,
                    "N2_over_N1_cummin": ratio_out,
                    "div_cumcount": div_cumcount,
                    "sputter_yield": sput_val,
                    "R_N": rn_val,
                })
                next_cp_i += 1

        last_state = {
            "surf_mean_u_A": u_val,
            "Rq_A": rq_val,
            "Rz_A": rz_val,
            "max_slope": slope_val,
            "tau_cummax_GPa": tau_cummax,
            "wi_cummax": wi_cummax,
            "N2_over_N1_cummin": ratio_out,
            "div_cumcount": div_cumcount,
            "sputter_yield": sput_val,
            "R_N": rn_val,
        }

    if n_rows == 0 or last_state is None:
        raise RuntimeError(f"No data rows found in {work_dir}")

    if next_cp_i < n_cp:
        rq_win_tail = win_rq_sum / len(win_deque)
        while next_cp_i < n_cp:
            ion_c = checkpoint_ions[next_cp_i]
            rec = {"ion": ion_c, "fluence_cm2": ion_c / area_cm2, "Rq_win_mean_A": rq_win_tail}
            rec.update(last_state)
            traj_pts.append(rec)
            next_cp_i += 1

    rq_arr = np.frombuffer(rq_tail, dtype=np.float64)
    rq_steady_mean = float(np.mean(rq_arr)) if rq_arr.size > 0 else last_state["Rq_A"]
    rq_steady_sd = float(np.std(rq_arr)) if rq_arr.size > 0 else 0.0

    return {
        "first_div_ion": first_div_ion,
        "first_div_fluence_cm2": (first_div_ion / area_cm2) if first_div_ion > 0 else 0.0,
        "total_div_events": int(div_cumcount),
        "rq_steady_mean_A": rq_steady_mean,
        "rq_steady_sd_A": rq_steady_sd,
        "max_slope_all_ions": float(slope_max_all),
        "N2_over_N1_global_min": 0.0 if rheo == "newtonian" else float(ratio_cummin),
        "trajectory": traj_pts,
    }


def _cache_matches(cached: Dict[str, Any], job: Dict[str, Any]) -> bool:
    s = cached.get("summary", {})
    return (
        str(s.get("rheology", "")) == job["rheology"]
        and int(s.get("seed", -1)) == int(job["seed"])
        and int(s.get("num_ions", -1)) == int(job["num_ions"])
        and int(s.get("log_interval", -1)) == int(job["log_interval"])
        and math.isclose(float(s.get("box_A", -1.0)), float(job["box_A"]), rel_tol=0.0, abs_tol=1e-6)
        and math.isclose(float(s.get("surface_grid_A", -1.0)), float(job["surface_grid_A"]), rel_tol=0.0, abs_tol=1e-6)
        and math.isclose(float(s.get("flux", -1.0)), float(job["flux"]), rel_tol=1e-9, abs_tol=0.0)
        and len(cached.get("trajectory", [])) == len(job["checkpoint_ions"])
    )


def run_one_job(job: Dict[str, Any]) -> Dict[str, Any]:
    exe = Path(job["exe"])
    wdir = Path(job["work_dir"])
    rheo = str(job["rheology"])
    seed = int(job["seed"])
    box_a = float(job["box_A"])
    surface_grid = float(job["surface_grid_A"])
    num_ions = int(job["num_ions"])
    flux = float(job["flux"])
    log_interval = int(job["log_interval"])
    area_cm2 = box_a * box_a * 1.0e-16
    checkpoint_ions: List[int] = job["checkpoint_ions"]
    wdir.mkdir(parents=True, exist_ok=True)

    done_marker = wdir / "job_summary.json"
    if done_marker.exists() and (wdir / "cumulative_surface_heightfield.txt").exists():
        cached = json.loads(done_marker.read_text(encoding="utf-8"))
        if _cache_matches(cached, job):
            return cached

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
        "--planar-length", f"{box_a:g}",
        "--hkl", "1,0,0",
        "--no-record-traj",
        "--ions", str(num_ions),
        "--cumulative",
        "--flux", f"{flux:g}",
        "--control-box", f"{box_a:g},{box_a:g}",
        "--seed", str(seed),
        "--no-export-ovito",
        "--evol-mode", "2",
        "--dynamic-surface",
        "--surface-grid", f"{surface_grid:g}",
        "--surface-rheology", rheo,
        "--visc-beta", "0.10",
        "--visc-de-target", "25",
        "--spike-envelope", "exp",
        "--spike-substeps", "20",
        "--log-interval", str(log_interval),
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    log_path = wdir / "stdout.log"

    t0 = time.perf_counter()
    with log_path.open("w", encoding="utf-8", errors="replace") as log_f:
        proc = subprocess.run(
            cmd,
            cwd=str(wdir),
            env=env,
            stdout=log_f,
            stderr=subprocess.STDOUT,
            check=False,
        )
    elapsed = time.perf_counter() - t0
    stdout_text = log_path.read_text(encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        raise RuntimeError(
            f"High-fluence job {rheo} seed={seed} failed (rc={proc.returncode}):\n{stdout_text[-800:]}"
        )

    base = parse_cumulative_outputs(wdir, num_ions, box_a, stdout_text)
    traj_info = extract_trajectory(wdir, rheo, area_cm2, num_ions, checkpoint_ions)
    rec: Dict[str, Any] = {
        "rheology": rheo,
        "seed": seed,
        "num_ions": num_ions,
        "log_interval": log_interval,
        "box_A": box_a,
        "surface_grid_A": surface_grid,
        "flux": flux,
        "fluence_cm2": num_ions / area_cm2,
        "elapsed_s": round(elapsed, 2),
        "ms_per_ion": round(elapsed / num_ions * 1000.0, 3),
    }
    rec.update(base)
    rec.update({k: v for k, v in traj_info.items() if k != "trajectory"})
    out_obj = {"summary": rec, "trajectory": traj_info["trajectory"]}

    tmp_marker = wdir / "job_summary.json.tmp"
    tmp_marker.write_text(json.dumps(out_obj), encoding="utf-8")
    tmp_marker.replace(done_marker)
    return out_obj


def compute_shared_plot_bounds(tags: List[str]) -> Dict[str, Any]:
    """Scan saved CSVs and heightfields across multiple tags to compute unified axes."""
    phi_lo, phi_hi = math.inf, -math.inf
    rq_max = 0.0
    tau_min, tau_max = math.inf, -math.inf
    trips_max = 0.0
    vmax_newt = 0.1
    vmax_visc = 0.05
    lv_max, lw_max = 0.0, 0.0

    for t in tags:
        csv_dir = OUT_ROOT / f"csv_hf_{t}"
        raw_dir = OUT_ROOT / f"raw_runs_hf_{t}"
        traj_csv = csv_dir / f"high_fluence_{t}_trajectories.csv"
        manifest_json = csv_dir / f"high_fluence_{t}_manifest.json"
        if not traj_csv.exists():
            continue

        n_seeds = 1
        rep_seed = 2026
        if manifest_json.exists():
            m = json.loads(manifest_json.read_text(encoding="utf-8"))
            seeds = m.get("seeds", [2026])
            n_seeds = len(seeds)
            if seeds:
                rep_seed = int(seeds[0])

        with traj_csv.open("r", encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f):
                phi = float(row["fluence_cm2"])
                phi_lo = min(phi_lo, phi)
                phi_hi = max(phi_hi, phi)
                rq_hi_cand = float(row["Rq_win_mean_A_mean"]) + (float(row["Rq_win_mean_A_sd"]) if n_seeds > 1 else 0.0)
                rq_max = max(rq_max, rq_hi_cand)
                if row["rheology"] != "newtonian":
                    t_lo_cand = max(1e-5, float(row["tau_cummax_GPa_min"]) if n_seeds > 1 else float(row["tau_cummax_GPa_median"]))
                    t_hi_cand = max(1e-5, float(row["tau_cummax_GPa_max"]) if n_seeds > 1 else float(row["tau_cummax_GPa_median"]))
                    tau_min = min(tau_min, t_lo_cand)
                    tau_max = max(tau_max, t_hi_cand)
                    if row["rheology"] == "convected_jeffreys":
                        tr_hi = float(row["div_cumcount_mean"]) + (float(row["div_cumcount_sd"]) if n_seeds > 1 else 0.0)
                        trips_max = max(trips_max, tr_hi)

        for rheo in ALL_MODELS:
            hf_path = raw_dir / f"{rheo}_seed{rep_seed}" / "cumulative_surface_heightfield.txt"
            if hf_path.exists():
                g, lv, lw = load_heightfield_grid(hf_path)
                amp = float(np.max(np.abs(g - np.mean(g))))
                lv_max = max(lv_max, lv)
                lw_max = max(lw_max, lw)
                if rheo == "newtonian":
                    vmax_newt = max(vmax_newt, amp)
                else:
                    vmax_visc = max(vmax_visc, amp)

    bounds: Dict[str, Any] = {}
    if phi_lo < phi_hi and math.isfinite(phi_lo) and math.isfinite(phi_hi):
        ratio = (phi_hi / phi_lo) ** 0.03
        bounds["xlim_phi"] = (phi_lo / ratio, phi_hi * ratio)
    if rq_max > 0.0:
        rq_top = 2.5 if (1.5 < rq_max <= 2.35) else (1.08 * rq_max)
        bounds["ylim_rq"] = (-0.04 * rq_top, rq_top)
    if math.isfinite(tau_min) and math.isfinite(tau_max) and tau_max > 0.0:
        bounds["ylim_tau"] = (max(1.0e-4, 0.35 * tau_min), max(tau_max * 4.5, tau_min * 30.0))
    if trips_max > 0.0:
        top_tr = max(2.0, float(math.ceil(trips_max * 1.08)))
        bot_tr = -top_tr * (0.02 / 0.56)
        bounds["ylim_trips"] = (bot_tr, top_tr)
    if lv_max > 0.0 and lw_max > 0.0:
        bounds["vlim_newt"] = vmax_newt
        bounds["vlim_visc"] = vmax_visc
        bounds["afm_extent"] = (-0.5 * lv_max, 0.5 * lv_max, -0.5 * lw_max, 0.5 * lw_max)
    return bounds


def generate_fig6(
    fig_dir: Path,
    fig_stem: str,
    raw_dir: Path,
    models: List[str],
    seeds: List[int],
    box_a: float,
    surface_grid: float,
    fluence_cm2: float,
    traj_stats: Dict[str, List[Dict[str, Any]]],
    model_stats: Dict[str, Dict[str, Any]],
    shared_bounds: Optional[Dict[str, Any]] = None,
) -> None:
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.6,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    n_seeds = len(seeds)
    rep_seed = seeds[0]
    phi_tex = _fmt_fluence_tex(fluence_cm2)
    styles = [
        ("newtonian", "Newtonian (Orchard)", "#1f77b4", "-"),
        ("corotational_jeffreys", "Corotational Jeffreys (De=25)", "#2ca02c", "-"),
        ("convected_jeffreys", "Convected Jeffreys / Oldroyd-B (De=25)", "#d62728", "--"),
    ]
    active_styles = [s for s in styles if s[0] in traj_stats]
    visc_styles = [s for s in active_styles if s[0] != "newtonian"]

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.2), dpi=300)

    # Top-left (a): RMS Roughness Rq(Phi)
    for rheo, lbl, col, ls in active_styles:
        pts = traj_stats[rheo]
        xs = np.array([p["fluence_cm2"] for p in pts])
        ym = np.array([p["Rq_win_mean_A_mean"] for p in pts])
        ys = np.array([p["Rq_win_mean_A_sd"] for p in pts])
        axes[0, 0].semilogx(xs, ym, color=col, ls=ls, lw=2.0, label=lbl)
        if n_seeds > 1:
            axes[0, 0].fill_between(xs, np.maximum(0.0, ym - ys), ym + ys, color=col, alpha=0.16)
    axes[0, 0].set_title(
        rf"(a) Roughness $R_q(\Phi)$ ({box_a:g}$\times${box_a:g} $\mathrm{{\AA}}$, $\Delta={surface_grid:g}\;\mathrm{{\AA}}$, $N_{{\mathrm{{seed}}}}={n_seeds}$)",
        fontsize=8.8,
    )
    axes[0, 0].set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
    axes[0, 0].set_ylabel(r"Window-Averaged $R_q$ ($\mathrm{\AA}$)")
    if shared_bounds and "xlim_phi" in shared_bounds:
        axes[0, 0].set_xlim(shared_bounds["xlim_phi"])
    if shared_bounds and "ylim_rq" in shared_bounds:
        axes[0, 0].set_ylim(shared_bounds["ylim_rq"])
    axes[0, 0].legend(loc="upper left")

    # Top-center (b): Cumulative Peak Stress tau_rms(Phi)
    if visc_styles:
        y_min_b = math.inf
        y_max_b = -math.inf
        for rheo, lbl, col, ls in visc_styles:
            pts = traj_stats[rheo]
            xs = np.array([p["fluence_cm2"] for p in pts])
            ymed = np.array([max(1e-5, p["tau_cummax_GPa_median"]) for p in pts])
            ymin = np.array([max(1e-5, p["tau_cummax_GPa_min"]) for p in pts])
            ymax = np.array([max(1e-5, p["tau_cummax_GPa_max"]) for p in pts])
            y_min_b = min(y_min_b, float(np.min(ymin if n_seeds > 1 else ymed)))
            y_max_b = max(y_max_b, float(np.max(ymax if n_seeds > 1 else ymed)))
            tag_stat = " (med., min-max)" if n_seeds > 1 else ""
            axes[0, 1].loglog(xs, ymed, color=col, ls=ls, lw=2.0, label=f"{lbl}{tag_stat}")
            if n_seeds > 1:
                axes[0, 1].fill_between(xs, ymin, ymax, color=col, alpha=0.18)

            if rheo == "convected_jeffreys":
                total_trips = int(round(model_stats[rheo]["total_div_events_mean"]))
                if total_trips > 0:
                    trip_phis: List[float] = []
                    if n_seeds == 1:
                        rheo_log = raw_dir / f"{rheo}_seed{rep_seed}" / "cumulative_surface_rheology.txt"
                        if rheo_log.exists():
                            area_cm2 = box_a * box_a * 1.0e-16
                            it = _nonempty_token_iter(rheo_log)
                            hdr = next(it, None)
                            if hdr and "stress_diverged" in hdr:
                                i_div_col = hdr.index("stress_diverged")
                                for row in it:
                                    if int(float(row[i_div_col])) > 0:
                                        trip_phis.append(int(row[0]) / area_cm2)
                    if not trip_phis:
                        div_arr = np.array([p["div_cumcount_mean"] for p in pts])
                        prev_d = 0.0
                        for idx_cp, dc in enumerate(div_arr):
                            if dc > prev_d:
                                trip_phis.append(float(xs[idx_cp]))
                            prev_d = dc
                    if trip_phis:
                        tx = np.clip(np.asarray(trip_phis, dtype=float), xs[0], xs[-1])
                        ty = 10.0 ** np.interp(np.log10(tx), np.log10(xs), np.log10(ymed))
                        axes[0, 1].plot(
                            tx, ty,
                            linestyle="None", marker="x", color="#8b0000",
                            markersize=5.8, markeredgewidth=1.5, zorder=5,
                            label=f"Oldroyd-B fuse trips (n={total_trips})",
                        )
        if shared_bounds and "xlim_phi" in shared_bounds:
            axes[0, 1].set_xlim(shared_bounds["xlim_phi"])
        if shared_bounds and "ylim_tau" in shared_bounds:
            axes[0, 1].set_ylim(shared_bounds["ylim_tau"])
        else:
            axes[0, 1].set_ylim(max(1.0e-4, 0.15 * y_min_b), max(y_max_b * 4.5, y_min_b * 30.0))
        axes[0, 1].set_title(r"(b) Running Peak Stress $\max\,\tau_{\mathrm{rms}}(\Phi)$")
        axes[0, 1].set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
        axes[0, 1].set_ylabel(r"Cumulative Peak $\tau_{\mathrm{rms}}$ (GPa)")
        axes[0, 1].legend(loc="upper left", fontsize=6.9, frameon=False)
    else:
        axes[0, 1].axis("off")

    # Top-right (c): Running Minimum |N2|/N1 and Cumulative Divergence Count
    ax_c = axes[0, 2]
    if visc_styles:
        has_ob = any(s[0] == "convected_jeffreys" for s in visc_styles)
        ax_c2 = ax_c.twinx() if has_ob else None
        for rheo, lbl, col, ls in visc_styles:
            pts = traj_stats[rheo]
            xs = np.array([p["fluence_cm2"] for p in pts])
            ym = np.array([p["N2_over_N1_cummin_mean"] for p in pts])
            ys = np.array([p["N2_over_N1_cummin_sd"] for p in pts])
            short_lbl = "Corot. Jeffreys" if rheo == "corotational_jeffreys" else "Oldroyd-B"
            ax_c.semilogx(xs, ym, color=col, ls=ls, lw=2.0, label=f"{short_lbl}: min $|N_2|/N_1$")
            if n_seeds > 1:
                ax_c.fill_between(xs, np.maximum(0.0, ym - ys), np.minimum(0.505, ym + ys), color=col, alpha=0.15)
            if rheo == "convected_jeffreys" and ax_c2 is not None:
                dm = np.array([p["div_cumcount_mean"] for p in pts])
                ds = np.array([p["div_cumcount_sd"] for p in pts])
                trip_leg = "OB trips/seed (mean±SD, R)" if n_seeds > 1 else "Oldroyd-B fuse trips (right)"
                ax_c2.semilogx(xs, dm, color="#8b0000", ls=":", lw=1.9, label=trip_leg)
                if n_seeds > 1:
                    ax_c2.fill_between(xs, np.maximum(0.0, dm - ds), dm + ds, color="#8b0000", alpha=0.12)
        ax_c.axhline(0.5, color="#2ca02c", ls=":", lw=1.1, alpha=0.65, label=r"Planar sym. ($\tau_{11}+\tau_{22}=0$)")
        if shared_bounds and "xlim_phi" in shared_bounds:
            ax_c.set_xlim(shared_bounds["xlim_phi"])
        ax_c.set_ylim(-0.02, 0.56)
        ax_c.set_title(r"(c) Normal-Stress Symmetry & Fuse Trips")
        ax_c.set_xlabel(r"Fluence $\Phi$ ($\mathrm{cm}^{-2}$)")
        ax_c.set_ylabel(r"Running Min $|N_2|/N_1$")
        lines1, labels1 = ax_c.get_legend_handles_labels()
        if ax_c2 is not None:
            ax_c2.set_ylabel("Mean Fuse Trips / Seed" if n_seeds > 1 else "Cumulative Fuse Trips (count)", color="#8b0000")
            ax_c2.tick_params(axis="y", labelcolor="#8b0000")
            ax_c2.grid(False)
            if shared_bounds and "ylim_trips" in shared_bounds:
                ax_c2.set_ylim(shared_bounds["ylim_trips"])
            lines2, labels2 = ax_c2.get_legend_handles_labels()
            lines1 += lines2
            labels1 += labels2
            leg_c = ax_c2.legend(lines1, labels1, loc="lower left", bbox_to_anchor=(0.01, 0.08), fontsize=6.4, frameon=False)
            leg_c.set_zorder(10)
        else:
            ax_c.legend(lines1, labels1, loc="lower left", bbox_to_anchor=(0.01, 0.08), fontsize=6.4, frameon=False)
    else:
        ax_c.axis("off")

    # Bottom row (d, e, f): Representative 2D AFM maps
    loaded = []
    for rheo, title, _, _ in active_styles:
        p = raw_dir / f"{rheo}_seed{rep_seed}" / "cumulative_surface_heightfield.txt"
        if p.exists():
            loaded.append((rheo, title, *load_heightfield_grid(p)))

    vmax_newt = max((float(np.max(np.abs(g - np.mean(g)))) for rheo, _, g, _, _ in loaded if rheo == "newtonian"), default=0.1)
    vmax_visc = max((float(np.max(np.abs(g - np.mean(g)))) for rheo, _, g, _, _ in loaded if rheo != "newtonian"), default=0.05)
    if shared_bounds and "vlim_newt" in shared_bounds:
        vmax_newt = max(vmax_newt, float(shared_bounds["vlim_newt"]))
    if shared_bounds and "vlim_visc" in shared_bounds:
        vmax_visc = max(vmax_visc, float(shared_bounds["vlim_visc"]))
    vmax_newt = max(vmax_newt, 1e-6)
    vmax_visc = max(vmax_visc, 1e-6)

    panel_tags = ["(d)", "(e)", "(f)"]
    for idx_p, (ax, ptag, (rheo, title, g, lv, lw)) in enumerate(zip(axes[1], panel_tags, loaded)):
        g_rel = g - np.mean(g)
        vmax_panel = vmax_newt if rheo == "newtonian" else vmax_visc
        im = ax.imshow(
            g_rel.T, origin="lower", cmap="coolwarm", vmin=-vmax_panel, vmax=vmax_panel,
            extent=[-0.5 * lv, 0.5 * lv, -0.5 * lw, 0.5 * lw], aspect="equal",
        )
        st = model_stats[rheo]
        trips = int(round(st["total_div_events_mean"]))
        total_trips_all = int(round(st["total_div_events_mean"] * n_seeds))
        div_cnt = int(st["stress_diverged_count"])
        trip_word_1 = "trip" if trips == 1 else "trips"
        trip_word_all = "trip" if total_trips_all == 1 else "trips"
        if div_cnt == 0 and trips == 0:
            div_lbl = f"div=0/{n_seeds}"
        elif n_seeds == 1:
            div_lbl = f"div={div_cnt}/1 ({trips} {trip_word_1})"
        else:
            div_lbl = f"div={div_cnt}/{n_seeds} ({total_trips_all} {trip_word_all})"
        scale_note = "" if (rheo == "newtonian" or "newtonian" not in model_stats) else f" | {vmax_newt / vmax_visc:.1f}x scale"
        rq_lbl = (
            rf"{st['rq_steady_mean_A_mean']:.4f}\;\mathrm{{\AA}}"
            if n_seeds == 1
            else rf"{st['rq_steady_mean_A_mean']:.4f}\pm{st['rq_steady_mean_A_sd']:.4f}\;\mathrm{{\AA}}"
        )
        ax.set_title(
            f"{ptag} {title} (seed={rep_seed}) @ ${phi_tex}\\;\\mathrm{{cm}}^{{-2}}$\n"
            f"(steady $R_q={rq_lbl}$ | {div_lbl}{scale_note})",
            fontsize=7.8,
        )
        ax.set_xlabel(r"$v$ ($\mathrm{\AA}$)")
        ax.set_ylabel(r"$w$ ($\mathrm{\AA}$)")
        if rheo == "newtonian" or "newtonian" not in model_stats:
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$)")
        elif idx_p == len(loaded) - 1:
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$, shared zoomed)")
    for ax in axes[1][len(loaded):]:
        ax.axis("off")

    fig.tight_layout(w_pad=2.2, h_pad=1.6)
    save_fig_dual(fig, fig_dir, fig_stem)


def main() -> int:
    ap = argparse.ArgumentParser(description="Configurable high-fluence benchmark (defaults to 40x40 nm, 6.25 A grid, 1 seed, 8 workers)")
    ap.add_argument("--exe", type=Path, default=DEFAULT_EXE)
    ap.add_argument("--box-a", type=float, default=400.0, help="Lateral box size in Angstrom (400 = 40 nm)")
    ap.add_argument("--surface-grid", type=float, default=6.25, help="Surface grid spacing in A (4.0->128, 6.25->64, 12.5->32 on 400 A)")
    ap.add_argument("--fluence", type=float, default=1.0e17, help="Target fluence in cm^-2")
    ap.add_argument("--flux", type=float, default=1.0e15, help="Flux in cm^-2 s^-1")
    ap.add_argument("--seeds", type=str, default="2026", help="Comma-separated seeds (e.g. 2026,2027,3037,4049,5059)")
    ap.add_argument("--models", type=str, default=",".join(ALL_MODELS), help="Comma-separated constitutive models")
    ap.add_argument("--workers", type=int, default=8, help="Max concurrent jobs (8 matches Ryzen 9 7940HS physical cores)")
    ap.add_argument("--log-interval", type=int, default=-1, help="Logging interval for dose/rheology files (-1=auto: 100 for N>50000 else 1)")
    ap.add_argument("--tag", type=str, default="", help="Optional output folder tag override")
    ap.add_argument("--unify-with", type=str, default="", help="Comma-separated tags whose saved CSVs/heightfields unify plot axes across figures")
    args = ap.parse_args()

    seeds = list(dict.fromkeys(int(s.strip()) for s in args.seeds.split(",") if s.strip()))
    models = list(dict.fromkeys(m.strip() for m in args.models.split(",") if m.strip()))
    if not seeds:
        raise ValueError("No valid seeds provided.")
    bad_models = [m for m in models if m not in ALL_MODELS]
    if not models or bad_models:
        raise ValueError(f"Invalid models {bad_models}; choose from {ALL_MODELS}.")

    exe = args.exe.resolve()
    box_a = float(args.box_a)
    surface_grid = float(args.surface_grid)
    flux = float(args.flux)
    area_cm2 = box_a * box_a * 1.0e-16
    num_ions = max(1, int(round(args.fluence * area_cm2)))
    actual_fluence = num_ions / area_cm2
    log_interval = (100 if num_ions > 50000 else 1) if args.log_interval < 0 else max(0, int(args.log_interval))
    checkpoint_ions = make_checkpoints(num_ions, area_cm2)

    tag = args.tag.strip() or f"box{_fmt_num_tag(box_a)}A_grid{_fmt_num_tag(surface_grid)}A_phi{_fmt_fluence_tag(actual_fluence)}"
    raw_dir = OUT_ROOT / f"raw_runs_hf_{tag}"
    csv_dir = OUT_ROOT / f"csv_hf_{tag}"
    fig_dir = OUT_ROOT / "figures"
    fig_stem = f"Fig6_HighFluence_{tag}"
    for d in (raw_dir, csv_dir, fig_dir):
        d.mkdir(parents=True, exist_ok=True)

    git_rev = get_git_commit()
    eff_workers = max(1, min(int(args.workers), len(seeds) * len(models)))
    t0 = time.perf_counter()
    print(
        f"=== High-Fluence [{tag}] | box={box_a:g} A | grid={surface_grid:g} A | "
        f"ions={num_ions:,} (Phi={actual_fluence:.3e} cm^-2) | log_interval={log_interval} | "
        f"seeds={seeds} | workers={eff_workers} | git={git_rev} ===",
        flush=True,
    )

    jobs: List[Dict[str, Any]] = []
    for rheo in models:
        for seed in seeds:
            jobs.append({
                "exe": str(exe),
                "work_dir": str(raw_dir / f"{rheo}_seed{seed}"),
                "rheology": rheo,
                "seed": seed,
                "box_A": box_a,
                "surface_grid_A": surface_grid,
                "num_ions": num_ions,
                "flux": flux,
                "log_interval": log_interval,
                "checkpoint_ions": checkpoint_ions,
            })
    # Longest-processing-time-first ordering to minimize idle tail wave
    jobs.sort(key=lambda j: (_MODEL_COST_ORDER.get(j["rheology"], 9), j["seed"]))

    results: Dict[Tuple[str, int], Dict[str, Any]] = {}
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=eff_workers) as pool:
        futs = {}
        for j in jobs:
            print(f"  [LAUNCH] {j['rheology']:22s} seed={j['seed']} -> {j['work_dir']}\\stdout.log", flush=True)
            futs[pool.submit(run_one_job, j)] = (j["rheology"], j["seed"])
        for fut in concurrent.futures.as_completed(futs):
            rheo, seed = futs[fut]
            obj = fut.result()
            results[(rheo, seed)] = obj
            done += 1
            s = obj["summary"]
            print(
                f"  [{done:2d}/{len(jobs)}] {rheo:22s} seed={seed} | t={s['elapsed_s']:7.1f}s ({s['ms_per_ion']:.2f} ms/ion) | "
                f"u={s['surf_mean_u_A']:5.1f} A | Rq={s['Rq_A']:.3f} A | tau_pk={s['tau_rms_peak_GPa']:.2e} GPa | "
                f"div={s['total_div_events']:3d} (1st@{s['first_div_fluence_cm2']:.2e}) | host_ok={s['host_cons_pass']}",
                flush=True,
            )

    all_summaries = [results[(rheo, seed)]["summary"] for rheo in models for seed in seeds]
    write_csv(csv_dir / f"high_fluence_{tag}_all_runs.csv", all_summaries)

    metrics_agg = [
        "elapsed_s", "surf_mean_u_A", "Rq_A", "rq_steady_mean_A", "Rz_A",
        "max_slope", "max_slope_all_ions", "am_thickness_A", "sputter_yield", "R_N",
        "tau_rms_peak_GPa", "N2_over_N1", "N2_over_N1_global_min", "max_wi",
        "total_div_events", "first_div_fluence_cm2", "surf_vol_err_A3",
    ]
    model_stats_list: List[Dict[str, Any]] = []
    model_stats_map: Dict[str, Dict[str, Any]] = {}
    for rheo in models:
        grp = [results[(rheo, seed)]["summary"] for seed in seeds]
        rec: Dict[str, Any] = {
            "rheology": rheo,
            "n_seeds": len(grp),
            "num_ions": num_ions,
            "log_interval": log_interval,
            "box_A": box_a,
            "surface_grid_A": surface_grid,
            "fluence_cm2": actual_fluence,
            "host_cons_pass_count": sum(int(x["host_cons_pass"]) for x in grp),
            "stress_diverged_count": sum(int(x["stress_diverged"]) for x in grp),
            "surf_vol_err_max_A3": max(float(x["surf_vol_err_A3"]) for x in grp),
        }
        for m in metrics_agg:
            st = summarize_n(float(x[m]) for x in grp)
            for k, v in st.items():
                rec[f"{m}_{k}"] = v
        model_stats_list.append(rec)
        model_stats_map[rheo] = rec
    write_csv(csv_dir / f"high_fluence_{tag}_stats.csv", model_stats_list)

    traj_rows: List[Dict[str, Any]] = []
    traj_stats_map: Dict[str, List[Dict[str, Any]]] = {}
    traj_metrics = [
        "surf_mean_u_A", "Rq_A", "Rq_win_mean_A", "Rz_A", "max_slope",
        "tau_cummax_GPa", "wi_cummax", "N2_over_N1_cummin", "div_cumcount",
        "sputter_yield", "R_N",
    ]
    for rheo in models:
        tlist: List[Dict[str, Any]] = []
        for c_idx, ion_c in enumerate(checkpoint_ions):
            pt: Dict[str, Any] = {"rheology": rheo, "ion": ion_c, "fluence_cm2": ion_c / area_cm2}
            for tm in traj_metrics:
                vals = [float(results[(rheo, seed)]["trajectory"][c_idx][tm]) for seed in seeds]
                st = summarize_n(vals)
                for k, v in st.items():
                    pt[f"{tm}_{k}"] = v
            tlist.append(pt)
            traj_rows.append(pt)
        traj_stats_map[rheo] = tlist
    write_csv(csv_dir / f"high_fluence_{tag}_trajectories.csv", traj_rows)

    total_elapsed = time.perf_counter() - t0
    manifest_git = git_rev
    if manifest_git == "unknown" and all_summaries:
        manifest_git = str(all_summaries[0].get("git_commit", "unknown") or "unknown")
    manifest = {
        "created_at": datetime.now().isoformat(),
        "tag": tag,
        "git_commit": manifest_git,
        "seeds": seeds,
        "models": models,
        "num_ions": num_ions,
        "log_interval": log_interval,
        "box_A": box_a,
        "surface_grid_A": surface_grid,
        "flux": flux,
        "fluence_cm2": actual_fluence,
        "workers": eff_workers,
        "total_runs": len(all_summaries),
        "host_cons_pass_total": sum(int(x["host_cons_pass"]) for x in all_summaries),
        "max_surf_vol_err_A3": max(float(x["surf_vol_err_A3"]) for x in all_summaries),
        "elapsed_s": round(total_elapsed, 2),
    }
    (csv_dir / f"high_fluence_{tag}_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    shared_bounds = None
    unify_tags = [t.strip() for t in args.unify_with.split(",") if t.strip()]
    if unify_tags:
        if tag not in unify_tags:
            unify_tags.append(tag)
        shared_bounds = compute_shared_plot_bounds(unify_tags)

    print(f"Generating {fig_stem}.{{png,pdf}}...", flush=True)
    generate_fig6(
        fig_dir, fig_stem, raw_dir, models, seeds,
        box_a, surface_grid, actual_fluence, traj_stats_map, model_stats_map,
        shared_bounds=shared_bounds,
    )
    print(f"ALL DONE [{tag}] in {total_elapsed:.1f} s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
