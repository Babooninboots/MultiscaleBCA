#!/usr/bin/env python3
"""
10-Seed Ensemble & Uncertainty Quantification Runner for Open Transport Letter
==============================================================================
Reuses existing seed=2026 baseline results in csv/ + raw_runs/, executes 9
additional independent random seeds across all 124 cumulative cells (1,116 new
cumulative runs -> 1,240 total) and all 20 x 2000-ion single-event purity
baselines (180 new runs -> 200 total), computes comprehensive 10-seed ensemble
statistics (mean, sample SD, SEM, Student-t 95% CI, median, IQR, min, max, and
paired seed-by-seed contrasts), regenerates Figs 1-5 with uncertainty bars/bands,
and updates Publication_Matrix_Report.md.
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
from typing import Any, Dict, Iterable, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_publication_matrix import (
    DEFAULT_EXE,
    IONS,
    OUT_ROOT,
    TARGETS,
    get_git_commit,
    load_heightfield_grid,
    run_cumulative_job,
    save_fig_dual,
    write_csv,
)

# 1 baseline seed (already completed) + 9 additional well-separated independent seeds
BASELINE_SEED = 2026
EXTRA_SEEDS = [2027, 3037, 4049, 5059, 6067, 7079, 8087, 9091, 10099]
ALL_SEEDS = [BASELINE_SEED] + EXTRA_SEEDS

# Exact two-sided Student-t critical value for df = 9 (N_seed = 10), alpha = 0.05
T_CRIT_DF9_95 = 2.2621571627409915

SINGLE_AUDIT_CASES: List[Tuple[str, str, float, float]] = [
    ("Ar", "Si", 0.25, 55.0), ("Ar", "Si", 0.5, 55.0), ("Ar", "Si", 1.0, 55.0), ("Ar", "Si", 2.0, 55.0),
    ("He", "Si", 0.1, 7.0), ("He", "Si", 0.3, 7.0), ("He", "Si", 0.5, 7.0), ("He", "Si", 1.0, 7.0), ("He", "Si", 1.5, 7.0), ("He", "Si", 2.0, 7.0),
    ("He", "Cu", 0.1, 7.0), ("He", "Cu", 0.3, 7.0), ("He", "Cu", 0.5, 7.0), ("He", "Cu", 1.0, 7.0), ("He", "Cu", 1.5, 7.0), ("He", "Cu", 2.0, 7.0),
    ("He", "Fe", 0.1, 7.0), ("He", "Fe", 0.3, 7.0), ("He", "Fe", 0.5, 7.0), ("He", "Fe", 1.0, 7.0), ("He", "Fe", 1.5, 7.0), ("He", "Fe", 2.0, 7.0),
    ("He", "W",  0.1, 7.0), ("He", "W",  0.3, 7.0), ("He", "W",  0.5, 7.0), ("He", "W",  1.0, 7.0), ("He", "W",  1.5, 7.0), ("He", "W",  2.0, 7.0),
]

NUMERIC_CUMUL_METRICS = [
    "Rp_mean_A", "dRp_A", "R_N", "sputter_yield", "surf_mean_u_A",
    "Rq_A", "Rz_A", "max_slope", "am_thickness_A", "am_swelling_A3",
    "he_in_bubbles", "he_outgassed", "he_trap_mutations", "he_loop_punches",
    "gas_retention_frac", "outgas_of_implanted_frac",
    "t_ballistic_s", "t_spike_s", "dt_flux_s", "De_spike", "De_flux",
    "h_eff_A", "eta0_Pa_s", "eta_eff_mean_Pa_s", "eta_eff_ratio",
    "tau_rms_peak_GPa", "tau_rms_mean_GPa", "N1_rms_peak_GPa", "N2_rms_peak_GPa",
    "N2_over_N1", "elastic_rebound_mean_A", "elastic_rebound_peak_A",
    "max_wi", "surf_vol_err_A3",
]


def build_cumulative_jobs_for_seed(exe: Path, raw_seed_dir: Path, seed: int) -> List[Dict[str, Any]]:
    """Construct the exact 124-cell publication matrix for a given random seed."""
    jobs: List[Dict[str, Any]] = []

    # Suite 1A: Ar -> Si Ablation (12 cells)
    for e_kev in (0.25, 0.5, 1.0, 2.0):
        for mode, coupled, rheo, de_t in (
            ("decoupled_bca", False, "newtonian", None),
            ("coupled_newtonian", True, "newtonian", 0.0),
            ("coupled_corot_jeffreys", True, "corotational_jeffreys", 5.0),
        ):
            tag = f"suite1a_Ar_Si_{e_kev:g}keV_{mode}"
            jobs.append({
                "suite": "suite1a_ar_si", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
                "ion": "Ar", "target": "Si", "energy_kev": e_kev, "angle_deg": 55.0,
                "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                "coupled": coupled, "mode": mode, "rheology": rheo, "de_target": de_t,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
            })

    # Suite 1B: He -> Si, Cu, Fe, W Ablation (48 cells: 0.1-2.0 keV)
    for tgt in ("Si", "Cu", "Fe", "W"):
        for e_kev in (0.1, 0.3, 0.5, 1.0, 1.5, 2.0):
            for mode, coupled, rheo, de_t in (
                ("decoupled_bca", False, "newtonian", None),
                ("coupled_transport", True, "corotational_jeffreys", 2.0),
            ):
                tag = f"suite1b_He_{tgt}_{e_kev:g}keV_{mode}"
                jobs.append({
                    "suite": "suite1b_he_targets", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
                    "ion": "He", "target": tgt, "energy_kev": e_kev, "angle_deg": 7.0,
                    "num_ions": 300, "flux": 1.0e16, "box_A": 64.0, "temp_K": 300.0,
                    "coupled": coupled, "mode": mode, "rheology": rheo, "de_target": de_t,
                    "visc_amorph_only": bool(coupled),
                    "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
                })

    # Suite 2A: 2D (De, theta) Phase Diagram on 1 keV Ar -> Si (36 cells)
    de_grid = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]
    for ang in (0.0, 55.0, 70.0):
        tag_n = f"suite2a_Ar_Si_1keV_ang{int(ang)}_newtonian"
        jobs.append({
            "suite": "suite2a_de_phase", "tag": tag_n, "exe": str(exe), "work_dir": str(raw_seed_dir / tag_n),
            "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": ang,
            "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
            "coupled": True, "mode": "newtonian", "rheology": "newtonian", "de_target": 0.0,
            "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
        })
        for de_v in de_grid:
            tag_d = f"suite2a_Ar_Si_1keV_ang{int(ang)}_De{de_v:g}"
            jobs.append({
                "suite": "suite2a_de_phase", "tag": tag_d, "exe": str(exe), "work_dir": str(raw_seed_dir / tag_d),
                "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": ang,
                "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                "coupled": True, "mode": "corotational_jeffreys", "rheology": "corotational_jeffreys", "de_target": de_v,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
            })

    # Suite 2B: Temporal Envelope Shape Sensitivity (3 cells)
    for env_shape in ("exp", "gauss", "step"):
        tag = f"suite2b_envelope_{env_shape}"
        jobs.append({
            "suite": "suite2b_envelope", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
            "ion": "Ar", "target": "Si", "energy_kev": 1.0, "angle_deg": 55.0,
            "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
            "coupled": True, "mode": f"env_{env_shape}", "rheology": "corotational_jeffreys", "de_target": 5.0,
            "visc_beta": 0.10, "spike_envelope": env_shape, "spike_substeps": 16, "seed": seed,
        })

    # Suite 3A: Oblique Constitutive Divergence (30 cells)
    for e_kev in (1.0, 2.0):
        for ang in (0.0, 45.0, 55.0, 65.0, 75.0):
            for rheo in ("newtonian", "corotational_jeffreys", "convected_jeffreys"):
                tag = f"suite3a_{e_kev:g}keV_ang{int(ang)}_{rheo}"
                jobs.append({
                    "suite": "suite3a_angle_sweep", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
                    "ion": "Ar", "target": "Si", "energy_kev": e_kev, "angle_deg": ang,
                    "num_ions": 400, "flux": 1.0e15, "box_A": 80.0, "temp_K": 300.0,
                    "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 10.0,
                    "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
                })

    # Suite 3B: High-Fluence Steep-Ripple Benchmark (3 cells, N=4096 -> Phi=1.00e16 cm^-2)
    for rheo in ("newtonian", "corotational_jeffreys", "convected_jeffreys"):
        tag = f"suite3b_2keV_Ar_Si_65deg_{rheo}"
        jobs.append({
            "suite": "suite3b_high_fluence_afm", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
            "ion": "Ar", "target": "Si", "energy_kev": 2.0, "angle_deg": 65.0,
            "num_ions": 4096, "flux": 1.0e15, "box_A": 64.0, "temp_K": 300.0,
            "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 25.0,
            "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 20, "seed": seed,
        })

    # Suite 3C: Cross-Material 1 keV He -> Si, Cu, Fe, W @ 55 deg (8 cells, G2 phase-gated)
    for tgt in ("Si", "Cu", "Fe", "W"):
        for rheo in ("newtonian", "corotational_jeffreys"):
            tag = f"suite3c_1keV_He_{tgt}_55deg_{rheo}"
            jobs.append({
                "suite": "suite3c_cross_material", "tag": tag, "exe": str(exe), "work_dir": str(raw_seed_dir / tag),
                "ion": "He", "target": tgt, "energy_kev": 1.0, "angle_deg": 55.0,
                "num_ions": 300, "flux": 1.0e16, "box_A": 64.0, "temp_K": 300.0,
                "coupled": True, "mode": rheo, "rheology": rheo, "de_target": 5.0,
                "visc_amorph_only": True,
                "visc_beta": 0.10, "spike_envelope": "exp", "spike_substeps": 16, "seed": seed,
            })

    return jobs


def run_single_event_job(job: Dict[str, Any]) -> Dict[str, Any]:
    exe = Path(job["exe"])
    wdir = Path(job["work_dir"])
    wdir.mkdir(parents=True, exist_ok=True)
    ion = job["ion"]
    target = job["target"]
    e_kev = float(job["energy_kev"])
    ang = float(job["angle_deg"])
    num_ions = int(job["num_ions"])
    seed = int(job["seed"])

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
        "--seed", str(seed),
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    proc = subprocess.run(cmd, cwd=str(wdir), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Single audit {job['tag']} seed={seed} failed:\n{proc.stdout[-500:]}")
    depths_path = wdir / "depths.txt"
    depths = [float(x) for x in depths_path.read_text(encoding="utf-8").splitlines() if x.strip()]
    arr = np.array(depths, dtype=float) if depths else np.array([], dtype=float)
    n_imp = len(depths)
    n_bs = max(0, num_ions - n_imp)
    min_d = float(np.min(arr)) if n_imp > 0 else 0.0
    return {
        "tag": job["tag"],
        "seed": seed,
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
    }


def _coerce_row_types(r: Dict[str, Any]) -> Dict[str, Any]:
    int_keys = {
        "num_ions", "spike_substeps", "seed", "host_cons_pass", "he_cons_pass",
        "n_implanted", "n_backscattered", "vacancies_end", "interstitials_end",
        "he_in_bubbles", "he_outgassed", "he_trap_mutations", "he_loop_punches",
        "stress_diverged", "implanted", "backscattered", "backscatter_clean",
    }
    bool_keys = {"coupled", "visc_amorph_only"}
    str_keys = {"suite", "tag", "ion", "target", "mode", "rheology", "spike_envelope"}
    out: Dict[str, Any] = {}
    for k, v in r.items():
        if k in str_keys:
            out[k] = str(v)
        elif k in bool_keys:
            out[k] = (v is True) or (str(v).strip().lower() == "true")
        elif k in int_keys:
            out[k] = int(float(v)) if v not in (None, "") else 0
        else:
            if v in (None, ""):
                out[k] = None
            else:
                out[k] = float(v)
    return out


def load_baseline_seed_2026(csv_dir: Path) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    cumul_files = [
        "suite1_ablation_ar_si.csv",
        "suite1_ablation_he_targets.csv",
        "suite2_de_phase_diagram.csv",
        "suite2_envelope_sensitivity.csv",
        "suite3_constitutive_divergence.csv",
        "suite3_cross_material_viscoelastic.csv",
    ]
    cumul: List[Dict[str, Any]] = []
    for fn in cumul_files:
        p = csv_dir / fn
        with p.open("r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                r = _coerce_row_types(row)
                r["seed"] = BASELINE_SEED
                cumul.append(r)

    purity: List[Dict[str, Any]] = []
    p_pur = csv_dir / "suite1_single_event_purity_audit.csv"
    with p_pur.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            r = _coerce_row_types(row)
            r["seed"] = BASELINE_SEED
            purity.append(r)

    return cumul, purity


def summarize_array(vals: Iterable[float]) -> Dict[str, float]:
    arr = np.asarray(list(vals), dtype=float)
    n = len(arr)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    sem = sd / math.sqrt(n) if n > 0 else 0.0
    # Student-t 95% CI (for n=10, df=9; fallback 1.96 otherwise)
    t_crit = T_CRIT_DF9_95 if n == 10 else 1.96
    ci95 = t_crit * sem
    return {
        "mean": mean,
        "sd": sd,
        "sem": sem,
        "ci95": ci95,
        "median": float(np.median(arr)),
        "q25": float(np.percentile(arr, 25)),
        "q75": float(np.percentile(arr, 75)),
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


def aggregate_cumulative_rows(all_rows: List[Dict[str, Any]], tag_order: List[str]) -> List[Dict[str, Any]]:
    by_tag: Dict[str, List[Dict[str, Any]]] = {}
    for r in all_rows:
        by_tag.setdefault(r["tag"], []).append(r)

    # Index Newtonian baseline Rq per (angle, seed) for Suite 2A paired ratio
    newt_rq_2a: Dict[Tuple[float, int], float] = {}
    for r in all_rows:
        if r["suite"] == "suite2a_de_phase" and r["rheology"] == "newtonian":
            newt_rq_2a[(float(r["angle_deg"]), int(r["seed"]))] = float(r["Rq_A"])

    # Index decoupled BCA retention per (target, energy, seed) for Suite 1B paired drop
    dec_ret_1b: Dict[Tuple[str, float, int], float] = {}
    for r in all_rows:
        if r["suite"] == "suite1b_he_targets" and r["mode"] == "decoupled_bca":
            dec_ret_1b[(r["target"], float(r["energy_kev"]), int(r["seed"]))] = float(r["gas_retention_frac"])

    # Index Newtonian Rq per (energy, seed) for Suite 1A paired CJ reduction
    newt_rq_1a: Dict[Tuple[float, int], float] = {}
    for r in all_rows:
        if r["suite"] == "suite1a_ar_si" and r["mode"] == "coupled_newtonian":
            newt_rq_1a[(float(r["energy_kev"]), int(r["seed"]))] = float(r["Rq_A"])

    stats_rows: List[Dict[str, Any]] = []
    meta_keys = [
        "suite", "tag", "ion", "target", "energy_kev", "angle_deg", "num_ions",
        "flux", "box_A", "temp_K", "coupled", "mode", "rheology", "de_target",
        "visc_beta", "spike_envelope", "spike_substeps", "fluence_cm2",
    ]

    for tag in tag_order:
        grp = sorted(by_tag[tag], key=lambda x: int(x["seed"]))
        first = grp[0]
        rec: Dict[str, Any] = {k: first.get(k) for k in meta_keys}
        rec["n_seeds"] = len(grp)
        rec["host_cons_pass_count"] = sum(int(x["host_cons_pass"]) for x in grp)
        rec["he_cons_pass_count"] = sum(int(x["he_cons_pass"]) for x in grp)
        rec["stress_diverged_count"] = sum(int(x["stress_diverged"]) for x in grp)
        rec["surf_vol_err_max_A3"] = max(float(x["surf_vol_err_A3"]) for x in grp)

        for m in NUMERIC_CUMUL_METRICS:
            s = summarize_array(float(x[m]) for x in grp)
            rec[f"{m}_mean"] = s["mean"]
            rec[f"{m}_sd"] = s["sd"]
            rec[f"{m}_sem"] = s["sem"]
            rec[f"{m}_ci95"] = s["ci95"]
            rec[f"{m}_median"] = s["median"]
            rec[f"{m}_q25"] = s["q25"]
            rec[f"{m}_q75"] = s["q75"]
            rec[f"{m}_min"] = s["min"]
            rec[f"{m}_max"] = s["max"]

        # Paired Suite 2A Rq / Rq_Newt
        if first["suite"] == "suite2a_de_phase":
            ang = float(first["angle_deg"])
            ratios = [
                float(x["Rq_A"]) / max(1e-6, newt_rq_2a.get((ang, int(x["seed"])), 1.0))
                for x in grp
            ]
            sr = summarize_array(ratios)
            for k, v in sr.items():
                rec[f"Rq_over_Newt_{k}"] = v

        # Paired Suite 1B retention drop (Decoupled - Coupled)
        if first["suite"] == "suite1b_he_targets":
            tgt = first["target"]
            ek = float(first["energy_kev"])
            drops = [
                dec_ret_1b.get((tgt, ek, int(x["seed"])), float(x["gas_retention_frac"])) - float(x["gas_retention_frac"])
                for x in grp
            ]
            sd_drop = summarize_array(drops)
            for k, v in sd_drop.items():
                rec[f"ret_drop_vs_bca_{k}"] = v

        # Paired Suite 1A Rq fractional change vs Newtonian
        if first["suite"] == "suite1a_ar_si":
            ek = float(first["energy_kev"])
            ratios1a = [
                float(x["Rq_A"]) / max(1e-6, newt_rq_1a.get((ek, int(x["seed"])), 1.0))
                for x in grp
            ]
            sr1 = summarize_array(ratios1a)
            for k, v in sr1.items():
                rec[f"Rq_over_Newt_{k}"] = v

        stats_rows.append(rec)

    return stats_rows


def aggregate_purity_rows(all_purity: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    by_tag: Dict[str, List[Dict[str, Any]]] = {}
    order: List[str] = []
    for r in all_purity:
        t = r["tag"]
        if t not in by_tag:
            order.append(t)
        by_tag.setdefault(t, []).append(r)

    out: List[Dict[str, Any]] = []
    for t in order:
        grp = sorted(by_tag[t], key=lambda x: int(x["seed"]))
        first = grp[0]
        rec: Dict[str, Any] = {
            "tag": t,
            "ion": first["ion"],
            "target": first["target"],
            "energy_kev": first["energy_kev"],
            "angle_deg": first["angle_deg"],
            "num_ions_per_seed": first["num_ions"],
            "n_seeds": len(grp),
            "total_ions": sum(int(x["num_ions"]) for x in grp),
            "backscatter_clean_count": sum(int(x["backscatter_clean"]) for x in grp),
            "min_depth_global_A": min(float(x["min_depth_A"]) for x in grp),
        }
        for m in ("R_N", "Rp_A", "dRp_A"):
            s = summarize_array(float(x[m]) for x in grp)
            rec[f"{m}_mean"] = s["mean"]
            rec[f"{m}_sd"] = s["sd"]
            rec[f"{m}_ci95"] = s["ci95"]
            rec[f"{m}_min"] = s["min"]
            rec[f"{m}_max"] = s["max"]
        out.append(rec)
    return out


def generate_ensemble_figures(
    fig_dir: Path,
    raw_dir_seed0: Path,
    stats_rows: List[Dict[str, Any]],
    all_cumul_rows: List[Dict[str, Any]],
) -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    ar_si = [r for r in stats_rows if r["suite"] == "suite1a_ar_si"]
    he_rows = [r for r in stats_rows if r["suite"] == "suite1b_he_targets"]
    de_rows = [r for r in stats_rows if r["suite"] == "suite2a_de_phase"]
    const_rows = [r for r in stats_rows if r["suite"] in ("suite3a_angle_sweep", "suite3b_high_fluence_afm")]
    cross_rows = [r for r in stats_rows if r["suite"] == "suite3c_cross_material"]

    # ------------------------------------------------------------------
    # Fig 1: Low-Energy Ablation with 10-seed Mean +/- 1 SD error bars
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), dpi=300)

    energies_ar = sorted(set(float(r["energy_kev"]) for r in ar_si))
    styles_ar = [
        ("decoupled_bca", "Pure BCA (Decoupled)", "#555555", "s", "--"),
        ("coupled_newtonian", "Coupled: Orchard Newtonian", "#1f77b4", "o", "-"),
        ("coupled_corot_jeffreys", "Coupled: Corotational Jeffreys (De=5)", "#d62728", "^", "-"),
    ]
    for mode, lbl, col, mk, ls in styles_ar:
        xs, y_rp, e_rp, y_rq, e_rq = [], [], [], [], []
        for e in energies_ar:
            hit = [r for r in ar_si if abs(float(r["energy_kev"]) - e) < 1e-9 and r["mode"] == mode]
            if hit:
                xs.append(e)
                y_rp.append(float(hit[0]["Rp_mean_A_mean"]))
                e_rp.append(float(hit[0]["Rp_mean_A_sd"]))
                y_rq.append(float(hit[0]["Rq_A_mean"]))
                e_rq.append(float(hit[0]["Rq_A_sd"]))
        axes[0, 0].errorbar(xs, y_rp, yerr=e_rp, color=col, marker=mk, ls=ls, lw=1.8, capsize=3.0, label=lbl)
        axes[0, 1].errorbar(xs, y_rq, yerr=e_rq, color=col, marker=mk, ls=ls, lw=1.8, capsize=3.0, label=lbl)

    axes[0, 0].set_title(r"(a) $\mathrm{Ar \to Si}$ ($55^\circ$, 300 K): Projected Range $R_p$ ($N_{\mathrm{seed}}=10$)")
    axes[0, 0].set_xlabel("Incident Energy (keV)")
    axes[0, 0].set_ylabel(r"Mean Projected Range $R_p$ ($\mathrm{\AA}$)")
    axes[0, 0].legend(loc="upper left")

    axes[0, 1].set_title(r"(b) $\mathrm{Ar \to Si}$ ($55^\circ$, 300 K): RMS Roughness $R_q$ ($\mathrm{mean \pm 1\,SD}$)")
    axes[0, 1].set_xlabel("Incident Energy (keV)")
    axes[0, 1].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)")
    axes[0, 1].set_ylim(-0.008, 0.152)
    axes[0, 1].legend(loc="lower left", bbox_to_anchor=(0.02, 0.09), framealpha=0.92)

    # Panel (c): He -> Cu Surface-Rheology & Phase-Gating Ablation + Spurious Win I Stress Inset
    ax_c = axes[1, 0]
    ablation_csv = OUT_ROOT / "csv_ensemble" / "stats_fig1d2_he_ablation.csv"
    if ablation_csv.exists():
        with ablation_csv.open("r", encoding="utf-8", newline="") as f:
            cu_ab = sorted([r for r in csv.DictReader(f) if r["target"] == "Cu"], key=lambda x: float(x["energy_kev"]))
        xs_cu = np.array([float(r["energy_kev"]) for r in cu_ab])
        def _clip_err(y, s):
            return np.vstack([np.minimum(y, s), s])

        y_bca = np.array([float(r["bca_mean"]) for r in cu_ab]); s_bca = np.array([float(r["bca_sd"]) for r in cu_ab])
        y_g1  = np.array([float(r["g1_diff_bub_mean"]) for r in cu_ab]); s_g1  = np.array([float(r["g1_diff_bub_sd"]) for r in cu_ab])
        y_g2  = np.array([float(r["g2_phase_gated_mean"]) for r in cu_ab]); s_g2  = np.array([float(r["g2_phase_gated_sd"]) for r in cu_ab])
        y_fl  = np.array([float(r["full_coupled_mean"]) for r in cu_ab]); s_fl  = np.array([float(r["full_coupled_sd"]) for r in cu_ab])

        ax_c.errorbar(xs_cu, y_bca, yerr=_clip_err(y_bca, s_bca), color="#555555", ls="--", marker="s", ms=4.5, lw=1.4, capsize=2.5, label=r"Pure BCA ($1-R_N$)")
        ax_c.errorbar(xs_cu - 0.018, y_g1, yerr=_clip_err(y_g1, s_g1), color="#1f77b4", ls="-", marker="o", ms=4.8, lw=1.7, capsize=2.6, label="G1: Diff. + Bubbles (No Dyn. Surf.)")
        ax_c.errorbar(xs_cu, y_g2, yerr=_clip_err(y_g2, s_g2), color="#2ca02c", ls="-.", marker="^", ms=5.2, lw=1.8, capsize=2.6, label="G2: Phase-Gated (Ret.)")
        ax_c.errorbar(xs_cu + 0.018, y_fl, yerr=_clip_err(y_fl, s_fl), color="#d62728", ls=":", marker="D", ms=4.4, lw=1.8, capsize=2.6, label=r"Full Ungated (Win I CJ $De=2$)")

        ax_c.set_ylim(-0.04, 1.10)
        ax_c.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax_c.set_xlim(0.0, 2.12)
        ax_c.legend(loc="upper left", fontsize=6.4, framealpha=0.93, borderpad=0.30, labelspacing=0.26)

        # Inset in bottom-right empty area (x=1.06-2.07 keV, y=0.09-0.45): spurious Win I stress spike on burst
        rh_full_p = OUT_ROOT / "raw_runs_fig1d2_ablation" / "seed_7079" / "fig1d2_full_ungated_He_Cu_0.5keV" / "cumulative_surface_rheology.txt"
        rh_g2_p   = OUT_ROOT / "raw_runs_fig1d2_ablation" / "seed_7079" / "fig1d2_phase_gated_visc_He_Cu_0.5keV" / "cumulative_surface_rheology.txt"
        if rh_full_p.exists() and rh_g2_p.exists():
            rf_rows = [ln.split() for ln in rh_full_p.read_text(errors="replace").splitlines()[1:] if ln.strip()]
            rg_rows = [ln.split() for ln in rh_g2_p.read_text(errors="replace").splitlines()[1:] if ln.strip()]
            ions_w = np.array([int(r[0]) for r in rf_rows[270:291]])
            tau_fl = np.array([float(r[12]) for r in rf_rows[270:291]])
            tau_g2 = np.array([float(r[12]) for r in rg_rows[270:291]])

            ax_in = ax_c.inset_axes([0.50, 0.11, 0.475, 0.285])
            ax_in.set_facecolor("white")
            ax_in.patch.set_alpha(0.96)
            ax_in.axvline(275, color="#666666", ls=":", lw=1.0)
            ax_in.plot(ions_w, tau_fl, color="#d62728", lw=1.5, marker=".", ms=3.2, label="Full Ungated")
            ax_in.plot(ions_w, tau_g2, color="#2ca02c", ls="--", lw=1.6, label=r"G2 ($\tau_{\mathrm{rms}}\equiv 0$)")
            ax_in.text(274.6, 1.80, "Burst\n(Ion 275)", ha="right", va="center", fontsize=6.0, color="#444444")
            ax_in.text(278.0, 2.74, "2.58 GPa\n(Ion 278)", ha="center", va="bottom", fontsize=6.0, color="#b91c1c", fontweight="bold")
            ax_in.set_title("0.5 keV Cu: Spurious Win I Stress", fontsize=7.0, pad=2.5)
            ax_in.set_xlabel("Ion #", fontsize=6.8, labelpad=1.0)
            ax_in.set_ylabel(r"$\tau_{\mathrm{rms}}$ (GPa)", fontsize=6.8, labelpad=1.5)
            ax_in.set_xlim(270.5, 291.5)
            ax_in.set_ylim(-0.22, 3.65)
            ax_in.set_xticks([272, 276, 280, 284, 288])
            ax_in.set_yticks([0.0, 1.0, 2.0, 3.0])
            ax_in.tick_params(labelsize=6.4, length=2.4, pad=1.6)
            ax_in.grid(True, alpha=0.22, lw=0.5)
            ax_in.legend(loc="upper right", fontsize=5.8, framealpha=0.92, handlelength=1.4, borderpad=0.28, labelspacing=0.25)

    ax_c.set_title(r"(c) $\mathrm{He \to Cu}$ ($7^\circ$, 300 K): Phase-Gating Ablation")
    ax_c.set_xlabel("Incident Energy (keV)")
    ax_c.set_ylabel("Retained Fraction of Incident Beam")

    # Panel (d): He -> Si, Cu, Fe, W Phase-Gated Net Beam Retention
    tgt_colors = {"Si": "#1f77b4", "Cu": "#ff7f0e", "Fe": "#2ca02c", "W": "#9467bd"}
    for tgt in ("Si", "Cu", "Fe", "W"):
        col = tgt_colors[tgt]
        dec = sorted([r for r in he_rows if r["target"] == tgt and r["mode"] == "decoupled_bca"], key=lambda x: float(x["energy_kev"]))
        cpl = sorted([r for r in he_rows if r["target"] == tgt and r["mode"] == "coupled_transport"], key=lambda x: float(x["energy_kev"]))
        if dec:
            axes[1, 1].errorbar(
                [float(r["energy_kev"]) for r in dec],
                [float(r["gas_retention_frac_mean"]) for r in dec],
                yerr=[float(r["gas_retention_frac_sd"]) for r in dec],
                color=col, ls="--", marker="s", ms=4.5, alpha=0.65, lw=1.3, capsize=2.5, label=f"He->{tgt} Pure BCA ($1-R_N$)",
            )
        if cpl:
            ret_y = np.array([float(r["gas_retention_frac_mean"]) for r in cpl])
            ret_sd = np.array([float(r["gas_retention_frac_sd"]) for r in cpl])
            axes[1, 1].errorbar(
                [float(r["energy_kev"]) for r in cpl],
                ret_y,
                yerr=np.vstack([np.minimum(ret_y, ret_sd), ret_sd]),
                color=col, ls="-", marker="o", ms=5.2, lw=1.9, capsize=2.8, label=f"He->{tgt} Phase-Gated (Ret.)",
            )

    axes[1, 1].set_title(r"(d) $\mathrm{He \to Si, Cu, Fe, W}$: Phase-Gated Retention ($\mathrm{mean \pm 1\,SD}$)")
    axes[1, 1].set_xlabel("Incident Energy (keV)")
    axes[1, 1].set_ylabel("Retained Fraction of Incident Beam")
    axes[1, 1].set_xlim(0.0, 2.12)
    axes[1, 1].set_ylim(-0.04, 1.10)
    axes[1, 1].set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axes[1, 1].legend(ncol=2, fontsize=6.1, loc="upper left", framealpha=0.92, columnspacing=0.9, handletextpad=0.5, borderpad=0.30, labelspacing=0.26)

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig1_LowEnergy_Ablation_He_Ar")

    # ------------------------------------------------------------------
    # Fig 2: 2D Deborah Phase Diagram (10-seed: Mean+/-SD & Median/IQR)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.75), dpi=300)
    cj_de = [r for r in de_rows if r["rheology"] == "corotational_jeffreys"]
    angles_de = sorted(set(float(r["angle_deg"]) for r in cj_de))

    ang_styles = {
        0.0: ("#1f77b4", "o", r"$\theta = 0^\circ$ (Normal)"),
        55.0: ("#d62728", "^", r"$\theta = 55^\circ$ (Oblique Ripple)"),
        70.0: ("#2ca02c", "s", r"$\theta = 70^\circ$ (High-angle)"),
    }
    for ang in angles_de:
        col, mk, lbl = ang_styles.get(ang, ("#333", "o", f"{ang} deg"))
        sub = sorted([r for r in cj_de if abs(float(r["angle_deg"]) - ang) < 1e-6], key=lambda x: float(x["de_target"]))
        xs = np.array([float(r["de_target"]) for r in sub])

        # Panel (a): Matched-seed Rq/Rq_Newt mean +/- 1 SD
        y0 = np.array([float(r["Rq_over_Newt_mean"]) for r in sub])
        s0 = np.array([float(r["Rq_over_Newt_sd"]) for r in sub])
        axes[0].semilogx(xs, y0, color=col, marker=mk, ms=5.5, lw=2.0, label=lbl)
        axes[0].fill_between(xs, np.maximum(0.0, y0 - s0), y0 + s0, color=col, alpha=0.15)

        # Panel (b): Elastic rebound mean +/- 1 SD (tight CV 3-9%, strictly > 0)
        y1 = np.array([max(1e-8, float(r["elastic_rebound_mean_A_mean"])) for r in sub])
        s1 = np.array([float(r["elastic_rebound_mean_A_sd"]) for r in sub])
        axes[1].loglog(xs, y1, color=col, marker=mk, ms=5.5, lw=2.0, label=lbl)
        axes[1].fill_between(xs, np.maximum(1e-8, y1 - s1), y1 + s1, color=col, alpha=0.15)

        # Panel (c): Peak polymeric stress median & IQR (matches Fig. 3b; no negative log bounds)
        y2 = np.array([max(1e-4, float(r["tau_rms_peak_GPa_median"])) for r in sub])
        q25 = np.array([max(1e-4, float(r["tau_rms_peak_GPa_q25"])) for r in sub])
        q75 = np.array([max(1e-4, float(r["tau_rms_peak_GPa_q75"])) for r in sub])
        axes[2].loglog(xs, y2, color=col, marker=mk, ms=5.5, lw=2.0, label=lbl)
        axes[2].fill_between(xs, q25, q75, color=col, alpha=0.16)

    for ax in axes:
        ax.axvline(1.0, color="#666666", ls=":", lw=1.3)
        ax.tick_params(axis="both", which="major", labelsize=10.5)
        ax.tick_params(axis="both", which="minor", labelsize=9.0)
    axes[0].axhline(1.0, color="#999999", ls="--", lw=1.1)
    axes[0].set_title(r"(a) Matched-Seed $R_q / R_{q,\mathrm{Newt}}$ ($\mathrm{mean \pm 1\,SD}$)", fontsize=12.0, pad=8)
    axes[0].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$", fontsize=11.5)
    axes[0].set_ylabel(r"$R_q / R_{q,\mathrm{Newt}}$", fontsize=11.5)

    axes[1].set_title(r"(b) Post-Spike Elastic Rebound ($\mathrm{mean \pm 1\,SD}$)", fontsize=12.0, pad=8)
    axes[1].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$", fontsize=11.5)
    axes[1].set_ylabel(r"Mean Elastic Rebound ($\mathrm{\AA}$)", fontsize=11.5)

    axes[2].set_title(r"(c) Peak Transient Stress $\tau_{\mathrm{rms}}$ (median & IQR)", fontsize=12.0, pad=8)
    axes[2].set_xlabel(r"Deborah Number $De = \lambda_1 / t_{\mathrm{spike}}$", fontsize=11.5)
    axes[2].set_ylabel(r"Peak $\tau_{\mathrm{rms}}$ (GPa)", fontsize=11.5)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="upper center", ncol=3,
        bbox_to_anchor=(0.5, 1.005),
        fontsize=11.0, frameon=True, framealpha=0.95,
        columnspacing=1.8, handlelength=2.4,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.90])
    save_fig_dual(fig, fig_dir, "Fig2_Deborah_Phase_Diagram_2D")

    # ------------------------------------------------------------------
    # Fig 3: Constitutive Equivalence (De=10) & Symmetry-Breaking Boxplot Inset (1x2)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.75), dpi=300)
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
            axes[0].errorbar(
                [float(r["angle_deg"]) for r in s1],
                [float(r["Rq_A_mean"]) for r in s1],
                yerr=[float(r["Rq_A_sd"]) for r in s1],
                color=col, marker=mk, ms=5.8, lw=2.0, capsize=3.0, label=f"{lbl} (1 keV)",
            )
        if s2:
            axes[0].errorbar(
                [float(r["angle_deg"]) for r in s2],
                [float(r["Rq_A_mean"]) for r in s2],
                yerr=[float(r["Rq_A_sd"]) for r in s2],
                color=col, marker=mk, ms=5.2, ls="--", lw=1.6, alpha=0.85, capsize=2.6, label=f"{lbl} (2 keV)",
            )
            if model != "newtonian":
                xs2 = np.array([float(r["angle_deg"]) for r in s2])
                ym = np.array([max(1e-5, float(r["tau_rms_peak_GPa_median"])) for r in s2])
                y_lo = np.maximum(0.0, ym - np.array([max(1e-5, float(r["tau_rms_peak_GPa_q25"])) for r in s2]))
                y_hi = np.maximum(0.0, np.array([max(1e-5, float(r["tau_rms_peak_GPa_q75"])) for r in s2]) - ym)
                x_jit = xs2 - 0.6 if model == "corotational_jeffreys" else xs2 + 0.6
                axes[1].errorbar(
                    x_jit, ym, yerr=[y_lo, y_hi], color=col, marker=mk, ms=6.0, lw=2.1, capsize=3.2,
                    label=f"{lbl} ($De=10, N=400$; med., IQR)",
                )

    axes[0].set_title(r"(a) Oblique Roughening $R_q(\theta)$ ($De=10, N=400$, mean $\pm$ 1 SD)", fontsize=10.8, pad=8)
    axes[0].set_xlabel("Incidence Angle (deg)", fontsize=10.8)
    axes[0].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)", fontsize=10.8)
    axes[0].tick_params(axis="both", labelsize=9.8)
    axes[0].legend(fontsize=8.0, loc="upper left", framealpha=0.92, handlelength=2.2)

    axes[1].set_yscale("log")
    axes[1].set_ylim(8e-3, 0.75)
    axes[1].set_title(r"(b) Low-$Wi$ Stress $\tau_{\mathrm{rms}}(\theta)$ (2 keV) & $\Phi=10^{16}\;\mathrm{cm}^{-2}$ Symmetry Inset", fontsize=10.4, pad=8)
    axes[1].set_xlabel("Incidence Angle (deg)", fontsize=10.8)
    axes[1].set_ylabel(r"Peak $\tau_{\mathrm{rms}}$ (GPa, median & IQR)", fontsize=10.8)
    axes[1].tick_params(axis="both", labelsize=9.8)
    axes[1].legend(fontsize=8.0, loc="lower right", framealpha=0.92, handlelength=2.0)

    # Upper-left inset in Panel (b): 10-seed Suite 3B (N=4096, Phi=1.00e16 cm^-2, De=25) min |N2|/N1 boxplot + points
    sym_csv = OUT_ROOT / "csv_ensemble" / "suite3b_4096_symmetry.csv"
    if sym_csv.exists():
        sym_rows = list(csv.DictReader(sym_csv.open("r", encoding="utf-8", newline="")))
        cj_sub = [r for r in sym_rows if r["rheology"] == "corotational_jeffreys"]
        ob_sub = [r for r in sym_rows if r["rheology"] == "convected_jeffreys"]
        cj_vals = np.array([float(r["min_n2_over_n1"]) for r in cj_sub], dtype=float)
        ob_vals = np.array([float(r["min_n2_over_n1"]) for r in ob_sub], dtype=float)
        cj_trips = sum(int(r["total_div_trips"]) for r in cj_sub)
        ob_trips = sum(int(r["total_div_trips"]) for r in ob_sub)

        ax_in = axes[1].inset_axes([0.11, 0.52, 0.48, 0.42])
        ax_in.set_facecolor("white")
        ax_in.patch.set_alpha(0.96)
        ax_in.axhline(0.5, color="#555555", ls=":", lw=1.0, alpha=0.85)

        bp = ax_in.boxplot(
            [cj_vals, ob_vals],
            positions=[0.0, 1.0],
            widths=0.38,
            whis=(0, 100),
            patch_artist=True,
            showfliers=False,
            showmeans=True,
            medianprops=dict(color="black", lw=1.7),
            meanprops=dict(marker="D", markerfacecolor="white", markeredgecolor="black", markersize=4.6, markeredgewidth=1.0, zorder=8),
            whiskerprops=dict(color="#444444", lw=1.1),
            capprops=dict(color="#444444", lw=1.1),
        )
        for patch, fc, ec in zip(bp["boxes"], ["#d4f0d4", "#fbd5d5"], ["#2ca02c", "#d62728"]):
            patch.set_facecolor(fc)
            patch.set_edgecolor(ec)
            patch.set_linewidth(1.3)
            patch.set_alpha(0.85)

        jitter = np.linspace(-0.11, 0.11, len(cj_vals))
        ax_in.scatter(
            0.0 + jitter, np.sort(cj_vals),
            color="#2ca02c", marker="^", s=24, alpha=0.88, edgecolors="white", linewidths=0.35, zorder=5,
        )
        ax_in.scatter(
            1.0 + jitter, np.sort(ob_vals),
            color="#d62728", marker="s", s=22, alpha=0.88, edgecolors="white", linewidths=0.35, zorder=5,
        )

        ax_in.text(
            0.0, 0.435,
            f"Mean: $0.500 \\pm 0.000$\n({cj_trips}/10 trips)",
            ha="center", va="top", fontsize=6.4, color="#1b6e1b", fontweight="semibold",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#f2fbf2", edgecolor="#2ca02c", lw=0.7, alpha=0.94),
            zorder=7,
        )
        ax_in.text(
            1.0, 0.150,
            f"Mean: ${ob_vals.mean():.3f} \\pm {ob_vals.std(ddof=1):.3f}$\n({ob_trips}/10 trips)",
            ha="center", va="top", fontsize=6.4, color="#9e1b1b", fontweight="semibold",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#fff5f5", edgecolor="#d62728", lw=0.7, alpha=0.94),
            zorder=7,
        )
        # Compact boxplot anatomy key in the empty lower-left space below CJ
        ax_in.text(
            -0.48, 0.045,
            "Box: IQR (Q1–Q3)\nBar: Median | $\\diamond$: Mean\nWhiskers: Min–Max\nMarkers: 10 seeds",
            ha="left", va="bottom", fontsize=5.9, color="#333333", linespacing=1.22,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#fafafa", edgecolor="#bbbbbb", lw=0.65, alpha=0.94),
            zorder=7,
        )

        ax_in.set_xticks([0.0, 1.0])
        ax_in.set_xticklabels(["Corot. Jeffreys", "Oldroyd-B"], fontsize=7.6)
        ax_in.set_xlim(-0.55, 1.55)
        ax_in.set_ylim(0.02, 0.555)
        ax_in.set_yticks([0.1, 0.2, 0.3, 0.4, 0.5])
        ax_in.set_ylabel(r"Min $|N_2|/N_1$", fontsize=7.8, labelpad=2.0)
        ax_in.set_title(r"$\Phi=10^{16}\;\mathrm{cm}^{-2}$ ($65^\circ, De=25, N=4096$)", fontsize=7.6, pad=3.0)
        ax_in.tick_params(axis="both", labelsize=7.3, length=2.5, pad=1.8)
        ax_in.grid(True, axis="y", alpha=0.25, lw=0.5)

    fig.tight_layout(w_pad=2.0)
    save_fig_dual(fig, fig_dir, "Fig3_Constitutive_Divergence_CJ_vs_OB")

    # ------------------------------------------------------------------
    # Fig 4: Cross-Material Timescales & Viscoelastic Contrast (+/- 1 SD)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=300)
    systems_order = [("Ar", "Si"), ("He", "Si"), ("He", "Cu"), ("He", "Fe"), ("He", "W")]
    labels_sys, t_bals, t_bals_sd, t_spks, t_spks_sd = [], [], [], [], []
    rqs_newt, rqs_newt_sd, rqs_cj, rqs_cj_sd = [], [], [], []
    for ion, tgt in systems_order:
        if ion == "Ar":
            cj_m = [r for r in ar_si if abs(float(r["energy_kev"]) - 1.0) < 1e-6 and r["mode"] == "coupled_corot_jeffreys"]
            nw_m = [r for r in ar_si if abs(float(r["energy_kev"]) - 1.0) < 1e-6 and r["mode"] == "coupled_newtonian"]
        else:
            cj_m = [r for r in cross_rows if r["ion"] == ion and r["target"] == tgt and r["rheology"] == "corotational_jeffreys"]
            nw_m = [r for r in cross_rows if r["ion"] == ion and r["target"] == tgt and r["rheology"] == "newtonian"]
        if cj_m and nw_m:
            labels_sys.append(f"{ion}\u2192{tgt}")
            t_bals.append(float(cj_m[0]["t_ballistic_s_mean"]) * 1e12)
            t_bals_sd.append(float(cj_m[0]["t_ballistic_s_sd"]) * 1e12)
            t_spks.append(float(cj_m[0]["t_spike_s_mean"]) * 1e12)
            t_spks_sd.append(float(cj_m[0]["t_spike_s_sd"]) * 1e12)
            rqs_newt.append(float(nw_m[0]["Rq_A_mean"]))
            rqs_newt_sd.append(float(nw_m[0]["Rq_A_sd"]))
            rqs_cj.append(float(cj_m[0]["Rq_A_mean"]))
            rqs_cj_sd.append(float(cj_m[0]["Rq_A_sd"]))

    x = np.arange(len(labels_sys))
    w = 0.36
    axes[0].bar(x - w/2, t_bals, yerr=t_bals_sd, capsize=3.0, width=w, color="#1f77b4", label=r"$t_{\mathrm{ballistic}}$ (ps)")
    axes[0].bar(x + w/2, t_spks, yerr=t_spks_sd, capsize=3.0, width=w, color="#ff7f0e", label=r"$t_{\mathrm{spike}}$ (ps)")
    axes[0].set_yscale("log")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels_sys, fontsize=10.0)
    axes[0].set_ylabel("Characteristic Timescale (ps)", fontsize=10.5)
    axes[0].set_title(r"(a) Cascade Timescales (1 keV, $55^\circ$, $N_{\mathrm{seed}}=10$)", fontsize=11.0)
    axes[0].legend(fontsize=9.0)

    axes[1].bar(x - w/2, rqs_newt, yerr=rqs_newt_sd, capsize=3.0, width=w, color="#1f77b4", label=r"$R_q$ Phase-Gated Newt. ($\mathrm{\AA}$)")
    axes[1].bar(x + w/2, rqs_cj, yerr=rqs_cj_sd, capsize=3.0, width=w, color="#d62728", label=r"$R_q$ Phase-Gated CJ, G2 ($\mathrm{\AA}$)")
    axes[1].axvline(1.5, color="#666666", ls="--", lw=1.0, alpha=0.8)
    axes[1].text(0.5, 0.148, "Covalent Si\n(VE active)", ha="center", va="top", fontsize=8.0, color="#333333")
    axes[1].text(3.35, 0.194, "Crystalline metals\n(VE gated off, $\\tau_{\\mathrm{rms}} \\equiv 0$)", ha="center", va="top", fontsize=8.0, color="#333333")
    axes[1].set_ylim(0.0, 0.205)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels_sys, fontsize=10.0)
    axes[1].set_ylabel(r"RMS Roughness $R_q$ ($\mathrm{\AA}$)", fontsize=10.5)
    axes[1].set_title(r"(b) Phase-Gated Surface Response ($\mathrm{mean \pm 1\,SD}$, $N_{\mathrm{seed}}=10$)", fontsize=11.0)
    axes[1].legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    save_fig_dual(fig, fig_dir, "Fig4_CrossMaterial_Timescales_and_Mechanics")

    # ------------------------------------------------------------------
    # Fig 5: 2D AFM Heightfield Maps (Seed 2026 + 10-Seed Ensemble Stats)
    # ------------------------------------------------------------------
    stats_by_tag = {r["tag"]: r for r in stats_rows}
    hf_tags = [
        ("suite3b_2keV_Ar_Si_65deg_newtonian", "Newtonian (Orchard)"),
        ("suite3b_2keV_Ar_Si_65deg_corotational_jeffreys", "Corotational Jeffreys (De=25)"),
        ("suite3b_2keV_Ar_Si_65deg_convected_jeffreys", "Convected Jeffreys / Oldroyd-B (De=25)"),
    ]
    loaded = []
    for tag, title in hf_tags:
        p = raw_dir_seed0 / tag / "cumulative_surface_heightfield.txt"
        if p.exists():
            loaded.append((tag, title, *load_heightfield_grid(p)))
    if loaded:
        fig, axes = plt.subplots(1, len(loaded), figsize=(4.7 * len(loaded), 4.2), dpi=300)
        if len(loaded) == 1:
            axes = [axes]
        vmax = max(float(np.max(np.abs(g - np.mean(g)))) for _, _, g, _, _ in loaded)
        vmax = max(vmax, 0.1)
        for ax, (tag, title, g, lv, lw) in zip(axes, loaded):
            g_rel = g - np.mean(g)
            im = ax.imshow(
                g_rel.T, origin="lower", cmap="coolwarm", vmin=-vmax, vmax=vmax,
                extent=[-0.5*lv, 0.5*lv, -0.5*lw, 0.5*lw], aspect="equal",
            )
            rq_rep = float(np.std(g))
            st = stats_by_tag.get(tag)
            if st:
                ax.set_title(
                    f"{title}\n"
                    f"(seed 2026: $R_q={rq_rep:.3f}$ A | 10-seed: ${st['Rq_A_mean']:.3f}\\pm{st['Rq_A_sd']:.3f}$ A)",
                    fontsize=8.6,
                )
            else:
                ax.set_title(f"{title}\n($R_q = {rq_rep:.3f}$ A)")
            ax.set_xlabel(r"$v$ ($\mathrm{\AA}$)")
            ax.set_ylabel(r"$w$ ($\mathrm{\AA}$)")
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(r"$h - \langle h \rangle$ ($\mathrm{\AA}$)")
        fig.tight_layout()
        save_fig_dual(fig, fig_dir, "Fig5_2D_AFM_Morphology_Comparison")


def write_ensemble_matrix_report(
    out_root: Path,
    git_rev: str,
    total_elapsed: float,
    stats_cumul: List[Dict[str, Any]],
    stats_purity: List[Dict[str, Any]],
) -> None:
    n_cells = len(stats_cumul)
    n_runs = sum(int(r["n_seeds"]) for r in stats_cumul)
    n_host_ok = sum(int(r["host_cons_pass_count"]) for r in stats_cumul)
    n_he_ok = sum(int(r["he_cons_pass_count"]) for r in stats_cumul)
    max_vol_err = max((float(r["surf_vol_err_max_A3"]) for r in stats_cumul), default=0.0)
    n_pur_runs = sum(int(r["n_seeds"]) for r in stats_purity)
    n_pur_ok = sum(int(r["backscatter_clean_count"]) for r in stats_purity)

    ar_si = [r for r in stats_cumul if r["suite"] == "suite1a_ar_si"]
    he_rows = [r for r in stats_cumul if r["suite"] == "suite1b_he_targets"]
    de_rows = [r for r in stats_cumul if r["suite"] == "suite2a_de_phase"]
    env_rows = [r for r in stats_cumul if r["suite"] == "suite2b_envelope"]
    const_rows = [r for r in stats_cumul if r["suite"] in ("suite3a_angle_sweep", "suite3b_high_fluence_afm")]
    cross_rows = [r for r in stats_cumul if r["suite"] == "suite3c_cross_material"]

    lines: List[str] = [
        "# Open Transport Short Letter — 10-Seed 发表级算例矩阵与不确定度统计报告",
        "",
        f"- **生成时间**：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"- **求解器版本**：`BCA_working` (git `{git_rev}`), Release C++20",
        f"- **随机种子系综（$N_{{\\mathrm{{seed}}}} = 10$）**：`{ALL_SEEDS}`",
        f"- **总计算规模**：{n_cells} 组工况 × 10 独立种子 = **{n_runs}** 个累积耦合算例 + {len(stats_purity)} × 10 = **{n_pur_runs}** 个单事件 2000-ion 基准（共 {sum(int(r['total_ions']) for r in stats_purity):,} 离子；新增 9 种子耗时 {total_elapsed:.1f} s）",
        f"- **守恒与洁净度审计**：宿体质量守恒 `{n_host_ok}/{n_runs} PASS` | 氦物种守恒 `{n_he_ok}/{n_runs} PASS` | 表面体积守恒全局最大误差 `{max_vol_err:.2e} Å³` | 单事件 `depths.txt` 零背散射污染 `{n_pur_ok}/{n_pur_runs} PASS`",
        f"- **统计口径**：所有均值与离散度均为 10 组独立种子统计量：`mean ± SD`（样本标准差 `ddof=1`），95% 置信区间基于双侧 Student-$t$ 分布（$\\nu = 9, t_{{0.975,9}} = 2.262$）；高偏态应力分布同步给出中位数与 `[min, max]` 及发散触发率。",
        "",
        "---",
        "",
        r"## Suite 1A：`Ar → Si` 低能耦合消融（$55^\circ$, 300 K, $N=400$, $N_{\mathrm{seed}}=10$）",
        "",
        "| E (keV) | Mode | $R_p$ (Å) | $R_N$ | Sputter $Y$ | $h_a$ (Å) | $R_q$ (Å) | Paired $R_q/R_{q,\\mathrm{Newt}}$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in ar_si:
        lines.append(
            f"| {float(r['energy_kev']):g} | {r['mode']} | "
            f"{r['Rp_mean_A_mean']:.2f} ± {r['Rp_mean_A_sd']:.2f} | "
            f"{r['R_N_mean']:.3f} ± {r['R_N_sd']:.3f} | "
            f"{r['sputter_yield_mean']:.3f} ± {r['sputter_yield_sd']:.3f} | "
            f"{r['am_thickness_A_mean']:.1f} ± {r['am_thickness_A_sd']:.1f} | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['Rq_over_Newt_mean']:.3f} ± {r['Rq_over_Newt_sd']:.3f} | "
            f"{r['tau_rms_peak_GPa_mean']:.3f} ± {r['tau_rms_peak_GPa_sd']:.3f} |"
        )

    lines += [
        "",
        r"## Suite 1B：`He → Si, Cu, Fe, W` 低能轻气体输运消融（$7^\circ$, 300 K, $N=300$, $N_{\mathrm{seed}}=10$）",
        "",
        "| Target | E (keV) | Mode | $R_p$ (Å) | $R_N$ | $R_q$ (Å) | He in Bubbles | He Outgassed | Net Retention | Paired $\\Delta$Ret vs BCA |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in he_rows:
        lines.append(
            f"| {r['target']} | {float(r['energy_kev']):g} | {r['mode']} | "
            f"{r['Rp_mean_A_mean']:.2f} ± {r['Rp_mean_A_sd']:.2f} | "
            f"{r['R_N_mean']:.3f} ± {r['R_N_sd']:.3f} | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['he_in_bubbles_mean']:.1f} ± {r['he_in_bubbles_sd']:.1f} | "
            f"{r['he_outgassed_mean']:.1f} ± {r['he_outgassed_sd']:.1f} | "
            f"{r['gas_retention_frac_mean']:.3f} ± {r['gas_retention_frac_sd']:.3f} | "
            f"{r['ret_drop_vs_bca_mean']:.3f} ± {r['ret_drop_vs_bca_sd']:.3f} |"
        )

    lines += [
        "",
        r"## Suite 2A：`1 keV Ar → Si` 2D Deborah 数相图摘要（$55^\circ$ 剖面，300 K, $N=400$, $N_{\mathrm{seed}}=10$）",
        "",
        "| $De_{\\mathrm{target}}$ | $t_{\\mathrm{bal}}$ (fs) | $t_{\\mathrm{spike}}$ (ps) | $R_q$ (Å) | Paired $R_q/R_{q,\\mathrm{Newt}}$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) | $|N_2|/N_1$ | Mean Rebound (Å) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in sorted([x for x in de_rows if x["rheology"] == "corotational_jeffreys" and abs(float(x["angle_deg"]) - 55.0) < 1e-6], key=lambda z: float(z["de_target"])):
        lines.append(
            f"| {float(r['de_target']):g} | "
            f"{r['t_ballistic_s_mean']*1e15:.1f} ± {r['t_ballistic_s_sd']*1e15:.1f} | "
            f"{r['t_spike_s_mean']*1e12:.3f} ± {r['t_spike_s_sd']*1e12:.3f} | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['Rq_over_Newt_mean']:.3f} ± {r['Rq_over_Newt_sd']:.3f} | "
            f"{r['tau_rms_peak_GPa_mean']:.3f} ± {r['tau_rms_peak_GPa_sd']:.3f} | "
            f"{r['N2_over_N1_mean']:.3f} ± {r['N2_over_N1_sd']:.3f} | "
            f"{r['elastic_rebound_mean_A_mean']:.2e} ± {r['elastic_rebound_mean_A_sd']:.2e} |"
        )

    lines += [
        "",
        r"## Suite 2B：时间包络形状敏感性检验（`1 keV Ar → Si`, $55^\circ$, $De=5$, $N_{\mathrm{seed}}=10$）",
        "",
        "| Envelope | $R_q$ (Å) | $\\max|\\nabla h|$ | Peak $\\tau_{\\mathrm{rms}}$ (GPa) | Mean Rebound (Å) |",
        "|---|---:|---:|---:|---:|",
    ]
    for r in env_rows:
        lines.append(
            f"| `{r['spike_envelope']}` | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['max_slope_mean']:.3f} ± {r['max_slope_sd']:.3f} | "
            f"{r['tau_rms_peak_GPa_mean']:.3f} ± {r['tau_rms_peak_GPa_sd']:.3f} | "
            f"{r['elastic_rebound_mean_A_mean']:.2e} ± {r['elastic_rebound_mean_A_sd']:.2e} |"
        )

    lines += [
        "",
        r"## Suite 3：斜入射本构分化（$N_{\mathrm{seed}}=10$）",
        "",
        "| Suite | E (keV) | Angle (°) | Rheology | $De$ | $R_q$ (Å) | Peak $\\tau_{\\mathrm{rms}}$ Mean±SD (GPa) | Peak $\\tau_{\\mathrm{rms}}$ Med [Min, Max] (GPa) | $|N_2|/N_1$ | Diverged |",
        "|---|---:|---:|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in const_rows:
        lines.append(
            f"| {r['suite']} | {float(r['energy_kev']):g} | {float(r['angle_deg']):g} | {r['rheology']} | "
            f"{float(r.get('de_target') or 0.0):g} | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['tau_rms_peak_GPa_mean']:.3e} ± {r['tau_rms_peak_GPa_sd']:.2e} | "
            f"{r['tau_rms_peak_GPa_median']:.3e} [{r['tau_rms_peak_GPa_min']:.2e}, {r['tau_rms_peak_GPa_max']:.2e}] | "
            f"{r['N2_over_N1_mean']:.3f} ± {r['N2_over_N1_sd']:.3f} | "
            f"{int(r['stress_diverged_count'])}/10 |"
        )

    lines += [
        "",
        r"## Suite 3C：跨材料 1 keV 粘弹性对比（`He → Si, Cu, Fe, W` @ $55^\circ$, 300 K, $N_{\mathrm{seed}}=10$）",
        "",
        "| Ion→Target | Rheology | $t_{\\mathrm{bal}}$ (fs) | $t_{\\mathrm{spike}}$ (ps) | $h_{\\mathrm{eff}}$ (Å) | $R_q$ (Å) | Peak $\\tau_{\\mathrm{rms}}$ (GPa) |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in cross_rows:
        lines.append(
            f"| {r['ion']}->{r['target']} | {r['rheology']} | "
            f"{r['t_ballistic_s_mean']*1e15:.1f} ± {r['t_ballistic_s_sd']*1e15:.1f} | "
            f"{r['t_spike_s_mean']*1e12:.3f} ± {r['t_spike_s_sd']*1e12:.3f} | "
            f"{r['h_eff_A_mean']:.2f} ± {r['h_eff_A_sd']:.2f} | "
            f"{r['Rq_A_mean']:.3f} ± {r['Rq_A_sd']:.3f} | "
            f"{r['tau_rms_peak_GPa_mean']:.3e} ± {r['tau_rms_peak_GPa_sd']:.2e} |"
        )

    lines += [
        "",
        "## 输出文件清单",
        "- 全系综原始数据：`csv_ensemble/all_seeds_cumulative.csv` (1,240 行)、`csv_ensemble/all_seeds_single_event_purity.csv` (200 行)",
        "- 10-Seed 统计汇总表：`csv_ensemble/stats_suite*.csv`（含 `mean`, `sd`, `sem`, `ci95`, `median`, `q25`, `q75`, `min`, `max` 及配对差/比统计）",
        "- 带误差棒发表级图表：`figures/Fig1_LowEnergy_Ablation_He_Ar.{png,pdf}` 至 `figures/Fig5_2D_AFM_Morphology_Comparison.{png,pdf}`",
    ]

    (out_root / "Publication_Matrix_Report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description="Run 9 additional random seeds and perform 10-seed uncertainty analysis")
    ap.add_argument("--exe", type=Path, default=DEFAULT_EXE)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--skip-run", action="store_true", help="Only re-aggregate cached seeds and regenerate figures/reports")
    args = ap.parse_args()

    exe = args.exe.resolve()
    if not exe.exists():
        print(f"ERROR: executable not found: {exe}", file=sys.stderr)
        return 1

    csv_dir = OUT_ROOT / "csv"
    ens_csv_dir = OUT_ROOT / "csv_ensemble"
    cache_dir = OUT_ROOT / "ensemble_cache"
    raw_seeds_dir = OUT_ROOT / "raw_runs_seeds"
    fig_dir = OUT_ROOT / "figures"
    for d in (ens_csv_dir, cache_dir, raw_seeds_dir, fig_dir):
        d.mkdir(parents=True, exist_ok=True)

    git_rev = get_git_commit()
    t_start = time.perf_counter()
    print(f"=== 10-Seed Ensemble UQ | git={git_rev} | workers={args.workers} | seeds={ALL_SEEDS} ===", flush=True)

    # Load baseline seed 2026
    base_cumul, base_purity = load_baseline_seed_2026(csv_dir)
    template_jobs = build_cumulative_jobs_for_seed(exe, OUT_ROOT / "raw_runs", BASELINE_SEED)
    tag_order = [j["tag"] for j in template_jobs]
    assert len(base_cumul) == len(tag_order), f"Baseline count mismatch: {len(base_cumul)} vs {len(tag_order)}"
    assert len(base_purity) == len(SINGLE_AUDIT_CASES), f"Baseline purity mismatch: {len(base_purity)}"
    print(f"Loaded baseline seed={BASELINE_SEED}: {len(base_cumul)} cumulative + {len(base_purity)} single-event rows.", flush=True)

    all_cumul: List[Dict[str, Any]] = list(base_cumul)
    all_purity: List[Dict[str, Any]] = list(base_purity)

    # Execute (or load cached) 9 extra seeds
    for s_idx, seed in enumerate(EXTRA_SEEDS, start=1):
        cache_file = cache_dir / f"seed_{seed}.json"
        if cache_file.exists():
            cached = json.loads(cache_file.read_text(encoding="utf-8"))
            if len(cached.get("cumul", [])) == len(tag_order) and len(cached.get("purity", [])) == len(SINGLE_AUDIT_CASES):
                all_cumul.extend(cached["cumul"])
                all_purity.extend(cached["purity"])
                print(f"[Seed {s_idx}/9: {seed}] Loaded from cache ({len(cached['cumul'])} cumul + {len(cached['purity'])} purity).", flush=True)
                continue

        if args.skip_run:
            raise RuntimeError(f"--skip-run set but cache missing for seed {seed}: {cache_file}")

        t_s0 = time.perf_counter()
        seed_raw_dir = raw_seeds_dir / f"seed_{seed}"
        cumul_jobs = build_cumulative_jobs_for_seed(exe, seed_raw_dir, seed)
        purity_jobs = [
            {
                "exe": str(exe),
                "work_dir": str(seed_raw_dir / "single_audit" / f"single_{ion}_{tgt}_{e_kev:g}keV"),
                "tag": f"single_{ion}_{tgt}_{e_kev:g}keV",
                "ion": ion,
                "target": tgt,
                "energy_kev": e_kev,
                "angle_deg": ang,
                "num_ions": 2000,
                "seed": seed,
            }
            for (ion, tgt, e_kev, ang) in SINGLE_AUDIT_CASES
        ]

        seed_cumul_map: Dict[str, Dict[str, Any]] = {}
        seed_purity_map: Dict[str, Dict[str, Any]] = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            f_pur = {pool.submit(run_single_event_job, j): j["tag"] for j in purity_jobs}
            f_cum = {pool.submit(run_cumulative_job, j): j["tag"] for j in cumul_jobs}
            for fut in concurrent.futures.as_completed(f_pur):
                t = f_pur[fut]
                seed_purity_map[t] = fut.result()
            done_c = 0
            for fut in concurrent.futures.as_completed(f_cum):
                t = f_cum[fut]
                seed_cumul_map[t] = fut.result()
                done_c += 1
                if done_c % 40 == 0 or done_c == len(cumul_jobs):
                    print(
                        f"  [Seed {s_idx}/9: {seed}] cumul {done_c:3d}/{len(cumul_jobs)} | seed_t={time.perf_counter()-t_s0:.1f}s | total_t={time.perf_counter()-t_start:.1f}s",
                        flush=True,
                    )

        ordered_c = [seed_cumul_map[t] for t in tag_order]
        ordered_p = [seed_purity_map[j["tag"]] for j in purity_jobs]
        cache_file.write_text(json.dumps({"seed": seed, "cumul": ordered_c, "purity": ordered_p}), encoding="utf-8")
        all_cumul.extend(ordered_c)
        all_purity.extend(ordered_p)
        print(
            f"[Seed {s_idx}/9: {seed}] DONE in {time.perf_counter()-t_s0:.1f}s | "
            f"host_ok={sum(x['host_cons_pass'] for x in ordered_c)}/{len(ordered_c)} | "
            f"he_ok={sum(x['he_cons_pass'] for x in ordered_c)}/{len(ordered_c)} | "
            f"purity_ok={sum(x['backscatter_clean'] for x in ordered_p)}/{len(ordered_p)}",
            flush=True,
        )

    # Write combined raw CSVs
    write_csv(ens_csv_dir / "all_seeds_cumulative.csv", all_cumul)
    write_csv(ens_csv_dir / "all_seeds_single_event_purity.csv", all_purity)

    # Aggregate 10-seed statistics
    stats_cumul = aggregate_cumulative_rows(all_cumul, tag_order)
    stats_purity = aggregate_purity_rows(all_purity)

    write_csv(ens_csv_dir / "stats_suite1a_ar_si.csv", [r for r in stats_cumul if r["suite"] == "suite1a_ar_si"])
    write_csv(ens_csv_dir / "stats_suite1b_he_targets.csv", [r for r in stats_cumul if r["suite"] == "suite1b_he_targets"])
    write_csv(ens_csv_dir / "stats_suite1_single_event_purity.csv", stats_purity)
    write_csv(ens_csv_dir / "stats_suite2a_de_phase.csv", [r for r in stats_cumul if r["suite"] == "suite2a_de_phase"])
    write_csv(ens_csv_dir / "stats_suite2b_envelope.csv", [r for r in stats_cumul if r["suite"] == "suite2b_envelope"])
    write_csv(
        ens_csv_dir / "stats_suite3_constitutive_divergence.csv",
        [r for r in stats_cumul if r["suite"] in ("suite3a_angle_sweep", "suite3b_high_fluence_afm")],
    )
    write_csv(ens_csv_dir / "stats_suite3c_cross_material.csv", [r for r in stats_cumul if r["suite"] == "suite3c_cross_material"])

    total_elapsed = time.perf_counter() - t_start
    manifest = {
        "created_at": datetime.now().isoformat(),
        "git_commit": git_rev,
        "executable": str(exe),
        "seeds": ALL_SEEDS,
        "n_seeds": len(ALL_SEEDS),
        "total_cumulative_runs": len(all_cumul),
        "total_single_event_runs": len(all_purity),
        "host_cons_pass_total": sum(int(r["host_cons_pass"]) for r in all_cumul),
        "he_cons_pass_total": sum(int(r["he_cons_pass"]) for r in all_cumul),
        "max_surf_vol_err_A3": max(float(r["surf_vol_err_A3"]) for r in all_cumul),
        "purity_clean_total": sum(int(r["backscatter_clean"]) for r in all_purity),
        "extra_9_seeds_elapsed_s": round(total_elapsed, 2),
    }
    (OUT_ROOT / "ensemble_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print("Generating 10-seed figures with uncertainty bars/bands...", flush=True)
    generate_ensemble_figures(fig_dir, OUT_ROOT / "raw_runs", stats_cumul, all_cumul)
    write_ensemble_matrix_report(OUT_ROOT, git_rev, total_elapsed, stats_cumul, stats_purity)

    print(f"ALL 10-SEED ENSEMBLE WORK COMPLETE in {total_elapsed:.1f} s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
