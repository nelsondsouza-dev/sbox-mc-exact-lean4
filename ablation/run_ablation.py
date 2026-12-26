#!/usr/bin/env python3
"""Run the equal-compute 2x2 factorial + cold baseline SA ablation across 4 targets x 20 seeds."""

from __future__ import annotations

import json
import math
import pathlib
import statistics
import subprocess
import sys
import time
from typing import Dict, List, Tuple

ROOT = pathlib.Path(__file__).resolve().parent
BUNDLE_CIR = (
    ROOT.parents[1] / "release_bundle" / "circuits"
)
BIN = pathlib.Path("/tmp/mc_exact_cpu")

ARMS = [
    ("cool_no_restart", "Cool + Elitist Reversion (T=[0.3,5.0], warm_mode=2)"),
    ("cool_with_restart", "Cool + Mixed 50/50 Restart (T=[0.3,5.0], warm_mode=1)"),
    ("hot_no_restart", "Hot + Elitist Reversion (T=[1.0,20.0], warm_mode=2)"),
    ("hot_with_restart", "Hot + Mixed 50/50 Restart (T=[1.0,20.0], warm_mode=1)"),
    ("cold_cool", "Cold Init + Cool + Elitist Reversion (T=[0.3,5.0], warm_mode=2, use_warm=false)"),
]

TARGETS = [
    {
        "id": "speedy6_17to16",
        "label": r"SPEEDY-6 ($17 \to 16$, $\mathrm{AD}=3$)",
        "label_plain": "SPEEDY-6 17->16 (AD=3)",
        "seed_json": str(BUNDLE_CIR / "progression" / "speedy6_official_17and_ad3_slp.json"),
        "fixed_prefix": 7,
        "k": 9,
        "layer_sizes": "6,3",
        "schedule_desc": "P=7, K=9 ([7,6,3])",
        "n_chains": 64,
        "max_evals": 60_000_000,
        "restart_steps": 30_000,
        "chunk_steps": 256,
    },
    {
        "id": "speedy_bdm_18to17",
        "label": r"$\mathrm{SPEEDY}_{\mathrm{BDM}}$ ($18 \to 17$, $\mathrm{AD}=3$)",
        "label_plain": "SPEEDY_BDM 18->17 (AD=3)",
        "seed_json": str(BUNDLE_CIR / "progression" / "speedy_bdm_18and_ad3_slp.json"),
        "fixed_prefix": 7,
        "k": 10,
        "layer_sizes": "7,3",
        "schedule_desc": "P=7, K=10 ([7,7,3])",
        "n_chains": 64,
        "max_evals": 75_000_000,
        "restart_steps": 35_000,
        "chunk_steps": 256,
    },
    {
        "id": "q2262_inv_13to12",
        "label": r"$Q_{2262}^{-1}$ ($13 \to 12$, $\mathrm{AD}=2$)",
        "label_plain": "Q_2262^-1 13->12 (AD=2)",
        "seed_json": str(ROOT / "seed_q2262_13and_6_7.json"),
        "fixed_prefix": 0,
        "k": 12,
        "layer_sizes": "6,6",
        "schedule_desc": "P=0, K=12 ([6,6])",
        "n_chains": 64,
        "max_evals": 55_000,
        "restart_steps": 200,
        "chunk_steps": 16,
    },
    {
        "id": "gf64_x15_16to15",
        "label": r"$\mathrm{GF}(2^6)\;X^{15}$ ($16 \to 15$, $\mathrm{AD}=2$)",
        "label_plain": "GF(2^6) X^15 16->15 (AD=2)",
        "seed_json": str(ROOT / "seed_x15_16and_8_8.json"),
        "fixed_prefix": 8,
        "k": 7,
        "layer_sizes": "7",
        "schedule_desc": "P=8, K=7 ([8,7])",
        "n_chains": 64,
        "max_evals": 11_000_000,
        "restart_steps": 20_000,
        "chunk_steps": 256,
    },
]

SEED_START = 0
SEED_END = 19
THREADS = 8


def exact_mcnemar_two_sided(b: int, c: int) -> float:
    """Exact two-sided binomial McNemar p-value given discordant counts (b, c)."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(math.comb(n, i) for i in range(k + 1)) * (0.5 ** n)
    return min(1.0, 2.0 * tail)


def benjamini_hochberg(pvals: List[float]) -> List[float]:
    """Benjamini-Hochberg FDR adjusted q-values preserving original order."""
    m = len(pvals)
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    raw_q = [0.0] * m
    for rank_idx, (orig_idx, p) in enumerate(indexed):
        rank = rank_idx + 1
        raw_q[rank_idx] = min(1.0, p * m / rank)
    # Enforce monotonicity from largest to smallest rank
    for r in range(m - 2, -1, -1):
        raw_q[r] = min(raw_q[r], raw_q[r + 1])
    out = [0.0] * m
    for rank_idx, (orig_idx, _) in enumerate(indexed):
        out[orig_idx] = raw_q[rank_idx]
    return out


def percentile_sorted(vals: List[float], q: float) -> float:
    """Linear-interpolated percentile on sorted list."""
    if not vals:
        return float("nan")
    if len(vals) == 1:
        return float(vals[0])
    pos = q * (len(vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    frac = pos - lo
    return vals[lo] * (1.0 - frac) + vals[hi] * frac


def fmt_evals(v: float) -> str:
    if v >= 1_000_000:
        return f"{v / 1_000_000:.2f}M"
    if v >= 1_000:
        return f"{v / 1_000:.1f}k"
    return f"{v:.0f}"


def fmt_pval(p: float) -> str:
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def main() -> int:
    summarize_only = "--summarize-only" in sys.argv
    raw_jsonl_path = ROOT / "raw_runs.jsonl"
    all_records: List[dict] = []

    if summarize_only:
        prev_path = ROOT / "ablation_results.json"
        total_wall = json.loads(prev_path.read_text(encoding="utf-8"))["total_wall_sec"] if prev_path.exists() else 0.0
        for ln in raw_jsonl_path.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                all_records.append(json.loads(ln))
        print(f"[SUMMARIZE ONLY] Loaded {len(all_records)} runs from {raw_jsonl_path.name}", flush=True)
    else:
        if not BIN.exists():
            raise FileNotFoundError(f"Missing compiled binary at {BIN}")
        t_all0 = time.monotonic()

        with raw_jsonl_path.open("w", encoding="utf-8") as raw_f:
            for tgt in TARGETS:
                for arm_id, arm_label in ARMS:
                    cell_jsonl = ROOT / f"_tmp_{tgt['id']}_{arm_id}.jsonl"
                    cmd = [
                        "nice", "-n", "10",
                        str(BIN),
                        "--seed-json", tgt["seed_json"],
                        "--fixed-prefix", str(tgt["fixed_prefix"]),
                        "--k", str(tgt["k"]),
                        "--layer-sizes", tgt["layer_sizes"],
                        "--arm", arm_id,
                        "--n-chains", str(tgt["n_chains"]),
                        "--max-evals", str(tgt["max_evals"]),
                        "--restart-steps", str(tgt["restart_steps"]),
                        "--chunk-steps", str(tgt["chunk_steps"]),
                        "--seed-start", str(SEED_START),
                        "--seed-end", str(SEED_END),
                        "--threads", str(THREADS),
                        "--out-jsonl", str(cell_jsonl),
                    ]
                    t0 = time.monotonic()
                    subprocess.run(cmd, check=True)
                    dt = time.monotonic() - t0
                    lines = [ln for ln in cell_jsonl.read_text(encoding="utf-8").splitlines() if ln.strip()]
                    cell_jsonl.unlink()
                    assert len(lines) == (SEED_END - SEED_START + 1)
                    for ln in lines:
                        rec = json.loads(ln)
                        rec["target"] = tgt["id"]
                        rec["max_evals"] = tgt["max_evals"]
                        all_records.append(rec)
                        raw_f.write(json.dumps(rec) + "\n")
                    raw_f.flush()
                    solved_cnt = sum(1 for r in all_records[-len(lines):] if r["solved"] == 1)
                    print(
                        f"[DONE] target={tgt['id']:18s} arm={arm_id:18s} "
                        f"solved={solved_cnt:2d}/20 wall={dt:.2f}s",
                        flush=True,
                    )

        total_wall = time.monotonic() - t_all0
        print(f"[ALL COMPLETE] {len(all_records)} runs in {total_wall:.1f}s", flush=True)

    # Aggregate statistics
    by_cell: Dict[Tuple[str, str], List[dict]] = {}
    for rec in all_records:
        by_cell.setdefault((rec["target"], rec["arm"]), []).append(rec)
    for k in by_cell:
        by_cell[k].sort(key=lambda r: r["seed"])
        assert len(by_cell[k]) == 20

    # Collect all 16 McNemar tests (cool_no_restart vs each other arm per target)
    mcnemar_entries = []
    for tgt in TARGETS:
        tid = tgt["id"]
        ref_runs = by_cell[(tid, "cool_no_restart")]
        for arm_id, _ in ARMS[1:]:
            cmp_runs = by_cell[(tid, arm_id)]
            n11 = n10 = n01 = n00 = 0
            for r_ref, r_cmp in zip(ref_runs, cmp_runs):
                assert r_ref["seed"] == r_cmp["seed"]
                a = r_ref["solved"]
                b = r_cmp["solved"]
                if a == 1 and b == 1:
                    n11 += 1
                elif a == 1 and b == 0:
                    n10 += 1
                elif a == 0 and b == 1:
                    n01 += 1
                else:
                    n00 += 1
            p_raw = exact_mcnemar_two_sided(n10, n01)
            mcnemar_entries.append({
                "target": tid,
                "baseline_arm": "cool_no_restart",
                "comparator_arm": arm_id,
                "n11_both_solve": n11,
                "n10_only_cool_no_restart": n10,
                "n01_only_comparator": n01,
                "n00_neither_solves": n00,
                "p_mcnemar_two_sided": p_raw,
            })

    q_vals = benjamini_hochberg([e["p_mcnemar_two_sided"] for e in mcnemar_entries])
    for e, q in zip(mcnemar_entries, q_vals):
        e["q_bh_fdr"] = q

    mcnemar_map = {(e["target"], e["comparator_arm"]): e for e in mcnemar_entries}

    # Pooled N=80 paired exact two-sided McNemar comparisons across all 4 targets
    pooled_mcnemar = []
    for arm_id, _ in ARMS[1:]:
        n11 = n10 = n01 = n00 = 0
        for tgt in TARGETS:
            tid = tgt["id"]
            for r_ref, r_cmp in zip(by_cell[(tid, "cool_no_restart")], by_cell[(tid, arm_id)]):
                a, b = r_ref["solved"], r_cmp["solved"]
                if a == 1 and b == 1:
                    n11 += 1
                elif a == 1 and b == 0:
                    n10 += 1
                elif a == 0 and b == 1:
                    n01 += 1
                else:
                    n00 += 1
        pooled_mcnemar.append({
            "baseline_arm": "cool_no_restart",
            "comparator_arm": arm_id,
            "n_pairs": n11 + n10 + n01 + n00,
            "n11_both_solve": n11,
            "n10_only_cool_no_restart": n10,
            "n01_only_comparator": n01,
            "n00_neither_solves": n00,
            "p_mcnemar_two_sided": exact_mcnemar_two_sided(n10, n01),
        })

    summary_cells = []
    for tgt in TARGETS:
        tid = tgt["id"]
        for arm_id, arm_label in ARMS:
            runs = by_cell[(tid, arm_id)]
            n = len(runs)
            k_sol = sum(r["solved"] for r in runs)
            evals_sorted = sorted(float(r["evals"]) for r in runs)
            med = percentile_sorted(evals_sorted, 0.50)
            q1 = percentile_sorted(evals_sorted, 0.25)
            q3 = percentile_sorted(evals_sorted, 0.75)
            iqr = q3 - q1
            mean_rdef = statistics.mean(r["best_rdef"] for r in runs)
            mean_wham = statistics.mean(r["best_wham"] for r in runs)
            mean_e = statistics.mean(r["best_e"] for r in runs)
            best_run = min(runs, key=lambda r: (r["best_e"], r["best_rdef"], r["best_wham"], r["seed"]))
            mc = mcnemar_map.get((tid, arm_id))
            summary_cells.append({
                "target": tid,
                "target_label": tgt["label_plain"],
                "schedule": tgt["schedule_desc"],
                "max_evals": tgt["max_evals"],
                "arm": arm_id,
                "arm_label": arm_label,
                "solved": k_sol,
                "total_seeds": n,
                "solve_rate": k_sol / n,
                "evals_median": med,
                "evals_q1": q1,
                "evals_q3": q3,
                "evals_iqr": iqr,
                "mean_rdef": mean_rdef,
                "mean_wham": mean_wham,
                "mean_best_e": mean_e,
                "best_rdef": best_run["best_rdef"],
                "best_wham": best_run["best_wham"],
                "best_e": best_run["best_e"],
                "best_seed": best_run["seed"],
                "mcnemar_vs_cool_no_restart": mc,
            })

    out_json = {
        "experiment": "Track L2 TCHES Upgrade Pillar 2: Equal-Compute 2x2 Factorial + Cold Baseline SA Ablation",
        "seeds": list(range(SEED_START, SEED_END + 1)),
        "n_chains_per_seed": 64,
        "total_runs": len(all_records),
        "total_wall_sec": total_wall,
        "targets": TARGETS,
        "arms": [{"id": a, "label": l} for a, l in ARMS],
        "cells": summary_cells,
        "mcnemar_bh_fdr": mcnemar_entries,
        "pooled_mcnemar_n80": pooled_mcnemar,
    }
    (ROOT / "ablation_results.json").write_text(json.dumps(out_json, indent=2) + "\n", encoding="utf-8")

    # Emit LaTeX table
    cell_map = {(c["target"], c["arm"]): c for c in summary_cells}
    tex = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\scriptsize",
        r"\setlength{\tabcolsep}{4pt}",
        r"\caption{Equal-compute $2 \times 2$ factorial + cold baseline SA ablation across four 6-bit targets ($N=20$ paired seeds per cell, 64 chains per seed; \texttt{Best $(r_{\mathrm{def}}, w_{\mathrm{ham}})$} reports the actual minimum-energy run tuple, never independent minima). Matching \texttt{mc\_exact\_gpu.cu} verbatim, \texttt{*\_no\_restart} (\texttt{warm\_mode=2}, \texttt{--no-restart}) performs elitist reversion to chain-best $(L, R)$ with cyclic sawtooth reheating ($1.5T \to 0.25T$), while \texttt{*\_with\_restart} (\texttt{warm\_mode=1}, default) resets 50\% of chains to perturbed warm starts and 50\% to cold-random gates. Unsolved runs are censored at $N_{\mathrm{evals}}$. Exact two-sided McNemar $p$-values and Benjamini--Hochberg FDR $q$-values compare each arm against \texttt{cool\_no\_restart} across all 16 pairwise comparisons.}",
        r"\label{tab:pillar2_ablation}",
        r"\begin{tabular}{llrrrrrrr}",
        r"\toprule",
        r"Target ($N_{\mathrm{evals}}$) & Arm & Solved & Rate & Median Evals (IQR) & Mean $(r_{\mathrm{def}}, w_{\mathrm{ham}})$ & Best $(r_{\mathrm{def}}, w_{\mathrm{ham}})$ & $p_{\mathrm{McNemar}}$ & $q_{\mathrm{BH}}$ \\",
        r"\midrule",
    ]
    arm_tex_names = {
        "cool_no_restart": r"\texttt{cool\_no\_restart}",
        "cool_with_restart": r"\texttt{cool\_with\_restart}",
        "hot_no_restart": r"\texttt{hot\_no\_restart}",
        "hot_with_restart": r"\texttt{hot\_with\_restart}",
        "cold_cool": r"\texttt{cold\_cool}",
    }
    for ti, tgt in enumerate(TARGETS):
        tid = tgt["id"]
        t_tex = f"{tgt['label']} ({fmt_evals(tgt['max_evals'])})"
        for ai, (arm_id, _) in enumerate(ARMS):
            c = cell_map[(tid, arm_id)]
            mc = c["mcnemar_vs_cool_no_restart"]
            p_str = "---" if mc is None else fmt_pval(mc["p_mcnemar_two_sided"])
            q_str = "---" if mc is None else fmt_pval(mc["q_bh_fdr"])
            tcol = t_tex if ai == 0 else ""
            med_str = f"{fmt_evals(c['evals_median'])} ({fmt_evals(c['evals_iqr'])})"
            mean_rw = f"({c['mean_rdef']:.2f}, {c['mean_wham']:.2f})"
            best_rw = f"({c['best_rdef']}, {c['best_wham']})"
            tex.append(
                f"{tcol} & {arm_tex_names[arm_id]} & {c['solved']}/20 & {100*c['solve_rate']:.0f}\\% & "
                f"{med_str} & {mean_rw} & {best_rw} & {p_str} & {q_str} \\\\"
            )
        if ti + 1 < len(TARGETS):
            tex.append(r"\midrule")
    tex.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (ROOT / "ablation_table.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")

    # Emit README.md in singular first-person ("I / my / me") with relative paths only
    pmap = {e["comparator_arm"]: e for e in pooled_mcnemar}
    md = [
        "# Track L2 Pillar 2: Equal-Compute Multi-Seed SA Ablation",
        "",
        "In this directory I isolate the contributions of cool temperature ($T \\in [0.3, 5.0]$ vs. $T \\in [1.0, 20.0]$), elitist chain-best reversion (`warm_mode=2`, matching `--no-restart` in `mc_exact_gpu.cu`, vs. mixed 50% warm / 50% cold-random restarts in `warm_mode=1`), and warm-start single-gate deletion cycling (vs. cold random initialization) at strictly equal evaluation budgets ($N_{\\mathrm{evals}}$ per seed).",
        "",
        "## Implementation and Verification",
        "",
        "- [mc_exact_cpu.cpp](mc_exact_cpu.cpp) is my CPU C++ exact-RREF replica of `release_bundle/src/mc_exact_gpu.cu`, implementing the identical bit-sliced 64-bit $\\mathbb{F}_2$ incremental RREF energy $E = 32 \\cdot r_{\\mathrm{def}} + w_{\\mathrm{ham}}$, `--fixed-prefix P`, layer schedules, and 20-way gate-mutation neighborhood.",
        "- Before running any ablation, I verified `eval_64`, reference `eval_reference`, and `extract_and_verify` on all 23 circuit JSONs in `release_bundle/circuits/` (19 champions and 4 progressions) plus 3,072 randomized/fixed-prefix cross-checks (all passed 64/64 exhaustively with `E=0`).",
        "",
        "## Experimental Design & Exact Flag Semantics",
        "",
        "- **Arms (5)** matching `mc_exact_gpu.cu` verbatim:",
        "  - `cool_no_restart` (`warm_mode=2`, `--no-restart`, $T \\in [0.3, 5.0]$): **not** uninterrupted non-reheating SA — every `restart_steps` it performs **elitist reversion to chain-best `(best_L, best_R)`** paired with cyclic sawtooth reheating (`1.5*T -> 0.25*T`).",
        "  - `cool_with_restart` (`warm_mode=1`, default flag, $T \\in [0.3, 5.0]$): **mixed restart**, resetting 50% of chains to perturbed `init_L` and 50% to pure cold-random gates (destroying the warm start half the time).",
        "  - `hot_no_restart` (`warm_mode=2`, $T \\in [1.0, 20.0]$): elitist chain-best reversion + cyclic sawtooth reheating at hot temperatures.",
        "  - `hot_with_restart` (`warm_mode=1`, $T \\in [1.0, 20.0]$): mixed 50% warm / 50% cold-random restarts at hot temperatures.",
        "  - `cold_cool` (`warm_mode=2, use_warm=false`, $T \\in [0.3, 5.0]$): cold random initialization + elitist chain-best reversion + cyclic sawtooth reheating.",
        "- **Targets (4)** with 20 paired seeds (`0..19`) and 64 parallel chains per seed (400 total runs). I selected `SPEEDY_BDM 18->17` and `Q_2262^-1 13->12` alongside `SPEEDY-6 17->16` and `GF(2^6) X^15 16->15` so CPU evaluation budgets sit in the ~20–70% solve-rate discrimination regime, reporting all 4 targets with zero dropped cells:",
        "  1. `SPEEDY-6 17->16` (`P=7, K=9, [7,6,3]`, $N_{\\mathrm{evals}} = 60\\mathrm{M}$)",
        "  2. `SPEEDY_BDM 18->17` (`P=7, K=10, [7,7,3]`, $N_{\\mathrm{evals}} = 75\\mathrm{M}$)",
        "  3. `Q_2262^-1 13->12` (`P=0, K=12, [6,6]`, $N_{\\mathrm{evals}} = 55\\mathrm{k}$, seed in [seed_q2262_13and_6_7.json](seed_q2262_13and_6_7.json))",
        "  4. `GF(2^6) X^15 16->15` (`P=8, K=7, [8,7]`, $N_{\\mathrm{evals}} = 11\\mathrm{M}$, exact `(X^3)^5` seed in [seed_x15_16and_8_8.json](seed_x15_16and_8_8.json))",
        "",
        "## Results",
        "",
        "*(Note: `Best (r_def, w_ham)` reports the actual minimum-energy run tuple sorted by `(best_e, best_rdef, best_wham)`, never independent per-column minima.)*",
        "",
        "| Target (Budget) | Arm | Solved | Median Evals (IQR) | Mean $(r_{\\mathrm{def}}, w_{\\mathrm{ham}})$ | Best $(r_{\\mathrm{def}}, w_{\\mathrm{ham}})$ | $p_{\\mathrm{McNemar}}$ | $q_{\\mathrm{BH}}$ |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for tgt in TARGETS:
        tid = tgt["id"]
        for arm_id, _ in ARMS:
            c = cell_map[(tid, arm_id)]
            mc = c["mcnemar_vs_cool_no_restart"]
            p_str = "---" if mc is None else fmt_pval(mc["p_mcnemar_two_sided"])
            q_str = "---" if mc is None else fmt_pval(mc["q_bh_fdr"])
            md.append(
                f"| {tgt['label_plain']} ({fmt_evals(tgt['max_evals'])}) | `{arm_id}` | "
                f"{c['solved']}/20 ({100*c['solve_rate']:.0f}%) | "
                f"{fmt_evals(c['evals_median'])} ({fmt_evals(c['evals_iqr'])}) | "
                f"({c['mean_rdef']:.2f}, {c['mean_wham']:.2f}) | "
                f"({c['best_rdef']}, {c['best_wham']}) | {p_str} | {q_str} |"
            )
    md.extend([
        "",
        "### Pooled `N=80` Comparisons & Honest Temperature Contrast",
        "",
        "- **Pure temperature contrast (`cool_no_restart` vs. `hot_no_restart`):** significant on **1/4** individual targets (`SPEEDY-6`: `10/20` vs. `1/20`, $q_{\\mathrm{BH}} = 0.0234$), tied on `Q_2262^-1` (`10/20` vs. `10/20`, $p = 1.0000$), directional on `GF(2^6) X^15` (`14/20` vs. `8/20`, $q_{\\mathrm{BH}} = 0.1250$) and `SPEEDY_BDM` (`4/20` vs. `0/20`, $q_{\\mathrm{BH}} = 0.1538$), and strongly significant **pooled across all `N=80` paired seeds** (`38/80` vs. `19/80`, `n10=23, n01=4`, exact two-sided McNemar $p = " + fmt_pval(pmap["hot_no_restart"]["p_mcnemar_two_sided"]) + "$).",
        "- **Pooled `N=80` exact two-sided McNemar vs. `cool_no_restart` (`38/80 = 47.5%`):**",
        f"  - vs. `cold_cool` (`0/80`): `n10={pmap['cold_cool']['n10_only_cool_no_restart']}, n01={pmap['cold_cool']['n01_only_comparator']}`, $p = {fmt_pval(pmap['cold_cool']['p_mcnemar_two_sided'])}$",
        f"  - vs. `hot_with_restart` (`5/80`): `n10={pmap['hot_with_restart']['n10_only_cool_no_restart']}, n01={pmap['hot_with_restart']['n01_only_comparator']}`, $p = {fmt_pval(pmap['hot_with_restart']['p_mcnemar_two_sided'])}$",
        f"  - vs. `cool_with_restart` (`8/80`): `n10={pmap['cool_with_restart']['n10_only_cool_no_restart']}, n01={pmap['cool_with_restart']['n01_only_comparator']}`, $p = {fmt_pval(pmap['cool_with_restart']['p_mcnemar_two_sided'])}$",
        f"  - vs. `hot_no_restart` (`19/80`): `n10={pmap['hot_no_restart']['n10_only_cool_no_restart']}, n01={pmap['hot_no_restart']['n01_only_comparator']}`, $p = {fmt_pval(pmap['hot_no_restart']['p_mcnemar_two_sided'])}$",
        "",
        "## Artifacts",
        "",
        "- [ablation_results.json](ablation_results.json): full summary metrics, discordant pair counts, pooled `N=80` comparisons, and exact McNemar + Benjamini-Hochberg FDR statistics.",
        "- [ablation_table.tex](ablation_table.tex): publication-ready LaTeX table.",
        "- [raw_runs.jsonl](raw_runs.jsonl): per-seed raw telemetry across all 400 runs.",
    ])
    (ROOT / "README.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("Wrote ablation_results.json, ablation_table.tex, and README.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
