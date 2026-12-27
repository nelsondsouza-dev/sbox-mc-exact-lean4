#!/usr/bin/env python3
"""Full bounded ANF+Native-XOR CryptoMiniSat5 probe runner with structured JSON output."""

import json
import os
import re
import subprocess
import sys
import time

LOWER_BOUND_DIR = os.path.dirname(os.path.abspath(__file__))
SLP_DIR = os.path.join(os.path.dirname(LOWER_BOUND_DIR), "hardware_eval", "slp_normalized")
OUT_JSON = os.path.join(LOWER_BOUND_DIR, "probe_results.json")

WORKER_CODE = """
import json, os, sys, time
sys.path.insert(0, %r)
from pycryptosat import Solver
from anf_xor_probe import encode_sbox_anf, verify_solution_lut, extract_cert_masks, SLP_DIR

cfg = json.loads(sys.argv[1])
slp = json.load(open(os.path.join(SLP_DIR, cfg["slp_file"])))
pinned_masks = None
if cfg.get("pinned"):
    pinned_masks, _ = extract_cert_masks(slp)

solver = Solver(verbose=1, time_limit=float(cfg["cpu_limit"]), threads=int(cfg["threads"]))
t_enc0 = time.monotonic()
b, meta = encode_sbox_anf(
    solver,
    slp["lut"],
    cfg["schedule"],
    pinned_masks=pinned_masks,
    order_sym_break=bool(cfg.get("order_sym_break", True)),
    rref_sym_break=bool(cfg.get("rref_sym_break", True)),
)
dt_enc = time.monotonic() - t_enc0

t0 = time.monotonic()
sat, sol = solver.solve()
dt_solve = time.monotonic() - t0

status = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN")
verified_lut = None
cert_sol = None
if sat is True:
    ok, info = verify_solution_lut(sol, slp["lut"], meta)
    assert ok, info
    verified_lut = True
    cert_sol = info

print("RESULT_JSON:" + json.dumps({
    "name": cfg["name"],
    "slp_file": cfg["slp_file"],
    "schedule": cfg["schedule"],
    "pinned": bool(cfg.get("pinned", False)),
    "order_sym_break": bool(cfg.get("order_sym_break", True)),
    "rref_sym_break": bool(cfg.get("rref_sym_break", True)),
    "threads": int(cfg["threads"]),
    "cpu_limit": float(cfg["cpu_limit"]),
    "status": status,
    "verified_lut": verified_lut,
    "encode_sec": round(dt_enc, 3),
    "wall_solve_sec": round(dt_solve, 3),
    "nvars": b.nvars,
    "nclauses": b.nclauses,
    "nxors": b.nxors,
    "solution_masks": cert_sol,
}), flush=True)
""" % LOWER_BOUND_DIR


def run_one(cfg):
    t0 = time.monotonic()
    p = subprocess.run(
        [sys.executable, "-c", WORKER_CODE, json.dumps(cfg)],
        capture_output=True,
        text=True,
    )
    dt_total = time.monotonic() - t0
    if p.returncode != 0:
        raise RuntimeError(f"Worker failed for {cfg['name']}: rc={p.returncode}\n{p.stderr}\n{p.stdout[-2000:]}")

    res = None
    conflicts = None
    cpu_time = None
    for ln in p.stdout.splitlines():
        m = re.search(r"c \[solve\] \d+ ret: \S+ confl: (\d+) assumps: \d+ T: ([0-9.]+)", ln)
        if m:
            conflicts = int(m.group(1))
            cpu_time = float(m.group(2))
        if ln.startswith("RESULT_JSON:"):
            res = json.loads(ln[len("RESULT_JSON:"):])

    assert res is not None, f"Missing RESULT_JSON for {cfg['name']}:\n{p.stdout[-2000:]}"
    res["conflicts_reported"] = conflicts
    res["cms_cpu_sec"] = cpu_time
    res["subprocess_wall_sec"] = round(dt_total, 3)
    print(
        f"[{res['name']}] status={res['status']} wall={res['wall_solve_sec']}s "
        f"cpu={res['cms_cpu_sec']}s confl={res['conflicts_reported']} "
        f"(vars={res['nvars']}, cls={res['nclauses']}, xors={res['nxors']})",
        flush=True,
    )
    return res


def main():
    jobs = [
        # Sanity checks
        {"name": "sanity_pinned_dillon10_3_3_4", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [3, 3, 4], "pinned": True, "order_sym_break": False, "rref_sym_break": False, "threads": 1, "cpu_limit": 15.0},
        {"name": "sanity_pinned_x21_3_4", "slp_file": "cert__x21_6_7and_ad2_slp.json", "schedule": [3, 4], "pinned": True, "order_sym_break": False, "rref_sym_break": False, "threads": 1, "cpu_limit": 15.0},
        {"name": "sanity_pinned_q2260_6_6", "slp_file": "base_seduval__q2260_inv.json", "schedule": [6, 6], "pinned": True, "order_sym_break": False, "rref_sym_break": False, "threads": 1, "cpu_limit": 15.0},
        {"name": "gate1_anf_dillon_3_2_ad2", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [3, 2], "threads": 1, "cpu_limit": 15.0},

        # Dillon-2010 9-AND AD=3 probes
        {"name": "dillon9_4_2_3", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [4, 2, 3], "threads": 1, "cpu_limit": 30.0},
        {"name": "dillon9_5_1_3", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [5, 1, 3], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_4_1_4", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [4, 1, 4], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_3_1_5", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [3, 1, 5], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_3_2_4", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [3, 2, 4], "threads": 4, "cpu_limit": 480.0},
        {"name": "dillon9_3_3_3", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [3, 3, 3], "threads": 4, "cpu_limit": 480.0},
        {"name": "dillon9_2_3_4", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [2, 3, 4], "threads": 4, "cpu_limit": 480.0},

        # Q_2260^-1 11-AND AD=2 probes
        {"name": "q2260_11_6_5", "slp_file": "base_seduval__q2260_inv.json", "schedule": [6, 5], "threads": 1, "cpu_limit": 30.0},
        {"name": "q2260_11_5_6", "slp_file": "base_seduval__q2260_inv.json", "schedule": [5, 6], "threads": 4, "cpu_limit": 240.0},
        {"name": "q2260_11_4_7", "slp_file": "base_seduval__q2260_inv.json", "schedule": [4, 7], "threads": 4, "cpu_limit": 240.0},
        {"name": "q2260_11_3_8", "slp_file": "base_seduval__q2260_inv.json", "schedule": [3, 8], "threads": 4, "cpu_limit": 240.0},
        {"name": "q2260_11_2_9", "slp_file": "base_seduval__q2260_inv.json", "schedule": [2, 9], "threads": 4, "cpu_limit": 240.0},
    ]

    results = []
    for cfg in jobs:
        res = run_one(cfg)
        results.append(res)
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
    print(f"Completed all {len(results)} probes -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
