#!/usr/bin/env python3
"""Run truth-table native-XOR CryptoMiniSat5 Gate #1 checks (1t & 4t) and log cms_gate1_results.json."""
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "cms_gate1_results.json")

WORKER_CODE = """
import json, os, sys
sys.path.insert(0, %r)
from cms_xor_probe import run_probe, extract_cert_masks, SLP_DIR

cfg = json.loads(sys.argv[1])
dillon = json.load(open(os.path.join(SLP_DIR, "cert__dillon_2010_6bit_10and_ad3_43g_slp.json")))
pinned_masks = None
if cfg.get("pinned"):
    pinned_masks, _ = extract_cert_masks(dillon)
res = run_probe(
    cfg["name"],
    dillon["lut"],
    cfg["schedule"],
    time_limit=float(cfg["cpu_limit"]),
    threads=int(cfg["threads"]),
    pinned_masks=pinned_masks,
    order_sym_break=bool(cfg.get("order_sym_break", False)),
    verbose=1,
)
print("RESULT_JSON:" + json.dumps(res), flush=True)
""" % HERE


def run_one(cfg):
    t0 = time.monotonic()
    p = subprocess.run([sys.executable, "-c", WORKER_CODE, json.dumps(cfg)], capture_output=True, text=True)
    dt_total = time.monotonic() - t0
    if p.returncode != 0:
        raise RuntimeError(f"CMS Gate #1 worker failed for {cfg['name']}: {p.stderr}\n{p.stdout[-1500:]}")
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
    assert res is not None, f"Missing RESULT_JSON for {cfg['name']}"
    res["conflicts_reported"] = conflicts
    res["cms_cpu_sec"] = cpu_time
    res["subprocess_wall_sec"] = round(dt_total, 3)
    print(f"[{res['name']}] status={res['status']} wall={res['solve_sec']}s cpu={res['cms_cpu_sec']}s confl={res['conflicts_reported']}", flush=True)
    return res


def main():
    jobs = [
        {"name": "cms_tt_dillon_3_2_1t", "schedule": [3, 2], "threads": 1, "cpu_limit": 30.0, "order_sym_break": False},
        {"name": "cms_tt_dillon_3_2_4t", "schedule": [3, 2], "threads": 4, "cpu_limit": 55.0, "order_sym_break": False},
    ]
    out = [run_one(j) for j in jobs]
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
