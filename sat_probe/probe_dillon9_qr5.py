#!/usr/bin/env python3
"""Bounded probe for remaining Dillon-2010 9-AND AD=3 schedules with Q+R <= 5."""
import json
import os
import sys

LOWER_BOUND_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, LOWER_BOUND_DIR)
from run_full_probe import run_one

OUT_JSON = os.path.join(LOWER_BOUND_DIR, "probe_dillon9_qr5.json")

def main():
    jobs = [
        {"name": "dillon9_6_1_2", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [6, 1, 2], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_6_2_1", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [6, 2, 1], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_5_2_2", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [5, 2, 2], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_5_3_1", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [5, 3, 1], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_4_3_2", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [4, 3, 2], "threads": 4, "cpu_limit": 120.0},
        {"name": "dillon9_4_4_1", "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json", "schedule": [4, 4, 1], "threads": 4, "cpu_limit": 120.0},
    ]
    results = []
    for cfg in jobs:
        res = run_one(cfg)
        results.append(res)
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)

if __name__ == "__main__":
    main()
