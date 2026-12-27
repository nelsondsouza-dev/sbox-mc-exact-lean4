#!/usr/bin/env python3
"""Standalone symmetry-breaking and lower-bound SAT cross-checks -> probe_crosschecks.json."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_full_probe import run_one

OUT_JSON = os.path.join(HERE, "probe_crosschecks.json")


def main():
    jobs = [
        {
            "name": "gate1_anf_dillon_3_2_ord",
            "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json",
            "schedule": [3, 2],
            "order_sym_break": True,
            "rref_sym_break": False,
            "threads": 1,
            "cpu_limit": 15.0,
        },
        {
            "name": "dillon9_4_2_3_ord",
            "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json",
            "schedule": [4, 2, 3],
            "order_sym_break": True,
            "rref_sym_break": False,
            "threads": 1,
            "cpu_limit": 30.0,
        },
        {
            "name": "dillon9_4_2_3_nosym",
            "slp_file": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json",
            "schedule": [4, 2, 3],
            "order_sym_break": False,
            "rref_sym_break": False,
            "threads": 1,
            "cpu_limit": 30.0,
        },
        {
            "name": "q2260_11_6_5_ord",
            "slp_file": "base_seduval__q2260_inv.json",
            "schedule": [6, 5],
            "order_sym_break": True,
            "rref_sym_break": False,
            "threads": 1,
            "cpu_limit": 30.0,
        },
        {
            "name": "q2260_11_1_10_rref",
            "slp_file": "base_seduval__q2260_inv.json",
            "schedule": [1, 10],
            "order_sym_break": True,
            "rref_sym_break": True,
            "threads": 1,
            "cpu_limit": 15.0,
        },
    ]
    results = []
    for cfg in jobs:
        results.append(run_one(cfg))
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
