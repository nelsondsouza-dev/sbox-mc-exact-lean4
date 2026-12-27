#!/usr/bin/env python3
import json
import os
import re
import shutil
import subprocess
import sys
import time

WORK = os.environ.get("PROLEAD_WORK_DIR", os.path.dirname(os.path.abspath(__file__)))
PROLEAD_BIN = os.environ.get("PROLEAD_BIN", "/work/PROLEAD/release/PROLEAD")
LIB_JSON = os.environ.get("PROLEAD_LIB_JSON", "/work/PROLEAD/libs/nang45.json")
RESULTS_DIR = os.path.join(WORK, "results")


def resolve_prolead_cwd(prolead_bin, fallback):
    if os.sep in prolead_bin:
        bin_dir = os.path.dirname(os.path.abspath(prolead_bin))
        parent = os.path.dirname(bin_dir) if os.path.basename(bin_dir) == "release" else bin_dir
        if os.path.isdir(parent):
            return parent
    return fallback

manifest = json.load(open(os.path.join(WORK, "manifest.json")))


def make_config(meta, transitional, n_sims, n_step, piped=True):
    n_shares = meta["n_shares"]
    n_rnd = meta["fresh_rnd_bits"]
    lat = meta["latency_cycles"]
    # Cycle 0 drives primary inputs before the 1st active posedge at cycle 1;
    # output registers settle at cycle `lat`, so total clock cycles = lat + 1.
    n_cycles = lat + 1

    # Use a fixed input with non-zero expected output for all three S-boxes:
    # dillon: lut[1] = 54 (6'b110110); fides: lut[0] = 54 (6'b110110); speedy6: lut[0] = 8 (6'b001000).
    fixed_in = 1 if meta["lut"][0] == 0 else 0
    fixed_in_str = f"6'b{fixed_in:06b}"
    exp_out_val = meta["lut"][fixed_in]
    assert exp_out_val != 0
    exp_out_str = f"6'b{exp_out_val:06b}"

    out_shares = [
        "{" + ",".join(f"y{q}[{s}]" for q in range(5, -1, -1)) + "}"
        for s in range(n_shares)
    ]
    seq = [
        {
            "signals": [
                {
                    "name": "{" + ",".join(f"x{q}[{s}]" for q in range(5, -1, -1)) + "}",
                    "value": f"group_in{s}[5:0]",
                }
                for s in range(n_shares)
            ]
        }
    ]
    if piped:
        for _ in range(1, n_cycles):
            seq.append(
                {
                    "signals": [
                        {
                            "name": "{" + ",".join(f"x{q}[{s}]" for q in range(5, -1, -1)) + "}",
                            "value": "6'b$$$$$$",
                        }
                        for s in range(n_shares)
                    ]
                }
            )

    return {
        "analysis_strategy": "sca",
        "performance": {
            "max_number_of_threads": "2",
            "minimize_probing_sets": "aggressive",
            "number_of_entries_in_report": 10,
        },
        "simulation": {
            "groups": ["6'b$$$$$$", fixed_in_str],
            "number_of_clock_cycles": n_cycles,
            "always_random_inputs": [f"rnd[{n_rnd - 1}:0]"],
            "output_shares": out_shares,
            "expected_output": ["6'b$$$$$$", exp_out_str],
            "input_sequence": seq,
            "number_of_simulations": n_sims,
            "number_of_simulations_per_step": n_step,
        },
        "hardware": {
            "clock_signal_name": "clk",
        },
        "side_channel_analysis": {
            "order": meta["order"],
            "transitional_leakage": transitional,
        },
    }


def run_one(tag, trans, n_sims, n_step, out_root, suffix=""):
    mode = "glitch_trans" if trans else "glitch_only"
    run_id = f"{tag}__{mode}{suffix}"
    rdir = os.path.join(out_root, run_id)
    os.makedirs(rdir, exist_ok=True)
    cfg_path = os.path.join(rdir, "config.json")
    log_path = os.path.join(rdir, "prolead.log")
    design_path = os.path.join(WORK, "gate", f"{tag}.v")

    cfg = make_config(manifest[tag], trans, n_sims, n_step, piped=True)
    with open(cfg_path, "w") as f:
        json.dump(cfg, f, indent=2)

    t0 = time.time()
    cmd = [
        PROLEAD_BIN,
        "-l", LIB_JSON,
        "-n", "nang45",
        "-d", design_path,
        "-m", "sbox_masked",
        "-c", cfg_path,
        "-r", rdir,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=resolve_prolead_cwd(PROLEAD_BIN, WORK))
    dt = time.time() - t0
    combined = res.stdout + "\n" + res.stderr
    with open(log_path, "w") as f:
        f.write(combined)

    last_row = None
    probe_stats = None
    for line in combined.splitlines():
        if re.search(r"\|\s+\d+-\d+:\d+:\d+\s+\|", line):
            last_row = line
        elif re.search(r"\|\s+\d+\s+\|\s+\d+\s+\|\s+\d+\s+\|", line):
            probe_stats = line

    status = "ERROR"
    max_log10p = None
    worst_probe = None
    sims_done = None
    sims_req = None
    mem_str = None
    if res.returncode == 0 and last_row:
        parts = [p.strip() for p in last_row.strip("|").split("|")]
        # Strip leading timestamp prefix from parts[0] if present
        if len(parts) >= 7:
            mem_str = parts[2] if len(parts) > 7 else parts[1]
            # Find the field containing '/'
            for idx, p in enumerate(parts):
                if "/" in p and p.replace("/", "").replace(" ", "").isdigit():
                    sim_parts = [s.strip() for s in p.split("/")]
                    sims_done = int(sim_parts[0])
                    sims_req = int(sim_parts[1])
                    mem_str = parts[idx - 1]
                    worst_probe = parts[idx + 1]
                    max_log10p = parts[idx + 2]
                    status = parts[idx + 3]
                    break

    std_probes = ext_probes = probing_sets = None
    if probe_stats:
        p_parts = [p.strip() for p in probe_stats.split("|") if p.strip()]
        # p_parts[0] is timestamp/first cell, find integers
        ints = [int(x) for x in p_parts if x.isdigit()]
        if len(ints) >= 3:
            std_probes, ext_probes, probing_sets = ints[0], ints[1], ints[2]

    rec = {
        "run_id": run_id,
        "tag": tag,
        "mode": mode,
        "n_cycles": cfg["simulation"]["number_of_clock_cycles"],
        "fixed_in": cfg["simulation"]["groups"][1],
        "expected_out": cfg["simulation"]["expected_output"][1],
        "returncode": res.returncode,
        "elapsed_sec": round(dt, 2),
        "status": status,
        "max_neg_log10_p": max_log10p,
        "worst_probe": worst_probe,
        "sims_done": sims_done,
        "sims_req": sims_req,
        "memory": mem_str,
        "std_probes": std_probes,
        "ext_probes": ext_probes,
        "probing_sets": probing_sets,
    }
    print(
        f"[{run_id}] rc={res.returncode} dt={dt:.1f}s status={status} "
        f"-log10(p)={max_log10p} sims={sims_done}/{sims_req} "
        f"sets={probing_sets} probe={worst_probe}",
        flush=True,
    )
    return rec


if __name__ == "__main__":
    mode_arg = sys.argv[1] if len(sys.argv) > 1 else "full"
    if mode_arg == "smoke":
        smoke_dir = os.path.join(WORK, "smoke_results")
        shutil.rmtree(smoke_dir, ignore_errors=True)
        os.makedirs(smoke_dir, exist_ok=True)
        for tag in ("dillon__dom_d1", "fides__dom_d1", "dillon__hpc2_min_d1", "fides__hpc2_min_d1"):
            rec = run_one(tag, True, 16384, 16384, smoke_dir)
            assert rec["returncode"] == 0, f"Smoke failed for {tag}"
    else:
        shutil.rmtree(RESULTS_DIR, ignore_errors=True)
        os.makedirs(RESULTS_DIR, exist_ok=True)
        RUNS = [
            ("dillon__dom_d1", False, 131072, 32768, ""),
            ("dillon__dom_d1", True, 131072, 32768, ""),
            ("dillon__hpc2_min_d1", False, 524288, 131072, ""),
            ("dillon__hpc2_min_d1", True, 524288, 131072, ""),
            ("dillon__hpc2_canon_d1", True, 524288, 131072, ""),
            ("fides__dom_d1", False, 131072, 32768, ""),
            ("fides__dom_d1", True, 131072, 32768, ""),
            ("fides__hpc2_min_d1", False, 524288, 131072, ""),
            ("fides__hpc2_min_d1", True, 1048576, 131072, "_1M"),
            ("fides__hpc2_canon_d1", True, 1048576, 131072, ""),
            ("speedy6__dom_d1", False, 131072, 32768, ""),
            ("speedy6__dom_d1", True, 131072, 32768, ""),
            ("speedy6__hpc2_min_d1", False, 524288, 131072, ""),
            ("speedy6__hpc2_min_d1", True, 1572864, 131072, ""),
            ("speedy6__hpc2_canon_d1", True, 1572864, 131072, ""),
        ]
        summary = []
        for tag, trans, n_sims, n_step, suffix in RUNS:
            rec = run_one(tag, trans, n_sims, n_step, RESULTS_DIR, suffix=suffix)
            summary.append(rec)
            with open(os.path.join(RESULTS_DIR, "summary_d1.json"), "w") as f:
                json.dump(summary, f, indent=2)
