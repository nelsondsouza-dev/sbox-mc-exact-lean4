#!/usr/bin/env python3
import json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

TAGS = json.load(open("/work/synth/_tags.json"))

def run_one(tag):
    v_file = f"/work/rtl/{tag}.v"
    tb_file = f"/work/rtl/{tag}_tb.v"
    sim_bin = f"/tmp/{tag}.vvp"
    json_out = f"/work/synth/{tag}_netlist.json"
    stat_out = f"/work/synth/{tag}_stat.txt"
    ys_cmd = (
        f"read_liberty -lib /work/lib/NangateOpenCellLibrary_typical.lib; "
        f"read_verilog {v_file}; "
        f"synth -top sbox_masked; "
        f"dfflibmap -liberty /work/lib/NangateOpenCellLibrary_typical.lib; "
        f"abc -liberty /work/lib/NangateOpenCellLibrary_typical.lib; "
        f"opt_clean -purge; "
        f"tee -q -o {stat_out} stat -top sbox_masked -liberty /work/lib/NangateOpenCellLibrary_typical.lib; "
        f"write_json {json_out}"
    )
    r1 = subprocess.run(["yosys", "-q", "-p", ys_cmd], capture_output=True, text=True)
    if r1.returncode != 0:
        return (tag, False, f"yosys failed: {r1.stderr}")
    r2 = subprocess.run(["iverilog", "-o", sim_bin, v_file, tb_file], capture_output=True, text=True)
    if r2.returncode != 0:
        return (tag, False, f"iverilog compile failed: {r2.stderr}")
    r3 = subprocess.run(["vvp", sim_bin], capture_output=True, text=True)
    if os.path.exists(sim_bin):
        os.remove(sim_bin)
    if r3.returncode != 0 or "IVERILOG_PASS_256" not in r3.stdout:
        return (tag, False, f"vvp failed: {r3.stdout} {r3.stderr}")
    return (tag, True, "OK")

with ProcessPoolExecutor(max_workers=4) as ex:
    results = list(ex.map(run_one, TAGS))

fails = [r for r in results if not r[1]]
print(f"Docker batch complete: {len(results) - len(fails)}/{len(results)} passed")
if fails:
    for f in fails[:10]:
        print("FAIL:", f)
    sys.exit(1)
