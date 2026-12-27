#!/usr/bin/env python3
"""Run full 248-design synthesis (31 circuits x {dom, hpc2_sym, hpc2_canon, hpc2_min} x {d=1, d=2})
via Yosys 0.33 in Docker (bounded to 4 cores / 12 GB RAM), verify RTL with Icarus Verilog 12.0,
and run post-synthesis netlist audit + Nangate45 gate-level simulation + exact gadget PINI check.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

WORK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(WORK, "scripts"))

import audit_and_sim as aas
import gen_masked_rtl_v4 as gmr

SLP_DIR = os.path.join(WORK, "slp_normalized")
RTL_DIR = os.path.join(WORK, "rtl")
SYNTH_DIR = os.path.join(WORK, "synth")
LIB_PATH = os.path.join(WORK, "lib/NangateOpenCellLibrary_typical.lib")
GADGETS = ("dom", "hpc2_sym", "hpc2_canon", "hpc2_min")


def make_tb_verilog(meta):
    n_shares = meta["n_shares"]
    n_rnd = meta["fresh_rnd_bits"]
    lat = meta["latency_cycles"]
    lut = meta["lut"]
    lines = [
        "`timescale 1ns/1ps",
        "module tb;",
        "    reg clk = 0;",
        "    always #5 clk = ~clk;",
    ]
    for i in range(6):
        lines.append(f"    reg [{n_shares-1}:0] x{i} = 0;")
    lines.append(f"    reg [{n_rnd-1}:0] rnd = 0;")
    for q in range(6):
        lines.append(f"    wire [{n_shares-1}:0] y{q};")
    port_conns = (
        [".clk(clk)"]
        + [f".x{i}(x{i})" for i in range(6)]
        + [".rnd(rnd)"]
        + [f".y{q}(y{q})" for q in range(6)]
    )
    lines.append(f"    sbox_masked dut ({', '.join(port_conns)});")
    lines.append("    reg [5:0] lut [0:63];")
    lines.append("    integer cyc, v, r_idx, seed;")
    lines.append("    reg [5:0] exp_q [0:511];")
    lines.append("    reg [5:0] got_y;")
    lines.append("    reg [31:0] tmp_sh;")
    lines.append("    initial begin")
    lines.append("        seed = 12345;")
    for idx, val in enumerate(lut):
        lines.append(f"        lut[{idx}] = 6'd{val};")
    lines.append(f"        for (cyc = 0; cyc < 256 + {lat - 1}; cyc = cyc + 1) begin")
    lines.append("            @(negedge clk);")
    lines.append("            v = cyc % 64;")
    lines.append("            if (cyc < 256) begin")
    lines.append(f"                exp_q[cyc + {lat - 1}] = lut[v];")
    lines.append("            end")
    for i in range(6):
        if n_shares == 2:
            lines.append("            tmp_sh = $urandom(seed) & 1;")
            lines.append(f"            x{i}[0] = tmp_sh[0];")
            lines.append(f"            x{i}[1] = tmp_sh[0] ^ ((v >> {i}) & 1);")
        else:
            lines.append("            tmp_sh = $urandom(seed);")
            lines.append(f"            x{i}[0] = tmp_sh[0];")
            lines.append(f"            x{i}[1] = tmp_sh[1];")
            lines.append(f"            x{i}[2] = tmp_sh[0] ^ tmp_sh[1] ^ ((v >> {i}) & 1);")
    lines.append(f"            for (r_idx = 0; r_idx < {n_rnd}; r_idx = r_idx + 1) begin")
    lines.append("                tmp_sh = $urandom(seed);")
    lines.append("                rnd[r_idx] = tmp_sh[0];")
    lines.append("            end")
    lines.append("            @(posedge clk);")
    lines.append("            #1;")
    lines.append(f"            if (cyc >= {lat - 1} && cyc < 256 + {lat - 1}) begin")
    lines.append("                got_y = {^y5, ^y4, ^y3, ^y2, ^y1, ^y0};")
    lines.append("                if (got_y !== exp_q[cyc]) begin")
    lines.append('                    $display("FAIL cyc=%0d got=%0d exp=%0d", cyc, got_y, exp_q[cyc]);')
    lines.append("                    $finish_and_return(1);")
    lines.append("                end")
    lines.append("            end")
    lines.append("        end")
    lines.append('        $display("IVERILOG_PASS_256");')
    lines.append("        $finish;")
    lines.append("    end")
    lines.append("endmodule")
    return "\n".join(lines)


def build_all_rtl():
    os.makedirs(RTL_DIR, exist_ok=True)
    os.makedirs(SYNTH_DIR, exist_ok=True)
    tasks = []
    for slp_path in sorted(glob.glob(os.path.join(SLP_DIR, "*.json"))):
        base = os.path.basename(slp_path).replace(".json", "")
        for gadget in GADGETS:
            for order in (1, 2):
                tag = f"{base}__{gadget}_d{order}"
                v_src, meta = gmr.generate_verilog(slp_path, gadget, order)
                open(os.path.join(RTL_DIR, f"{tag}.v"), "w").write(v_src)
                open(os.path.join(RTL_DIR, f"{tag}_tb.v"), "w").write(make_tb_verilog(meta))
                json.dump(meta, open(os.path.join(SYNTH_DIR, f"{tag}_meta.json"), "w"), indent=2)
                tasks.append(tag)
    return tasks


def write_container_runner(tags):
    runner_py = os.path.join(WORK, "scripts/_docker_synth_worker_v4.py")
    code = '''#!/usr/bin/env python3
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
'''
    open(runner_py, "w").write(code)
    json.dump(tags, open(os.path.join(SYNTH_DIR, "_tags.json"), "w"))


def run_docker_synth():
    cname = "tches_synth_worker_v4"
    subprocess.run(["docker", "rm", "-f", cname], capture_output=True)
    try:
        subprocess.run(
            [
                "docker", "run", "-d", "--name", cname,
                "--memory=12g", "--memory-swap=12g", "--cpus=4",
                "-v", f"{WORK}:/work",
                "tches-yosys:ubuntu24",
                "sleep", "3600",
            ],
            check=True,
            capture_output=True,
        )
        res = subprocess.run(
            ["docker", "exec", cname, "python3", "/work/scripts/_docker_synth_worker_v4.py"],
            capture_output=True,
            text=True,
        )
        print(res.stdout.strip())
        if res.returncode != 0:
            print(res.stderr.strip(), file=sys.stderr)
            res.check_returncode()
    finally:
        subprocess.run(["docker", "rm", "-f", cname], capture_output=True)


LIB_CELLS = aas.parse_liberty(LIB_PATH)


def audit_one_host(tag):
    meta = json.load(open(os.path.join(SYNTH_DIR, f"{tag}_meta.json")))
    jpath = os.path.join(SYNTH_DIR, f"{tag}_netlist.json")
    stat_txt = open(os.path.join(SYNTH_DIR, f"{tag}_stat.txt")).read()

    m_area = re.search(r"Chip area for top module '\\sbox_masked':\s*([0-9.]+)", stat_txt)
    assert m_area, f"Missing Yosys chip area in {tag}_stat.txt"
    yosys_area = float(m_area.group(1))

    pi, po, cells = aas.flatten_yosys_json(jpath, LIB_CELLS)
    area_info = aas.compute_area_and_ge(cells, LIB_CELLS)
    assert abs(area_info["total_area"] - yosys_area) < 1e-3, (
        f"Area mismatch {tag}: python={area_info['total_area']} yosys={yosys_area}"
    )

    comb_topo = aas.audit_netlist(pi, po, cells, LIB_CELLS, meta["latency_cycles"], meta["lut"])
    sim_vecs = aas.simulate_netlist(
        pi, po, cells, comb_topo, LIB_CELLS, meta["lut"], meta["latency_cycles"], meta["n_shares"], seed=2026
    )
    return {
        "tag": tag,
        "circuit_id": tag.split("__")[0] + "__" + tag.split("__")[1],
        "group": "certified" if tag.startswith("cert__") else "baseline",
        "name": meta["name"],
        "source": meta["source"],
        "gadget": meta["gadget"],
        "order": meta["order"],
        "n_shares": meta["n_shares"],
        "and_count": meta["and_count"],
        "xor_count": meta["xor_count"],
        "xnor_count": meta["xnor_count"],
        "not_count": meta["not_count"],
        "and_depth": meta["and_depth"],
        "latency_cycles": meta["latency_cycles"],
        "fresh_rnd_bits": meta["fresh_rnd_bits"],
        "sync_ff_count": meta["sync_ff_count"],
        "total_ff_cells": area_info["ff_cells"],
        "comb_cells": area_info["comb_cells"],
        "comb_area_um2": area_info["comb_area"],
        "seq_area_um2": area_info["seq_area"],
        "total_area_um2": area_info["total_area"],
        "comb_ge": area_info["comb_ge"],
        "seq_ge": area_info["seq_ge"],
        "total_ge": area_info["total_ge"],
        "share_isolation_audit": "PASS",
        "ff_depth_audit": f"PASS (exact {meta['latency_cycles']} FFs on all PI->PO paths)",
        "gate_sim_audit": f"PASS ({sim_vecs} pipelined vectors, 64/64 LUT parity)",
        "iverilog_rtl_audit": "PASS (256 pipelined vectors, 64/64 LUT parity)",
    }


def main():
    keep_netlists = "--keep-netlists" in sys.argv
    print("1. Generating 248 masked Verilog RTL + testbenches...")
    tags = build_all_rtl()
    write_container_runner(tags)
    print(f"   Generated {len(tags)} RTL+TB pairs.")

    print("2. Running Yosys synthesis + Icarus Verilog simulation in Docker (4 CPUs, 12G RAM)...")
    run_docker_synth()

    print("3. Running post-synthesis netlist audits & Nangate45 gate-level simulation...")
    with ProcessPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(audit_one_host, tags))
    print(f"   Audited and simulated {len(rows)}/{len(tags)} synthesized netlists: ALL PASS!")

    out_json = os.path.join(WORK, "hardware_results.json")
    payload = {
        "metadata": {
            "library": "NangateOpenCellLibrary_typical.lib",
            "library_url": "https://raw.githubusercontent.com/The-OpenROAD-Project/OpenROAD-flow-scripts/master/flow/platforms/nangate45/lib/NangateOpenCellLibrary_typical.lib",
            "library_repo_commit": "ab3f839e9229a2276ae3d50084233c7431d7bd2b",
            "library_sha256": "8d540a4d4cf6d09d27c87ad067857a9c0c2eeb023ab7a56e058cd3113db4e9b1",
            "nand2_x1_area_um2": LIB_CELLS["NAND2_X1"]["area"],
            "dff_x1_area_um2": LIB_CELLS["DFF_X1"]["area"],
            "xor2_x1_area_um2": LIB_CELLS["XOR2_X1"]["area"],
            "yosys_version": "Yosys 0.33 (Ubuntu 24.04)",
            "iverilog_version": "Icarus Verilog 12.0",
            "gadget_specs": {
                "dom": {
                    "latency_per_and": 1,
                    "rnd_d1": 1,
                    "rnd_d2": 3,
                    "ffs_d1": 4,
                    "ffs_d2": 9,
                    "role": "non-PINI reference cost floor",
                },
                "hpc2_sym": {
                    "latency_per_and": 2,
                    "rnd_d1": 1,
                    "rnd_d2": 3,
                    "ffs_d1": 13,
                    "ffs_d2": 30,
                    "role": "symmetric 2-cycle self-contained d-PINI HPC2 (matches v3)",
                },
                "hpc2_canon": {
                    "latency_per_and": 2,
                    "rnd_d1": 1,
                    "rnd_d2": 3,
                    "ffs_d1": 11,
                    "ffs_d2": 27,
                    "role": "canonical staggered MSKand_HPC2.v (Cassiers et al., IEEE TC 2021), shared ina sync_dff",
                },
                "hpc2_min": {
                    "latency_per_and": 2,
                    "rnd_d1": 1,
                    "rnd_d2": 3,
                    "ffs_d1": 9,
                    "ffs_d2": 24,
                    "role": "canonical staggered MSKand_HPC2.v with shared ina and inb_prev sync_dff",
                },
            },
            "missing_baseline_asts": [
                "BDM26 (seduval/implem-sbox@6500beee & tches-2026-a26.zip): Q_2256^-1 (13/68), GF(2^6) X^31 (21/100), SC2000-6 (28/128), SPEEDY_BDM (20/87), GF(2^6) X^15 (18/104); caramba.loria.fr/sbox precomputation tables timed out.",
                "seduval/implem-sbox companion power-map ASTs: X^11 (16 AND), X^13 (16 AND), X^19 (18 AND), X^21 (10 AND).",
                "SLICE (TCHES 2026(3), tches-2026-a37.zip): FIDES-96 (12/51) AST is not in the artifact archive (only Dillon-2010 AD=3 12/51 and AD=2 20/69 are included).",
            ],
            "note_generated_rtl_and_netlists": "Generated Verilog RTL and Yosys JSON netlists are deterministically regenerated by running python3 scripts/run_matrix_v4.py inside Docker (tches-yosys:ubuntu24); they are not committed directly in hardware_eval/.",
        },
        "results": rows,
    }
    json.dump(payload, open(out_json, "w"), indent=2)
    print(f"Wrote {out_json} ({len(rows)} rows).")

    # Run exact gadget-level PINI proof on synthesized Dillon-10 gadgets BEFORE cleaning synth/
    print("4. Running exact exhaustive gadget-level glitch-extended d-PINI check on Nangate45 netlists...")
    import verify_pini_exact as vpe
    pini_res = vpe.run_all(SYNTH_DIR, LIB_CELLS)
    pini_out = os.path.join(WORK, "pini_audit_results.json")
    json.dump(pini_res, open(pini_out, "w"), indent=2)
    print(f"   Wrote {pini_out}.")

    if not keep_netlists:
        # Keep tches_v4/hardware_eval/ lean so disk stays clean and reproducibility claims stay exact.
        shutil.rmtree(RTL_DIR, ignore_errors=True)
        shutil.rmtree(SYNTH_DIR, ignore_errors=True)
        print("   Cleaned temporary rtl/ and synth/ directories.")


if __name__ == "__main__":
    main()
