#!/usr/bin/env python3
"""Generate masked Verilog RTL and Yosys Nangate45 gate-level netlists for PROLEAD."""
import argparse
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HW_DIR = os.path.join(os.path.dirname(HERE), "hardware_eval")
HW_SCRIPTS = os.path.join(HW_DIR, "scripts")
HW_SLP = os.path.join(HW_DIR, "slp_normalized")
HW_LIB = os.path.join(HW_DIR, "lib", "NangateOpenCellLibrary_typical.lib")
WORK = os.environ.get("PROLEAD_WORK_DIR", HERE)
DOCKER_IMAGE = os.environ.get("YOSYS_DOCKER_IMAGE", "tches-yosys:ubuntu24")

sys.path.insert(0, HW_SCRIPTS)
import gen_masked_rtl_v4 as gmr

CIRCUITS = {
    "dillon": os.path.join(HW_SLP, "cert__dillon_2010_6bit_10and_ad3_43g_slp.json"),
    "fides": os.path.join(HW_SLP, "cert__fides_ches2013_6bit_10and_ad3_slp.json"),
    "speedy6": os.path.join(HW_SLP, "cert__speedy6_official_15and_ad3_slp.json"),
}
GADGETS = ("hpc2_min", "hpc2_canon", "dom")
ORDERS = (1, 2)


def synth_one(tag, rtl_path, gate_path, stat_path):
    ys_cmd_local = (
        f"read_liberty -lib {HW_LIB}; "
        f"read_verilog {rtl_path}; "
        f"hierarchy -check -top sbox_masked; "
        f"setattr -mod -set keep_hierarchy 1; "
        f"synth -top sbox_masked; "
        f"dfflibmap -liberty {HW_LIB}; "
        f"abc -liberty {HW_LIB}; "
        f"opt_clean -purge; "
        f"tee -q -o {stat_path} stat -top sbox_masked -liberty {HW_LIB}; "
        f"write_verilog -noattr -noexpr {gate_path}"
    )
    if shutil.which("yosys"):
        cmd = ["yosys", "-q", "-p", ys_cmd_local]
    elif shutil.which("docker"):
        ys_cmd_ctr = (
            f"read_liberty -lib /lib/NangateOpenCellLibrary_typical.lib; "
            f"read_verilog /work/rtl/{tag}.v; "
            f"hierarchy -check -top sbox_masked; "
            f"setattr -mod -set keep_hierarchy 1; "
            f"synth -top sbox_masked; "
            f"dfflibmap -liberty /lib/NangateOpenCellLibrary_typical.lib; "
            f"abc -liberty /lib/NangateOpenCellLibrary_typical.lib; "
            f"opt_clean -purge; "
            f"tee -q -o /work/gate/{tag}_stat.txt stat -top sbox_masked -liberty /lib/NangateOpenCellLibrary_typical.lib; "
            f"write_verilog -noattr -noexpr /work/gate/{tag}.v"
        )
        cmd = [
            "docker", "run", "--rm", "--cpus=4", "--memory=12g",
            "-v", f"{os.path.dirname(HW_LIB)}:/lib:ro",
            "-v", f"{os.path.abspath(WORK)}:/work",
            DOCKER_IMAGE, "yosys", "-q", "-p", ys_cmd_ctr,
        ]
    else:
        raise RuntimeError("Neither local 'yosys' nor 'docker' is available; pass --rtl-only to skip synthesis.")

    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Yosys synthesis failed for {tag}:\n{res.stderr}\n{res.stdout}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rtl-only", action="store_true", help="Emit RTL and manifest.json without running Yosys.")
    args = parser.parse_args()

    rtl_dir = os.path.join(WORK, "rtl")
    gate_dir = os.path.join(WORK, "gate")
    os.makedirs(rtl_dir, exist_ok=True)
    os.makedirs(gate_dir, exist_ok=True)

    manifest = {}
    for cname, slp_path in CIRCUITS.items():
        for gadget in GADGETS:
            for order in ORDERS:
                tag = f"{cname}__{gadget}_d{order}"
                v_src, meta = gmr.generate_verilog(slp_path, gadget, order)
                v_path = os.path.join(rtl_dir, f"{tag}.v")
                with open(v_path, "w") as f:
                    f.write(v_src)
                manifest[tag] = meta

    with open(os.path.join(WORK, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Generated {len(manifest)} RTL files in {rtl_dir}")

    if not args.rtl_only:
        for tag in manifest:
            rtl_path = os.path.join(rtl_dir, f"{tag}.v")
            gate_path = os.path.join(gate_dir, f"{tag}.v")
            stat_path = os.path.join(gate_dir, f"{tag}_stat.txt")
            synth_one(tag, rtl_path, gate_path, stat_path)
            print(f"Synthesized {gate_path}", flush=True)


if __name__ == "__main__":
    main()
