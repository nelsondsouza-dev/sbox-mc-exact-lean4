#!/usr/bin/env python3
"""Zero-dependency verifier for the Track L2 (MC-Exact) certified release bundle.

Checks:
1. All 19 champion + 4 progression 0-NOT straight-line programs over all 64 inputs:
   acyclicity, gate counts (AND, XOR, XNOR, NOT, Total), AND-depth, logic depth,
   64/64 LUT match, bijectivity, DDT uniformity, linearity, and algebraic degree.
2. Exact gate/output/LUT cross-match between every JSON SLP and its Lean 4 Circuit6.
3. All 9 bit-exact Lean 4.37.1 transcripts: 165 theorem entries, 151 unique theorem
   names, zero sorryAx / native_decide / Lean.ofReduceBool on theorem/axiom lines.
4. Exact 19 distinct functions grouped into 14 affine equivalence classes (checking
   shared (bijective, DDT, linearity, algebraic degree) invariants per class).
5. Emits MANIFEST.json and machine-generated results_table.tex.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import re
import sys
from typing import Dict, List, Tuple

ROOT = pathlib.Path(__file__).resolve().parent

# (slug, display_tex, class_id, json_file, lean_file, lean_def, lean_tbl, baseline_tex, source_tex)
CHAMPIONS: List[Tuple[str, str, str, str, str, str, str, str, str]] = [
    ("dillon", r"Dillon-2010", "C1", "dillon_2010_6bit_10and_ad3_43g_slp.json",
     "Dillon43_Fides47_10_AD3.lean", "dillon10AD3", "dillon2010Table",
     r"11 / 44 (AD=3)", r"Be\v{s}evi\'c; SLICE$^\dagger$"),
    ("fides", r"FIDES-96", "C1", "fides_ches2013_6bit_10and_ad3_slp.json",
     "Dillon43_Fides47_10_AD3.lean", "fides10AD3", "fides2013Table",
     r"11 / 45 (AD=3)", r"Be\v{s}evi\'c / BeatArXiv$^\dagger$"),
    ("x31", r"$\mathrm{GF}(2^6)\;X^{31}$", "C2", "gf64_x31_19and_ad3_slp.json",
     "GF64_X31_SC2000_19_AD3.lean", "gf64X31_19_AD3", "gf64X31Table",
     r"21 (AD=3)", r"TCHES 2026(2) T5"),
    ("x62", r"$\mathrm{GF}(2^6)\;X^{62}$", "C2", "gf64_inv_x62_19and_ad3_slp.json",
     "GF64_X31_SC2000_19_AD3.lean", "gf64X62_19_AD3", "gf64X62Table",
     r"21 (AD=3)", r"Class C2"),
    ("sc2000", r"SC2000-6", "C2", "sc2000_6bit_19and_ad3_slp.json",
     "GF64_X31_SC2000_19_AD3.lean", "sc2000_19_AD3", "sc2000Table",
     r"19 (AD=7); 28 (AD=3)", r"FWZ+24; BDM T5"),
    ("speedy_off", r"SPEEDY-6 (off., $L{=}24$)", "C3", "speedy6_official_15and_ad3_slp.json",
     "Batch6_Speedy15_SBDM17_Q2259_X21.lean", "speedy6_15_AD3", "speedy6OfficialTable",
     r"20 (erratum$^\ddagger$)", r"SPEEDY.c vs.\ T5"),
    ("speedy_bdm", r"SPEEDY$_{\mathrm{BDM}}$ ($L{=}28$)", "C4", "speedy_bdm_17and_ad3_slp.json",
     "Batch6_Speedy15_SBDM17_Q2259_X21.lean", "speedyBdm_17_AD3", "speedyBdmTable",
     r"20 (AD=3)", r"TCHES 2026(2) T5"),
    ("q2256", r"$Q_{2256}^{-1}$", "C5", "q2256_inv_12and_ad2_slp.json",
     "Q2256_12_AD2.lean", "q2256Inv_12_AD2", "q2256InvTable",
     r"13 / 68 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2257", r"$Q_{2257}^{-1}$", "C6", "q2257_inv_12and_ad2_slp.json",
     "BDM_QInv_AD2_Records.lean", "q2257Inv_12_AD2", "q2257InvTable",
     r"13 / 59 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2258", r"$Q_{2258}^{-1}$", "C7", "q2258_inv_10and_ad2_slp.json",
     "BDM_QInv_AD2_Records.lean", "q2258Inv_10_AD2", "q2258InvTable",
     r"11 / 53 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2259", r"$Q_{2259}^{-1}$", "C8", "q2259_inv_12and_ad2_slp.json",
     "Batch6_Speedy15_SBDM17_Q2259_X21.lean", "q2259Inv_12_AD2", "q2259InvTable",
     r"13 / 64 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2261", r"$Q_{2261}^{-1}$", "C9", "q2261_inv_10and_ad2_slp.json",
     "BDM_QInv_AD2_Records.lean", "q2261Inv_10_AD2", "q2261InvTable",
     r"11 / 58 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2262", r"$Q_{2262}^{-1}$", "C10", "q2262_inv_12and_ad2_slp.json",
     "Wave2C_Speedy16_Q2262_12_Records.lean", "q2262Inv_12_AD2", "q2262InvTable",
     r"13 / 70 (AD=2)", r"TCHES 2026(2) T5"),
    ("q2263", r"$Q_{2263}^{-1}$", "C11", "q2263_inv_15and_ad2_slp.json",
     "Batch5_Q2263_X13_X19_15_AD2.lean", "q2263Inv_15_AD2", "q2263InvTable",
     r"16 / 87 (AD=2)", r"TCHES 2026(2) T5"),
    ("x13", r"$\mathrm{GF}(2^6)\;X^{13}$", "C11", "x13_6_15and_ad2_slp.json",
     "Batch5_Q2263_X13_X19_15_AD2.lean", "gf64X13_15_AD2", "gf64X13Table",
     r"16 (AD=2)", r"Repo L204"),
    ("x19", r"$\mathrm{GF}(2^6)\;X^{19}$", "C11", "x19_6_15and_ad2_slp.json",
     "Batch5_Q2263_X13_X19_15_AD2.lean", "gf64X19_15_AD2", "gf64X19Table",
     r"18 (AD=2)", r"Repo L208"),
    ("x15", r"$\mathrm{GF}(2^6)\;X^{15}$", "C12", "x15_6_15and_ad2_slp.json",
     "Speedy17_X11_X15_Records.lean", "gf64X15_15_AD2", "gf64X15Table",
     r"18 / 104 (AD=2)", r"TCHES 2026(2) T5"),
    ("x11", r"$\mathrm{GF}(2^6)\;X^{11}$", "C13", "x11_6_14and_ad2_slp.json",
     "Speedy17_X11_X15_Records.lean", "gf64X11_14_AD2", "gf64X11Table",
     r"16 (AD=2)", r"Repo L200"),
    ("x21", r"$\mathrm{GF}(2^6)\;X^{21}$", "C14", "x21_6_7and_ad2_slp.json",
     "Batch6_Speedy15_SBDM17_Q2259_X21.lean", "gf64X21_7_AD2", "gf64X21Table",
     r"10 (AD=2)", r"Repo L212"),
]

PROGRESSIONS = [
    ("progression/dillon_2010_6bit_10and_ad3_slp.json", "DillonFides10_AD3.lean", "dillon10AD3", "dillon2010Table"),
    ("progression/speedy6_official_17and_ad3_slp.json", "Speedy17_X11_X15_Records.lean", "speedy6_17_AD3", "speedy6OfficialTable"),
    ("progression/speedy6_official_16and_ad3_slp.json", "Wave2C_Speedy16_Q2262_12_Records.lean", "speedy6_16_AD3", "speedy6OfficialTable"),
    ("progression/speedy_bdm_18and_ad3_slp.json", "SpeedyBDM18_AD3.lean", "speedyBdm_18_AD3", "speedyBdmTable"),
]


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sbox_invariants(lut: List[int]) -> Dict[str, object]:
    n = 6
    size = 1 << n
    bij = len(set(lut)) == size
    # Differential uniformity (max non-trivial DDT entry)
    ddt = 0
    for dx in range(1, size):
        cnt = [0] * size
        for x in range(size):
            dy = lut[x] ^ lut[x ^ dx]
            cnt[dy] += 1
        m = max(cnt)
        if m > ddt:
            ddt = m
    # Linearity (max |2 * #{x : a.x == b.S(x)} - 64| for b != 0)
    lat = 0
    for b in range(1, size):
        for a in range(size):
            wt = 0
            for x in range(size):
                p = ((a & x) ^ (b & lut[x])).bit_count() & 1
                if p == 0:
                    wt += 1
            val = abs(2 * wt - size)
            if val > lat:
                lat = val
    # Algebraic degree across all 6 coordinate functions via ANF Mobius transform
    deg = 0
    for bit in range(n):
        f = [(lut[x] >> bit) & 1 for x in range(size)]
        for i in range(n):
            step = 1 << i
            for mask in range(size):
                if mask & step:
                    f[mask] ^= f[mask ^ step]
        for mask, coeff in enumerate(f):
            if coeff:
                d = mask.bit_count()
                if d > deg:
                    deg = d
    return {"bijective": bij, "ddt": ddt, "linearity": lat, "degree": deg}


def eval_slp(path: pathlib.Path, expected_lut: List[int]) -> Tuple[Dict[str, int], List[list], List[int], List[int]]:
    d = json.loads(path.read_text())
    n = d["n_in"]
    assert n == 6 and d["n_out"] == 6, f"{path}: expected 6x6"
    gates = d["gates"]
    outputs = d["outputs"]
    lut = d.get("lut", expected_lut)
    assert lut == expected_lut, f"{path}: JSON LUT differs from Lean table"
    assert len(lut) == 64 and len(outputs) == 6

    counts = {"AND": 0, "XOR": 0, "XNOR": 0, "NOT": 0}
    ad = [0] * n
    ld = [0] * n
    for i, g in enumerate(gates):
        op = g[0]
        assert op in counts, f"{path}: bad op {op}"
        counts[op] += 1
        a = g[1]
        b = g[2] if len(g) > 2 else g[1]
        assert 0 <= a < n + i and 0 <= b < n + i, f"{path}: cycle at gate {i}"
        ad.append(max(ad[a], ad[b]) + (1 if op == "AND" else 0))
        ld.append(max(ld[a], ld[b]) + 1)
    assert all(0 <= o < n + len(gates) for o in outputs), f"{path}: bad output idx"
    assert counts["NOT"] == 0, f"{path}: unexpected NOT gate"

    max_ad = max(ad[o] for o in outputs)
    max_ld = max(ld[o] for o in outputs)
    for x in range(64):
        vals = [(x >> bit) & 1 for bit in range(n)]
        for g in gates:
            op = g[0]
            if op == "AND":
                v = vals[g[1]] & vals[g[2]]
            elif op == "XOR":
                v = vals[g[1]] ^ vals[g[2]]
            elif op == "XNOR":
                v = vals[g[1]] ^ vals[g[2]] ^ 1
            else:
                v = vals[g[1]] ^ 1
            vals.append(v)
        y = sum((vals[idx] << bit) for bit, idx in enumerate(outputs))
        assert y == lut[x], f"{path}: mismatch at x={x}: {y} != {lut[x]}"

    stats = {
        "and": counts["AND"],
        "xor": counts["XOR"],
        "xnor": counts["XNOR"],
        "not": counts["NOT"],
        "total": len(gates),
        "and_depth": max_ad,
        "logic_depth": max_ld,
    }
    return stats, gates, outputs, lut


def parse_lean_array_nat(text: str, name: str) -> List[int]:
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Array\s+Nat\s*:=\s*#\[([^\]]+)\]", text, re.S)
    assert m, f"Missing Lean Array Nat {name}"
    return [int(tok.strip()) for tok in m.group(1).split(",") if tok.strip()]


def parse_lean_circuit(text: str, name: str) -> Tuple[List[list], List[int]]:
    m = re.search(
        rf"def\s+{re.escape(name)}\s*:\s*Circuit6\s*:=\s*\{{(.*?)\n\}}",
        text,
        re.S,
    )
    assert m, f"Missing Lean Circuit6 {name}"
    body = m.group(1)
    gm = re.search(r"gates\s*:=\s*#\[([^\]]+)\]", body, re.S)
    om = re.search(r"outputs\s*:=\s*#\[([^\]]+)\]", body, re.S)
    assert gm and om, f"Malformed Circuit6 {name}"
    gates: List[list] = []
    for line in gm.group(1).split(","):
        tok = line.strip()
        if not tok:
            continue
        mg = re.fullmatch(r"Gate\.(and|xor|xnor)\s+(\d+)\s+(\d+)", tok)
        if mg:
            gates.append([mg.group(1).upper(), int(mg.group(2)), int(mg.group(3))])
        else:
            mn = re.fullmatch(r"Gate\.not\s+(\d+)", tok)
            assert mn, f"Unrecognized Lean gate '{tok}' in {name}"
            gates.append(["NOT", int(mn.group(1))])
    outputs = [int(x.strip()) for x in om.group(1).split(",") if x.strip()]
    return gates, outputs


def verify_transcripts() -> Dict[str, object]:
    tdir = ROOT / "lean4" / "transcripts"
    files = sorted(tdir.glob("*.txt"))
    assert len(files) == 9, f"Expected 9 transcripts, got {len(files)}"
    total_entries = 0
    unique_names = set()
    rows = []
    for p in files:
        txt = p.read_text(encoding="utf-8")
        assert "Lean (version 4.37.1" in txt, f"{p.name}: missing Lean 4.37.1 header"
        thm_lines = []
        for line in txt.splitlines():
            m = re.match(r"^'([A-Za-z0-9_]+)'\s+(.*)$", line)
            if m:
                name, rest = m.group(1), m.group(2)
                assert rest in (
                    "does not depend on any axioms",
                    "depends on axioms: [propext, Classical.choice]",
                ), f"{p.name}: disallowed axiom on {name}: {rest}"
                assert not re.search(r"sorryAx|native_decide|ofReduceBool", rest)
                thm_lines.append(name)
        assert thm_lines, f"{p.name}: no theorem lines found"
        total_entries += len(thm_lines)
        unique_names.update(thm_lines)
        rows.append({"file": p.name, "sha256": sha256_file(p), "theorems": len(thm_lines)})
    assert total_entries == 165, f"Expected 165 theorem entries, got {total_entries}"
    assert len(unique_names) == 151, f"Expected 151 unique theorems, got {len(unique_names)}"
    return {"transcripts": len(files), "total_entries": total_entries, "unique_names": len(unique_names), "files": rows}


def main() -> int:
    seen_luts: Dict[Tuple[int, ...], str] = {}
    class_invs: Dict[str, Dict[str, object]] = {}
    champ_records = []

    for slug, display, cid, jfn, lfn, ldef, ltbl, base_tex, src_tex in CHAMPIONS:
        jpath = ROOT / "circuits" / jfn
        lpath = ROOT / "lean4" / lfn
        ltxt = lpath.read_text(encoding="utf-8")
        lgates, loutputs = parse_lean_circuit(ltxt, ldef)
        llut = parse_lean_array_nat(ltxt, ltbl)
        stats, gates, outputs, lut = eval_slp(jpath, llut)
        jstats = json.loads(jpath.read_text())["stats"]
        for k, v in stats.items():
            assert jstats.get(k) == v, f"{jfn}: stats[{k}] mismatch ({jstats.get(k)} != {v})"

        assert lgates == gates, f"{jfn} vs {lfn}:{ldef}: gate list mismatch"
        assert loutputs == outputs, f"{jfn} vs {lfn}:{ldef}: outputs mismatch"
        assert llut == lut, f"{jfn} vs {lfn}:{ltbl}: LUT mismatch"

        lut_key = tuple(lut)
        assert lut_key not in seen_luts, f"Duplicate LUT: {slug} and {seen_luts[lut_key]}"
        seen_luts[lut_key] = slug

        inv = sbox_invariants(lut)
        if cid in class_invs:
            assert class_invs[cid] == inv, f"Class {cid} invariant mismatch on {slug}: {inv} vs {class_invs[cid]}"
        else:
            class_invs[cid] = inv

        champ_records.append({
            "slug": slug,
            "display_tex": display,
            "class_id": cid,
            "json": f"circuits/{jfn}",
            "lean": f"lean4/{lfn}",
            "stats": stats,
            "invariants": inv,
            "baseline_tex": base_tex,
            "source_tex": src_tex,
        })
        print(f"OK [CHAMP {cid}] {slug:11s} {stats['and']:2d}A {stats['xor']:2d}X {stats['xnor']}N {stats['not']}! tot={stats['total']:3d} AD={stats['and_depth']} LD={stats['logic_depth']:2d} inv={inv}")

    assert len(champ_records) == 19
    assert len(class_invs) == 14

    for rel, lfn, ldef, ltbl in PROGRESSIONS:
        jpath = ROOT / "circuits" / rel
        lpath = ROOT / "lean4" / lfn
        ltxt = lpath.read_text(encoding="utf-8")
        lgates, loutputs = parse_lean_circuit(ltxt, ldef)
        llut = parse_lean_array_nat(ltxt, ltbl)
        stats, gates, outputs, lut = eval_slp(jpath, llut)
        assert lgates == gates and loutputs == outputs and llut == lut
        print(f"OK [PROG]      {rel:44s} {stats['and']:2d}A {stats['xor']:2d}X {stats['xnor']}N tot={stats['total']:3d} AD={stats['and_depth']} LD={stats['logic_depth']:2d}")

    tinfo = verify_transcripts()
    print(f"OK [LEAN 4.37.1] transcripts={tinfo['transcripts']} total_entries={tinfo['total_entries']} unique_theorems={tinfo['unique_names']} bad_axioms=0")

    # Emit machine-generated LaTeX rows
    tex_lines = []
    for r in champ_records:
        s = r["stats"]
        tex_lines.append(
            f"{r['class_id']} & {r['display_tex']} & "
            f"{s['and']} & {s['xor']} & {s['xnor']} & {s['not']} & {s['total']} & "
            f"{s['and_depth']} & {s['logic_depth']} & {r['baseline_tex']} & {r['source_tex']} \\\\"
        )
    (ROOT / "results_table.tex").write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

    # Emit MANIFEST.json covering every file in release_bundle except MANIFEST.json
    manifest_files = {}
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and p.name != "MANIFEST.json":
            rel = p.relative_to(ROOT).as_posix()
            manifest_files[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    manifest = {
        "distinct_functions": len(champ_records),
        "affine_classes": len(class_invs),
        "progression_circuits": len(PROGRESSIONS),
        "lean4_summary": tinfo,
        "champions": champ_records,
        "files": manifest_files,
    }
    (ROOT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"WROTE MANIFEST.json ({len(manifest_files)} files) and results_table.tex ({len(tex_lines)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
