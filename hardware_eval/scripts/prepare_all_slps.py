#!/usr/bin/env python3
"""Parse, convert, and verify 64/64 LUT parity for all 19 certified circuits and all available baselines."""
import glob
import json
import os
import re

WORK = "hardware_eval"
CERT_DIR = "release_bundle/circuits"
OUT_DIR = os.path.join(WORK, "slp_normalized")
os.makedirs(OUT_DIR, exist_ok=True)


def eval_slp(circuit, bit_order="lsb"):
    """Evaluate SLP circuit over all 64 inputs.
    bit_order='lsb': x_idx = (v >> idx) & 1, output = sum((wires[o] << q)).
    bit_order='msb': x_idx = (v >> (n_in - 1 - idx)) & 1, output = sum((wires[o] << (n_out - 1 - q))).
    """
    n_in = circuit["n_in"]
    n_out = circuit["n_out"]
    gates = circuit["gates"]
    outputs = circuit["outputs"]
    lut = []
    for v in range(1 << n_in):
        if bit_order == "lsb":
            wires = [(v >> i) & 1 for i in range(n_in)]
        else:
            wires = [(v >> (n_in - 1 - i)) & 1 for i in range(n_in)]
        for g in gates:
            op = g[0]
            if op == "XOR":
                wires.append(wires[g[1]] ^ wires[g[2]])
            elif op == "XNOR":
                wires.append(wires[g[1]] ^ wires[g[2]] ^ 1)
            elif op == "AND":
                wires.append(wires[g[1]] & wires[g[2]])
            elif op == "NOT":
                wires.append(wires[g[1]] ^ 1)
            else:
                raise ValueError(f"Unsupported op {op}")
        y = 0
        for q, o_idx in enumerate(outputs):
            b = wires[o_idx]
            if bit_order == "lsb":
                y |= b << q
            else:
                y |= b << (n_out - 1 - q)
        lut.append(y)
    return lut


def compute_stats(n_in, gates, outputs):
    n_wires = n_in + len(gates)
    ad = [0] * n_in
    ld = [0] * n_in
    counts = {"and": 0, "xor": 0, "xnor": 0, "not": 0}
    for g in gates:
        op = g[0]
        if op == "NOT":
            a = g[1]
            ad.append(ad[a])
            ld.append(ld[a] + 1)
            counts["not"] += 1
        elif op in ("XOR", "XNOR"):
            a, b = g[1], g[2]
            ad.append(max(ad[a], ad[b]))
            ld.append(max(ld[a], ld[b]) + 1)
            counts[op.lower()] += 1
        elif op == "AND":
            a, b = g[1], g[2]
            ad.append(max(ad[a], ad[b]) + 1)
            ld.append(max(ld[a], ld[b]) + 1)
            counts["and"] += 1
        else:
            raise ValueError(op)
    max_ad = max(ad[o] for o in outputs)
    max_ld = max(ld[o] for o in outputs)
    return {
        "and": counts["and"],
        "xor": counts["xor"],
        "xnor": counts["xnor"],
        "not": counts["not"],
        "total": sum(counts.values()),
        "and_depth": max_ad,
        "logic_depth": max_ld,
    }


def parse_seduval_c(text, name):
    """Parse C-like Sbox(...) AST from seduval/implem-sbox."""
    var_idx = {f"x[{i}]": i for i in range(6)}
    gates = []
    outputs = [None] * 6

    def add_gate(op, a, b=None):
        idx = 6 + len(gates)
        if b is None:
            gates.append([op, a])
        else:
            gates.append([op, a, b])
        return idx

    def parse_expr(expr):
        expr = expr.strip()
        # Handle alias like "x[5]" or "l2"
        if expr in var_idx:
            return var_idx[expr]
        # Match patterns from seduval output:
        # 1) ((A) ^ (B)) & ((C) ^ (D)) ^ (E)  or ((A) ^ (B)) & ((C)) ^ (D)
        # 2) ty4 ^ ((A) ^ (B)) & ((C) ^ (D)) ^ (E)  or ty4 ^ ty3 ^ ((A) ^ (B)) & ((C)) ^ (D)
        # 3) l13 & l14 ^ l6
        # 4) A ^ B
        # 5) 1 ^ X or X ^ 1
        # Tokenize top-level ^ and & respecting parentheses!
        def split_top(s, sep):
            parts = []
            depth = 0
            cur = []
            for ch in s:
                if ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                if ch == sep and depth == 0:
                    parts.append("".join(cur).strip())
                    cur = []
                else:
                    cur.append(ch)
            parts.append("".join(cur).strip())
            return parts

        def strip_parens(s):
            s = s.strip()
            while s.startswith("(") and s.endswith(")"):
                depth = 0
                ok = True
                for i, ch in enumerate(s):
                    if ch == "(":
                        depth += 1
                    elif ch == ")":
                        depth -= 1
                    if depth == 0 and i < len(s) - 1:
                        ok = False
                        break
                if ok:
                    s = s[1:-1].strip()
                else:
                    break
            return s

        expr = strip_parens(expr)
        if expr in var_idx:
            return var_idx[expr]

        xor_parts = split_top(expr, "^")
        if len(xor_parts) > 1:
            # Special case: constant 1 in XOR -> fold into NOT/XNOR!
            const_ones = [p for p in xor_parts if strip_parens(p) == "1"]
            non_ones = [p for p in xor_parts if strip_parens(p) != "1"]
            vals = [parse_expr(p) for p in non_ones]
            acc = vals[0]
            for v in vals[1:]:
                acc = add_gate("XOR", acc, v)
            if len(const_ones) % 2 == 1:
                # If acc was produced by a XOR just now, we can turn it into XNOR, or add NOT
                if acc >= 6 and gates[acc - 6][0] == "XOR" and len(vals) >= 2:
                    gates[acc - 6][0] = "XNOR"
                else:
                    acc = add_gate("NOT", acc)
            return acc

        and_parts = split_top(expr, "&")
        if len(and_parts) > 1:
            assert len(and_parts) == 2, f"Unexpected multi-AND: {expr}"
            a = parse_expr(and_parts[0])
            b = parse_expr(and_parts[1])
            return add_gate("AND", a, b)

        raise ValueError(f"Cannot parse expr: {expr}")

    for line in text.splitlines():
        line = line.strip()
        if line.startswith("uint32_t Y ="):
            break
        m = re.match(r"uint32_t\s+(\w+)\s*=\s*(.+);", line)
        if m:
            vname, rhs = m.group(1), m.group(2)
            var_idx[vname] = parse_expr(rhs)
            continue
        m = re.match(r"y\[(\d+)\]\s*=\s*(.+);", line)
        if m:
            q = int(m.group(1))
            outputs[q] = parse_expr(m.group(2))

    assert all(o is not None for o in outputs), f"Missing outputs in {name}"
    stats = compute_stats(6, gates, outputs)
    return {
        "name": name,
        "n_in": 6,
        "n_out": 6,
        "stats": stats,
        "outputs": outputs,
        "gates": gates,
    }


def parse_slice_py(text, name):
    """Parse SLICE python script AST into SLP JSON.
    Note: SLICE bit order has x0 as MSB (0x00000000FFFFFFFF) and x5 as LSB (0x5555555555555555),
    and y0..y5 packed MSB..LSB in zip(*output). So we map SLICE's x[i] to SLP input (5-i)
    and y[q] to SLP output (5-q) so our SLP uses consistent LSB=0 indexing!
    """
    var_idx = {f"x{i}": 5 - i for i in range(6)}
    gates = []
    outputs = [None] * 6

    def add_gate(op, a, b=None):
        idx = 6 + len(gates)
        if b is None:
            gates.append([op, a])
        else:
            gates.append([op, a, b])
        return idx

    for line in text.splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        m = re.match(r"^(\w+)\s*=\s*(AND|NAND|OR|NOR|XOR|XNOR)\((\w+),\s*(\w+)\)$", line)
        if m:
            lhs, op, a_s, b_s = m.groups()
            a, b = var_idx[a_s], var_idx[b_s]
            if op in ("AND", "XOR", "XNOR"):
                var_idx[lhs] = add_gate(op, a, b)
            elif op == "NAND":
                t = add_gate("AND", a, b)
                var_idx[lhs] = add_gate("NOT", t)
            elif op == "NOR":
                na = add_gate("NOT", a)
                nb = add_gate("NOT", b)
                var_idx[lhs] = add_gate("AND", na, nb)
            elif op == "OR":
                na = add_gate("NOT", a)
                nb = add_gate("NOT", b)
                t = add_gate("AND", na, nb)
                var_idx[lhs] = add_gate("NOT", t)
            continue
        m = re.match(r"^(\w+)\s*=\s*NOT\((\w+)\)$", line)
        if m:
            lhs, a_s = m.groups()
            var_idx[lhs] = add_gate("NOT", var_idx[a_s])
            continue
        m = re.match(r"^y([0-5])\s*=\s*(\w+)$", line)
        if m:
            q = int(m.group(1))
            outputs[5 - q] = var_idx[m.group(2)]
            continue

    assert all(o is not None for o in outputs)
    stats = compute_stats(6, gates, outputs)
    return {
        "name": name,
        "n_in": 6,
        "n_out": 6,
        "stats": stats,
        "outputs": outputs,
        "gates": gates,
    }


def main():
    # 1. Load and verify all 19 certified circuits
    cert_luts = {}
    print("=== Certified Circuits (19) ===")
    for p in sorted(glob.glob(os.path.join(CERT_DIR, "*.json"))):
        base = os.path.basename(p)
        d = json.load(open(p))
        lut_lsb = eval_slp(d, "lsb")
        if "lut" in d:
            assert lut_lsb == d["lut"], f"LUT mismatch in {base}"
        # Save normalized copy
        d_out = dict(d)
        d_out["lut"] = lut_lsb
        d_out["source"] = f"release_bundle/circuits/{base}"
        out_path = os.path.join(OUT_DIR, f"cert__{base}")
        json.dump(d_out, open(out_path, "w"), indent=2)
        cert_luts[base] = lut_lsb
        print(f"PASS {base}: AD={d['stats']['and_depth']} AND={d['stats']['and']} XOR={d['stats']['xor']} XNOR={d['stats']['xnor']} NOT={d['stats']['not']} TOT={d['stats']['total']}")

    # 2. Check FIDES LUT parity against ivan-fr
    ivan_dir = os.path.join(WORK, "baselines/ivan_fr")
    print("\n=== Bešević (ivan-fr) Baselines ===")
    for fname, cert_key in [
        ("dillon_2010_6bit_11and_ad3.json", "dillon_2010_6bit_10and_ad3_43g_slp.json"),
        ("fides_ches2013_6bit_11and_ad3.json", "fides_ches2013_6bit_10and_ad3_slp.json"),
    ]:
        d = json.load(open(os.path.join(ivan_dir, fname)))
        lut = eval_slp(d, "lsb")
        assert lut == cert_luts[cert_key], f"LUT mismatch between {fname} and {cert_key}!"
        d["lut"] = lut
        d["source"] = f"ivan-fr/crypto-sbox-aes108-lean4/data/{fname}"
        json.dump(d, open(os.path.join(OUT_DIR, f"base_ivanfr__{fname}"), "w"), indent=2)
        print(f"PASS 64/64 {fname} == {cert_key}: AD={d['stats']['and_depth']} AND={d['stats']['and']} TOT={d['stats']['total']}")

    # 3. SLICE Baselines
    slice_dir = os.path.join(WORK, "baselines/iacr_a37")
    print("\n=== SLICE (TCHES 2026 a37) Baselines ===")
    for fname, short, exp_nl in [
        ("06.Dillon_D10_AD3_NL12_L39_G51.py", "slice_dillon_12and_ad3.json", 12),
        ("07.Dillon_D7_AD2_NL20_L49_G69.py", "slice_dillon_20and_ad2.json", 20),
    ]:
        txt = open(os.path.join(slice_dir, fname)).read()
        d = parse_slice_py(txt, short.replace(".json", ""))
        lut = eval_slp(d, "lsb")
        assert lut == cert_luts["dillon_2010_6bit_10and_ad3_43g_slp.json"], f"SLICE LUT mismatch in {fname}!"
        assert d["stats"]["and"] == exp_nl
        d["lut"] = lut
        d["source"] = f"artifacts.iacr.org/files/tches/2026/tches-2026-a37.zip/{fname}"
        json.dump(d, open(os.path.join(OUT_DIR, f"base_slice__{short}"), "w"), indent=2)
        print(f"PASS 64/64 {fname} == Dillon-2010: AD={d['stats']['and_depth']} AND={d['stats']['and']} (XOR={d['stats']['xor']}, XNOR={d['stats']['xnor']}, NOT={d['stats']['not']})")

    # 4. seduval/implem-sbox Baselines
    sed_dir = os.path.join(WORK, "baselines/seduval")
    luts_txt = open(os.path.join(sed_dir, "list_of_test_luts.txt")).read()
    # Extract Q_2260 Inv LUT from list_of_test_luts.txt
    m_q2260 = re.search(r"Q_2260 Inv\s*:[^\n]*\n\s*([0-9,]+)", luts_txt)
    q2260_lut = [int(x) for x in m_q2260.group(1).split(",")]

    print("\n=== seduval/implem-sbox (6500beee) Baselines ===")
    sed_map = [
        ("dillon.txt", "dillon_2010_6bit_10and_ad3_43g_slp.json", cert_luts["dillon_2010_6bit_10and_ad3_43g_slp.json"]),
        ("q2257_inv.txt", "q2257_inv_12and_ad2_slp.json", cert_luts["q2257_inv_12and_ad2_slp.json"]),
        ("q2258_inv.txt", "q2258_inv_10and_ad2_slp.json", cert_luts["q2258_inv_10and_ad2_slp.json"]),
        ("q2259_inv.txt", "q2259_inv_12and_ad2_slp.json", cert_luts["q2259_inv_12and_ad2_slp.json"]),
        ("q2260_inv.txt", "q2260_inv_baseline", q2260_lut),
        ("q2261_inv.txt", "q2261_inv_10and_ad2_slp.json", cert_luts["q2261_inv_10and_ad2_slp.json"]),
        ("q2262_inv.txt", "q2262_inv_12and_ad2_slp.json", cert_luts["q2262_inv_12and_ad2_slp.json"]),
        ("q2263_inv.txt", "q2263_inv_15and_ad2_slp.json", cert_luts["q2263_inv_15and_ad2_slp.json"]),
    ]
    for fname, match_name, exp_lut in sed_map:
        txt = open(os.path.join(sed_dir, fname)).read()
        d = parse_seduval_c(txt, "seduval_" + fname.replace(".txt", ""))
        lut = eval_slp(d, "lsb")
        assert lut == exp_lut, f"LUT mismatch in {fname}!"
        d["lut"] = lut
        d["source"] = f"seduval/implem-sbox@6500beee/Results/6_bits/{fname}"
        out_name = f"base_seduval__{fname.replace('.txt', '.json')}"
        json.dump(d, open(os.path.join(OUT_DIR, out_name), "w"), indent=2)
        print(f"PASS 64/64 {fname} == {match_name}: AD={d['stats']['and_depth']} AND={d['stats']['and']} XOR={d['stats']['xor']} XNOR={d['stats']['xnor']} NOT={d['stats']['not']} TOT={d['stats']['total']}")

    print("\nTotal normalized SLP circuits:", len(glob.glob(os.path.join(OUT_DIR, "*.json"))))


if __name__ == "__main__":
    main()
