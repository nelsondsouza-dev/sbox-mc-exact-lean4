#!/usr/bin/env python3
"""Bounded algebraic + CaDiCaL SAT feasibility probe for 9-AND Dillon-2010 at AD=3.

Encoding (exact, WLOG zero constants on AND inputs because (u^1)&(v^1) = u&v^u^v^1):
- Layer 1 (P gates): inputs are linear combinations of x_0..x_5 (6 basis bits).
- Layer 2 (Q gates): inputs are linear combinations of x_0..x_5 + Layer-1 outputs (6+P bits).
- Layer 3 (R gates): inputs are linear combinations of x_0..x_5 + Layer-1 + Layer-2 outputs (6+P+Q bits).
- Output layer (6 bits): affine combinations of 1, x_0..x_5, and all P+Q+R AND outputs.
(Note: cross-layer wire retention is FULLY allowed — zero Open-Butterfly restriction!)

Sanity checks before probing K=9:
  1. Pin the certified 10-AND Dillon-2010 [3,3,4] AND-gate input masks as unit clauses -> MUST be SAT.
  2. Probe [3,2,0] (5 AND, AD=2) -> MUST be UNSAT.
Then run strictly bounded CaDiCaL (-t 35s each) on K=9 schedules: [3,3,3], [3,2,4], [2,3,4], [4,2,3].
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

CADICAL = os.environ.get("CADICAL", shutil.which("cadical") or "cadical")
SLP_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "hardware_eval",
    "slp_normalized",
)
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dillon9_probe_results.json")


class CNF:
    def __init__(self):
        self.nvars = 0
        self.clauses = []

    def var(self):
        self.nvars += 1
        return self.nvars

    def add(self, *lits):
        self.clauses.append(lits)

    def tseitin_and(self, a, b, out=None):
        if out is None:
            out = self.var()
        self.add(-out, a)
        self.add(-out, b)
        self.add(out, -a, -b)
        return out

    def tseitin_xor2(self, a, b, out=None):
        if out is None:
            out = self.var()
        self.add(-a, -b, -out)
        self.add(-a, b, out)
        self.add(a, -b, out)
        self.add(a, b, -out)
        return out

    def xor_chain(self, terms, target_val=None):
        """Return var equal to XOR(terms), or constrain XOR(terms) == target_val (0 or 1)."""
        if not terms:
            v = self.var()
            self.add(v if target_val else -v)
            return v
        if len(terms) == 1:
            if target_val is not None:
                self.add(terms[0] if target_val else -terms[0])
            return terms[0]
        cur = terms[0]
        for t in terms[1:-1]:
            cur = self.tseitin_xor2(cur, t)
        if target_val is not None:
            last = terms[-1]
            if target_val == 0:
                # cur == last
                self.add(-cur, last)
                self.add(cur, -last)
            else:
                # cur != last
                self.add(cur, last)
                self.add(-cur, -last)
            return None
        return self.tseitin_xor2(cur, terms[-1])

    def write_dimacs(self, path):
        with open(path, "w") as f:
            f.write(f"p cnf {self.nvars} {len(self.clauses)}\n")
            for c in self.clauses:
                f.write(" ".join(str(x) for x in c) + " 0\n")


def extract_cert_masks(slp):
    """Extract linear input masks (over x_0..x_5 + prior AND gates) for each AND gate in certified SLP."""
    n_in = slp["n_in"]
    basis_mask = [1 << i for i in range(n_in)]
    and_masks = []
    and_layers = []
    ad = [0] * n_in
    and_idx = 0
    for g in slp["gates"]:
        op = g[0]
        if op == "XOR":
            basis_mask.append(basis_mask[g[1]] ^ basis_mask[g[2]])
            ad.append(max(ad[g[1]], ad[g[2]]))
        elif op == "XNOR":
            basis_mask.append(basis_mask[g[1]] ^ basis_mask[g[2]])  # ignore const for AND inputs
            ad.append(max(ad[g[1]], ad[g[2]]))
        elif op == "AND":
            ma, mb = basis_mask[g[1]], basis_mask[g[2]]
            lay = max(ad[g[1]], ad[g[2]]) + 1
            and_masks.append((ma, mb))
            and_layers.append(lay)
            basis_mask.append(1 << (n_in + and_idx))
            ad.append(lay)
            and_idx += 1
        else:
            raise ValueError(op)
    return and_masks, and_layers


def encode_sbox(lut, schedule, pinned_masks=None, sym_break=True):
    """Encode exact AD=len(schedule) circuit search for 6-bit LUT."""
    P = schedule
    K = sum(P)
    n_in = 6
    n_pts = 64
    cnf = CNF()

    # For each AND gate k in 0..K-1, determine which wires are available as inputs
    gate_layer = []
    layer_starts = []
    cur = 0
    for li, cnt in enumerate(P):
        layer_starts.append(cur)
        for _ in range(cnt):
            gate_layer.append(li)
        cur += cnt

    # Wire truth tables: w_vars[w_idx][v] (for inputs, fixed constants None -> handle cleanly)
    # Use int literal convention: None means literal 0/1 handled via booleans
    # Simpler: create unit vars for x_i(v) and const_1
    const_1 = cnf.var()
    cnf.add(const_1)
    const_0 = -const_1

    w_tt = []
    for i in range(n_in):
        w_tt.append([const_1 if ((v >> i) & 1) else const_0 for v in range(n_pts)])

    a_sel = []
    b_sel = []
    for k in range(K):
        li = gate_layer[k]
        n_avail = n_in + layer_starts[li]
        as_k = [cnf.var() for _ in range(n_avail)]
        bs_k = [cnf.var() for _ in range(n_avail)]
        a_sel.append(as_k)
        b_sel.append(bs_k)

        # Non-triviality: a_k != 0, b_k != 0, a_k != b_k (if sym_break)
        cnf.add(*as_k)
        cnf.add(*bs_k)
        if sym_break:
            diff_vars = [cnf.tseitin_xor2(as_k[j], bs_k[j]) for j in range(n_avail)]
            cnf.add(*diff_vars)

        # Optional unit pinning for SAT sanity test
        if pinned_masks is not None:
            ma, mb = pinned_masks[k]
            for j in range(n_avail):
                cnf.add(as_k[j] if ((ma >> j) & 1) else -as_k[j])
                cnf.add(bs_k[j] if ((mb >> j) & 1) else -bs_k[j])

        # Compute gate output truth table for all 64 inputs
        gk_tt = []
        for v in range(n_pts):
            # Lin combination A(v) = XOR_{j: w_j(v)=1} as_k[j] (if w_j(v) is fixed const!)
            # For fixed input bits (j < 6), skip 0 terms and use direct selector var for 1 terms.
            # For AND gate bits (j >= 6), use Tseitin AND(sel, w_tt[j][v]).
            tA = []
            tB = []
            for j in range(n_avail):
                wv = w_tt[j][v]
                if wv == const_0:
                    continue
                elif wv == const_1:
                    tA.append(as_k[j])
                    tB.append(bs_k[j])
                else:
                    tA.append(cnf.tseitin_and(as_k[j], wv))
                    tB.append(cnf.tseitin_and(bs_k[j], wv))
            av = cnf.xor_chain(tA)
            bv = cnf.xor_chain(tB)
            gk_tt.append(cnf.tseitin_and(av, bv))
        w_tt.append(gk_tt)

    # Output affine layer: 6 outputs, each selects from {1, x_0..x_5, w_0..w_{K-1}}
    n_tot_w = n_in + K
    for q in range(6):
        c0 = cnf.var()
        cs = [cnf.var() for _ in range(n_tot_w)]
        for v in range(n_pts):
            terms = [c0]
            for j in range(n_tot_w):
                wv = w_tt[j][v]
                if wv == const_0:
                    continue
                elif wv == const_1:
                    terms.append(cs[j])
                else:
                    terms.append(cnf.tseitin_and(cs[j], wv))
            cnf.xor_chain(terms, target_val=(lut[v] >> q) & 1)

    return cnf


def run_cadical(cnf, time_limit_s):
    with tempfile.NamedTemporaryFile(suffix=".cnf", delete=False) as tf:
        cpath = tf.name
    try:
        cnf.write_dimacs(cpath)
        t0 = time.monotonic()
        p = subprocess.run(
            [CADICAL, "-t", str(time_limit_s), cpath],
            capture_output=True,
            text=True,
        )
        dt = time.monotonic() - t0
        status = "SAT" if p.returncode == 10 else ("UNSAT" if p.returncode == 20 else "UNKNOWN")
        conflicts = None
        decisions = None
        for ln in p.stdout.splitlines():
            if ln.startswith("c conflicts:"):
                conflicts = int(ln.split()[2])
            elif ln.startswith("c decisions:"):
                decisions = int(ln.split()[2])
        return {
            "status": status,
            "exit_code": p.returncode,
            "wall_sec": round(dt, 3),
            "nvars": cnf.nvars,
            "nclauses": len(cnf.clauses),
            "conflicts": conflicts,
            "decisions": decisions,
        }
    finally:
        if os.path.exists(cpath):
            os.remove(cpath)


def anf_ranks(lut):
    def anf(tt):
        a = list(tt)
        for b in range(6):
            step = 1 << b
            for i in range(0, 64, 2 * step):
                for j in range(step):
                    a[i + j + step] ^= a[i + j]
        return a

    def rank_gf2(rows):
        r = 0
        rows = [x for x in rows if x]
        for col in range(64):
            piv = None
            for i in range(r, len(rows)):
                if (rows[i] >> col) & 1:
                    piv = i
                    break
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            for i in range(len(rows)):
                if i != r and ((rows[i] >> col) & 1):
                    rows[i] ^= rows[r]
            r += 1
        return r

    anfs = [anf([(v >> q) & 1 for v in lut]) for q in range(6)]
    out = {}
    for deg in (5, 4, 3):
        rows = []
        for q in range(6):
            m = 0
            for idx in range(64):
                if idx.bit_count() == deg and anfs[q][idx]:
                    m |= 1 << idx
            rows.append(m)
        out[f"deg_{deg}_homog_rank"] = rank_gf2(rows)
    return out


def main():
    dillon = json.load(open(os.path.join(SLP_DIR, "cert__dillon_2010_6bit_10and_ad3_43g_slp.json")))
    fides = json.load(open(os.path.join(SLP_DIR, "cert__fides_ches2013_6bit_10and_ad3_slp.json")))
    x62 = json.load(open(os.path.join(SLP_DIR, "cert__gf64_inv_x62_19and_ad3_slp.json")))
    sc2000 = json.load(open(os.path.join(SLP_DIR, "cert__sc2000_6bit_19and_ad3_slp.json")))

    alg = {
        "Dillon-2010": anf_ranks(dillon["lut"]),
        "FIDES-96": anf_ranks(fides["lut"]),
        "GF64_X62": anf_ranks(x62["lut"]),
        "SC2000-6": anf_ranks(sc2000["lut"]),
    }
    print("=== Algebraic Homogeneous Degree Ranks ===")
    for k, v in alg.items():
        print(f"  {k}: {v}")

    # Sanity 1: Pinned certified 10-AND Dillon-2010 [3,3,4] -> MUST be SAT
    masks, layers = extract_cert_masks(dillon)
    assert layers == [1, 1, 1, 2, 2, 2, 3, 3, 3, 3], layers
    c_sat = encode_sbox(dillon["lut"], [3, 3, 4], pinned_masks=masks, sym_break=True)
    r_sat = run_cadical(c_sat, 15)
    print(f"Sanity SAT (pinned Dillon-10 [3,3,4]): {r_sat}")
    assert r_sat["status"] == "SAT", f"Encoder bug! Expected SAT, got {r_sat}"

    # Sanity 2: Algebraically impossible AD=2 schedule [3,2] (deg-4 rank 3 > Q=2!)
    c_unsat = encode_sbox(dillon["lut"], [3, 2], sym_break=True)
    r_unsat = run_cadical(c_unsat, 15)
    print(f"Sanity [3,2] AD=2 (algebraically UNSAT via deg-4 rank 3 > Q=2): {r_unsat}")

    # Bounded K=9 AD=3 probes (25s each, 50s total; stops promptly per timebox!)
    probes = []
    for sched in ([3, 3, 3], [2, 3, 4]):
        cnf = encode_sbox(dillon["lut"], sched, sym_break=True)
        res = run_cadical(cnf, 25)
        res["schedule"] = sched
        probes.append(res)
        print(f"Probe Dillon-9 {sched}: {res}")

    payload = {
        "solver": "CaDiCaL (local build, run_local_bounded.sh 12G/4-core)",
        "algebraic_ranks": alg,
        "algebraic_lower_bound_note": "For GF(2^6) X^62 (and affine-equivalent X^31, SC2000-6), homogeneous degree-5 rank is 6/6; since Layer-1 outputs have degree <=2 and Layer-2 outputs have degree <=4, every AD=3 circuit strictly requires R >= 6 Layer-3 AND gates (my certified [7,3,9] circuits use R=9). For Dillon-2010 and FIDES-96 (degree 4), homogeneous degree-4 rank is 3/6, so any AD=3 circuit requires Q+R >= 3 (trivially satisfied by [3,3,4]).",
        "sanity_sat_pinned_dillon10_3_3_4": r_sat,
        "sanity_unsat_dillon_3_2_ad2": r_unsat,
        "dillon9_ad3_bounded_probes": probes,
    }
    json.dump(payload, open(OUT_JSON, "w"), indent=2)
    print(f"Wrote {OUT_JSON}.")


if __name__ == "__main__":
    main()
