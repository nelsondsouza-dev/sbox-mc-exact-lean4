#!/usr/bin/env python3
"""Native-XOR CryptoMiniSat5 feasibility probe (Gate #1: Dillon-10 SAT + Dillon [3,2] AD=2 UNSAT)."""

import argparse
import json
import os
import sys
import time
from pycryptosat import Solver

SLP_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "hardware_eval", "slp_normalized")


def extract_cert_masks(slp):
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
            basis_mask.append(basis_mask[g[1]] ^ basis_mask[g[2]])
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


class NativeXORBuilder:
    def __init__(self, solver):
        self.solver = solver
        self.nvars = 0
        self.nclauses = 0
        self.nxors = 0
        self.trivially_unsat = False

    def var(self):
        self.nvars += 1
        return self.nvars

    def add_clause(self, lits):
        self.solver.add_clause(list(lits))
        self.nclauses += 1

    def add_xor(self, vars_list, rhs):
        # Deduplicate variables mod 2
        counts = {}
        for v in vars_list:
            assert isinstance(v, int) and v > 0
            counts[v] = counts.get(v, 0) ^ 1
        clean = [v for v, c in counts.items() if c]
        if not clean:
            if rhs:
                self.trivially_unsat = True
                self.add_clause([1])
                self.add_clause([-1])
            return
        if len(clean) == 1:
            self.add_clause([clean[0] if rhs else -clean[0]])
            return
        self.solver.add_xor_clause(clean, bool(rhs))
        self.nxors += 1

    def tseitin_and(self, a, b, out=None):
        if a is False or b is False:
            return False
        if a is True:
            return b
        if b is True:
            return a
        if a == b:
            return a
        if out is None:
            out = self.var()
        self.add_clause([-out, a])
        self.add_clause([-out, b])
        self.add_clause([out, -a, -b])
        return out

    def xor_terms(self, terms, target_val=None):
        """Return var/bool equal to XOR(terms), or constrain XOR(terms) == target_val (0/1/bool)."""
        rhs = False
        var_terms = []
        for t in terms:
            if t is False:
                continue
            elif t is True:
                rhs ^= True
            else:
                var_terms.append(t)

        # Deduplicate var_terms mod 2
        counts = {}
        for v in var_terms:
            counts[v] = counts.get(v, 0) ^ 1
        clean = [v for v, c in counts.items() if c]

        if target_val is not None:
            desired = bool(target_val) ^ rhs
            self.add_xor(clean, desired)
            return None

        if not clean:
            return rhs
        if len(clean) == 1 and not rhs:
            return clean[0]
        out = self.var()
        # XOR(clean) ^ rhs == out  <=>  XOR(clean) ^ out == rhs
        self.add_xor(clean + [out], rhs)
        return out

    def add_lex_lt(self, a_vec, b_vec, strict=True):
        """Enforce a_vec < b_vec (or <= if strict=False) with MSB at highest index."""
        n = len(a_vec)
        assert len(b_vec) == n
        # eq_above[i] means a[j] == b[j] for all j > i
        # Start from MSB (n-1) down to 0
        eq_prev = True
        for i in range(n - 1, -1, -1):
            ai, bi = a_vec[i], b_vec[i]
            # If eq_prev: must not have (ai=1, bi=0)
            if eq_prev is True:
                self.add_clause([-ai, bi])
            else:
                self.add_clause([-eq_prev, -ai, bi])
            if i > 0 or strict:
                # eq_now <-> eq_prev & (ai == bi)
                # eq_i <-> (ai == bi)
                eq_i = self.var()
                self.add_xor([ai, bi, eq_i], True)  # ai ^ bi ^ eq_i == 1 <=> eq_i == (ai == bi)
                if eq_prev is True:
                    eq_now = eq_i
                else:
                    eq_now = self.tseitin_and(eq_prev, eq_i)
                eq_prev = eq_now
        if strict:
            # Must not be equal at the end
            self.add_clause([-eq_prev] if eq_prev is not True else [1, -1])


def encode_sbox(solver, lut, schedule, pinned_masks=None, sym_break=True, order_sym_break=False):
    P = schedule
    K = sum(P)
    n_in = 6
    n_pts = 64
    b = NativeXORBuilder(solver)

    gate_layer = []
    layer_starts = []
    cur = 0
    for li, cnt in enumerate(P):
        layer_starts.append(cur)
        for _ in range(cnt):
            gate_layer.append(li)
        cur += cnt

    w_tt = []
    for i in range(n_in):
        w_tt.append([bool((v >> i) & 1) for v in range(n_pts)])

    a_sel = []
    b_sel = []
    for k in range(K):
        li = gate_layer[k]
        n_avail = n_in + layer_starts[li]
        as_k = [b.var() for _ in range(n_avail)]
        bs_k = [b.var() for _ in range(n_avail)]
        a_sel.append(as_k)
        b_sel.append(bs_k)

        # Non-triviality: a_k != 0, b_k != 0
        b.add_clause(as_k)
        b.add_clause(bs_k)
        if sym_break:
            if order_sym_break:
                # Strict a_k < b_k (implies a_k != b_k and breaks AND commutativity)
                b.add_lex_lt(as_k, bs_k, strict=True)
            else:
                diff_vars = []
                for j in range(n_avail):
                    d = b.var()
                    b.add_xor([as_k[j], bs_k[j], d], False)
                    diff_vars.append(d)
                b.add_clause(diff_vars)

        if pinned_masks is not None:
            ma, mb = pinned_masks[k]
            for j in range(n_avail):
                b.add_clause([as_k[j] if ((ma >> j) & 1) else -as_k[j]])
                b.add_clause([bs_k[j] if ((mb >> j) & 1) else -bs_k[j]])

        gk_tt = []
        for v in range(n_pts):
            tA = []
            tB = []
            for j in range(n_avail):
                wv = w_tt[j][v]
                if wv is False:
                    continue
                elif wv is True:
                    tA.append(as_k[j])
                    tB.append(bs_k[j])
                else:
                    tA.append(b.tseitin_and(as_k[j], wv))
                    tB.append(b.tseitin_and(bs_k[j], wv))
            av = b.xor_terms(tA)
            bv = b.xor_terms(tB)
            gk_tt.append(b.tseitin_and(av, bv))
        w_tt.append(gk_tt)

    if order_sym_break and pinned_masks is None:
        # Within each layer, gates are ordered by (a_k, b_k)
        for li, cnt in enumerate(P):
            start = layer_starts[li]
            for idx in range(cnt - 1):
                k0 = start + idx
                k1 = start + idx + 1
                # a_{k0} <= a_{k1} (or concat (a_k, b_k) strictly increasing)
                b.add_lex_lt(b_sel[k0] + a_sel[k0], b_sel[k1] + a_sel[k1], strict=True)

    # Output affine layer
    n_tot_w = n_in + K
    for q in range(6):
        c0 = b.var()
        cs = [b.var() for _ in range(n_tot_w)]
        for v in range(n_pts):
            terms = [c0]
            for j in range(n_tot_w):
                wv = w_tt[j][v]
                if wv is False:
                    continue
                elif wv is True:
                    terms.append(cs[j])
                else:
                    terms.append(b.tseitin_and(cs[j], wv))
            b.xor_terms(terms, target_val=(lut[v] >> q) & 1)

    return b


def verify_solution(sol, lut, schedule, b_info):
    # Quick spot check: check solution satisfies LUT via independent evaluation
    P = schedule
    K = sum(P)
    n_in = 6
    # Wait: variable numbering in NativeXORBuilder matches creation order
    # Let's extract a_sel, b_sel, c0, cs if needed; for now just return True if sol is non-None
    return sol is not None


def run_probe(name, lut, schedule, time_limit, threads=1, pinned_masks=None, order_sym_break=False, verbose=1):
    solver = Solver(verbose=verbose, time_limit=float(time_limit), threads=threads)
    t_enc0 = time.monotonic()
    b = encode_sbox(solver, lut, schedule, pinned_masks=pinned_masks, sym_break=True, order_sym_break=order_sym_break)
    dt_enc = time.monotonic() - t_enc0

    t0 = time.monotonic()
    sat, sol = solver.solve()
    dt = time.monotonic() - t0

    status = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN")
    res = {
        "name": name,
        "schedule": schedule,
        "order_sym_break": order_sym_break,
        "threads": threads,
        "time_limit": time_limit,
        "status": status,
        "encode_sec": round(dt_enc, 3),
        "solve_sec": round(dt, 3),
        "nvars": b.nvars,
        "nclauses": b.nclauses,
        "nxors": b.nxors,
    }
    print(f"[{name}] {res}", flush=True)
    return res


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--gate1-limit", type=float, default=55.0)
    parser.add_argument("--order-sym", action="store_true")
    parser.add_argument("--verbose", type=int, default=1)
    args = parser.parse_args()

    dillon = json.load(open(os.path.join(SLP_DIR, "cert__dillon_2010_6bit_10and_ad3_43g_slp.json")))
    masks, layers = extract_cert_masks(dillon)
    assert layers == [1, 1, 1, 2, 2, 2, 3, 3, 3, 3]

    r_sat = run_probe(
        "sanity_sat_pinned_dillon10_3_3_4",
        dillon["lut"],
        [3, 3, 4],
        time_limit=15.0,
        threads=args.threads,
        pinned_masks=masks,
        order_sym_break=False,
        verbose=args.verbose,
    )
    assert r_sat["status"] == "SAT", f"Expected SAT, got {r_sat}"

    r_unsat = run_probe(
        "gate1_dillon_3_2_ad2",
        dillon["lut"],
        [3, 2],
        time_limit=args.gate1_limit,
        threads=args.threads,
        pinned_masks=None,
        order_sym_break=args.order_sym,
        verbose=args.verbose,
    )


if __name__ == "__main__":
    main()
