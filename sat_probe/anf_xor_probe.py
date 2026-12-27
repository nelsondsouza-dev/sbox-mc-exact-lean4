#!/usr/bin/env python3
"""ANF-augmented native-XOR CryptoMiniSat5 probe with circuit verification and JSON logging."""

import argparse
import json
import os
import re
import time
from pycryptosat import Solver

HERE = os.path.dirname(os.path.abspath(__file__))
SLP_DIR = os.path.join(os.path.dirname(HERE), "hardware_eval", "slp_normalized")
OUT_DIR = HERE


def compute_anf(tt):
    a = list(tt)
    for b in range(6):
        step = 1 << b
        for i in range(0, 64, 2 * step):
            for j in range(step):
                a[i + j + step] ^= a[i + j]
    return a


def anf_ranks(lut):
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

    anfs = [compute_anf([(v >> q) & 1 for v in lut]) for q in range(6)]
    out = {}
    for deg in (6, 5, 4, 3, 2):
        rows = []
        for q in range(6):
            m = 0
            for idx in range(64):
                if idx.bit_count() == deg and anfs[q][idx]:
                    m |= 1 << idx
            rows.append(m)
        out[f"deg_{deg}_homog_rank"] = rank_gf2(rows)
    return out


def extract_cert_masks(slp):
    n_in = slp["n_in"]
    basis_mask = [1 << i for i in range(n_in)]
    and_masks = []
    and_layers = []
    ad = [0] * n_in
    and_idx = 0
    for g in slp["gates"]:
        op = g[0]
        if op in ("XOR", "XNOR"):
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

    def var(self):
        self.nvars += 1
        return self.nvars

    def add_clause(self, lits):
        self.solver.add_clause(list(lits))
        self.nclauses += 1

    def add_xor(self, vars_list, rhs):
        counts = {}
        for v in vars_list:
            assert isinstance(v, int) and v > 0
            counts[v] = counts.get(v, 0) ^ 1
        clean = [v for v, c in counts.items() if c]
        if not clean:
            if rhs:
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
        rhs = False
        var_terms = []
        for t in terms:
            if t is False:
                continue
            elif t is True:
                rhs ^= True
            else:
                var_terms.append(t)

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
        self.add_xor(clean + [out], rhs)
        return out

    def add_lex_lt(self, a_vec, b_vec, strict=True):
        n = len(a_vec)
        assert len(b_vec) == n
        eq_prev = True
        for i in range(n - 1, -1, -1):
            ai, bi = a_vec[i], b_vec[i]
            if eq_prev is True:
                self.add_clause([-ai, bi])
            else:
                self.add_clause([-eq_prev, -ai, bi])
            if i > 0 or strict:
                eq_i = self.var()
                self.add_xor([ai, bi, eq_i], True)
                if eq_prev is True:
                    eq_now = eq_i
                else:
                    eq_now = self.tseitin_and(eq_prev, eq_i)
                eq_prev = eq_now
        if strict:
            self.add_clause([-eq_prev] if eq_prev is not True else [1, -1])

    def mobius_anf_from_tt(self, tt, max_deg=6):
        cur = list(tt)
        for bit in range(6):
            step = 1 << bit
            nxt = list(cur)
            for i in range(0, 64, 2 * step):
                for j in range(step):
                    a = cur[i + j]
                    b = cur[i + j + step]
                    nxt[i + j + step] = self.xor_terms([a, b])
            cur = nxt
        for m in range(64):
            if m.bit_count() > max_deg:
                if cur[m] is True:
                    self.add_clause([1])
                    self.add_clause([-1])
                elif cur[m] is not False:
                    self.add_clause([-cur[m]])
                cur[m] = False
        return cur


def encode_sbox_anf(solver, lut, schedule, pinned_masks=None, order_sym_break=True, rref_sym_break=True):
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
    w_anf = []
    for i in range(n_in):
        w_tt.append([bool((v >> i) & 1) for v in range(n_pts)])
        w_anf.append([m == (1 << i) for m in range(n_pts)])

    a_sel = []
    b_sel = []
    for k in range(K):
        li = gate_layer[k]
        max_deg = min(6, 1 << (li + 1))
        n_avail = n_in + layer_starts[li]
        as_k = [b.var() for _ in range(n_avail)]
        bs_k = [b.var() for _ in range(n_avail)]
        a_sel.append(as_k)
        b_sel.append(bs_k)

        b.add_clause(as_k)
        b.add_clause(bs_k)
        if pinned_masks is None and rref_sym_break:
            # RREF of 2 x n_avail matrix: msb(a_k) < msb(b_k) and b_k[msb(a_k)] == 0
            zero_above_a = [None] * n_avail
            zero_above_b = [None] * n_avail
            zero_above_a[n_avail - 1] = True
            zero_above_b[n_avail - 1] = True
            for j in range(n_avail - 2, -1, -1):
                zero_above_a[j] = b.tseitin_and(zero_above_a[j + 1], -as_k[j + 1])
                zero_above_b[j] = b.tseitin_and(zero_above_b[j + 1], -bs_k[j + 1])
            for j in range(n_avail):
                # If no bit > j is set in b_k, then a_k[j] must be 0 (forces msb(a_k) < msb(b_k))
                if zero_above_b[j] is True:
                    b.add_clause([-as_k[j]])
                else:
                    b.add_clause([-zero_above_b[j], -as_k[j]])
                # If j == msb(a_k), then b_k[j] must be 0
                if zero_above_a[j] is True:
                    b.add_clause([-as_k[j], -bs_k[j]])
                else:
                    b.add_clause([-zero_above_a[j], -as_k[j], -bs_k[j]])
        elif pinned_masks is None and order_sym_break:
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

        gk_tt = [False]
        for v in range(1, n_pts):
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
        gk_anf = b.mobius_anf_from_tt(gk_tt, max_deg=max_deg)
        w_anf.append(gk_anf)

    if order_sym_break and pinned_masks is None:
        for li, cnt in enumerate(P):
            start = layer_starts[li]
            for idx in range(cnt - 1):
                k0 = start + idx
                k1 = start + idx + 1
                b.add_lex_lt(b_sel[k0] + a_sel[k0], b_sel[k1] + a_sel[k1], strict=True)

    n_tot_w = n_in + K
    target_anfs = [compute_anf([(v >> q) & 1 for v in lut]) for q in range(6)]
    out_cs = []
    out_c0 = []
    for q in range(6):
        out_c0.append(target_anfs[q][0])
        cs = [b.var() for _ in range(n_tot_w)]
        out_cs.append(cs)
        for m in range(1, n_pts):
            terms = []
            for j in range(n_tot_w):
                am = w_anf[j][m]
                if am is False:
                    continue
                elif am is True:
                    terms.append(cs[j])
                else:
                    terms.append(b.tseitin_and(cs[j], am))
            b.xor_terms(terms, target_val=target_anfs[q][m])

    meta = {
        "schedule": schedule,
        "a_sel": a_sel,
        "b_sel": b_sel,
        "out_cs": out_cs,
        "out_c0": out_c0,
    }
    return b, meta


def verify_solution_lut(sol, lut, meta):
    schedule = meta["schedule"]
    K = sum(schedule)
    a_masks = []
    b_masks = []
    for k in range(K):
        am = 0
        for j, v in enumerate(meta["a_sel"][k]):
            if sol[v]:
                am |= 1 << j
        bm = 0
        for j, v in enumerate(meta["b_sel"][k]):
            if sol[v]:
                bm |= 1 << j
        a_masks.append(am)
        b_masks.append(bm)
    c_masks = []
    for q in range(6):
        cm = 0
        for j, v in enumerate(meta["out_cs"][q]):
            if sol[v]:
                cm |= 1 << j
        c_masks.append(cm)
    c0 = meta["out_c0"]

    for v in range(64):
        wires = v
        for k in range(K):
            av = (wires & a_masks[k]).bit_count() & 1
            bv = (wires & b_masks[k]).bit_count() & 1
            wires |= (av & bv) << (6 + k)
        out = 0
        for q in range(6):
            bit = ((wires & c_masks[q]).bit_count() & 1) ^ c0[q]
            out |= bit << q
        if out != lut[v]:
            return False, f"Mismatch at v={v}: got {out}, expected {lut[v]}"
    return True, {"a_masks": a_masks, "b_masks": b_masks, "c_masks": c_masks, "c0": c0}


def run_probe(name, lut, schedule, time_limit, threads=1, pinned_masks=None, order_sym_break=True, rref_sym_break=True, verbose=1):
    solver = Solver(verbose=verbose, time_limit=float(time_limit), threads=threads)
    t_enc0 = time.monotonic()
    b, meta = encode_sbox_anf(solver, lut, schedule, pinned_masks=pinned_masks, order_sym_break=order_sym_break, rref_sym_break=rref_sym_break)
    dt_enc = time.monotonic() - t_enc0

    t0 = time.monotonic()
    sat, sol = solver.solve()
    dt = time.monotonic() - t0

    status = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN")
    verified = None
    if sat is True:
        ok, info = verify_solution_lut(sol, lut, meta)
        assert ok, info
        verified = True

    res = {
        "name": name,
        "schedule": schedule,
        "threads": threads,
        "time_limit": time_limit,
        "status": status,
        "verified_lut": verified,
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
    parser.add_argument("--limit", type=float, default=60.0)
    parser.add_argument("--mode", choices=["sanity", "dillon9", "q2260", "all"], default="sanity")
    parser.add_argument("--no-rref-sym", action="store_true", help="Disable per-gate GL(2,2) RREF symmetry breaking (order-only).")
    parser.add_argument("--no-order-sym", action="store_true", help="Disable within-layer and a_k < b_k ordering symmetry breaking.")
    args = parser.parse_args()
    order_sym = not args.no_order_sym
    rref_sym = not args.no_rref_sym

    dillon = json.load(open(os.path.join(SLP_DIR, "cert__dillon_2010_6bit_10and_ad3_43g_slp.json")))
    x21 = json.load(open(os.path.join(SLP_DIR, "cert__x21_6_7and_ad2_slp.json")))
    q2260 = json.load(open(os.path.join(SLP_DIR, "base_seduval__q2260_inv.json")))

    results = []
    masks, _ = extract_cert_masks(dillon)
    results.append(run_probe("sanity_pinned_dillon10_3_3_4", dillon["lut"], [3, 3, 4], 15.0, threads=args.threads, pinned_masks=masks, order_sym_break=False, rref_sym_break=False))
    results.append(run_probe("sanity_unpinned_x21_3_4", x21["lut"], [3, 4], 30.0, threads=args.threads, order_sym_break=order_sym, rref_sym_break=rref_sym))
    results.append(run_probe("gate1_anf_dillon_3_2_ad2", dillon["lut"], [3, 2], 15.0, threads=args.threads, order_sym_break=order_sym, rref_sym_break=rref_sym))

    if args.mode in ("dillon9", "all"):
        for sched in ([3, 3, 3], [2, 3, 4], [3, 2, 4], [4, 2, 3]):
            results.append(run_probe(f"anf_dillon9_{'_'.join(map(str,sched))}", dillon["lut"], sched, args.limit, threads=args.threads, order_sym_break=order_sym, rref_sym_break=rref_sym))

    if args.mode in ("q2260", "all"):
        for sched in ([5, 6], [4, 7], [3, 8], [2, 9], [1, 10]):
            results.append(run_probe(f"anf_q2260_11_{'_'.join(map(str,sched))}", q2260["lut"], sched, args.limit, threads=args.threads, order_sym_break=order_sym, rref_sym_break=rref_sym))

    suffix = "" if (order_sym and rref_sym) else ("_ord" if (order_sym and not rref_sym) else "_nosym")
    out_path = os.path.join(OUT_DIR, f"anf_results_{args.mode}{suffix}.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
