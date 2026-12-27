#!/usr/bin/env python3
"""Algebraic homogeneous ANF ranks, P=1 rank-2 1,953-pair bound, and GL(6,2) linear automorphism check."""
import json
import os
import time
from pycryptosat import Solver

HERE = os.path.dirname(os.path.abspath(__file__))
SLP_DIR = os.path.join(os.path.dirname(HERE), "hardware_eval", "slp_normalized")
OUT_JSON = os.path.join(HERE, "algebraic_checks.json")


def compute_anf(tt):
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


def anf_ranks(lut):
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


def check_p1_rank2_pairs():
    t0 = time.monotonic()
    pairs = 0
    max_deg3_dim = 0
    example = None
    for a in range(1, 64):
        for b in range(a + 1, 64):
            pairs += 1
            # g0(x) = (a.x)*(b.x)
            g0 = [((a & x).bit_count() & 1) & ((b & x).bit_count() & 1) for x in range(64)]
            rows = []
            for i in range(6):
                tt = [((x >> i) & 1) & g0[x] for x in range(64)]
                a_tt = compute_anf(tt)
                m = 0
                for idx in range(64):
                    if idx.bit_count() == 3 and a_tt[idx]:
                        m |= 1 << idx
                rows.append(m)
            d = rank_gf2(rows)
            if d > max_deg3_dim:
                max_deg3_dim = d
                example = [a, b]
    return {
        "rank2_pairs_checked": pairs,
        "max_deg3_homog_dim": max_deg3_dim,
        "example_pair": example,
        "elapsed_sec": round(time.monotonic() - t0, 3),
    }


def check_gl62_automorphisms(lut):
    """Exact SAT check for non-trivial (A, B) in GL(6,2)^2 with B(S(A(x))) = S(x)."""
    # Encode S(A(x)) = B_inv(S(x)) with A, B_inv invertible over GF(2) and (A, B_inv) != (I, I).
    t0 = time.monotonic()
    s = Solver(threads=1)
    nvars = 0

    def var():
        nonlocal nvars
        nvars += 1
        return nvars

    def tand(x, y):
        z = var()
        s.add_clause([-z, x])
        s.add_clause([-z, y])
        s.add_clause([z, -x, -y])
        return z

    def add_mat_invertible(M):
        M_inv = [[var() for _ in range(6)] for _ in range(6)]
        for r in range(6):
            for c in range(6):
                prods = [tand(M_inv[r][k], M[k][c]) for k in range(6)]
                s.add_xor_clause(prods, r == c)

    A = [[var() for _ in range(6)] for _ in range(6)]
    Bi = [[var() for _ in range(6)] for _ in range(6)]
    add_mat_invertible(A)
    add_mat_invertible(Bi)

    # Non-triviality: at least one entry differs from (I, I).
    nontriv = []
    for r in range(6):
        for c in range(6):
            want = 1 if r == c else 0
            nontriv.append(A[r][c] if want == 0 else -A[r][c])
            nontriv.append(Bi[r][c] if want == 0 else -Bi[r][c])
    s.add_clause(nontriv)

    for x in range(1, 64):
        # u = A(x)
        u = []
        for r in range(6):
            terms = [A[r][c] for c in range(6) if (x >> c) & 1]
            uv = var()
            s.add_xor_clause(terms + [uv], False)
            u.append(uv)
        # Tree-based one-hot encoding of u in 1..63 (since A is invertible and x != 0).
        layer = [None]
        # Build prefixes bit by bit: bit 0..5
        prefixes = {(): None}
        for bit in range(6):
            nxt = {}
            for pref, pv in prefixes.items():
                for bval in (0, 1):
                    lit = u[bit] if bval == 1 else -u[bit]
                    if pv is None:
                        v_new = var()
                        s.add_clause([-v_new, lit])
                        s.add_clause([v_new, -lit])
                    else:
                        v_new = var()
                        s.add_clause([-v_new, pv])
                        s.add_clause([-v_new, lit])
                        s.add_clause([v_new, -pv, -lit])
                    nxt[pref + (bval,)] = v_new
            prefixes = nxt
        sel = [prefixes[tuple((uv >> bit) & 1 for bit in range(6))] for uv in range(64)]
        # u != 0 automatically since A is invertible
        s.add_clause([-sel[0]])

        sx = lut[x]
        for q in range(6):
            # rhs = (B_inv * S(x))_q
            rhs_terms = [Bi[q][c] for c in range(6) if (sx >> c) & 1]
            # lhs = XOR_{uv: (lut[uv]>>q)&1} sel[uv]
            lhs_terms = [sel[uv] for uv in range(64) if (lut[uv] >> q) & 1]
            s.add_xor_clause(lhs_terms + rhs_terms, False)

    sat, _ = s.solve()
    assert sat is False, f"Expected UNSAT (trivial automorphism group), got {sat}"
    return {
        "nvars": nvars,
        "status": "UNSAT",
        "automorphism_group": "{I}",
        "elapsed_sec": round(time.monotonic() - t0, 3),
    }


def main():
    targets = {
        "Dillon-2010": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json",
        "FIDES-96": "cert__fides_ches2013_6bit_10and_ad3_slp.json",
        "GF64_X62": "cert__gf64_inv_x62_19and_ad3_slp.json",
        "SC2000-6": "cert__sc2000_6bit_19and_ad3_slp.json",
        "Q2260_inv": "base_seduval__q2260_inv.json",
    }
    ranks = {}
    dillon_lut = None
    for name, fn in targets.items():
        d = json.load(open(os.path.join(SLP_DIR, fn)))
        ranks[name] = anf_ranks(d["lut"])
        if name == "Dillon-2010":
            dillon_lut = d["lut"]

    payload = {
        "homogeneous_anf_ranks": ranks,
        "p1_rank2_pairs_ad2": check_p1_rank2_pairs(),
        "dillon_gl62_automorphism_check": check_gl62_automorphisms(dillon_lut),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2)
    print(json.dumps(payload, indent=2))
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
