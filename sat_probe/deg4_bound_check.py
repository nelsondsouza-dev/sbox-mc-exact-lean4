#!/usr/bin/env python3
"""Formal algebraic bound verification, 10k randomized soundness checks,
exhaustive 2^22 ANF idempotence check, complete 28-schedule Dillon-9 partition,
and K-1 algebraic pruning across all certified 6-bit S-boxes.
"""

import json
import math
import os
import random
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TCHES_V5 = os.path.dirname(HERE)
SAT_PROBE_DIR = HERE
SLP_DIR = os.path.join(TCHES_V5, "hardware_eval", "slp_normalized")
OUT_JSON = os.path.join(HERE, "qw2_algebra_results.json")


def compute_anf(tt):
    """6-variable Mobius transform: 64-entry truth table -> 64-entry ANF."""
    a = list(tt)
    for b in range(6):
        step = 1 << b
        for i in range(0, 64, 2 * step):
            for j in range(step):
                a[i + j + step] ^= a[i + j]
    return a


def anf_deg_mask(anf, deg):
    """Bitmask over monomial indices 0..63 of homogeneous degree `deg`."""
    m = 0
    for idx in range(64):
        if idx.bit_count() == deg and anf[idx]:
            m |= 1 << idx
    return m


def rank_gf2(rows):
    """Exact GF(2) rank of a list of integer bit-vectors."""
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
    """Compute exact homogeneous ANF ranks for degrees 6, 5, 4, 3, 2, 1."""
    anfs = [compute_anf([(v >> q) & 1 for v in lut]) for q in range(6)]
    out = {}
    for deg in (6, 5, 4, 3, 2, 1):
        rows = [anf_deg_mask(anfs[q], deg) for q in range(6)]
        out[f"deg_{deg}_homog_rank"] = rank_gf2(rows)
    return out


def eval_slp_and_schedule(slp):
    """Evaluate SLP truth table (returns 64-entry LUT) and extract layer schedule."""
    n_in = slp["n_in"]
    n_out = slp["n_out"]
    wires = [0] * n_in
    for x in range(64):
        for i in range(n_in):
            if (x >> i) & 1:
                wires[i] |= 1 << x
    all_ones = (1 << 64) - 1
    ad = [0] * n_in
    layer_counts = {}
    for g in slp["gates"]:
        op = g[0]
        if op == "XOR":
            wires.append(wires[g[1]] ^ wires[g[2]])
            ad.append(max(ad[g[1]], ad[g[2]]))
        elif op == "XNOR":
            wires.append((wires[g[1]] ^ wires[g[2]]) ^ all_ones)
            ad.append(max(ad[g[1]], ad[g[2]]))
        elif op == "NOT":
            wires.append(wires[g[1]] ^ all_ones)
            ad.append(ad[g[1]])
        elif op == "AND":
            wires.append(wires[g[1]] & wires[g[2]])
            lay = max(ad[g[1]], ad[g[2]]) + 1
            ad.append(lay)
            layer_counts[lay] = layer_counts.get(lay, 0) + 1
        else:
            raise ValueError(f"Unsupported gate op: {op}")
    lut = []
    for x in range(64):
        val = 0
        for q in range(n_out):
            if (wires[slp["outputs"][q]] >> x) & 1:
                val |= 1 << q
        lut.append(val)
    max_lay = max(layer_counts) if layer_counts else 0
    schedule = [layer_counts.get(l, 0) for l in range(1, max_lay + 1)]
    return lut, schedule


def verify_exhaustive_quadratic_idempotence():
    """Verify g^2 = g across ALL 2^22 = 4,194,304 quadratic GF(2)^6 polynomials
    using literal 22x22 ANF monomial multiplication in F_2[x_1..x_6]/(x_i^2 - x_i).
    """
    t0 = time.monotonic()
    n_funcs = 1 << 22
    mons = [m for m in range(64) if m.bit_count() <= 2]
    assert len(mons) == 22

    # Bit-sliced coefficient vectors: bit p of bits[k] is coeff k of polynomial p.
    bits = []
    for k in range(22):
        v = ((1 << (1 << k)) - 1) << (1 << k)
        span = 1 << (k + 1)
        while span < n_funcs:
            v |= v << span
            span <<= 1
        bits.append(v)

    prod = [0] * 64
    for i, mi in enumerate(mons):
        bi = bits[i]
        for j, mj in enumerate(mons):
            prod[mi | mj] ^= bi & bits[j]

    mon_to_idx = {m: i for i, m in enumerate(mons)}
    for m in range(64):
        expected = bits[mon_to_idx[m]] if m in mon_to_idx else 0
        assert prod[m] == expected, f"Idempotence failure at monomial {m}"

    return {
        "total_quadratic_functions_checked": n_funcs,
        "anf_terms_per_poly": 22,
        "failures": 0,
        "elapsed_sec": round(time.monotonic() - t0, 3),
    }


def verify_rank2_p1_and_p2_witnesses():
    """Verify exact degree-3 bounds for P=1 (all 1,953 pairs -> max 4) and P=2
    (explicit counterexample to 4*P without +C(P,2), plus witness achieving 4*2+1=9).
    """
    # 1. Exhaustive P=1 check over all C(63,2) = 1,953 pairs (a, b)
    max_p1 = 0
    for a in range(1, 64):
        for b in range(a + 1, 64):
            g1 = [((a & x).bit_count() & 1) & ((b & x).bit_count() & 1) for x in range(64)]
            rows = [
                anf_deg_mask(compute_anf([((x >> m) & 1) & g1[x] for x in range(64)]), 3)
                for m in range(6)
            ]
            d = rank_gf2(rows)
            if d > max_p1:
                max_p1 = d
    assert max_p1 == 4

    # 2. P=2 witness achieving dim_3(Layer 2) = 4*2 + C(2,2) = 9
    # Masks from exact search: g1 = (u1.x)(v1.x), g2 = (u2.x)(v2.x)
    u1, v1, u2, v2 = 9, 59, 29, 51
    g1 = [((u1 & x).bit_count() & 1) & ((v1 & x).bit_count() & 1) for x in range(64)]
    g2 = [((u2 & x).bit_count() & 1) & ((v2 & x).bit_count() & 1) for x in range(64)]
    rows_g1 = [
        anf_deg_mask(compute_anf([((x >> m) & 1) & g1[x] for x in range(64)]), 3)
        for m in range(6)
    ]
    rows_g2 = [
        anf_deg_mask(compute_anf([((x >> m) & 1) & g2[x] for x in range(64)]), 3)
        for m in range(6)
    ]
    row_g1g2 = anf_deg_mask(compute_anf([g1[x] & g2[x] for x in range(64)]), 3)
    dim_lin = rank_gf2(rows_g1 + rows_g2)
    dim_with_prod = rank_gf2(rows_g1 + rows_g2 + [row_g1g2])
    assert dim_lin == 8 and dim_with_prod == 9, (dim_lin, dim_with_prod)

    return {
        "p1_pairs_checked": 1953,
        "p1_max_deg3_dim": max_p1,
        "p2_witness_masks": [u1, v1, u2, v2],
        "p2_lin_times_g_dim": dim_lin,
        "p2_with_g1g2_dim": dim_with_prod,
    }


def _tt_from_coeffs(basis_tts, mask, const_bit):
    """Linear/affine combination of basis truth tables (64-bit integer masks)."""
    v = (1 << 64) - 1 if const_bit else 0
    m = mask
    while m:
        lsb = m & -m
        idx = lsb.bit_length() - 1
        v ^= basis_tts[idx]
        m ^= lsb
    return v


def _deg_rank_from_tts(tts, deg):
    rows = []
    for tt in tts:
        tt_list = [(tt >> x) & 1 for x in range(64)]
        m = anf_deg_mask(compute_anf(tt_list), deg)
        if m:
            rows.append(m)
    return rank_gf2(rows)


def run_randomized_soundness_check(num_trials=10000, seed=20261227):
    """Sample 10,000 random GF(2) depth-3 [P, Q, R] circuits with affine shifts
    across diverse schedules (including P=0, P=1, Q=0, R=0 edge cases) and verify
    0 violations of the proven dim_2, dim_3, dim_4, dim_5, dim_6 bounds.
    """
    t0 = time.monotonic()
    rng = random.Random(seed)

    # Precompute 6 input coordinate 64-bit truth tables
    x_tts = [0] * 6
    for x in range(64):
        for i in range(6):
            if (x >> i) & 1:
                x_tts[i] |= 1 << x

    schedule_pool = [
        (0, 4, 0), (0, 4, 2),
        (1, 3, 0), (1, 5, 0), (1, 6, 0), (1, 7, 1), (1, 6, 2), (1, 5, 3),
        (2, 2, 0), (2, 5, 0), (2, 9, 0), (2, 6, 1), (2, 5, 2), (2, 3, 4),
        (3, 1, 5), (3, 2, 4), (3, 3, 3), (3, 4, 2), (3, 5, 1), (3, 6, 0),
        (4, 0, 3), (4, 1, 4), (4, 2, 3), (4, 4, 1), (4, 5, 0),
        (5, 1, 3), (5, 3, 1), (6, 2, 1), (7, 1, 1),
    ]

    violations = {
        "dim4_layer2": 0,
        "dim3_layer2": 0,
        "dim6_out": 0,
        "dim5_out": 0,
        "dim4_out": 0,
        "dim3_out": 0,
        "dim2_out": 0,
    }
    tight_hits = {k: 0 for k in violations}

    for trial in range(num_trials):
        P, Q, R = schedule_pool[trial % len(schedule_pool)]

        # Layer 1: P gates, affine combinations of x_1..x_6
        g_tts = []
        for _ in range(P):
            a_tt = _tt_from_coeffs(x_tts, rng.randrange(64), rng.randrange(2))
            b_tt = _tt_from_coeffs(x_tts, rng.randrange(64), rng.randrange(2))
            g_tts.append(a_tt & b_tt)

        # Layer 2: Q gates, affine combinations of x_1..x_6, g_1..g_P
        l1_basis = x_tts + g_tts
        n_l1 = len(l1_basis)
        h_tts = []
        for _ in range(Q):
            a_tt = _tt_from_coeffs(l1_basis, rng.randrange(1 << n_l1), rng.randrange(2))
            b_tt = _tt_from_coeffs(l1_basis, rng.randrange(1 << n_l1), rng.randrange(2))
            h_tts.append(a_tt & b_tt)

        # Layer 3: R gates, affine combinations of x_1..x_6, g_1..g_P, h_1..h_Q
        l2_basis = l1_basis + h_tts
        n_l2 = len(l2_basis)
        z_tts = []
        for _ in range(R):
            a_tt = _tt_from_coeffs(l2_basis, rng.randrange(1 << n_l2), rng.randrange(2))
            b_tt = _tt_from_coeffs(l2_basis, rng.randrange(1 << n_l2), rng.randrange(2))
            z_tts.append(a_tt & b_tt)

        # 6 outputs: affine combinations of all wires
        all_basis = l2_basis + z_tts
        n_all = len(all_basis)
        out_tts = [
            _tt_from_coeffs(all_basis, rng.randrange(1 << n_all), rng.randrange(2))
            for _ in range(6)
        ]

        # Exact homogeneous dimensions for Layer 2 and Outputs
        d4_l2 = _deg_rank_from_tts(h_tts, 4)
        d3_l2 = _deg_rank_from_tts(h_tts, 3)
        d6_out = _deg_rank_from_tts(out_tts, 6)
        d5_out = _deg_rank_from_tts(out_tts, 5)
        d4_out = _deg_rank_from_tts(out_tts, 4)
        d3_out = _deg_rank_from_tts(out_tts, 3)
        d2_out = _deg_rank_from_tts(out_tts, 2)

        ub4_l2 = min(math.comb(P, 2), Q, 15)
        ub3_l2 = min(Q, 4 * P + math.comb(P, 2), 20)
        ub6_out = min(R, 1)
        ub5_out = min(R, 6)
        ub4_out = min(ub4_l2 + R, 15)
        ub3_out = min(ub3_l2 + R, 20)
        ub2_out = min(P + Q + R, 15)

        checks = [
            ("dim4_layer2", d4_l2, ub4_l2),
            ("dim3_layer2", d3_l2, ub3_l2),
            ("dim6_out", d6_out, ub6_out),
            ("dim5_out", d5_out, ub5_out),
            ("dim4_out", d4_out, ub4_out),
            ("dim3_out", d3_out, ub3_out),
            ("dim2_out", d2_out, ub2_out),
        ]
        for key, obs, ub in checks:
            if obs > ub:
                violations[key] += 1
            elif obs == ub:
                tight_hits[key] += 1

    assert sum(violations.values()) == 0, f"Bound violation detected: {violations}"
    return {
        "trials": num_trials,
        "seed": seed,
        "distinct_schedules_sampled": len(schedule_pool),
        "violations": violations,
        "total_violations": 0,
        "tight_bound_hits": tight_hits,
        "elapsed_sec": round(time.monotonic() - t0, 3),
    }


def load_sat_evidence():
    """Load all Dillon-9 and Q2260-11 SAT probe records keyed by (target, schedule)."""
    files = [
        "probe_results.json",
        "probe_dillon9_qr5.json",
        "probe_dillon9_p23_extra.json",
        "probe_crosschecks.json",
        "anf_results_dillon9.json",
        "dillon9_probe_results.json",
    ]
    dillon9_records = {}
    q2260_records = {}
    for fn in files:
        path = os.path.join(SAT_PROBE_DIR, fn)
        data = json.load(open(path))
        rel_path = f"tches_v5/sat_probe/{fn}"
        if isinstance(data, list):
            for r in data:
                sched = tuple(r["schedule"])
                rec = {
                    "source_json": rel_path,
                    "name": r.get("name"),
                    "status": r.get("status"),
                    "conflicts": r.get("conflicts_reported"),
                    "wall_solve_sec": r.get("wall_solve_sec", r.get("solve_sec")),
                    "cms_cpu_sec": r.get("cms_cpu_sec"),
                    "threads": r.get("threads"),
                    "order_sym_break": r.get("order_sym_break"),
                    "rref_sym_break": r.get("rref_sym_break"),
                }
                slp = (r.get("slp_file") or r.get("name") or "").lower()
                if "dillon" in slp and len(sched) == 3 and sum(sched) == 9:
                    dillon9_records.setdefault(sched, []).append(rec)
                elif "q2260" in slp and len(sched) == 2 and sum(sched) == 11:
                    q2260_records.setdefault(sched, []).append(rec)
        elif isinstance(data, dict):
            for r in data.get("dillon9_ad3_bounded_probes", []):
                sched = tuple(r["schedule"])
                rec = {
                    "source_json": rel_path,
                    "name": "cadical_tseitin_baseline",
                    "status": r.get("status"),
                    "conflicts": r.get("conflicts"),
                    "wall_solve_sec": r.get("wall_sec"),
                    "cms_cpu_sec": None,
                    "threads": 1,
                    "order_sym_break": None,
                    "rref_sym_break": None,
                }
                dillon9_records.setdefault(sched, []).append(rec)
    return dillon9_records, q2260_records


def classify_dillon9_28(dillon9_sat):
    """Enumerate and classify all 28 AD=3 9-AND schedules for Dillon-2010."""
    # Dillon-2010 ranks: deg_4 = 3, deg_3 = 6
    rows = []
    counts = {
        "UNSAT_algebraic_only": 0,
        "UNSAT_algebraic_and_SAT": 0,
        "UNKNOWN_SAT_tested": 0,
        "OPEN_untested": 0,
    }
    for P in range(1, 8):
        for Q in range(1, 9 - P):
            R = 9 - P - Q
            sched = (P, Q, R)
            deg4_ub = min(math.comb(P, 2), Q) + R
            deg3_ub = min(Q, 4 * P + math.comb(P, 2), 20) + R
            fails_deg4 = deg4_ub < 3
            fails_deg3 = deg3_ub < 6
            alg_unsat = fails_deg4 or fails_deg3

            sat_list = dillon9_sat.get(sched, [])
            has_sat_unsat = any(r["status"] == "UNSAT" for r in sat_list)
            has_sat_unknown = any(r["status"] == "UNKNOWN" for r in sat_list)

            if alg_unsat and has_sat_unsat:
                classification = "UNSAT (algebraic & SAT)"
                counts["UNSAT_algebraic_and_SAT"] += 1
            elif alg_unsat:
                classification = "UNSAT (algebraic)"
                counts["UNSAT_algebraic_only"] += 1
            elif has_sat_unsat:
                classification = "UNSAT (SAT)"
            elif has_sat_unknown:
                classification = "UNKNOWN (SAT tested)"
                counts["UNKNOWN_SAT_tested"] += 1
            else:
                classification = "OPEN (untested)"
                counts["OPEN_untested"] += 1

            reasons = []
            if fails_deg4:
                reasons.append(f"dim_4 <= min(C({P},2),{Q})+{R} = {deg4_ub} < 3")
            if fails_deg3:
                reasons.append(f"dim_3 <= min({Q},{4*P + math.comb(P,2)})+{R} = {deg3_ub} < 6")

            rows.append({
                "schedule": [P, Q, R],
                "deg4_ub": deg4_ub,
                "deg3_ub": deg3_ub,
                "fails_deg4": fails_deg4,
                "fails_deg3": fails_deg3,
                "algebraic_reasons": reasons,
                "classification": classification,
                "upgraded_from_sat_unknown": bool(alg_unsat and has_sat_unknown),
                "sat_records": sat_list,
            })
    assert len(rows) == 28
    return {"total_schedules": 28, "summary_counts": counts, "schedules": rows}


def classify_q2260_ad2_11(q2260_sat):
    """Classify all 10 AD=2 11-AND schedules for Q_2260^-1 (deg_3=6, deg_4=0)."""
    rows = []
    counts = {"UNSAT_algebraic_and_SAT": 0, "UNSAT_algebraic_only": 0, "UNKNOWN_SAT_tested": 0, "OPEN_untested": 0}
    for P in range(1, 11):
        Q = 11 - P
        deg3_ub = min(Q, 4 * P + math.comb(P, 2), 20)
        alg_unsat = deg3_ub < 6
        sat_list = q2260_sat.get((P, Q), [])
        has_sat_unsat = any(r["status"] == "UNSAT" for r in sat_list)
        has_sat_unknown = any(r["status"] == "UNKNOWN" for r in sat_list)
        if alg_unsat and has_sat_unsat:
            cls = "UNSAT (algebraic & SAT)"
            counts["UNSAT_algebraic_and_SAT"] += 1
        elif alg_unsat:
            cls = "UNSAT (algebraic)"
            counts["UNSAT_algebraic_only"] += 1
        elif has_sat_unknown:
            cls = "UNKNOWN (SAT tested)"
            counts["UNKNOWN_SAT_tested"] += 1
        else:
            cls = "OPEN (untested)"
            counts["OPEN_untested"] += 1
        rows.append({
            "schedule": [P, Q],
            "deg3_ub": deg3_ub,
            "alg_unsat": alg_unsat,
            "classification": cls,
            "sat_records": sat_list,
        })
    return {"total_schedules": 10, "summary_counts": counts, "schedules": rows}


def algebraic_elimination_for_target(ranks, target_K):
    """Compute exact K-1 algebraic pruning for AD=2 and AD=3 given homogeneous ranks."""
    r6 = ranks["deg_6_homog_rank"]
    r5 = ranks["deg_5_homog_rank"]
    r4 = ranks["deg_4_homog_rank"]
    r3 = ranks["deg_3_homog_rank"]
    r2 = ranks["deg_2_homog_rank"]

    # AD=2: P + Q = target_K, P,Q >= 1
    ad2_total = max(0, target_K - 1)
    ad2_elim = []
    ad2_surv = []
    for P in range(1, target_K):
        Q = target_K - P
        ub4 = min(math.comb(P, 2), Q, 15)
        ub3 = min(Q, 4 * P + math.comb(P, 2), 20)
        ub2 = min(target_K, 15)
        reasons = []
        if r6 > 0:
            reasons.append(f"deg_6={r6}>0")
        if r5 > 0:
            reasons.append(f"deg_5={r5}>0")
        if r4 > ub4:
            reasons.append(f"deg_4={r4}>{ub4}")
        if r3 > ub3:
            reasons.append(f"deg_3={r3}>{ub3}")
        if r2 > ub2:
            reasons.append(f"deg_2={r2}>{ub2}")
        entry = {"schedule": [P, Q], "reasons": reasons}
        if reasons:
            ad2_elim.append(entry)
        else:
            ad2_surv.append([P, Q])

    # AD=3: P + Q + R = target_K, P,Q,R >= 1
    ad3_total = max(0, (target_K - 1) * (target_K - 2) // 2)
    ad3_elim = []
    ad3_surv = []
    for P in range(1, target_K - 1):
        for Q in range(1, target_K - P):
            R = target_K - P - Q
            ub6 = min(R, 1)
            ub5 = min(R, 6)
            ub4 = min(math.comb(P, 2), Q, 15) + R
            ub3 = min(Q, 4 * P + math.comb(P, 2), 20) + R
            ub2 = min(target_K, 15)
            reasons = []
            if r6 > ub6:
                reasons.append(f"deg_6={r6}>{ub6}")
            if r5 > ub5:
                reasons.append(f"deg_5={r5}>{ub5}")
            if r4 > ub4:
                reasons.append(f"deg_4={r4}>{ub4}")
            if r3 > ub3:
                reasons.append(f"deg_3={r3}>{ub3}")
            if r2 > ub2:
                reasons.append(f"deg_2={r2}>{ub2}")
            entry = {"schedule": [P, Q, R], "reasons": reasons}
            if reasons:
                ad3_elim.append(entry)
            else:
                ad3_surv.append([P, Q, R])

    return {
        "target_K": target_K,
        "ad2": {
            "total": ad2_total,
            "eliminated_count": len(ad2_elim),
            "surviving_count": len(ad2_surv),
            "eliminated": ad2_elim,
            "surviving": ad2_surv,
        },
        "ad3": {
            "total": ad3_total,
            "eliminated_count": len(ad3_elim),
            "surviving_count": len(ad3_surv),
            "eliminated": ad3_elim,
            "surviving": ad3_surv,
        },
    }


def verify_all_slp_and_sboxes():
    """Verify every SLP file in slp_normalized/ and analyze K-1 algebraic pruning
    for all 20 unique S-boxes (19 cert__* + base_seduval__q2260_inv.json).
    """
    slp_checks = []
    by_lut = {}
    for fn in sorted(os.listdir(SLP_DIR)):
        if not fn.endswith(".json"):
            continue
        path = os.path.join(SLP_DIR, fn)
        slp = json.load(open(path))
        lut_eval, actual_sched = eval_slp_and_schedule(slp)
        assert lut_eval == slp["lut"], f"LUT mismatch in {fn}"
        assert sum(actual_sched) == slp["stats"]["and"]
        assert len(actual_sched) == slp["stats"]["and_depth"]

        ranks = anf_ranks(slp["lut"])
        # Verify the actual SLP circuit satisfies all proven algebraic bounds
        if len(actual_sched) == 2:
            P, Q = actual_sched
            R = 0
        elif len(actual_sched) == 3:
            P, Q, R = actual_sched
        else:
            raise ValueError(f"Unexpected AD in {fn}: {actual_sched}")

        assert ranks["deg_6_homog_rank"] <= min(R, 1)
        assert ranks["deg_5_homog_rank"] <= min(R, 6)
        assert ranks["deg_4_homog_rank"] <= min(math.comb(P, 2), Q, 15) + R
        assert ranks["deg_3_homog_rank"] <= min(Q, 4 * P + math.comb(P, 2), 20) + R
        assert ranks["deg_2_homog_rank"] <= min(sum(actual_sched), 15)

        rec = {
            "file": fn,
            "name": slp.get("name"),
            "K": slp["stats"]["and"],
            "and_depth": slp["stats"]["and_depth"],
            "actual_schedule": actual_sched,
            "ranks": ranks,
            "bounds_satisfied": True,
        }
        slp_checks.append(rec)
        by_lut.setdefault(tuple(slp["lut"]), []).append(rec)

    # Pick the minimum-K representative (preferring cert__* on ties) for each of the 20 S-boxes
    unique_sboxes = []
    for lut_tup, group in by_lut.items():
        best = min(group, key=lambda r: (r["K"], 0 if r["file"].startswith("cert__") else 1, r["file"]))
        pruning = algebraic_elimination_for_target(best["ranks"], best["K"] - 1)
        unique_sboxes.append({
            "representative_file": best["file"],
            "name": best["name"],
            "best_K": best["K"],
            "best_and_depth": best["and_depth"],
            "best_schedule": best["actual_schedule"],
            "ranks": best["ranks"],
            "k_minus_1_pruning": pruning,
        })
    unique_sboxes.sort(key=lambda r: r["representative_file"])
    return slp_checks, unique_sboxes


def main():
    idemp = verify_exhaustive_quadratic_idempotence()
    witnesses = verify_rank2_p1_and_p2_witnesses()
    rand_check = run_randomized_soundness_check(num_trials=10000, seed=20261227)

    dillon9_sat, q2260_sat = load_sat_evidence()
    dillon9_partition = classify_dillon9_28(dillon9_sat)
    q2260_partition = classify_q2260_ad2_11(q2260_sat)
    slp_checks, unique_sboxes = verify_all_slp_and_sboxes()

    # Cross-check against tches_v5/sat_probe/algebraic_checks.json
    alg_ref = json.load(open(os.path.join(SAT_PROBE_DIR, "algebraic_checks.json")))
    ref_map = {
        "Dillon-2010": "cert__dillon_2010_6bit_10and_ad3_43g_slp.json",
        "FIDES-96": "cert__fides_ches2013_6bit_10and_ad3_slp.json",
        "GF64_X62": "cert__gf64_inv_x62_19and_ad3_slp.json",
        "SC2000-6": "cert__sc2000_6bit_19and_ad3_slp.json",
        "Q2260_inv": "base_seduval__q2260_inv.json",
    }
    by_file = {r["representative_file"]: r for r in unique_sboxes}
    for ref_name, fn in ref_map.items():
        r = by_file[fn]["ranks"]
        for deg_key, val in alg_ref["homogeneous_anf_ranks"][ref_name].items():
            assert r[deg_key] == val, f"Rank mismatch for {ref_name} {deg_key}: {r[deg_key]} != {val}"

    payload = {
        "idempotence_exhaustive_check": idemp,
        "degree3_witnesses": witnesses,
        "randomized_10k_soundness_check": rand_check,
        "dillon9_ad3_28_schedule_partition": dillon9_partition,
        "q2260_ad2_11_schedule_partition": q2260_partition,
        "all_31_slp_file_checks": slp_checks,
        "all_20_unique_sboxes_k_minus_1_pruning": unique_sboxes,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2)

    print("=== QW2 Algebraic Verification Summary ===")
    print(f"Idempotence g^2=g across all {idemp['total_quadratic_functions_checked']:,} quadratic GF(2)^6 functions: {idemp['failures']} failures ({idemp['elapsed_sec']}s)")
    print(f"Rank-2 P=1 max dim_3: {witnesses['p1_max_deg3_dim']} (1,953 pairs); P=2 witness dim_3: {witnesses['p2_lin_times_g_dim']} (lin*g) -> {witnesses['p2_with_g1g2_dim']} (with g1*g2)")
    print(f"Randomized 10k soundness check: {rand_check['total_violations']}/{rand_check['trials']} violations ({rand_check['elapsed_sec']}s)")
    print(f"Dillon-9 (28 schedules): {dillon9_partition['summary_counts']}")
    print(f"Q2260-11 AD=2 (10 schedules): {q2260_partition['summary_counts']}")
    print(f"Verified {len(slp_checks)} SLP files and {len(unique_sboxes)} unique S-boxes; wrote qw2_algebra_results.json")


if __name__ == "__main__":
    main()
