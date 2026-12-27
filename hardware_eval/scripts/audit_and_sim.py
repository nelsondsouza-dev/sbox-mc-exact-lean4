#!/usr/bin/env python3
"""Post-synthesis Nangate45 netlist flattener, area/GE extractor,
strict share-isolation & FF-depth auditor, and 64/64 cycle-accurate gate-level simulator."""
import json
import os
import random
import re
from collections import defaultdict, deque


def _eval_bool_expr(expr, env):
    """Recursive-descent evaluator for Nangate45 Liberty boolean function strings."""
    tokens = re.findall(r"[A-Za-z0-9_]+|[!&|^()]", expr)
    pos = [0]

    def peek():
        return tokens[pos[0]] if pos[0] < len(tokens) else None

    def consume(tok=None):
        t = tokens[pos[0]]
        if tok is not None and t != tok:
            raise ValueError(f"Expected {tok}, got {t} in {expr}")
        pos[0] += 1
        return t

    def parse_or():
        val = parse_xor()
        while peek() == "|":
            consume("|")
            val = val | parse_xor()
        return val

    def parse_xor():
        val = parse_and()
        while peek() == "^":
            consume("^")
            val = val ^ parse_and()
        return val

    def parse_and():
        val = parse_unary()
        while peek() == "&":
            consume("&")
            val = val & parse_unary()
        return val

    def parse_unary():
        if peek() == "!":
            consume("!")
            return parse_unary() ^ 1
        return parse_atom()

    def parse_atom():
        t = peek()
        if t == "(":
            consume("(")
            val = parse_or()
            consume(")")
            return val
        consume()
        if t == "0":
            return 0
        if t == "1":
            return 1
        return env[t]

    res = parse_or()
    if pos[0] != len(tokens):
        raise ValueError(f"Trailing tokens in {expr}: {tokens[pos[0]:]}")
    return res


def parse_liberty(lib_path):
    """Parse cell area, FF status, and pin functions from Nangate45 .lib."""
    txt = open(lib_path).read()
    cells = {}
    # Find each cell block by brace matching
    for m in re.finditer(r"cell\s*\(\s*([A-Za-z0-9_]+)\s*\)\s*\{", txt):
        cname = m.group(1)
        start = m.end()
        depth = 1
        i = start
        while i < len(txt) and depth > 0:
            if txt[i] == "{":
                depth += 1
            elif txt[i] == "}":
                depth -= 1
            i += 1
        body = txt[start : i - 1]
        am = re.search(r"\barea\s*:\s*([0-9.]+)\s*;", body)
        area = float(am.group(1)) if am else 0.0
        is_ff = bool(re.search(r"\bff\s*\(", body))
        pins = {}
        for pm in re.finditer(r"\bpin\s*\(\s*([A-Za-z0-9_]+)\s*\)\s*\{", body):
            pname = pm.group(1)
            pstart = pm.end()
            pdepth = 1
            j = pstart
            while j < len(body) and pdepth > 0:
                if body[j] == "{":
                    pdepth += 1
                elif body[j] == "}":
                    pdepth -= 1
                j += 1
            pbody = body[pstart : j - 1]
            dm = re.search(r'\bdirection\s*:\s*([a-z]+)\s*;', pbody)
            fm = re.search(r'\bfunction\s*:\s*"([^"]+)"\s*;', pbody)
            pins[pname] = {
                "direction": dm.group(1) if dm else None,
                "function": fm.group(1) if fm else None,
            }
        cells[cname] = {"area": area, "is_ff": is_ff, "pins": pins}
    return cells


class UnionFind:
    def __init__(self):
        self.parent = {}

    def add(self, x):
        if x not in self.parent:
            self.parent[x] = x

    def find(self, x):
        self.add(x)
        r = x
        while self.parent[r] != r:
            r = self.parent[r]
        while self.parent[x] != r:
            nxt = self.parent[x]
            self.parent[x] = r
            x = nxt
        return r

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return ra
        # Prefer constant strings "0"/"1" as canonical root
        if isinstance(rb, str) and not isinstance(ra, str):
            ra, rb = rb, ra
        self.parent[rb] = ra
        return ra


def flatten_yosys_json(json_path, lib_cells, top_name="sbox_masked"):
    """Flatten hierarchical Yosys JSON netlist while preserving full instance hierarchy paths."""
    data = json.load(open(json_path))
    modules = data["modules"]
    uf = UnionFind()
    uf.add("0")
    uf.add("1")
    next_gid = [1]

    def alloc_gid():
        g = next_gid[0]
        next_gid[0] += 1
        uf.add(g)
        return g

    leaf_cells = []
    pi_ports = {}
    po_ports = {}

    def expand_module(mod_name, prefix, port_bindings):
        mod = modules[mod_name]
        local_map = {}

        def get_gid(lbit):
            if isinstance(lbit, str):
                return lbit
            if lbit not in local_map:
                local_map[lbit] = alloc_gid()
            return local_map[lbit]

        # Bind ports to parent global bits
        for pname, pinfo in mod["ports"].items():
            pbits = pinfo["bits"]
            if port_bindings is not None:
                parent_bits = port_bindings[pname]
                assert len(pbits) == len(parent_bits), f"Width mismatch on {mod_name}.{pname}"
                for lb, pb in zip(pbits, parent_bits):
                    if isinstance(lb, str):
                        if lb in ("0", "1"):
                            uf.union(lb, pb)
                    else:
                        if lb not in local_map:
                            local_map[lb] = pb
                        else:
                            uf.union(local_map[lb], pb)

        # Expand cells
        for cname, cinfo in mod["cells"].items():
            ctype = cinfo["type"]
            cpath = f"{prefix}/{cname}" if prefix else cname
            conns = cinfo["connections"]
            if ctype in modules and ctype not in lib_cells:
                sub_bind = {p: [get_gid(b) for b in blist] for p, blist in conns.items()}
                expand_module(ctype, cpath, sub_bind)
            else:
                if ctype not in lib_cells:
                    raise ValueError(f"Unmapped or unknown cell type {ctype} at {cpath}")
                mapped_conns = {p: [get_gid(b) for b in blist] for p, blist in conns.items()}
                leaf_cells.append({"path": cpath, "type": ctype, "conns": mapped_conns})

        if port_bindings is None:
            for pname, pinfo in mod["ports"].items():
                gbits = [get_gid(b) for b in pinfo["bits"]]
                if pinfo["direction"] == "input":
                    pi_ports[pname] = gbits
                elif pinfo["direction"] == "output":
                    po_ports[pname] = gbits

    expand_module(top_name, "", None)

    # Canonicalize all net IDs via UnionFind
    pi_canon = {p: [uf.find(b) for b in blist] for p, blist in pi_ports.items()}
    po_canon = {p: [uf.find(b) for b in blist] for p, blist in po_ports.items()}
    for cell in leaf_cells:
        cell["conns"] = {p: [uf.find(b) for b in blist] for p, blist in cell["conns"].items()}

    return pi_canon, po_canon, leaf_cells


def compute_area_and_ge(leaf_cells, lib_cells):
    nand2_area = lib_cells["NAND2_X1"]["area"]
    comb_area = 0.0
    seq_area = 0.0
    ff_count = 0
    comb_count = 0
    cell_hist = defaultdict(int)
    for c in leaf_cells:
        ct = c["type"]
        info = lib_cells[ct]
        cell_hist[ct] += 1
        if info["is_ff"]:
            seq_area += info["area"]
            ff_count += 1
        else:
            comb_area += info["area"]
            comb_count += 1
    tot_area = comb_area + seq_area
    return {
        "nand2_x1_area": nand2_area,
        "comb_area": round(comb_area, 6),
        "seq_area": round(seq_area, 6),
        "total_area": round(tot_area, 6),
        "comb_ge": round(comb_area / nand2_area, 3),
        "seq_ge": round(seq_area / nand2_area, 3),
        "total_ge": round(tot_area / nand2_area, 3),
        "ff_cells": ff_count,
        "comb_cells": comb_count,
        "cell_histogram": dict(sorted(cell_hist.items())),
    }


def parse_leaf_context(path):
    """Classify a leaf cell's hierarchy path into its isolation domain."""
    parts = path.split("/")
    # Examples:
    # u_sync_w0_st0_sh0/$_DFF_P_...
    # u_lin_l0_sh0/$abc$...
    # u_and_0_w10/u_diag_0_0/$abc$...
    # u_and_0_w10/u_cross_0_1/$abc$...
    # u_and_0_w10/u_sum_sh0/$abc$...
    # u_and_0_w10/u_ina_reg_0/...
    # u_and_0_w10/u_inb_prev_0/...
    # u_and_0_w10/u_rnd_prev_0/...
    # u_and_0_w10/u_v_0_1/...
    # u_and_0_w10/u_u_0_1/...
    # u_and_0_w10/u_w_0_1/...
    p0 = parts[0]
    if p0.startswith("u_sync_"):
        m = re.search(r"_sh(\d+)$", p0)
        return ("sync_dff", int(m.group(1)))
    if p0.startswith("u_lin_"):
        m = re.search(r"_sh(\d+)$", p0)
        return ("lin", int(m.group(1)))
    if p0.startswith("u_and_"):
        p1 = parts[1]
        if p1.startswith("u_diag_"):
            nums = [int(x) for x in re.findall(r"\d+", p1)]
            return ("diag", p0, nums[0])
        if p1.startswith("u_cross_"):
            nums = [int(x) for x in re.findall(r"\d+", p1)]
            return ("dom_cross", p0, nums[0], nums[1])
        if p1.startswith("u_sum_sh"):
            sh = int(re.search(r"u_sum_sh(\d+)", p1).group(1))
            return ("sum", p0, sh)
        if p1.startswith("u_ina_reg_") or p1.startswith("u_inb_prev_"):
            sh = int(re.search(r"(\d+)$", p1).group(1))
            return ("gadget_reg", p0, sh)
        if p1.startswith("u_rnd_prev_"):
            rk = int(re.search(r"(\d+)$", p1).group(1))
            return ("rnd_prev", p0, rk)
        if p1.startswith("u_v_"):
            nums = [int(x) for x in re.findall(r"\d+", p1)]
            return ("hpc2_v", p0, nums[0], nums[1])
        if p1.startswith("u_u_"):
            nums = [int(x) for x in re.findall(r"\d+", p1)]
            return ("hpc2_u", p0, nums[0], nums[1])
        if p1.startswith("u_w_"):
            nums = [int(x) for x in re.findall(r"\d+", p1)]
            return ("hpc2_w", p0, nums[0], nums[1])
    raise ValueError(f"Unrecognized cell path: {path}")


def audit_netlist(pi_canon, po_canon, leaf_cells, lib_cells, expected_latency, expected_lut=None):
    """Audit 1: Strict share-isolation & registered cross-domain verification.
    Audit 2: Exact FF depth == expected_latency on every PI->PO path, zero comb cycles."""
    # Map nets to drivers and consumers
    driver_cell = {}
    consumers = defaultdict(list)
    comb_cells = []
    ff_cells = []

    for idx, c in enumerate(leaf_cells):
        info = lib_cells[c["type"]]
        c["idx"] = idx
        c["is_ff"] = info["is_ff"]
        in_bits = []
        out_bits = []
        for pname, blist in c["conns"].items():
            pdir = info["pins"][pname]["direction"]
            if pdir == "input":
                if not (info["is_ff"] and pname == "CK"):
                    in_bits.extend(blist)
            elif pdir == "output":
                out_bits.extend(blist)
        c["in_bits"] = in_bits
        c["out_bits"] = out_bits
        for b in out_bits:
            if not isinstance(b, str):
                driver_cell[b] = c
        for b in in_bits:
            if not isinstance(b, str):
                consumers[b].append(c)
        if info["is_ff"]:
            ff_cells.append(c)
        else:
            comb_cells.append(c)

    # Topological sort of combinational cells
    in_deg = {}
    comb_adj = defaultdict(list)
    for c in comb_cells:
        deps = set()
        for b in c["in_bits"]:
            if not isinstance(b, str) and b in driver_cell and not driver_cell[b]["is_ff"]:
                deps.add(driver_cell[b]["idx"])
        in_deg[c["idx"]] = len(deps)
        for d_idx in deps:
            comb_adj[d_idx].append(c["idx"])

    q = deque([c["idx"] for c in comb_cells if in_deg[c["idx"]] == 0])
    comb_topo = []
    while q:
        u = q.popleft()
        comb_topo.append(leaf_cells[u])
        for v in comb_adj[u]:
            in_deg[v] -= 1
            if in_deg[v] == 0:
                q.append(v)
    assert len(comb_topo) == len(comb_cells), "Combinational loop detected in netlist!"

    # Also full topological sort across FFs (circuit must be an acyclic pipeline DAG)
    full_in_deg = {}
    full_adj = defaultdict(list)
    for c in leaf_cells:
        deps = set()
        for b in c["in_bits"]:
            if not isinstance(b, str) and b in driver_cell:
                deps.add(driver_cell[b]["idx"])
        full_in_deg[c["idx"]] = len(deps)
        for d_idx in deps:
            full_adj[d_idx].append(c["idx"])
    fq = deque([c["idx"] for c in leaf_cells if full_in_deg[c["idx"]] == 0])
    full_topo = []
    while fq:
        u = fq.popleft()
        full_topo.append(leaf_cells[u])
        for v in full_adj[u]:
            full_in_deg[v] -= 1
            if full_in_deg[v] == 0:
                fq.append(v)
    assert len(full_topo) == len(leaf_cells), "Sequential loop detected in netlist!"

    # === AUDIT 1: Share-Isolation & Registered Cross-Domain Taint Analysis ===
    # Seed PI taints
    net_taint = defaultdict(set)
    for pname, blist in pi_canon.items():
        if pname.startswith("x"):
            for s, b in enumerate(blist):
                net_taint[b].add(("sh", s))
        elif pname == "rnd":
            for r_idx, b in enumerate(blist):
                net_taint[b].add(("rnd", r_idx))

    # Track leaf-term combinational confinement:
    # A combinational cell inside dom_cross / hpc2_v / hpc2_u / hpc2_w must ONLY feed cells
    # in the exact same leaf submodule (same parts[0], parts[1]) ending at that submodule's single DFF.
    leaf_term_dff_counts = defaultdict(int)
    for c in ff_cells:
        parts = c["path"].split("/")
        if len(parts) >= 2 and parts[1].startswith(("u_cross_", "u_v_", "u_u_", "u_w_", "u_diag_")):
            leaf_term_dff_counts[(parts[0], parts[1])] += 1

    # Propagate taints in full topological order (stepping cleanly across FFs with rules!)
    for c in full_topo:
        ctx = parse_leaf_context(c["path"])
        parts = c["path"].split("/")
        in_taint = set()
        for b in c["in_bits"]:
            if not isinstance(b, str):
                in_taint |= net_taint[b]

        if not c["is_ff"]:
            # Check combinational isolation
            kind = ctx[0]
            if kind in ("lin", "sum", "diag"):
                sh = ctx[-1]
                assert in_taint <= {("sh", sh)}, f"Cross-share comb leak in {c['path']}: {in_taint} (expected sh {sh})"
            elif kind in ("dom_cross", "hpc2_v", "hpc2_u", "hpc2_w"):
                # Must feed ONLY cells inside the exact same (parts[0], parts[1]) leaf submodule!
                for ob in c["out_bits"]:
                    for cons in consumers[ob]:
                        cp = cons["path"].split("/")
                        assert (cp[0], cp[1]) == (parts[0], parts[1]), (
                            f"Cross-term comb gate {c['path']} leaked outside submodule to {cons['path']}!"
                        )
                    # Also cannot directly drive a primary output!
                    for po_name, po_blist in po_canon.items():
                        assert ob not in po_blist, f"Cross-term comb gate {c['path']} drives PO {po_name} directly!"
            # Propagate combinational taint
            for ob in c["out_bits"]:
                net_taint[ob] |= in_taint
        else:
            # Flip-flop checks and Q taint assignment!
            kind = ctx[0]
            if kind in ("sync_dff", "gadget_reg", "diag"):
                sh = ctx[-1]
                assert in_taint <= {("sh", sh)}, f"Cross-share FF input in {c['path']}: {in_taint}"
                q_taint = {("sh", sh)}
            elif kind == "rnd_prev":
                rnd_tags = {t for t in in_taint if t[0] == "rnd"}
                assert len(in_taint) == 1 and len(rnd_tags) == 1, f"Bad rnd_prev FF input in {c['path']}: {in_taint}"
                q_taint = in_taint
            elif kind == "dom_cross":
                _, and_inst, i, j = ctx
                sh_tags = {t for t in in_taint if t[0] == "sh"}
                rnd_tags = {t for t in in_taint if t[0] == "rnd"}
                assert sh_tags == {("sh", i), ("sh", j)}, f"Bad dom_cross shares in {c['path']}: {in_taint}"
                assert len(rnd_tags) == 1, f"Missing fresh RNG in dom_cross {c['path']}: {in_taint}"
                q_taint = {("sh", i)}
            elif kind == "hpc2_v":
                _, and_inst, i, j = ctx
                sh_tags = {t for t in in_taint if t[0] == "sh"}
                rnd_tags = {t for t in in_taint if t[0] == "rnd"}
                assert sh_tags == {("sh", j)}, f"Bad hpc2_v share in {c['path']}: {in_taint}"
                assert len(rnd_tags) == 1, f"Missing fresh RNG in hpc2_v {c['path']}: {in_taint}"
                q_taint = {("hpc2_v", and_inst, i, j)}
            elif kind == "hpc2_u":
                _, and_inst, i, j = ctx
                sh_tags = {t for t in in_taint if t[0] == "sh"}
                rnd_tags = {t for t in in_taint if t[0] == "rnd"}
                assert sh_tags == {("sh", i)}, f"Bad hpc2_u share in {c['path']}: {in_taint}"
                assert len(rnd_tags) == 1, f"Missing fresh RNG in hpc2_u {c['path']}: {in_taint}"
                q_taint = {("sh", i)}
            elif kind == "hpc2_w":
                _, and_inst, i, j = ctx
                assert in_taint == {("sh", i), ("hpc2_v", and_inst, i, j)}, (
                    f"Bad hpc2_w input in {c['path']}: {in_taint}"
                )
                q_taint = {("sh", i)}
            else:
                raise ValueError(f"Unexpected FF kind {kind}")
            # Assign Q taint (ignore QN if unused, or tag Q)
            for ob in c["out_bits"]:
                net_taint[ob] |= q_taint

    # Check every PO bit has single-share taint {("sh", s)}
    for pname, blist in po_canon.items():
        for s, b in enumerate(blist):
            assert net_taint[b] == {("sh", s)}, f"PO {pname}[{s}] taint={net_taint[b]}"

    # === AUDIT 2: Exact Flip-Flop Depth Path Check ===
    INF = 10**9
    min_d = defaultdict(lambda: INF)
    max_d = defaultdict(lambda: -1)
    for pname, blist in pi_canon.items():
        if pname.startswith("x"):
            for b in blist:
                min_d[b] = 0
                max_d[b] = 0

    for c in full_topo:
        vals_min = [min_d[b] for b in c["in_bits"] if not isinstance(b, str) and min_d[b] < INF]
        vals_max = [max_d[b] for b in c["in_bits"] if not isinstance(b, str) and max_d[b] >= 0]
        if not vals_min:
            continue
        c_min = min(vals_min) + (1 if c["is_ff"] else 0)
        c_max = max(vals_max) + (1 if c["is_ff"] else 0)
        for ob in c["out_bits"]:
            if not isinstance(ob, str):
                if c_min < min_d[ob]:
                    min_d[ob] = c_min
                if c_max > max_d[ob]:
                    max_d[ob] = c_max

    for pname, blist in po_canon.items():
        q_idx = int(pname[1:]) if pname.startswith("y") else None
        for s, b in enumerate(blist):
            if min_d[b] == INF and max_d[b] == -1:
                if expected_lut is not None and q_idx is not None:
                    vals = {(v >> q_idx) & 1 for v in expected_lut}
                    assert len(vals) == 1, f"Non-constant PO {pname}[{s}] has no PI path!"
                    continue
            assert min_d[b] == expected_latency and max_d[b] == expected_latency, (
                f"FF depth mismatch on {pname}[{s}]: min={min_d[b]} max={max_d[b]} expected={expected_latency}"
            )

    return comb_topo


def simulate_netlist(pi_canon, po_canon, leaf_cells, comb_topo, lib_cells, expected_lut, latency, n_shares, seed=42):
    """Pipelined cycle-accurate Nangate45 gate-level simulation over all 64 inputs x 4 random sharings."""
    rng = random.Random(seed)
    ff_cells = [c for c in leaf_cells if c["is_ff"]]

    # Pre-identify Q/QN and D pins for FFs and comb cell outputs
    comb_eval_plan = []
    for c in comb_topo:
        info = lib_cells[c["type"]]
        in_map = {}
        out_funcs = []
        for pname, blist in c["conns"].items():
            pinfo = info["pins"][pname]
            if pinfo["direction"] == "input":
                in_map[pname] = blist[0]
            elif pinfo["direction"] == "output":
                out_funcs.append((blist[0], pinfo["function"]))
        comb_eval_plan.append((in_map, out_funcs))

    ff_plan = []
    for c in ff_cells:
        d_bit = c["conns"]["D"][0]
        q_bit = c["conns"]["Q"][0] if "Q" in c["conns"] and c["conns"]["Q"] else None
        qn_bit = c["conns"]["QN"][0] if "QN" in c["conns"] and c["conns"]["QN"] else None
        ff_plan.append((d_bit, q_bit, qn_bit))

    n_rnd = len(pi_canon["rnd"])
    n_in = sum(1 for p in pi_canon if p.startswith("x"))
    n_out = sum(1 for p in po_canon if p.startswith("y"))

    # Stream 4 * 64 = 256 pipelined vectors back-to-back
    total_inputs = 4 * (1 << n_in)
    ff_state = {i: 0 for i in range(len(ff_plan))}
    expected_queue = {}

    for cyc in range(total_inputs + latency):
        net = {"0": 0, "1": 1}
        # Drive FF outputs from current cycle state
        for idx, (_, q_bit, qn_bit) in enumerate(ff_plan):
            val = ff_state[idx]
            if q_bit is not None and not isinstance(q_bit, str):
                net[q_bit] = val
            if qn_bit is not None and not isinstance(qn_bit, str):
                net[qn_bit] = val ^ 1

        # Drive PIs
        v = cyc % (1 << n_in)
        for i in range(n_in):
            bit_val = (v >> i) & 1
            shares = [rng.randint(0, 1) for _ in range(n_shares - 1)]
            last = bit_val
            for s in shares:
                last ^= s
            shares.append(last)
            for s, b in enumerate(pi_canon[f"x{i}"]):
                net[b] = shares[s]
        for b in pi_canon["rnd"]:
            net[b] = rng.randint(0, 1)
        if cyc < total_inputs:
            expected_queue[cyc + latency] = expected_lut[v]

        # Evaluate combinational cells in topological order
        for in_map, out_funcs in comb_eval_plan:
            env = {pname: net[b] for pname, b in in_map.items()}
            for ob, fstr in out_funcs:
                if not isinstance(ob, str):
                    net[ob] = _eval_bool_expr(fstr, env)

        # Check outputs if cyc >= latency
        if cyc in expected_queue:
            y_got = 0
            for q in range(n_out):
                sh_sum = 0
                for b in po_canon[f"y{q}"]:
                    sh_sum ^= net[b]
                y_got |= sh_sum << q
            assert y_got == expected_queue[cyc], (
                f"Gate-level sim mismatch at cycle {cyc}: got {y_got}, expected {expected_queue[cyc]}"
            )

        # Clock edge: latch next FF states
        next_ff = {}
        for idx, (d_bit, _, _) in enumerate(ff_plan):
            next_ff[idx] = net[d_bit]
        ff_state = next_ff

    return total_inputs


if __name__ == "__main__":
    WORK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    lib_cells = parse_liberty(os.path.join(WORK, "lib/NangateOpenCellLibrary_typical.lib"))
    slp = json.load(open(os.path.join(WORK, "slp_normalized/cert__dillon_2010_6bit_10and_ad3_43g_slp.json")))
    for g, lg in [("dom", 1), ("hpc2", 2)]:
        for o in (1, 2):
            name = f"test_dillon_{g}_d{o}"
            jpath = os.path.join(WORK, f"synth/{name}.json")
            pi, po, cells = flatten_yosys_json(jpath, lib_cells)
            area_info = compute_area_and_ge(cells, lib_cells)
            lat = slp["stats"]["and_depth"] * lg
            comb_topo = audit_netlist(pi, po, cells, lib_cells, lat)
            n_vecs = simulate_netlist(pi, po, cells, comb_topo, lib_cells, slp["lut"], lat, o + 1)
            print(
                f"PASS {name}: lat={lat} comb_GE={area_info['comb_ge']} seq_GE={area_info['seq_ge']} "
                f"tot_GE={area_info['total_ge']} FFs={area_info['ff_cells']} sim_vecs={n_vecs}"
            )
