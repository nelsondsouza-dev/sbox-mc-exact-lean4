#!/usr/bin/env python3
"""Generate share-isolated, cycle-synchronized masked Verilog RTL (DOM-indep & HPC2, d=1 & d=2)
from normalized SLP JSON circuits."""
import json
import os


def eval_slp_lut(d):
    lut = []
    for v in range(1 << d["n_in"]):
        w = [(v >> i) & 1 for i in range(d["n_in"])]
        for g in d["gates"]:
            op = g[0]
            if op == "XOR":
                w.append(w[g[1]] ^ w[g[2]])
            elif op == "XNOR":
                w.append(w[g[1]] ^ w[g[2]] ^ 1)
            elif op == "AND":
                w.append(w[g[1]] & w[g[2]])
            elif op == "NOT":
                w.append(w[g[1]] ^ 1)
            else:
                raise ValueError(op)
        y = 0
        for q, o in enumerate(d["outputs"]):
            y |= w[o] << q
        lut.append(y)
    return lut


def count_sync_stages(d):
    ad = [0] * d["n_in"]
    for g in d["gates"]:
        if g[0] == "AND":
            ad.append(max(ad[g[1]], ad[g[2]]) + 1)
        elif g[0] == "NOT":
            ad.append(ad[g[1]])
        else:
            ad.append(max(ad[g[1]], ad[g[2]]))
    needed = set()
    for g in d["gates"]:
        if g[0] == "NOT":
            continue
        s = max(ad[g[1]], ad[g[2]])
        for w in (g[1], g[2]):
            for k in range(ad[w] + 1, s + 1):
                needed.add((w, k))
    max_ad = max(ad[o] for o in d["outputs"])
    for o in d["outputs"]:
        for k in range(ad[o] + 1, max_ad + 1):
            needed.add((o, k))
    return len(needed)


def optimize_cross_stage_xors(d):
    """Lossless fanout-1 linear reassociation: XOR same-stage wires before registering
    whenever doing so strictly reduces global sync register stages without adding gates."""
    d = json.loads(json.dumps(d))
    n_in = d["n_in"]
    gates = d["gates"]
    outputs = d["outputs"]
    cur_sync = count_sync_stages(d)

    changed = True
    while changed:
        changed = False
        ad = [0] * n_in
        for g in gates:
            if g[0] == "AND":
                ad.append(max(ad[g[1]], ad[g[2]]) + 1)
            elif g[0] == "NOT":
                ad.append(ad[g[1]])
            else:
                ad.append(max(ad[g[1]], ad[g[2]]))
        fanout = [0] * (n_in + len(gates))
        for g in gates:
            for inp in g[1:]:
                fanout[inp] += 1
        for o in outputs:
            fanout[o] += 1

        for idx, g in enumerate(gates):
            if g[0] not in ("XOR", "XNOR"):
                continue
            for pos in (1, 2):
                other_pos = 2 if pos == 1 else 1
                u = g[pos]
                c = g[other_pos]
                if u >= n_in and fanout[u] == 1 and gates[u - n_in][0] in ("XOR", "XNOR") and c < u:
                    ug = gates[u - n_in]
                    a, b = ug[1], ug[2]
                    orig_ug = list(ug)
                    orig_g = list(g)
                    inv = (1 if g[0] == "XNOR" else 0) ^ (1 if ug[0] == "XNOR" else 0)
                    best = None
                    for cand_pair, rem in [((a, c), b), ((b, c), a)]:
                        if max(ad[cand_pair[0]], ad[cand_pair[1]]) < ad[u]:
                            ug[0] = "XOR"
                            ug[1], ug[2] = cand_pair
                            g[0] = "XNOR" if inv else "XOR"
                            g[1], g[2] = u, rem
                            new_sync = count_sync_stages(d)
                            if new_sync < cur_sync:
                                cur_sync = new_sync
                                best = (list(ug), list(g))
                            ug[:] = orig_ug
                            g[:] = orig_g
                    if best is not None:
                        ug[:], g[:] = best
                        changed = True
                        break
            if changed:
                break

    assert eval_slp_lut(d) == d["lut"], "LUT mismatch after stage reassociation!"
    return d


GADGET_PRIMITIVES_V = """
(* keep_hierarchy *)
module sync_dff (
    input  wire clk,
    input  wire d,
    output reg  q
);
    always @(posedge clk) begin
        q <= d;
    end
endmodule

(* keep_hierarchy *)
module dom_diag_term (
    input  wire clk,
    input  wire a,
    input  wire b,
    output reg  q
);
    (* keep = "true" *) wire prod = a & b;
    always @(posedge clk) begin
        q <= prod;
    end
endmodule

(* keep_hierarchy *)
module dom_cross_term (
    input  wire clk,
    input  wire a,
    input  wire b,
    input  wire r,
    output reg  q
);
    (* keep = "true" *) wire prod = a & b;
    (* keep = "true" *) wire masked = prod ^ r;
    always @(posedge clk) begin
        q <= masked;
    end
endmodule

(* keep_hierarchy *)
module hpc2_v_term (
    input  wire clk,
    input  wire b,
    input  wire r,
    output reg  q
);
    (* keep = "true" *) wire masked = b ^ r;
    always @(posedge clk) begin
        q <= masked;
    end
endmodule

(* keep_hierarchy *)
module hpc2_u_term (
    input  wire clk,
    input  wire a_reg,
    input  wire r_prev,
    output reg  q
);
    (* keep = "true" *) wire not_a = ~a_reg;
    (* keep = "true" *) wire prod = not_a & r_prev;
    always @(posedge clk) begin
        q <= prod;
    end
endmodule

(* keep_hierarchy *)
module hpc2_w_term (
    input  wire clk,
    input  wire a_reg,
    input  wire v_reg,
    output reg  q
);
    (* keep = "true" *) wire prod = a_reg & v_reg;
    always @(posedge clk) begin
        q <= prod;
    end
endmodule

(* keep_hierarchy *)
module hpc2_diag_term (
    input  wire clk,
    input  wire a_reg,
    input  wire b_reg,
    output reg  q
);
    (* keep = "true" *) wire prod = a_reg & b_reg;
    always @(posedge clk) begin
        q <= prod;
    end
endmodule
"""


def emit_gadget_modules(gadget, n_shares):
    """Emit share_sum and top-level dom_and / hpc2_and gadget modules."""
    n_rnd = n_shares * (n_shares - 1) // 2
    lines = [GADGET_PRIMITIVES_V]

    # Share sum module (takes n_shares bits from same share domain, XORs them)
    lines.append(f"(* keep_hierarchy *)")
    lines.append(f"module share_sum_{n_shares} (")
    lines.append(f"    input  wire [{n_shares-1}:0] terms,")
    lines.append(f"    output wire out_bit")
    lines.append(f");")
    lines.append(f"    assign out_bit = ^terms;")
    lines.append(f"endmodule\n")

    if gadget == "dom":
        lines.append(f"(* keep_hierarchy *)")
        lines.append(f"module dom_and_s{n_shares} (")
        lines.append(f"    input  wire clk,")
        lines.append(f"    input  wire [{n_shares-1}:0] ina,")
        lines.append(f"    input  wire [{n_shares-1}:0] inb,")
        lines.append(f"    input  wire [{n_rnd-1}:0] rnd,")
        lines.append(f"    output wire [{n_shares-1}:0] out")
        lines.append(f");")
        # Map rnd pairs (i < j) -> index
        pair_idx = {}
        idx = 0
        for i in range(n_shares):
            for j in range(i + 1, n_shares):
                pair_idx[(i, j)] = idx
                pair_idx[(j, i)] = idx
                idx += 1
        for i in range(n_shares):
            lines.append(f"    (* keep = \"true\" *) wire [{n_shares-1}:0] terms_sh{i};")
            for j in range(n_shares):
                if i == j:
                    lines.append(f"    dom_diag_term u_diag_{i}_{j} (.clk(clk), .a(ina[{i}]), .b(inb[{j}]), .q(terms_sh{i}[{j}]));")
                else:
                    r_i = pair_idx[(i, j)]
                    lines.append(f"    dom_cross_term u_cross_{i}_{j} (.clk(clk), .a(ina[{i}]), .b(inb[{j}]), .r(rnd[{r_i}]), .q(terms_sh{i}[{j}]));")
            lines.append(f"    share_sum_{n_shares} u_sum_sh{i} (.terms(terms_sh{i}), .out_bit(out[{i}]));")
        lines.append(f"endmodule\n")

    elif gadget == "hpc2":
        lines.append(f"(* keep_hierarchy *)")
        lines.append(f"module hpc2_and_s{n_shares} (")
        lines.append(f"    input  wire clk,")
        lines.append(f"    input  wire [{n_shares-1}:0] ina,")
        lines.append(f"    input  wire [{n_shares-1}:0] inb,")
        lines.append(f"    input  wire [{n_rnd-1}:0] rnd,")
        lines.append(f"    output wire [{n_shares-1}:0] out")
        lines.append(f");")
        lines.append(f"    (* keep = \"true\" *) wire [{n_shares-1}:0] ina_reg;")
        lines.append(f"    (* keep = \"true\" *) wire [{n_shares-1}:0] inb_prev;")
        lines.append(f"    (* keep = \"true\" *) wire [{n_rnd-1}:0] rnd_prev;")
        for i in range(n_shares):
            lines.append(f"    sync_dff u_ina_reg_{i} (.clk(clk), .d(ina[{i}]), .q(ina_reg[{i}]));")
            lines.append(f"    sync_dff u_inb_prev_{i} (.clk(clk), .d(inb[{i}]), .q(inb_prev[{i}]));")
        for k in range(n_rnd):
            lines.append(f"    sync_dff u_rnd_prev_{k} (.clk(clk), .d(rnd[{k}]), .q(rnd_prev[{k}]));")
        pair_idx = {}
        idx = 0
        for i in range(n_shares):
            for j in range(i + 1, n_shares):
                pair_idx[(i, j)] = idx
                pair_idx[(j, i)] = idx
                idx += 1
        # Each output share i sums: aibi (1) + u_{i,j} (n_shares-1) + w_{i,j} (n_shares-1) = 2*n_shares - 1 terms
        n_terms = 2 * n_shares - 1
        lines.append(f"    (* keep_hierarchy *)")
        # Define per-share sum inline via share_sum or direct
        for i in range(n_shares):
            lines.append(f"    (* keep = \"true\" *) wire [{n_terms-1}:0] terms_sh{i};")
            lines.append(f"    hpc2_diag_term u_diag_{i} (.clk(clk), .a_reg(ina_reg[{i}]), .b_reg(inb_prev[{i}]), .q(terms_sh{i}[0]));")
            t_pos = 1
            for j in range(n_shares):
                if i == j:
                    continue
                r_i = pair_idx[(i, j)]
                lines.append(f"    (* keep = \"true\" *) wire v_{i}_{j};")
                lines.append(f"    hpc2_v_term u_v_{i}_{j} (.clk(clk), .b(inb[{j}]), .r(rnd[{r_i}]), .q(v_{i}_{j}));")
                lines.append(f"    hpc2_u_term u_u_{i}_{j} (.clk(clk), .a_reg(ina_reg[{i}]), .r_prev(rnd_prev[{r_i}]), .q(terms_sh{i}[{t_pos}]));")
                lines.append(f"    hpc2_w_term u_w_{i}_{j} (.clk(clk), .a_reg(ina_reg[{i}]), .v_reg(v_{i}_{j}), .q(terms_sh{i}[{t_pos+1}]));")
                t_pos += 2
            # Sum all n_terms in share i
            lines.append(f"    share_sum_{n_terms} u_sum_sh{i} (.terms(terms_sh{i}), .out_bit(out[{i}]));")
        lines.append(f"endmodule\n")
        # Emit share_sum_{n_terms} module
        sum_mod = [
            f"(* keep_hierarchy *)",
            f"module share_sum_{n_terms} (",
            f"    input  wire [{n_terms-1}:0] terms,",
            f"    output wire out_bit",
            f");",
            f"    assign out_bit = ^terms;",
            f"endmodule\n",
        ]
        lines.insert(1, "\n".join(sum_mod))
    else:
        raise ValueError(gadget)

    return "\n".join(lines)


def generate_verilog(slp_path, gadget, order):
    assert gadget in ("dom", "hpc2")
    assert order in (1, 2)
    n_shares = order + 1
    L_g = 1 if gadget == "dom" else 2
    n_rnd_per_and = n_shares * (n_shares - 1) // 2

    raw_d = json.load(open(slp_path))
    d = optimize_cross_stage_xors(raw_d)

    n_in = d["n_in"]
    n_out = d["n_out"]
    gates = d["gates"]
    outputs = d["outputs"]
    max_ad = d["stats"]["and_depth"]
    total_latency = max_ad * L_g

    # Compute exact AND-layer and cycle stage for every wire
    and_layer = [0] * n_in
    for g in gates:
        op = g[0]
        if op == "AND":
            and_layer.append(max(and_layer[g[1]], and_layer[g[2]]) + 1)
        elif op == "NOT":
            and_layer.append(and_layer[g[1]])
        else:
            and_layer.append(max(and_layer[g[1]], and_layer[g[2]]))

    wire_stage = [layer * L_g for layer in and_layer]

    # Collect required delayed wire stages (wire_id, target_stage)
    # Build shared delay chain w^(stage(w)+1), ..., w^(max_needed_stage(w))
    max_use_stage = list(wire_stage)
    for g in gates:
        if g[0] == "NOT":
            continue
        s_in = max(wire_stage[g[1]], wire_stage[g[2]])
        for inp in (g[1], g[2]):
            if s_in > max_use_stage[inp]:
                max_use_stage[inp] = s_in
    for o in outputs:
        if total_latency > max_use_stage[o]:
            max_use_stage[o] = total_latency

    # Group linear gates by AND-layer k = 0..max_ad
    lin_gates_by_layer = {k: [] for k in range(max_ad + 1)}
    and_gates = []
    for idx, g in enumerate(gates):
        w_id = n_in + idx
        if g[0] == "AND":
            and_gates.append((w_id, g[1], g[2], and_layer[w_id]))
        else:
            lin_gates_by_layer[and_layer[w_id]].append((w_id, g))

    total_rnd_bits = len(and_gates) * n_rnd_per_and
    lines = [emit_gadget_modules(gadget, n_shares)]

    # For each layer k with >=1 linear gate, emit per-share isolated modules lin_l{k}_sh{s}
    lin_module_calls = []
    for k in range(max_ad + 1):
        lgates = lin_gates_by_layer[k]
        if not lgates:
            continue
        stage_k = k * L_g
        produced_set = set(w_id for w_id, _ in lgates)
        ext_inputs = []
        ext_seen = set()
        for w_id, g in lgates:
            for inp in g[1:]:
                if inp not in produced_set and inp not in ext_seen:
                    ext_seen.add(inp)
                    ext_inputs.append(inp)
        # Outputs of lin_l{k}_sh{s}: all produced_set wires that are used outside this layer or are S-box outputs
        # (Actually exposing all produced_set wires cleanly lets top-level route them to sync_dff/AND/outputs)
        for s in range(n_shares):
            mod_name = f"lin_l{k}_sh{s}"
            lines.append(f"(* keep_hierarchy *)")
            lines.append(f"module {mod_name} (")
            port_decls = []
            for inp in ext_inputs:
                port_decls.append(f"    input  wire in_w{inp}")
            for w_id in sorted(produced_set):
                port_decls.append(f"    output wire out_w{w_id}")
            lines.append(",\n".join(port_decls))
            lines.append(");")
            for w_id, g in lgates:
                op = g[0]
                def ref(wid):
                    return f"w_{wid}" if wid in produced_set else f"in_w{wid}"
                lines.append(f"    (* keep = \"true\" *) wire w_{w_id};")
                if op == "XOR":
                    lines.append(f"    assign w_{w_id} = {ref(g[1])} ^ {ref(g[2])};")
                elif op == "XNOR":
                    if s == 0:
                        lines.append(f"    assign w_{w_id} = ~({ref(g[1])} ^ {ref(g[2])});")
                    else:
                        lines.append(f"    assign w_{w_id} = {ref(g[1])} ^ {ref(g[2])};")
                elif op == "NOT":
                    if s == 0:
                        lines.append(f"    assign w_{w_id} = ~{ref(g[1])};")
                    else:
                        lines.append(f"    assign w_{w_id} = {ref(g[1])};")
                else:
                    raise ValueError(op)
            for w_id in sorted(produced_set):
                lines.append(f"    assign out_w{w_id} = w_{w_id};")
            lines.append("endmodule\n")

        lin_module_calls.append((k, stage_k, ext_inputs, sorted(produced_set)))

    # Top-level module sbox_masked
    lines.append("(* keep_hierarchy *)")
    lines.append("module sbox_masked (")
    top_ports = ["    input  wire clk"]
    for i in range(n_in):
        top_ports.append(f"    input  wire [{n_shares-1}:0] x{i}")
    top_ports.append(f"    input  wire [{total_rnd_bits-1}:0] rnd")
    for q in range(n_out):
        top_ports.append(f"    output wire [{n_shares-1}:0] y{q}")
    lines.append(",\n".join(top_ports))
    lines.append(");\n")

    # Declare base wires w{id}_s{st}[n_shares-1:0] at their creation stage and delayed stages
    n_total_wires = n_in + len(gates)
    for wid in range(n_total_wires):
        st0 = wire_stage[wid]
        st_max = max_use_stage[wid]
        for st in range(st0, st_max + 1):
            lines.append(f"    (* keep = \"true\" *) wire [{n_shares-1}:0] w{wid}_st{st};")

    lines.append("")
    # Connect primary inputs at stage 0
    for i in range(n_in):
        lines.append(f"    assign w{i}_st0 = x{i};")

    lines.append("")
    # Emit shared per-wire delay FF chains
    sync_ff_count = 0
    for wid in range(n_total_wires):
        st0 = wire_stage[wid]
        st_max = max_use_stage[wid]
        for st in range(st0, st_max):
            for s in range(n_shares):
                lines.append(f"    sync_dff u_sync_w{wid}_st{st}_sh{s} (.clk(clk), .d(w{wid}_st{st}[{s}]), .q(w{wid}_st{st+1}[{s}]));")
                sync_ff_count += 1

    lines.append("")
    # Instantiate linear layer modules per (layer, share)
    for k, stage_k, ext_inputs, prod_list in lin_module_calls:
        for s in range(n_shares):
            conns = []
            for inp in ext_inputs:
                conns.append(f".in_w{inp}(w{inp}_st{stage_k}[{s}])")
            for w_id in prod_list:
                conns.append(f".out_w{w_id}(w{w_id}_st{stage_k}[{s}])")
            lines.append(f"    lin_l{k}_sh{s} u_lin_l{k}_sh{s} ({', '.join(conns)});")

    lines.append("")
    # Instantiate masked AND gadgets
    mod_and = f"{gadget}_and_s{n_shares}"
    for and_idx, (w_id, a, b, layer_out) in enumerate(and_gates):
        s_in = (layer_out - 1) * L_g
        r_lo = and_idx * n_rnd_per_and
        r_hi = r_lo + n_rnd_per_and - 1
        lines.append(
            f"    {mod_and} u_and_{and_idx}_w{w_id} ("
            f".clk(clk), .ina(w{a}_st{s_in}), .inb(w{b}_st{s_in}), "
            f".rnd(rnd[{r_hi}:{r_lo}]), .out(w{w_id}_st{layer_out * L_g})"
            f");"
        )

    lines.append("")
    # Connect outputs at total_latency
    for q, o_wid in enumerate(outputs):
        lines.append(f"    assign y{q} = w{o_wid}_st{total_latency};")

    lines.append("endmodule\n")

    meta = {
        "name": d["name"],
        "source": d.get("source", ""),
        "gadget": gadget,
        "order": order,
        "n_shares": n_shares,
        "L_g": L_g,
        "and_depth": max_ad,
        "latency_cycles": total_latency,
        "and_count": len(and_gates),
        "xor_count": d["stats"]["xor"],
        "xnor_count": d["stats"]["xnor"],
        "not_count": d["stats"]["not"],
        "fresh_rnd_bits": total_rnd_bits,
        "sync_ff_count": sync_ff_count,
        "lut": d["lut"],
    }
    return "\n".join(lines), meta


if __name__ == "__main__":
    import sys
    WORK = "hardware_eval"
    p = os.path.join(WORK, "slp_normalized/cert__dillon_2010_6bit_10and_ad3_43g_slp.json")
    for g in ("dom", "hpc2"):
        for o in (1, 2):
            v_src, meta = generate_verilog(p, g, o)
            out_v = os.path.join(WORK, f"rtl/test_dillon_{g}_d{o}.v")
            open(out_v, "w").write(v_src)
            print(f"Generated {out_v}: latency={meta['latency_cycles']} rnd={meta['fresh_rnd_bits']} sync_ffs={meta['sync_ff_count']}")
