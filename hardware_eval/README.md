# Track L2 — Pillar 1: Real Post-Synthesis Masked Hardware Evaluation

I synthesized and verified all 19 certified 6-bit SLP circuits alongside all 12 publicly pinned baseline ASTs across **DOM-indep** ($d \in \{1, 2\}$) and **HPC2** ($d \in \{1, 2\}$) — **124 masked Verilog designs** in total — through **Yosys 0.33** and **Icarus Verilog 12.0** inside an isolated Docker environment (`tches-yosys:ubuntu24`) mapped to the open **Nangate45** standard-cell library.

## 1. Cell Library & Toolchain Provenance

- **Standard-cell library:** `NangateOpenCellLibrary_typical.lib`
- **Source URL:** `https://raw.githubusercontent.com/The-OpenROAD-Project/OpenROAD-flow-scripts/master/flow/platforms/nangate45/lib/NangateOpenCellLibrary_typical.lib` (commit `ab3f839e9229a2276ae3d50084233c7431d7bd2b`)
- **SHA-256:** `8d540a4d4cf6d09d27c87ad067857a9c0c2eeb023ab7a56e058cd3113db4e9b1`
- **Gate Equivalent (GE) reference:** `NAND2_X1` area = `0.798 um^2` (= **1.000 GE**); `DFF_X1` = `4.522 um^2` (`5.667 GE`); `XOR2_X1` = `1.596 um^2` (`2.000 GE`).
- **Synthesis & Verification Tools:** Yosys 0.33 (Ubuntu 24.04), Icarus Verilog 12.0.
- **Yosys flow:** `read_liberty -lib` -> `read_verilog` -> `synth -top sbox_masked` (NO `-flatten`) -> `dfflibmap -liberty` -> `abc -liberty` -> `opt_clean -purge` -> `stat -top sbox_masked -liberty` -> `write_json`.

## 2. Masking Architecture, Synchronization, and Soundness Guarantees

### Gadget Specifications
- **DOM-indep** (Gross et al., CCS 2016; symmetric 1-cycle stage, $L_g = 1$; **standard non-PINI reference cost floor**):
  - Shares: $d+1$ ($2$ for $d=1$, $3$ for $d=2$).
  - Fresh randomness per AND: $d(d+1)/2$ bits ($1$ for $d=1$, $3$ for $d=2$).
  - Flip-flops inside gadget: $(d+1)^2$ FFs ($4$ for $d=1$, $9$ for $d=2$), isolating every inner-domain and cross-domain product behind a `DFF_X1` before per-share XOR compression.
  - Total latency: $\mathrm{AD}$ clock cycles.
  - **Security scope note:** Matching prior S-box synthesis literature, `DOM-indep` is reported strictly as a **non-PINI reference cost floor**, not a formally probing-secure realization of these circuits. Direct dependency tracing shows `9/10` AND gates in Dillon-10 and `10/11` AND gates in Bešević-11 multiply **dependent inputs** sharing secret input variables (already in Layer 1: `t3 = x0 & (x0 ^ x1 ^ x2)`, `t4 = x1 & (x0 ^ x1 ^ x2)`), violating 1st-order glitch-extended probing security under known/chosen inputs and across layers without output compression registers (Moos et al., CHES 2019; Cassiers et al., TCHES 2021). Securing those gates requires `DOM-dep` or SNI refreshes, which would raise per-AND overhead further in favor of 10-AND.
- **HPC2** (Cassiers et al., TCHES 2021; **provably glitch-extended $d$-PINI-composable**, symmetric 2-cycle input alignment, uniform $L_g = 2$, rather than staggered 1-cycle-on-`ina` `HPC2`; safe under dependent inputs and arbitrary cross-layer composition):
  - Shares: $d+1$ ($2$ for $d=1$, $3$ for $d=2$).
  - Fresh randomness per AND: $d(d+1)/2$ bits ($1$ for $d=1$, $3$ for $d=2$).
  - Flip-flops inside gadget: `ina_reg` ($d{+}1$) + `inb_prev` ($d{+}1$) + `rnd_prev` ($d(d{+}1)/2$) + `aibi` ($d{+}1$) + `u, v, w` ($3d(d{+}1)$) = **13 FFs** ($d=1$) and **30 FFs** ($d=2$).
  - Total latency: $2\cdot\mathrm{AD}$ clock cycles.
- **Baseline inverter transparency:** `SLICE`'s `NAND`/`NOR`/`OR` gates expand to masked `AND` plus share-0 `INV_X1` (`18` `NOT`s on `SLICE 12/51` $\approx 12$ GE; even discounting those `12` GE, Dillon-10 still beats `SLICE 12/51` by `-52.0` GE on `DOM-1` and `-124.7` GE on `HPC2-1`).

### Hierarchy Isolation & Cross-Layer Synchronization
- Every linear layer $(k, s)$ is enclosed in its own `(* keep_hierarchy *)` module (`lin_l{k}_sh{s}`) receiving **only** share-$s$ signals; every `NOT`/`XNOR` constant inversion is applied strictly on share $0$.
- Every masked AND gadget (`dom_and_s*`, `hpc2_and_s*`) and every internal term (`dom_diag_term`, `dom_cross_term`, `hpc2_v_term`, `hpc2_u_term`, `hpc2_w_term`, `hpc2_diag_term`, `share_sum_*`) is enclosed in `(* keep_hierarchy *)` submodules with `(* keep = "true" *)` internal wires so Yosys/ABC cannot merge gates across share domains.
- Every bypassed wire feeding a deeper AND layer or linear gate uses a **single shared per-wire shift-register chain** of `sync_dff` instances across all $d+1$ shares ($L_g$ cycles per skipped AND layer). Before RTL emission, I run a uniform lossless fanout-1 linear reassociation pass that combines same-stage wires before registering whenever doing so strictly reduces global sync FFs without adding gates.
- All 6 output ports `y0..y5` are aligned to exact cycle $\mathrm{AD}\cdot L_g$.

### Automated Post-Synthesis Netlist Audits (124/124 PASS)
1. **Share-Isolation Taint Audit (`124/124 PASS`):** Flattening the Yosys JSON netlist in `scripts/audit_and_sim.py`, I trace domain taint across every combinational cell and flip-flop. Every linear module, sync DFF, diagonal AND term, and share-sum module touches strictly a single share $s$, and every cross-domain combinational term (`dom_cross_term`, `hpc2_v_term`, `hpc2_u_term`, `hpc2_w_term`) feeds only its single enclosed `DFF_X1` with zero combinational path to any other share or output. *(This audit verifies that Yosys/ABC preserved share boundaries; it does **not** prove formal probing security for non-PINI `DOM-indep`. Formal glitch-extended $d$-PINI composability rests solely on `HPC2`.)*
2. **Exact Flip-Flop Depth Path Audit (`124/124 PASS`):** Every primary-input-to-primary-output path in the flattened Nangate45 gate graph traverses **exact** $\mathrm{AD}\cdot L_g$ flip-flops with zero combinational shortcuts (handling constant-zero subfield bits $y_4, y_5$ on $X^{21}$ explicitly verified against its LUT).
3. **Functional 64/64 Share-Sum Equivalence (`124/124 PASS`):** Verified independently on **both** the post-synthesis Nangate45 gate-level JSON netlist (256 pipelined random-shared vectors in Python using exact Liberty pin boolean equations) **and** the generated Verilog RTL (256 pipelined vectors in Icarus Verilog 12.0).

## 3. Headline Comparisons & Honest Losses

| S-box | Variant | AD | Lat (D/H) | RNG ($d{=}1/d{=}2$) | DOM $d{=}1$ Comb / Seq / **Tot GE** | DOM $d{=}2$ **Tot GE** | HPC2 $d{=}1$ Comb / Seq / **Tot GE** | HPC2 $d{=}2$ **Tot GE** |
|---|---|---:|:---:|:---:|---:|---:|---:|---:|
| Dillon-2010 | **Mine (10/43, AD=3)** | 3 | 3/6 | 10/30 | 268.0 / 521.3 / **789.3** | **1514.0** | 348.0 / 1326.0 / **1674.0** | **3386.0** |
| Dillon-2010 | Bešević (11/44, AD=3) | 3 | 3/6 | 11/33 | 284.0 / 498.7 / **782.7** | **1537.0** | 372.0 / 1309.0 / **1681.0** | **3484.0** |
| Dillon-2010 | SLICE (12/51, AD=3) | 3 | 3/6 | 12/36 | 332.0 / 521.3 / **853.3** | **1671.3** | 428.0 / 1382.7 / **1810.7** | **3761.3** |
| Dillon-2010 | BDM26 (17/90, AD=2) | 2 | 2/4 | 17/51 | 526.0 / 691.3 / **1217.3** | **2386.7** | 662.0 / 1864.3 / **2526.3** | **5276.7** |
| Dillon-2010 | SLICE (20/69, AD=2) | 2 | 2/4 | 20/60 | 488.0 / 646.0 / **1134.0** | **2351.0** | 648.0 / 1858.7 / **2506.7** | **5500.0** |
| FIDES-96 | **Mine (10/47, AD=3)** | 3 | 3/6 | 10/30 | 292.7 / 510.0 / **802.7** | **1534.3** | 372.7 / 1303.3 / **1676.0** | **3389.3** |
| FIDES-96 | Bešević (11/45, AD=3) | 3 | 3/6 | 11/33 | 288.0 / 498.7 / **786.7** | **1543.0** | 376.0 / 1309.0 / **1685.0** | **3490.0** |
| $Q_{2257}^{-1}$ | **Mine (12/59, AD=2)** | 2 | 2/4 | 12/36 | 358.7 / 453.3 / **812.0** | **1614.0** | 454.7 / 1246.7 / **1701.3** | **3602.0** |
| $Q_{2257}^{-1}$ | BDM26 (13/60, AD=2) | 2 | 2/4 | 13/39 | 360.7 / 566.7 / **927.3** | **1819.7** | 464.7 / 1501.7 / **1966.3** | **4086.7** |
| $Q_{2258}^{-1}$ | **Mine (10/47, AD=2)** | 2 | 2/4 | 10/30 | 284.0 / 408.0 / **692.0** | **1368.0** | 364.0 / 1099.3 / **1463.3** | **3070.0** |
| $Q_{2258}^{-1}$ | BDM26 (11/53, AD=2) | 2 | 2/4 | 11/33 | 321.3 / 487.3 / **808.7** | **1576.0** | 409.3 / 1286.3 / **1695.7** | **3506.0** |
| $Q_{2259}^{-1}$ | **Mine (12/61, AD=2)** | 2 | 2/4 | 12/36 | 364.0 / 498.7 / **862.7** | **1690.0** | 460.0 / 1337.3 / **1797.3** | **3746.0** |
| $Q_{2259}^{-1}$ | BDM26 (13/69, AD=2) | 2 | 2/4 | 13/39 | 410.7 / 544.0 / **954.7** | **1861.0** | 514.7 / 1456.3 / **1971.0** | **4094.0** |
| $Q_{2260}^{-1}$ | BDM26 tied (12/61, AD=2) | 2 | 2/4 | 12/36 | 361.3 / 498.7 / **860.0** | **1686.0** | 457.3 / 1337.3 / **1794.7** | **3742.0** |
| $Q_{2261}^{-1}$ | **Mine (10/48, AD=2)** | 2 | 2/4 | 10/30 | 294.7 / 442.0 / **736.7** | **1435.0** | 374.7 / 1167.3 / **1542.0** | **3188.0** |
| $Q_{2261}^{-1}$ | BDM26 (11/57, AD=2) | 2 | 2/4 | 11/33 | 344.0 / 476.0 / **820.0** | **1593.0** | 432.0 / 1263.7 / **1695.7** | **3506.0** |
| $Q_{2262}^{-1}$ | **Mine (12/56, AD=2)** | 2 | 2/4 | 12/36 | 344.0 / 464.7 / **808.7** | **1609.0** | 440.0 / 1269.3 / **1709.3** | **3614.0** |
| $Q_{2262}^{-1}$ | BDM26 (13/63, AD=2) | 2 | 2/4 | 13/39 | 380.7 / 589.3 / **970.0** | **1883.7** | 484.7 / 1547.0 / **2031.7** | **4184.7** |
| $Q_{2263}^{-1}$ | **Mine (15/78, AD=2)** | 2 | 2/4 | 15/45 | 465.3 / 600.7 / **1066.0** | **2094.0** | 585.3 / 1626.3 / **2211.7** | **4630.0** |
| $Q_{2263}^{-1}$ | BDM26 (16/82, AD=2) | 2 | 2/4 | 16/48 | 489.3 / 600.7 / **1090.0** | **2163.0** | 617.3 / 1654.7 / **2272.0** | **4808.0** |

### Explicit Losses & Key Findings
- **Where my circuits LOSE on GE (`DOM-indep d=1`):**
  - **Dillon-2010 (`10/43`, AD=3) vs. Bešević (`11/44`, AD=3):** Under `DOM-indep d=1`, my 10-AND circuit is **789.3 GE** vs. Bešević's **782.7 GE** (**+6.7 GE / +0.85% loss**). Even though my circuit saves 1 AND gate (-16.0 comb GE, -9.1% fresh randomness: 10 vs. 11 bits, -4 gadget FFs), it requires +8 cross-layer sync FFs (52 vs. 44; +4 total FFs: 92 vs. 88, +22.7 seq GE). However, my circuit beats Bešević on **DOM-indep $d=2$** (1514.0 vs. 1537.0 GE, **-23.0 GE**), **HPC2 $d=1$** (1674.0 vs. 1681.0 GE, **-7.0 GE**), and **HPC2 $d=2$** (3386.0 vs. 3484.0 GE, **-98.0 GE**), and beats SLICE (`12/51`, AD=3) across all four configurations (e.g., 789.3 vs. 853.3 GE on `DOM-1`, **-7.5%**).
  - **FIDES-96 (`10/47`, AD=3) vs. Bešević (`11/45`, AD=3):** Under `DOM-indep d=1`, my 10-AND circuit is **802.7 GE** vs. Bešević's **786.7 GE** (**+16.0 GE / +2.0% loss**), due to +3 linear gates (37 vs. 34; +4.7 comb GE net of -1 AND) and +6 cross-layer sync FFs (50 vs. 44; +2 total FFs: 90 vs. 88, +11.3 seq GE). Again, once higher-order or 2-cycle HPC2 gadget FFs dominate, my 10-AND circuit wins on **DOM-indep $d=2$** (1534.3 vs. 1543.0 GE, **-8.7 GE**), **HPC2 $d=1$** (1676.0 vs. 1685.0 GE, **-9.0 GE**), and **HPC2 $d=2$** (3389.3 vs. 3490.0 GE, **-100.7 GE**).
- **Where my circuits WIN across the board (`AD=2` `Q_k^-1` vs. BDM26):**
  - Across all 6 directly comparable inverse permutations ($Q_{2257}^{-1}, Q_{2258}^{-1}, Q_{2259}^{-1}, Q_{2261}^{-1}, Q_{2262}^{-1}, Q_{2263}^{-1}$ at identical $\mathrm{AD}=2$ latency), my circuits strictly beat BDM26 on **all 24/24** `(S-box, gadget, order)` cells by **-2.2% to -16.6% total GE** (`DOM-1`: -14.4% on $Q_{2258}^{-1}$, -16.6% on $Q_{2262}^{-1}$, -12.4% on $Q_{2257}^{-1}$, -10.2% on $Q_{2261}^{-1}$, -9.6% on $Q_{2259}^{-1}$, -2.2% on $Q_{2263}^{-1}$).

## 4. Complete 19-Circuit Certified Matrix

| Circuit | AD | AND | Lin | DOM-1 (SyncFF / Comb / Seq / **Tot GE**) | DOM-2 (SyncFF / **Tot GE**) | HPC2-1 (SyncFF / **Tot GE**) | HPC2-2 (SyncFF / **Tot GE**) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dillon-2010 (Mine) | 3 | 10 | 33 | 52 / 268.0 / 521.3 / **789.3** | 78 / **1514.0** | 104 / **1674.0** | 156 / **3386.0** |
| FIDES-96 (Mine) | 3 | 10 | 37 | 50 / 292.7 / 510.0 / **802.7** | 75 / **1534.3** | 100 / **1676.0** | 150 / **3389.3** |
| $\mathrm{GF}(2^6)\,X^{-1}$ (Mine) | 3 | 19 | 81 | 102 / 586.7 / 1008.7 / **1595.3** | 153 / **3020.0** | 204 / **3294.3** | 306 / **6604.0** |
| $\mathrm{GF}(2^6)\,X^{31}$ (Mine) | 3 | 19 | 82 | 104 / 592.0 / 1020.0 / **1612.0** | 156 / **3045.0** | 208 / **3322.3** | 312 / **6646.0** |
| SC2000-6 (Mine) | 3 | 19 | 84 | 108 / 599.3 / 1042.7 / **1642.0** | 162 / **3090.3** | 216 / **3375.0** | 324 / **6725.3** |
| SPEEDY-6 Official (Mine) | 3 | 15 | 62 | 66 / 454.7 / 714.0 / **1168.7** | 99 / **2248.0** | 132 / **2427.7** | 198 / **4954.0** |
| $\mathrm{SPEEDY}_{\mathrm{BDM}}$ (Mine) | 3 | 17 | 64 | 64 / 489.3 / 748.0 / **1237.3** | 96 / **2417.0** | 128 / **2603.0** | 192 / **5392.0** |
| $Q_{2256}^{-1}$ (Mine) | 2 | 12 | 51 | 34 / 376.0 / 464.7 / **840.7** | 51 / **1657.0** | 68 / **1741.3** | 102 / **3662.0** |
| $Q_{2257}^{-1}$ (Mine) | 2 | 12 | 47 | 32 / 358.7 / 453.3 / **812.0** | 48 / **1614.0** | 64 / **1701.3** | 96 / **3602.0** |
| $Q_{2258}^{-1}$ (Mine) | 2 | 10 | 37 | 32 / 284.0 / 408.0 / **692.0** | 48 / **1368.0** | 64 / **1463.3** | 96 / **3070.0** |
| $Q_{2259}^{-1}$ (Mine) | 2 | 12 | 49 | 40 / 364.0 / 498.7 / **862.7** | 60 / **1690.0** | 80 / **1797.3** | 120 / **3746.0** |
| $Q_{2261}^{-1}$ (Mine) | 2 | 10 | 38 | 38 / 294.7 / 442.0 / **736.7** | 57 / **1435.0** | 76 / **1542.0** | 114 / **3188.0** |
| $Q_{2262}^{-1}$ (Mine) | 2 | 12 | 44 | 34 / 344.0 / 464.7 / **808.7** | 51 / **1609.0** | 68 / **1709.3** | 102 / **3614.0** |
| $Q_{2263}^{-1}$ (Mine) | 2 | 15 | 63 | 46 / 465.3 / 600.7 / **1066.0** | 69 / **2094.0** | 92 / **2211.7** | 138 / **4630.0** |
| $X^{11}$ (Mine) | 2 | 14 | 63 | 40 / 464.0 / 544.0 / **1008.0** | 60 / **1974.0** | 80 / **2060.7** | 120 / **4316.0** |
| $X^{13}$ (Mine) | 2 | 15 | 65 | 44 / 474.7 / 589.3 / **1064.0** | 66 / **2091.0** | 88 / **2198.3** | 132 / **4610.0** |
| $X^{15}$ (Mine) | 2 | 15 | 64 | 32 / 466.7 / 521.3 / **988.0** | 48 / **1977.0** | 64 / **2054.3** | 96 / **4394.0** |
| $X^{19}$ (Mine) | 2 | 15 | 65 | 46 / 472.0 / 600.7 / **1072.7** | 69 / **2104.0** | 92 / **2218.3** | 138 / **4640.0** |
| $X^{21}$ (Mine) | 2 | 7 | 30 | 32 / 213.3 / 340.0 / **553.3** | 48 / **1061.0** | 64 / **1147.7** | 96 / **2334.0** |

## 5. Missing Primary-Source Baseline ASTs

I verified every primary repository and official IACR TCHES 2026 artifact archive before running synthesis. The following published metrics do **not** have public AST files in their primary repositories or artifact zips:

- BDM26 (seduval/implem-sbox@6500beee & tches-2026-a26.zip): Q_2256^-1 (13/68), GF(2^6) X^31 (21/100), SC2000-6 (28/128), SPEEDY_BDM (20/87), GF(2^6) X^15 (18/104); caramba.loria.fr/sbox precomputation tables timed out.
- seduval/implem-sbox companion power-map ASTs: X^11 (16 AND), X^13 (16 AND), X^19 (18 AND), X^21 (10 AND).
- SLICE (TCHES 2026(3), tches-2026-a37.zip): FIDES-96 (12/51) AST is not in the artifact archive (only Dillon-2010 AD=3 12/51 and AD=2 20/69 are included).
- Note on `seduval/implem-sbox@6500beee/README.md`: The README includes an illustrative `15 AND / 52 XOR` C AST below a `--lut <Q_2256^-1>` command line, but 64/64 LUT evaluation proves that AST implements `Q_2257^-1`, not `Q_2256^-1` (and `Results/6_bits/q2257_inv.txt` already provides the superior `13 AND / 47 XOR` baseline for `Q_2257^-1`).

## 6. Reproducibility

```bash
python3 scripts/prepare_all_slps.py
python3 scripts/run_full_matrix.py
python3 scripts/generate_reports.py
```
