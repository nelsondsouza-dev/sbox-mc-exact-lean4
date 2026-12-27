# Paper #2 — Post-Synthesis Masked Hardware Evaluation (built in v4, unchanged in v5)

I synthesized and verified all 19 certified 6-bit circuits alongside all 12 publicly pinned baseline ASTs (31 ASTs total) across four gadget configurations (`dom`, `hpc2_sym`, `hpc2_canon`, `hpc2_min`) and two masking orders (`d = 1, 2`) — **248 masked Verilog designs** — through **Yosys 0.33** and **Icarus Verilog 12.0** inside `tches-yosys:ubuntu24` (bounded to 4 cores / 12 GB RAM) mapped to **Nangate45**.

## Gadget Configurations

- `dom` (`DOM-indep`, Gross et al. CCS 2016): $L_g = 1$, $G = 4/9$ FFs/gadget, **non-PINI reference cost floor**.
- `hpc2_sym` (symmetric 2-cycle self-contained `HPC2`, matches v3 exactly): $L_g = 2$, $G = 13/30$ FFs/gadget (`124/124` shared cells match v3 with `0` mismatches).
- `hpc2_canon` (canonical staggered `MSKand_HPC2.v`, Cassiers et al. IEEE TC 2021): `ina` enters at cycle `t+1` from shared wire `sync_dff`, `inb` and `rnd` at `t`, `out` at `t+2`; $G = 11/27$ internal FFs/gadget.
- `hpc2_min` (wire-shared canonical `MSKand_HPC2.v`): identical equations with both `ina` and `inb_prev` hoisted to shared per-wire single-share `sync_dff` chains; $G = 9/24$ dedicated FFs/gadget.

## Verification Summary

- **248/248** designs pass share-isolation boundary taint audit, exact FF-depth audit (`AD * L_g`), 256-vector Nangate45 gate-level simulation, and 256-vector Icarus Verilog RTL simulation.
- **Exhaustive gadget-level glitch-extended $d$-PINI check** (`pini_audit_results.json`, run individually on each synthesized Nangate45 gadget submodule; on `hpc2_min`, hoisted `ina`/`inb_prev` sync FFs live in the parent wrapper outside the checked submodule):
  - `dom_and_s2` (`4` FFs, `32` rows, `1` probe sets): **FAIL**, `dep_a=b_leak=True`
  - `dom_and_s3` (`9` FFs, `512` rows, `1` probe sets): **FAIL**, `dep_a=b_leak=True`
  - `hpc2_sym_and_s2` (`13` FFs, `32` rows, `21` probe sets): **PASS**
  - `hpc2_sym_and_s3` (`30` FFs, `512` rows, `1176` probe sets): **PASS**
  - `hpc2_canon_and_s2` (`11` FFs, `32` rows, `19` probe sets): **PASS**
  - `hpc2_canon_and_s3` (`27` FFs, `512` rows, `1035` probe sets): **PASS**
  - `hpc2_min_and_s2` (`9` FFs, `32` rows, `17` probe sets): **PASS**
  - `hpc2_min_and_s3` (`24` FFs, `512` rows, `903` probe sets): **PASS**

## Pre-Layout Nangate45 Static Timing (`qw3_timing_results.json`)

- `scripts/extract_timing_v5.py` runs full 2D Liberty NLDM static timing analysis (`PI -> DFF.D`, `DFF.CK -> DFF.D`, `DFF.CK -> PO`, typical `1.10 V / 25 C`, ideal clock, zero wire RC) across all **248/248** masked designs with exact `comb_cells`, `total_ff_cells`, and `total_ge` parity: $T_{\min} \in [0.3771, 0.8317]\text{ ns}$ ($f_{\max} \in [1202.35, 2651.62]\text{ MHz}$); `202` `DFF->DFF`, `28` `DFF->PO`, and `18` `PI->DFF` critical paths.
- Cross-checked against `yosys-abc stime`: `0.00%` error on a 7-gate unate benchmark (`130.76 ps` vs. `130.76 ps`); `-1.86%` to `-6.51%` delta on masked XOR/XNOR cones due to ABC `sclLiberty` merging mutually exclusive `when` timing blocks (`B` vs. `!B`).

## Reproducibility

This directory intentionally stores only scripts, normalized SLP inputs, the Nangate45 Liberty file, and structured JSON/LaTeX outputs (`hardware_results.json`, `pini_audit_results.json`, `x31_sc2000_bounds.json`, `qw3_timing_results.json`, `hardware_table_v4.tex`, `bounds_table_v4.tex`). Generated Verilog RTL and Yosys JSON netlists are **not** committed here; regenerate them deterministically with:

```bash
python3 scripts/run_matrix_v4.py
python3 scripts/analytical_bounds.py
python3 scripts/generate_reports_v4.py
python3 scripts/extract_timing_v5.py --scope all --out-dir .
```
