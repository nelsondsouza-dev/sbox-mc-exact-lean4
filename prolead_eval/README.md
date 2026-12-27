# Paper #2 (`MC-Exact`) v5 — Full-Circuit `PROLEAD` `d=1` Evaluation

This directory holds the portable scripts, circuit manifest, and exact `PROLEAD` `d=1` summary from my full-circuit masked probing evaluation across all 3 Appendix A headline S-boxes: **Dillon-2010** (10 AND, AD=3), **FIDES-96** (10 AND, AD=3), and **Official SPEEDY-6** (15 AND, AD=3), synthesized for Nangate45 (`sbox_masked`, Yosys 0.33). Large simulation dumps and the `1.5 GB` upstream `PROLEAD` checkout are intentionally omitted.

## Contents

- `prolead_summary.json`: machine-readable summary for all **15** canonical `d=1` runs (`6` `dom` negative controls + `9` protected `hpc2_min`/`hpc2_canon` runs, every protected run exceeding `N_req`), plus `superseded_runs_d1` retaining the 2 earlier undersampled 524k `fides` runs, `d=1` synthesis statistics for all 3 S-boxes, and the `d=2` feasibility probe.
- `manifest.json`: circuit metadata for all 18 generated RTL variants (`{dillon, fides, speedy6} x {hpc2_min, hpc2_canon, dom} x {d=1, 2}`).
- `synth_prolead.py`: generates the masked Verilog RTL via `../hardware_eval/scripts/gen_masked_rtl_v4.py` and synthesizes `gate/{tag}.v` via local `yosys` or Docker `tches-yosys:ubuntu24` (`--rtl-only` skips synthesis; set `PROLEAD_WORK_DIR` to override output directory).
- `run_d1_matrix.py`: defaults `PROLEAD_WORK_DIR` to this directory, derives the `PROLEAD` working directory from `PROLEAD_BIN`, builds configs (`number_of_clock_cycles = latency_cycles + 1`, non-zero checks `6'b110110` on Dillon-2010/FIDES-96 and `6'b001000` on SPEEDY-6, `alpha_threshold = 5.0`), and reproduces all 15 canonical `d=1` runs. Set `PROLEAD_BIN` and `PROLEAD_LIB_JSON` for your local `PROLEAD` installation.

## Tooling Provenance

- Upstream tool: `https://github.com/ChairImpSec/PROLEAD`, commit `2c8c8486d84f58b21b7198fc267ce520d29d39a`
- Cell library: built-in `libs/nang45.json` (`35` cells) paired with `../hardware_eval/lib/NangateOpenCellLibrary_typical.lib`
- Synthesis: Yosys 0.33 (`tches-yosys:ubuntu24`), preserving `keep_hierarchy` boundaries

## Headline Scope & Caveats

- All `6/6` `dom_d1` negative controls return `LEAKAGE` (`-log10(p) = inf`) at `131,072` simulations (note: `speedy6__dom_d1__glitch_trans` reached `inf` already at the configured `131,072 < 439,587`).
- All `9/9` protected `hpc2_min` and `hpc2_canon` runs return `OKAY` with **`#Sims > N_req`** (`max -log10(p) <= 3.760022 < 5.0`), including `fides__hpc2_canon_d1` (`1,048,576 / 989,583`, `2.972221`, superseding the earlier 524k run) and `fides__hpc2_min_d1` (`1,048,576 / 989,358`, `2.516772`, superseding the earlier 524k run).
- On `speedy6__hpc2_canon_d1` (`glitch_trans`), an undersampled step-1 transient reached `5.389997` at `131,072 / 411,477` sims, then decayed cleanly below `5.0` (`3.414163` at `262,144` sims; final `3.760022` `OKAY` at `1,572,864 / 874,557`).
- `d=2` feasibility probe (`dillon__hpc2_min_d2`, cycle 6 only; recorded in `prolead_summary.json` under `d2_feasibility_probe`): generated `699` standard probes (`765` extensions) and `243,951 = C(699, 2)` bivariate probing sets (~30 min for cycle 6 alone, >180 min across all 6 active cycles without compact distributions) and was left out of scope.
- This evaluation covers **only** Dillon-2010, FIDES-96, and Official SPEEDY-6 (`3/19` certified S-boxes) at `d=1` in pre-layout Nangate45 simulation — not the remaining 16 S-boxes, not full `d=2`, and not post-layout silicon/FPGA TVLA.
