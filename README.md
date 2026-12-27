# Low-Depth Multiplicative-Complexity Records for Cryptographic 6-Bit S-Boxes (`sbox-mc-exact-lean4`)

Formally verified low-depth multiplicative-complexity circuits for **19 distinct 6-bit cryptographic S-boxes and power maps** spanning **14 distinct affine equivalence classes**, verified exhaustively over all 64 inputs and certified in the pure kernel of Lean 4.37.1 with zero Mathlib, zero `sorryAx`, and zero `native_decide` (**151 unique theorems**, 165 theorem entries across 10 Lean files and 9 verbatim transcripts), accompanied by a **248-design Yosys 0.33 / Nangate45 masked hardware and pre-layout NLDM static timing evaluation**, **full-circuit `d = 1` `PROLEAD` simulation across all three Appendix A S-boxes**, **$\mathbb{F}_2$ idempotence degree-rank bounds and ANF+native-XOR CryptoMiniSat5 exclusions**, and a **400-run paired equal-compute solver ablation**.

- **Preprint PDF (v5):** [`mc_exact_paper.pdf`](./mc_exact_paper.pdf) (18 pages, `iacrtrans.cls`, BeatArXiv PR #166 merged)
- **Zenodo DOI (v5):** [`10.5281/zenodo.25692633`](https://doi.org/10.5281/zenodo.25692633) (concept DOI: [`10.5281/zenodo.25638997`](https://doi.org/10.5281/zenodo.25638997); prior published v4 DOI: [`10.5281/zenodo.25679608`](https://doi.org/10.5281/zenodo.25679608))
- **Plain-language summary:** [nelsondsouza.dev/research/sbox-mc-exact-lean4](https://www.nelsondsouza.dev/research/sbox-mc-exact-lean4)
- **Author:** Nelson Dsouza (Independent Researcher, `nelson@adaptiveweights.com`, ORCID [`0009-0008-5328-2722`](https://orcid.org/0009-0008-5328-2722))

## Headline Results

- **6-bit APN permutation class (`C1`):** I reach **10 AND gates at `AD = 3`** for both Dillon-2010 (**43** total gates, vs. 12/51 in SLICE and 11/44 in Bešević) and FIDES-96 (**47** total gates, vs. 12/51 in SLICE and 11/45 in Bešević, trading **+3 linear gates**—37 vs. 34 linear, **+2 total gates**—to cut AND count from 11 to 10).
- **Bolzer, Duval, and Minier (*IACR TCHES* 2026(2), Table 5):** Among the 12 non-quadratic 6-bit benchmarks in Table 5, I improve **11 of 12** (`X^31`, `SC2000-6`, `SPEEDY_BDM`, `X^15`, and 7 of 8 inverse permutations `Q_2256^{-1}`..`Q_2259^{-1}`, `Q_2261^{-1}`..`Q_2263^{-1}`; only `Q_2260^{-1}` at 12 AND held), plus official `SPEEDY-6` (15 AND) and four power maps from `seduval/implem-sbox` (`X^11`, `X^13`, `X^19`, `X^21`).

| Class | Function | AND | Total (0 NOT) | AD | LD | Prior Baseline |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| C1 | Dillon-2010 (APN) | **10** | **43** | 3 | 15 | 11 / 44 (Bešević); 12 / 51 (SLICE) |
| C1 | FIDES-96 (APN, CHES 2013) | **10** | 47 | 3 | 18 | 11 / 45 (Bešević / BeatArXiv); 12 / 51 (SLICE) |
| C2 | GF(2^6) `X^31` / `X^62` | **19** | 101 / 100 | 3 | 23 | 21 (TCHES 2026(2) Table 5) |
| C2 | SC2000-6 | **19** | 103 | 3 | 22 | 19 at AD = 7 (FWZ+24); 28 at AD = 3 (BDM T5) |
| C3 | SPEEDY-6 (official `SPEEDY.c`, `L = 24`) | **15** | **77** | 3 | 15 | 20 (erratum vs. transposed table) |
| C4 | `SPEEDY_BDM` (transposed, `L = 28`) | **17** | 81 | 3 | 13 | 20 (TCHES 2026(2) Table 5) |
| C5–C10 | `Q_2256^{-1}`, `Q_2257^{-1}`, `Q_2259^{-1}`, `Q_2262^{-1}` | **12** | 56–63 | 2 | 10–16 | 13 (TCHES 2026(2) Table 5) |
| C7, C9 | `Q_2258^{-1}`, `Q_2261^{-1}` | **10** | 47–48 | 2 | 12 | 11 (TCHES 2026(2) Table 5) |
| C11 | `Q_2263^{-1}`, `X^13`, `X^19` | **15** | 78–80 | 2 | 16–19 | 16 / 16 / 18 (Table 5 & repo) |
| C12 | GF(2^6) `X^15` | **15** | **79** | 2 | 18 | 18 / 104 (TCHES 2026(2) Table 5) |
| C13 | GF(2^6) `X^11` | **14** | 77 | 2 | 24 | 16 (repo line 200) |
| C14 | GF(2^6) `X^21` | **7** | 37 | 2 | 14 | 10 (repo line 212) |

## Masked Hardware, Timing, `PROLEAD` (`d = 1`), Rank Bounds & Ablation (v5)

- **Masked Hardware Synthesis (`hardware_eval/`):** All 19 certified circuits plus 12 publicly pinned baseline ASTs synthesized through Yosys 0.33 / Icarus Verilog 12.0 on Nangate45 (**248/248** verified designs across `DOM-indep` non-PINI reference floor `4/9` FFs, `HPC2-sym` `13/30` FFs, canonical staggered `MSKand_HPC2.v` `HPC2-canon` `11/27` FFs, and wire-shared `HPC2-min` `9/24` dedicated FFs at `d = 1, 2`). Unconditional area wins on **48/48** `Q_k^{-1}` cells (`-0.70%` to `-17.88%` GE), **8/8** Dillon-2010 vs. SLICE cells (`-7.50%` to `-13.51%` GE), and on the APN pair vs. Bešević-11 a `-9.1%` fresh randomness cut, **8/8** `d = 2` wins (`-0.56%` to `-3.08%` GE), and `HPC2-min` `d = 1` wins (`-7.0/-9.0` GE) alongside thin `d = 1` losses under `DOM-indep` (`+6.7/+16.0` GE) and `HPC2-canon` (`+4.3/+2.3` GE).
- **Pre-Layout Nangate45 NLDM Static Timing (`hardware_eval/scripts/extract_timing_v5.py` -> `qw3_timing_results.json`):** All **248/248** designs timed (`typical 1.10 V / 25 °C`, ideal clock, zero wire RC; `T_min` in `[0.3771, 0.8317]` ns, `f_max` in `[1202.35, 2651.62]` MHz; `202` `DFF->DFF`, `28` `DFF->PO`, `18` `PI->DFF`), cross-checked against `yosys-abc stime` (`0.00%` unate; `-1.86%` to `-6.51%` on masked XOR cones) and three `< 0.002 ps` hand-traced critical paths. Dillon-2010 `HPC2-min` beats BDM26 across GE, `f_max`, `GE * T_min`, and `GE * L`, while Bešević-11 and SLICE-12 have shorter intra-stage XOR paths (`1%–7%` lower `GE * T_min` on Dillon-2010 `HPC2-min`).
- **Exhaustive Gadget-Level Glitch-Extended `d`-PINI Check (`hardware_eval/pini_audit_results.json`):** `verify_pini_exact.py` checks every synthesized Nangate45 gadget submodule (`6/6` HPC2 PASS; `2/2` DOM-indep FAIL as expected negative controls). On `HPC2-min`, hoisted shared `ina`/`inb_prev` sync registers sit in the parent `sbox_masked` wrapper outside the checked gadget submodule.
- **Full-Circuit `PROLEAD` (`d = 1`) Simulation (`prolead_eval/`):** Composed Nangate45 gate-level simulation (`ChairImpSec/PROLEAD` `2c8c8486`, `libs/nang45.json`, `alpha_threshold = 5.0`) on **3 of 19** S-boxes (Appendix A: Dillon-2010, FIDES-96, official SPEEDY-6) catches **6/6** `DOM-indep` negative controls (`LEAKAGE`, `-log10(p) = inf`) and reports **9/9** protected runs **`OKAY` past `N_req`** (`HPC2-min` in glitch-only and glitch+transition; `HPC2-canon` in glitch+transition; `max -log10(p) <= 3.760022`). Full `d = 2`, the remaining 16 S-boxes, and post-layout silicon/FPGA TVLA remain future work.
- **Analytical GE Bounds (`hardware_eval/x31_sc2000_bounds.json`):** Six absent primary-source baseline ASTs are bounded analytically via `analytical_bounds.py` with zero fabricated netlists.
- **$\mathbb{F}_2$ Idempotence Rank Bounds & ANF+Native-XOR CryptoMiniSat5 (`sat_probe/`):** Proves exact degree-rank upper bounds (`deg4_bound_check.py` -> `qw2_algebra_results.json`; `0 / 4,194,304` `g^2 = g` failures, `0 / 10,000` random depth-3 violations, `31/31` SLPs), explains the `P >= 4` vs. `P <= 3` SAT phase transition, upgrades `[2,6,1]` from SAT `UNKNOWN` to algebraic `UNSAT`, and excludes **13/28** Dillon-9 `AD = 3` schedules (`9` alg.+SAT, `4` alg.-only; `7/8` `AD = 2`), **6/10** `Q_2260^{-1}` `AD = 2` schedules (incl. direct SAT `UNSAT` on `[1,10]`), **70/136** `X^62`/`X^31`/`SC2000-6`, **19/78** `SPEEDY-6`, and **30/105** `SPEEDY_BDM`. Full `K = 9` and `K = 11` optimality remain open.
- **Equal-Compute Solver Ablation (`ablation/`):** 400 paired multi-seed CPU runs across four 6-bit targets (budgets `55k–75M`): `cool_no_restart` solves **38/80 (47.5%)** pooled runs vs. **19/80 (23.8%)** hot (`p = 3.11e-4`; significant on 1 of 4 targets individually), **8/80 (10.0%)** mixed warm/cold restarts (`p = 6.94e-8`), and **0/80** cold random starts (`p = 7.28e-12`).

## Quick Verification

Verify all 19 champion circuits, four progression circuits, Lean 4 gate-for-gate parity, all nine Lean 4.37.1 transcripts, and every SHA-256 checksum in `release_bundle/MANIFEST.json` with standard-library Python 3:

```bash
python3 release_bundle/verify_all_records.py
```

Re-check every pure-kernel Lean 4.37.1 proof from scratch (zero Mathlib required):

```bash
cd release_bundle
for f in lean4/*.lean; do
  lean "$f"
done
```

Compile the solver sources:

```bash
g++ -O3 -fopenmp release_bundle/src/bp_slp_opt.cpp -o bp_slp_opt
nvcc -O3 -arch=sm_80 release_bundle/src/mc_exact_gpu.cu -o mc_exact_gpu_fp
```

## Repository Contents

- `mc_exact_paper.pdf`: v5 preprint manuscript (`iacrtrans.cls`, 18 pages) with full tables, methods, TCHES 2026(2) errata, 248-design masked hardware & pre-layout NLDM static timing evaluation, full-circuit `d = 1` `PROLEAD` simulation, analytical bounds for absent ASTs, $\mathbb{F}_2$ idempotence rank bounds + ANF+native-XOR CryptoMiniSat5 probe, equal-compute solver ablation, and Appendix A straight-line circuits (Dillon-2010, FIDES-96, official SPEEDY-6).
- `release_bundle/`: Complete SHA-256-verified reproducibility bundle (`47` files, `MANIFEST.json`, `verify_all_records.py`, JSON SLPs, Lean 4.37.1 proofs, verbatim transcripts, CUDA & OpenMP solver sources).
- `hardware_eval/`: Yosys 0.33 / Nangate45 masked hardware and pre-layout NLDM timing pipeline (`gen_masked_rtl_v4.py`, `run_matrix_v4.py`, `verify_pini_exact.py`, `analytical_bounds.py`, `extract_timing_v5.py`, `generate_reports_v4.py`, `audit_and_sim.py`, `_docker_synth_worker_v4.py`), `Dockerfile`, `lib/NangateOpenCellLibrary_typical.lib`, normalized SLPs, `hardware_results.json` (248 rows), `qw3_timing_results.json` (248 rows), `pini_audit_results.json`, `x31_sc2000_bounds.json`, `hardware_table_v4.tex`, and `bounds_table_v4.tex`.
- `prolead_eval/`: Portable full-circuit `d = 1` `PROLEAD` scripts (`synth_prolead.py`, `run_d1_matrix.py`), `manifest.json` (`18` entries), `prolead_summary.json` (`15` canonical runs + `2` superseded provenance runs), and `README.md`.
- `sat_probe/`: Algebraic $\mathbb{F}_2$ degree-rank bounds (`deg4_bound_check.py`, `qw2_algebra_results.json`, `algebraic_checks.py`, `algebraic_checks.json`), bounded CaDiCaL 3.1.1 probe (`dillon9_sat_probe.py`, `dillon9_probe_results.json`), and ANF+native-XOR CryptoMiniSat5 scripts/JSONs (`cms_xor_probe.py`, `run_cms_gate1.py`, `cms_gate1_results.json`, `anf_xor_probe.py`, `run_full_probe.py`, `probe_results.json`, `probe_dillon9_qr5.py`, `probe_dillon9_qr5.json`, `probe_dillon9_p23_extra.json`, `probe_crosschecks.py`, `probe_crosschecks.json`, `anf_results_dillon9.json`, `README.md`).
- `ablation/`: 400-run paired equal-compute CPU ablation harness, `mc_exact_cpu.cpp`, `raw_runs.jsonl`, `ablation_results.json`, and `ablation_table.tex`.
- `LICENSE`: Dual license (MIT for software; CC BY 4.0 for circuits, proofs, transcripts, and paper).

## License

Code (`release_bundle/src/`, `release_bundle/verify_all_records.py`, `hardware_eval/scripts/`, `prolead_eval/`, `sat_probe/`, `ablation/`) is licensed under the **MIT License**. Circuit data, Lean 4 proofs, verification transcripts, synthesis/timing/PROLEAD/ablation logs, and the manuscript are licensed under **CC BY 4.0**. See [`LICENSE`](./LICENSE).
