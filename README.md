# Low-Depth Multiplicative-Complexity Records for Cryptographic 6-Bit S-Boxes (`sbox-mc-exact-lean4`)

Formally verified low-depth multiplicative-complexity circuits for **19 distinct 6-bit cryptographic S-boxes and power maps** spanning **14 distinct affine equivalence classes**, verified exhaustively over all 64 inputs and certified in the pure kernel of Lean 4.37.1 with zero Mathlib, zero `sorryAx`, and zero `native_decide` (**151 unique theorems**, 165 theorem entries across 10 Lean files and 9 verbatim transcripts), accompanied by a **124-design Yosys 0.33 / Nangate45 masked hardware synthesis evaluation** and a **400-run paired equal-compute solver ablation**.

- **Preprint PDF (v4):** [`mc_exact_paper.pdf`](./mc_exact_paper.pdf) (16 pages, `iacrtrans.cls`, BeatArXiv PR #166 merged)
- **Zenodo Concept DOI:** [`10.5281/zenodo.25638997`](https://doi.org/10.5281/zenodo.25638997) (prior v3 DOI: [`10.5281/zenodo.25645600`](https://doi.org/10.5281/zenodo.25645600); v4 deposit pending link update)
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

## Masked Hardware Evaluation, Gadget `d`-PINI Check & Solver Ablation (v4)

- **Masked Hardware Synthesis (`hardware_eval/`):** All 19 certified circuits plus 12 publicly pinned baseline ASTs synthesized through Yosys 0.33 / Icarus Verilog 12.0 on Nangate45 (**248/248** verified designs across `DOM-indep` non-PINI reference floor `4/9` FFs, `HPC2-sym` `13/30` FFs, canonical staggered `MSKand_HPC2.v` `HPC2-canon` `11/27` FFs, and wire-shared `HPC2-min` `9/24` dedicated FFs at `d = 1, 2`). Unconditional area wins on **48/48** `Q_k^{-1}` cells (`-0.70%` to `-17.88%` GE), **8/8** Dillon-2010 vs. SLICE cells (`-7.50%` to `-13.51%` GE), and on the APN pair vs. Bešević-11 a `-9.1%` fresh randomness cut, **8/8** `d = 2` wins (`-0.56%` to `-3.08%` GE), and `HPC2-min` `d = 1` wins (`-7.0/-9.0` GE) alongside honest thin losses under `DOM-indep` (`+6.7/+16.0` GE) and `HPC2-canon` (`+4.3/+2.3` GE).
- **Exhaustive Gadget-Level Glitch-Extended `d`-PINI Check (`hardware_eval/pini_audit_results.json`):** `verify_pini_exact.py` checks every synthesized Nangate45 gadget submodule (`6/6` HPC2 PASS; `2/2` DOM-indep FAIL as expected negative controls). On `HPC2-min`, hoisted shared `ina`/`inb_prev` sync registers sit in the parent `sbox_masked` wrapper outside the checked gadget submodule, so full S-box security relies on `d`-PINI composition backed by the 248/248 taint and FF-depth audits rather than whole-circuit formal verification (e.g., SILVER/PROLEAD).
- **Analytical GE Bounds (`hardware_eval/x31_sc2000_bounds.json`):** Six absent primary-source baseline ASTs are bounded analytically via `analytical_bounds.py` with zero fabricated netlists.
- **Bounded SAT & Degree-Rank Probe (`sat_probe/`):** Homogeneous ANF degree ranks and bounded CaDiCaL 3.1.1 probes on 9-AND Dillon-2010 (`AD = 3`) are included in `dillon9_sat_probe.py` and `dillon9_probe_results.json`.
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

- `mc_exact_paper.pdf`: v4 preprint manuscript (`iacrtrans.cls`, 16 pages) with full tables, methods, TCHES 2026(2) errata, 248-design masked hardware evaluation, analytical bounds for absent ASTs, bounded SAT/rank probe, equal-compute solver ablation, and Appendix A straight-line circuits (Dillon-2010, FIDES-96, official SPEEDY-6).
- `release_bundle/`: Complete SHA-256-verified reproducibility bundle (`47` files, `MANIFEST.json`, `verify_all_records.py`, JSON SLPs, Lean 4.37.1 proofs, verbatim transcripts, CUDA & OpenMP solver sources).
- `hardware_eval/`: Yosys 0.33 / Nangate45 v4 masked hardware pipeline (`gen_masked_rtl_v4.py`, `run_matrix_v4.py`, `verify_pini_exact.py`, `analytical_bounds.py`, `generate_reports_v4.py`, `audit_and_sim.py`, `_docker_synth_worker_v4.py`), `Dockerfile`, `lib/NangateOpenCellLibrary_typical.lib`, normalized SLPs, `hardware_results.json` (248 rows), `pini_audit_results.json`, `x31_sc2000_bounds.json`, `hardware_table_v4.tex`, and `bounds_table_v4.tex`.
- `sat_probe/`: Algebraic degree-rank analysis and bounded CaDiCaL 3.1.1 feasibility probe (`dillon9_sat_probe.py`, `dillon9_probe_results.json`).
- `ablation/`: 400-run paired equal-compute CPU ablation harness, `mc_exact_cpu.cpp`, `raw_runs.jsonl`, `ablation_results.json`, and `ablation_table.tex`.
- `LICENSE`: Dual license (MIT for software; CC BY 4.0 for circuits, proofs, transcripts, and paper).

## License

Code (`release_bundle/src/`, `release_bundle/verify_all_records.py`, `hardware_eval/scripts/`, `ablation/`) is licensed under the **MIT License**. Circuit data, Lean 4 proofs, verification transcripts, synthesis/ablation logs, and the manuscript are licensed under **CC BY 4.0**. See [`LICENSE`](./LICENSE).
