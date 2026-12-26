# Low-Depth Multiplicative-Complexity Records for Cryptographic 6-Bit S-Boxes (`sbox-mc-exact-lean4`)

Formally verified low-depth multiplicative-complexity circuits for **19 distinct 6-bit cryptographic S-boxes and power maps** spanning **14 distinct affine equivalence classes**, verified exhaustively over all 64 inputs and certified in the pure kernel of Lean 4.37.1 with zero Mathlib, zero `sorryAx`, and zero `native_decide` (**151 unique theorems**, 165 theorem entries across 10 Lean files and 9 verbatim transcripts), accompanied by a **124-design Yosys 0.33 / Nangate45 masked hardware synthesis evaluation** and a **400-run paired equal-compute solver ablation**.

- **Preprint PDF (v3):** [`mc_exact_paper.pdf`](./mc_exact_paper.pdf)
- **Zenodo DOI (v3):** [`10.5281/zenodo.25645600`](https://doi.org/10.5281/zenodo.25645600) (concept DOI: [`10.5281/zenodo.25638997`](https://doi.org/10.5281/zenodo.25638997))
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

## Masked Hardware Evaluation & Equal-Compute Solver Ablation (v3)

- **Masked Hardware Synthesis (`hardware_eval/`):** All 19 certified circuits plus 12 publicly pinned baseline ASTs synthesized through Yosys 0.33 on Nangate45 (**124/124** verified designs under `HPC2` glitch-extended `d`-PINI and `DOM-indep` reference cost floor at `d = 1, 2`). Unconditional area wins on **24/24** comparable `AD = 2` `Q_k^{-1}` cells (**12/12** `HPC2` `-2.66%` to `-15.87%` GE; **12/12** `DOM-indep` `-2.20%` to `-16.63%` GE), **4/4** Dillon-10 vs. SLICE cells, and **`d >= 2`** APN vs. Bešević-11 (`HPC2 d = 2`: `-98.0`/`-100.7` GE, and `-30.0`/`-32.7` GE even at minimal-FF `G = 18`), plus exact `d = 1` gadget-FF break-even law (`G_be = 11.76 / 11.41` FFs/gadget) and `-9.1%` fresh randomness (10 vs. 11 bits/call).
- **Equal-Compute Solver Ablation (`ablation/`):** 400 paired multi-seed CPU runs across four 6-bit targets (budgets `55k–75M`): `cool_no_restart` solves **38/80 (47.5%)** pooled runs vs. **19/80 (23.8%)** hot (`p = 3.11e-4`), **8/80 (10.0%)** mixed warm/cold restarts (`p = 6.94e-8`), and **0/80** cold random starts (`p = 7.28e-12`).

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

- `mc_exact_paper.pdf`: v3 preprint manuscript with full tables, methods, TCHES 2026(2) errata, masked hardware evaluation, equal-compute solver ablation, frontier negative telemetry, and representative straight-line circuits.
- `release_bundle/`: Complete SHA-256-verified reproducibility bundle (`47` files, `MANIFEST.json`, `verify_all_records.py`, JSON SLPs, Lean 4.37.1 proofs, verbatim transcripts, CUDA & OpenMP solver sources).
- `hardware_eval/`: Yosys 0.33 / Nangate45 masked hardware evaluation scripts, Dockerfile, normalized SLPs, `hardware_results.json`, and `hardware_table.tex`.
- `ablation/`: 400-run paired equal-compute CPU ablation harness, `mc_exact_cpu.cpp`, `raw_runs.jsonl`, `ablation_results.json`, and `ablation_table.tex`.
- `LICENSE`: Dual license (MIT for software; CC BY 4.0 for circuits, proofs, transcripts, and paper).

## License

Code (`release_bundle/src/`, `release_bundle/verify_all_records.py`, `hardware_eval/scripts/`, `ablation/`) is licensed under the **MIT License**. Circuit data, Lean 4 proofs, verification transcripts, synthesis/ablation logs, and the manuscript are licensed under **CC BY 4.0**. See [`LICENSE`](./LICENSE).
