# Low-Depth Multiplicative-Complexity Records for Cryptographic 6-Bit S-Boxes (`sbox-mc-exact-lean4`)

Formally verified low-depth multiplicative-complexity circuits for **19 distinct 6-bit cryptographic S-boxes and power maps** spanning **14 distinct affine equivalence classes**, verified exhaustively over all 64 inputs and certified in the pure kernel of Lean 4.37.1 with zero Mathlib, zero `sorryAx`, and zero `native_decide` (**151 unique theorems**, 165 theorem entries across nine verbatim transcripts).

- **Preprint PDF:** [`mc_exact_paper.pdf`](./mc_exact_paper.pdf)
- **Zenodo DOI:** [`10.5281/zenodo.25638998`](https://doi.org/10.5281/zenodo.25638998) (concept DOI: [`10.5281/zenodo.25638997`](https://doi.org/10.5281/zenodo.25638997))
- **Author:** Nelson Dsouza (Independent Researcher, `nelson@adaptiveweights.com`, ORCID [`0009-0008-5328-2722`](https://orcid.org/0009-0008-5328-2722))

## Headline Results

Among the 12 non-quadratic 6-bit benchmarks in Bolzer, Duval, and Minier (*IACR TCHES* 2026(2), Table 5), this repository improves **11 of 12** targets, plus four power maps from `seduval/implem-sbox`:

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

- `mc_exact_paper.pdf`: Preprint manuscript with full tables, methods, TCHES 2026(2) errata, frontier negative telemetry, and representative straight-line circuits.
- `release_bundle/`: Complete SHA-256-verified reproducibility bundle (`47` files, `MANIFEST.json`, `verify_all_records.py`, JSON SLPs, Lean 4.37.1 proofs, verbatim transcripts, CUDA & OpenMP solver sources).
- `LICENSE`: Dual license (MIT for software; CC BY 4.0 for circuits, proofs, transcripts, and paper).

## License

Code (`release_bundle/src/`, `release_bundle/verify_all_records.py`) is licensed under the **MIT License**. Circuit data, Lean 4 proofs, verification transcripts, and the manuscript are licensed under **CC BY 4.0**. See [`LICENSE`](./LICENSE).
