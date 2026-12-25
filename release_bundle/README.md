# Track L2 (`MC-Exact`) Reproducibility Bundle

This bundle contains all 19 certified 6-bit cryptographic S-box and power-map circuits (14 affine equivalence classes), four intermediate progression circuits, 10 pure-kernel Lean 4.37.1 proof files, nine verbatim verification transcripts (151 unique theorems, 165 total entries), and both solver source files (`mc_exact_gpu.cu` and `bp_slp_opt.cpp`).

## Verify all circuits and transcripts

Run the zero-dependency verifier from this directory:

```bash
python3 verify_all_records.py
```

The script checks four properties and exits `0` only if every check passes:

1. Every circuit is acyclic, uses zero `NOT` gates, matches its 64-entry lookup table exactly, and records exact `(AND, XOR, XNOR, NOT, Total, AD, LD)` counts.
2. Every JSON straight-line program matches its corresponding Lean 4 `Circuit6` definition gate for gate, output for output, and lookup table for lookup table.
3. Every Lean 4.37.1 transcript uses only empty axioms or `[propext, Classical.choice]`, with zero `sorryAx`, `native_decide`, or `Lean.ofReduceBool`.
4. All 19 functions are distinct and partition into 14 affine equivalence classes whose members share `(bijective, DDT, linearity, degree)` invariants.

The script also regenerates `results_table.tex` and `MANIFEST.json`.

## Re-run the Lean 4.37.1 proofs

Install Lean 4.37.1 (`leanprover/lean4:v4.37.1`, commit `6be762c4573d467cf3159beda61a8e74cc269a36`) and check each file without Mathlib:

```bash
for f in lean4/*.lean; do
	lean "$f"
done
```

Each proof uses finite bounds (`maxRecDepth 20000` and `maxHeartbeats 4000000`) and pure-kernel `by decide`.

## Compile the solver sources

Compile the Boyar-Peralta straight-line optimizer on CPU:

```bash
g++ -O3 -fopenmp src/bp_slp_opt.cpp -o bp_slp_opt
```

Compile the CUDA exact-RREF multiplicative-complexity solver on an NVIDIA GPU (`sm_80` for A100):

```bash
nvcc -O3 -arch=sm_80 src/mc_exact_gpu.cu -o mc_exact_gpu_fp
```

## Directory layout

- `circuits/`: 19 final champion 0-`NOT` SLP JSON files. Only `x21_6_7and_ad2_slp.json` has normalized lowercase `stats` keys matching the other 18 files; its `gates`, `outputs`, and `lut` arrays are identical to the certified archive file.
- `circuits/progression/`: four intermediate Lean-certified checkpoints (`Dillon-2010` 44-gate, `SPEEDY-6` 17- and 16-AND, and `SPEEDY_BDM` 18-AND).
- `lean4/`: 10 standalone Lean 4.37.1 proof files.
- `lean4/transcripts/`: nine SHA-256-locked verbatim check and `#print axioms` transcripts.
- `src/`: `mc_exact_gpu.cu` (CUDA exact-RREF solver) and `bp_slp_opt.cpp` (OpenMP SLP optimizer).
- `results_table.tex`: machine-generated LaTeX table rows included by the paper.
- `MANIFEST.json`: SHA-256 checksums for every file in the bundle.

## Provenance notes

- We compare `X^11`, `X^13`, `X^19`, and `X^21` against `seduval/implem-sbox` (`main` at `6500beee`, lines 200, 204, 208, and 212), not `TCHES 2026(2)` Table 5.
- Official `SPEEDY-6` uses the `SPEEDY.c`/`SB.vhd` lookup table (`L = 24`), while `SPEEDY_BDM` uses the transposed `42 <-> 43` lookup table at line 254 of `seduval/implem-sbox` (`L = 28`) for an apples-to-apples comparison against `TCHES 2026(2)` Table 5.
- The `GF(2^6)` power maps in `seduval/implem-sbox` use the irreducible polynomial `x^6 + x^4 + x^3 + x + 1` (`0x5b`), not `0x57`.
