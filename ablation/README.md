# Track L2 Pillar 2: Equal-Compute Multi-Seed SA Ablation

In this directory I isolate the contributions of cool temperature ($T \in [0.3, 5.0]$ vs. $T \in [1.0, 20.0]$), elitist chain-best reversion (`warm_mode=2`, matching `--no-restart` in `mc_exact_gpu.cu`, vs. mixed 50% warm / 50% cold-random restarts in `warm_mode=1`), and warm-start single-gate deletion cycling (vs. cold random initialization) at strictly equal evaluation budgets ($N_{\mathrm{evals}}$ per seed).

## Implementation and Verification

- [mc_exact_cpu.cpp](mc_exact_cpu.cpp) is my CPU C++ exact-RREF replica of `release_bundle/src/mc_exact_gpu.cu`, implementing the identical bit-sliced 64-bit $\mathbb{F}_2$ incremental RREF energy $E = 32 \cdot r_{\mathrm{def}} + w_{\mathrm{ham}}$, `--fixed-prefix P`, layer schedules, and 20-way gate-mutation neighborhood.
- Before running any ablation, I verified `eval_64`, reference `eval_reference`, and `extract_and_verify` on all 23 circuit JSONs in `release_bundle/circuits/` (19 champions and 4 progressions) plus 3,072 randomized/fixed-prefix cross-checks (all passed 64/64 exhaustively with `E=0`).

## Experimental Design & Exact Flag Semantics

- **Arms (5)** matching `mc_exact_gpu.cu` verbatim:
  - `cool_no_restart` (`warm_mode=2`, `--no-restart`, $T \in [0.3, 5.0]$): **not** uninterrupted non-reheating SA — every `restart_steps` it performs **elitist reversion to chain-best `(best_L, best_R)`** paired with cyclic sawtooth reheating (`1.5*T -> 0.25*T`).
  - `cool_with_restart` (`warm_mode=1`, default flag, $T \in [0.3, 5.0]$): **mixed restart**, resetting 50% of chains to perturbed `init_L` and 50% to pure cold-random gates (destroying the warm start half the time).
  - `hot_no_restart` (`warm_mode=2`, $T \in [1.0, 20.0]$): elitist chain-best reversion + cyclic sawtooth reheating at hot temperatures.
  - `hot_with_restart` (`warm_mode=1`, $T \in [1.0, 20.0]$): mixed 50% warm / 50% cold-random restarts at hot temperatures.
  - `cold_cool` (`warm_mode=2, use_warm=false`, $T \in [0.3, 5.0]$): cold random initialization + elitist chain-best reversion + cyclic sawtooth reheating.
- **Targets (4)** with 20 paired seeds (`0..19`) and 64 parallel chains per seed (400 total runs). I selected `SPEEDY_BDM 18->17` and `Q_2262^-1 13->12` alongside `SPEEDY-6 17->16` and `GF(2^6) X^15 16->15` so CPU evaluation budgets sit in the ~20–70% solve-rate discrimination regime, reporting all 4 targets with zero dropped cells:
  1. `SPEEDY-6 17->16` (`P=7, K=9, [7,6,3]`, $N_{\mathrm{evals}} = 60\mathrm{M}$)
  2. `SPEEDY_BDM 18->17` (`P=7, K=10, [7,7,3]`, $N_{\mathrm{evals}} = 75\mathrm{M}$)
  3. `Q_2262^-1 13->12` (`P=0, K=12, [6,6]`, $N_{\mathrm{evals}} = 55\mathrm{k}$, seed in [seed_q2262_13and_6_7.json](seed_q2262_13and_6_7.json))
  4. `GF(2^6) X^15 16->15` (`P=8, K=7, [8,7]`, $N_{\mathrm{evals}} = 11\mathrm{M}$, exact `(X^3)^5` seed in [seed_x15_16and_8_8.json](seed_x15_16and_8_8.json))

## Results

*(Note: `Best (r_def, w_ham)` reports the actual minimum-energy run tuple sorted by `(best_e, best_rdef, best_wham)`, never independent per-column minima.)*

| Target (Budget) | Arm | Solved | Median Evals (IQR) | Mean $(r_{\mathrm{def}}, w_{\mathrm{ham}})$ | Best $(r_{\mathrm{def}}, w_{\mathrm{ham}})$ | $p_{\mathrm{McNemar}}$ | $q_{\mathrm{BH}}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| SPEEDY-6 17->16 (AD=3) (60.00M) | `cool_no_restart` | 10/20 (50%) | 59.48M (20.75M) | (0.50, 0.50) | (0, 0) | --- | --- |
| SPEEDY-6 17->16 (AD=3) (60.00M) | `cool_with_restart` | 0/20 (0%) | 60.00M (0) | (1.00, 1.70) | (1, 1) | 0.0020 | 0.0045 |
| SPEEDY-6 17->16 (AD=3) (60.00M) | `hot_no_restart` | 1/20 (5%) | 60.00M (0) | (0.95, 1.75) | (0, 0) | 0.0117 | 0.0234 |
| SPEEDY-6 17->16 (AD=3) (60.00M) | `hot_with_restart` | 0/20 (0%) | 60.00M (0) | (1.00, 2.40) | (1, 2) | 0.0020 | 0.0045 |
| SPEEDY-6 17->16 (AD=3) (60.00M) | `cold_cool` | 0/20 (0%) | 60.00M (0) | (1.00, 2.80) | (1, 1) | 0.0020 | 0.0045 |
| SPEEDY_BDM 18->17 (AD=3) (75.00M) | `cool_no_restart` | 4/20 (20%) | 75.00M (0) | (0.80, 0.80) | (0, 0) | --- | --- |
| SPEEDY_BDM 18->17 (AD=3) (75.00M) | `cool_with_restart` | 1/20 (5%) | 75.00M (0) | (0.95, 1.35) | (0, 0) | 0.3750 | 0.4000 |
| SPEEDY_BDM 18->17 (AD=3) (75.00M) | `hot_no_restart` | 0/20 (0%) | 75.00M (0) | (1.00, 1.85) | (1, 1) | 0.1250 | 0.1538 |
| SPEEDY_BDM 18->17 (AD=3) (75.00M) | `hot_with_restart` | 0/20 (0%) | 75.00M (0) | (1.00, 2.30) | (1, 1) | 0.1250 | 0.1538 |
| SPEEDY_BDM 18->17 (AD=3) (75.00M) | `cold_cool` | 0/20 (0%) | 75.00M (0) | (1.00, 3.20) | (1, 2) | 0.1250 | 0.1538 |
| Q_2262^-1 13->12 (AD=2) (55.0k) | `cool_no_restart` | 10/20 (50%) | 54.5k (34.6k) | (0.50, 7.20) | (0, 0) | --- | --- |
| Q_2262^-1 13->12 (AD=2) (55.0k) | `cool_with_restart` | 7/20 (35%) | 55.0k (21.1k) | (0.65, 9.60) | (0, 0) | 0.3750 | 0.4000 |
| Q_2262^-1 13->12 (AD=2) (55.0k) | `hot_no_restart` | 10/20 (50%) | 50.2k (37.3k) | (0.50, 6.70) | (0, 0) | 1.0000 | 1.0000 |
| Q_2262^-1 13->12 (AD=2) (55.0k) | `hot_with_restart` | 5/20 (25%) | 55.0k (4.5k) | (0.75, 11.00) | (0, 0) | 0.1250 | 0.1538 |
| Q_2262^-1 13->12 (AD=2) (55.0k) | `cold_cool` | 0/20 (0%) | 55.0k (0) | (5.45, 83.30) | (5, 78) | 0.0020 | 0.0045 |
| GF(2^6) X^15 16->15 (AD=2) (11.00M) | `cool_no_restart` | 14/20 (70%) | 8.82M (4.07M) | (0.30, 1.40) | (0, 0) | --- | --- |
| GF(2^6) X^15 16->15 (AD=2) (11.00M) | `cool_with_restart` | 0/20 (0%) | 11.00M (0) | (1.00, 10.70) | (1, 6) | 0.0001 | 0.0007 |
| GF(2^6) X^15 16->15 (AD=2) (11.00M) | `hot_no_restart` | 8/20 (40%) | 11.00M (1.63M) | (0.60, 4.40) | (0, 0) | 0.0703 | 0.1250 |
| GF(2^6) X^15 16->15 (AD=2) (11.00M) | `hot_with_restart` | 0/20 (0%) | 11.00M (0) | (1.00, 11.90) | (1, 6) | 0.0001 | 0.0007 |
| GF(2^6) X^15 16->15 (AD=2) (11.00M) | `cold_cool` | 0/20 (0%) | 11.00M (0) | (3.90, 48.50) | (3, 42) | 0.0001 | 0.0007 |

### Pooled `N=80` Comparisons & Honest Temperature Contrast

- **Pure temperature contrast (`cool_no_restart` vs. `hot_no_restart`):** significant on **1/4** individual targets (`SPEEDY-6`: `10/20` vs. `1/20`, $q_{\mathrm{BH}} = 0.0234$), tied on `Q_2262^-1` (`10/20` vs. `10/20`, $p = 1.0000$), directional on `GF(2^6) X^15` (`14/20` vs. `8/20`, $q_{\mathrm{BH}} = 0.1250$) and `SPEEDY_BDM` (`4/20` vs. `0/20`, $q_{\mathrm{BH}} = 0.1538$), and strongly significant **pooled across all `N=80` paired seeds** (`38/80` vs. `19/80`, `n10=23, n01=4`, exact two-sided McNemar $p = 0.0003$).
- **Pooled `N=80` exact two-sided McNemar vs. `cool_no_restart` (`38/80 = 47.5%`):**
  - vs. `cold_cool` (`0/80`): `n10=38, n01=0`, $p = 7.28e-12$
  - vs. `hot_with_restart` (`5/80`): `n10=34, n01=1`, $p = 2.10e-09$
  - vs. `cool_with_restart` (`8/80`): `n10=32, n01=2`, $p = 6.94e-08$
  - vs. `hot_no_restart` (`19/80`): `n10=23, n01=4`, $p = 0.0003$

## Artifacts

- [ablation_results.json](ablation_results.json): full summary metrics, discordant pair counts, pooled `N=80` comparisons, and exact McNemar + Benjamini-Hochberg FDR statistics.
- [ablation_table.tex](ablation_table.tex): publication-ready LaTeX table.
- [raw_runs.jsonl](raw_runs.jsonl): per-seed raw telemetry across all 400 runs.
