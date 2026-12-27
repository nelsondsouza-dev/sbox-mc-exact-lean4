# Paper #2 (`MC-Exact`) v5 — Bounded Algebraic & SAT Lower-Bound Probes

This directory holds the portable scripts and structured JSON outputs for my bounded lower-bound probes on 9-AND Dillon-2010 (`AD=3`) and 11-AND `Q_2260^-1` (`AD=2`).

## Dependencies

- `dillon9_sat_probe.py`: requires a local `cadical` binary (set `CADICAL=/path/to/cadical` or ensure `cadical` is on `PATH`).
- All remaining scripts require **`pycryptosat==5.20.0`** (CryptoMiniSat5 with native `add_xor_clause` Gauss-Jordan elimination). No virtual environment is bundled here.

## Scripts & Outputs

- `dillon9_sat_probe.py` / `dillon9_probe_results.json`: v4 baseline pure Tseitin-XOR CaDiCaL 3.1.1 probe and algebraic degree ranks (`[3,2]` `UNKNOWN` in `15.003s` / `1,194,904` conflicts).
- `cms_xor_probe.py`, `run_cms_gate1.py` / `cms_gate1_results.json`: truth-table native-XOR CryptoMiniSat5 Gate #1 check (`[3,2]` `UNKNOWN` in `30.621s` / `1,863,902` conflicts 1t; `14.988s` / `816,478` conflicts 4t).
- `anf_xor_probe.py`: 6-stage Möbius-butterfly ANF + degree-vanishing + native-XOR encoder (supports `--no-rref-sym` for order-only and `--no-order-sym` for no symmetry breaking).
- `run_full_probe.py` / `probe_results.json`: main bounded runner covering pinned `SAT` sanity checks, Gate #1 RREF+order (`0.018s`, `7` conflicts), Dillon-9 schedules, and `Q_2260^-1` schedules.
- `probe_dillon9_qr5.py` / `probe_dillon9_qr5.json`: remaining `P >= 4` (`Q + R <= 5`) Dillon-9 `UNSAT` proofs.
- `probe_dillon9_p23_extra.json`: four extra `P in {2, 3}` (`Q + R >= 6`) Dillon-9 `UNKNOWN` probes.
- `probe_crosschecks.py` / `probe_crosschecks.json`: standalone cross-checks for Gate #1 order-only (`0.020s`, `5` conflicts), Dillon-9 `[4,2,3]` order-only (`8.757s`, `326,081`) and no-sym (`10.555s`, `382,977`), `Q_2260^-1 [6,5]` order-only (`8.236s`, `322,108`), and `Q_2260^-1 [1,10]` RREF+order (`UNSAT`, `10.578s`, `607,363`).
- `algebraic_checks.py` / `algebraic_checks.json`: exact homogeneous ANF degree ranks for all 5 targets, exhaustive `1,953`-pair rank-2 algebraic bound (`max_deg3_homog_dim = 4 < 6`), and exact `GL(6,2)` linear automorphism SAT check for Dillon-2010 (`UNSAT`, `{I}`, `8,892` vars, `3.096s`).
- `deg4_bound_check.py` / `qw2_algebra_results.json`: stdlib-only proof checker for the $\mathbb{F}_2$ idempotence bounds ($\operatorname{rank}_4 \le \min(\binom{P}{2}, Q, \binom{n}{4}) + R$, $\operatorname{rank}_3 \le \min(Q, (n-2)P+\binom{P}{2}, \binom{n}{3})+R$), exhaustive $2^{22}$ quadratic $g^2=g$ verification (`0` failures), `P=2` sharpness witness `masks=(9,59,29,51)` (`dim_3: 8 -> 9`), `10,000`-circuit randomized depth-3 check (`0` violations), complete 28-schedule Dillon-9 `AD=3` partition (`13/28` `UNSAT`: `9` alg.+SAT, `4` alg.-only incl. upgraded `[2,6,1]`; `7` SAT `UNKNOWN`; `8` open), `AD=2` (`7/8` eliminated), and `K-1` pruning across all 20 unique S-boxes (`31/31` SLPs verified).
- `anf_results_sanity.json`, `anf_results_dillon9.json`: earlier ANF sanity and 1-thread `[4,2,3]` (`8.925s`) records retained for provenance.

All paths resolve relative to this directory and `../hardware_eval/slp_normalized/`.
