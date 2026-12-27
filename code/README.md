# Programs for "Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model"

Python 3.11 or later (run with 3.11.0). The twenty-eight programs of `certificates/` and `four_state/four.py` and
`four_state/second.py` use the standard library only. All acceptance tests use rational arithmetic or interval arithmetic
with outward rounding. Nothing is random. Only the four-state programs read data, the exact file described below. Do not run Python with `-O`: the checks are assertions.

From the repository root, all of them together (less than a minute; output `results/verify.out`):

    python3 -B code/verify.py

One program: `python3 -B code/certificates/<name>.py`. Do not use the isolated mode `-I`: `cycle.py`, `comp.py` and
`moments.py` import `unique.py` from the same folder. Run times are wall times of one run on a desktop computer. The
output of each program is `results/<name>.out`; its first line is the command.

| Program in `certificates/` | Time | What it gives |
|---|---|---|
| `bounds.py` | 1 s | Theorem 13: the inequality for the stated parameters. Section 3: the critical capital share 1/3 of the three-state example. Theorem 56: initial budgets, resets and the bounds of the core region |
| `unique.py` | 1 s | Section 10.1: signs of the stationary clearing condition on 542 closed return intervals, over all eight saving partitions |
| `cycle.py` | 1 s | Section 10.2: existence of the two-cycle by a contraction on a box, with the saving and reset margins |
| `saddle.py` | 1 s | Theorem 20: rational derivative of the five-coordinate map, root bounds, trace and determinant |
| `audit_saddle.py` | 1 s | Theorem 20: the same derivative by dual numbers and the root count by a Routh array |
| `transient.py` | 1 s | Theorem 56: signs of the two determinants and the bound on the leading minor |
| `threshold.py` | 1 s | Section 4, after Theorem 5: signs at the returns .96 and 1 over a rectangle of log moments |
| `moments.py` | 4 s | Theorem 9: exact match of the sixteen pairs of log moments |
| `benchmark_match.py` | 1 s | Section 6: match of the moments of the two-state annual economy of Paper 2 |
| `level.py` | 1 s | Theorem 11: coefficient of variation and lag-one correlation in levels |
| `partial.py` | 1 s | Theorem 14: both conditions for every positive depreciation rate in the example |
| `det.py` | 1 s | Theorems 15 and 16: rational bounds behind the simple conditions |
| `smallbeta.py` | 1 s | Theorem 17: the example with curvature two and partial depreciation |
| `innovation.py` | 1 s | Theorem 18: the example with thirteen labels |
| `spanned.py` | 1 s | Theorem 19: the four-state example |
| `comp.py` | 2 s | Theorems 21 and 23: stationary uniqueness, the two-cycle, root counts at the steady state and at both phases. Theorem 44 uses these root counts |
| `sink.py` | 1 s | Theorem 24: the derivatives of the forecast map and of stationary clearing |
| `audit_sink.py` | 1 s | Theorem 24: the same quantities by dual numbers |
| `stationary_transition.py` | 1 s | Theorem 28: the numerical margins of the proof |
| `audit_transitions.py` | 1 s | Theorem 28: the two date-one capital stocks by a separate interval calculation. It also recomputes bounds of Theorems 14, 19 and 30 |
| `algebraic.py` | 1 s | Theorems 29 and 30: sign and derivative margins |
| `limitsink.py` | 1 s | Theorem 32: the limiting derivatives |
| `box.py` | 1 s | Theorem 34: the example with infinite stationary support |
| `longcheck.py` | 2 s | Theorem 39: finite identities of the proof for periods 3 to 24. The proof is analytical |
| `glob_audit.py` | 1 s | Theorem 44: direct enclosure of the second orbit of the five-state economy, and three determinant signs |
| `ties.py` | 1 s | Section 17.3: a second price at the critical share for relative risk aversion of at least 1,000 |
| `critical21.py` | 2 s | Section 17.6: the same for relative risk aversion of at least 21 |
| `reversal_run.py` | 1 s | Section 17.6: the same with nineteen labels at relative risk aversion five |

## The four-state economy (Proposition 3)

| Program in `four_state/` | Time | What it gives |
|---|---|---|
| `four.py` | 2 s | Stationary allocation; signs of the determinants of the periodic price equations at the stationary pair and at the first orbit, used by the degree argument; root counts at the stationary law and at both phases of the first orbit, which Paper 2 uses |
| `second.py` | 2 s | Runs `four.py`, then encloses the second orbit in a box of radius 10^-14, with strict savings, strict resets, the capital ratio and the sign of the determinant |
| `replay.sh` | 65 s | Runs the seven programs below and `second.py` in order |

`replay.sh` needs Bash and SymPy. It repeats here the results of Paper 1 that Proposition 3 uses:

| Program | What it gives |
|---|---|
| `first_cycle/verify_finite_cycle.py` | Exact check of the first orbit: budgets, Euler inequalities, transport of the wealth distribution, market clearing |
| `first_cycle/rebuild_main_certificate.py` (with `exact_spell_cycle.py`) | Rebuilds the data file `exact_spell_large_independent.json` from the primitives and compares every field |
| `first_cycle/exact_spell_jacobian.py` | The derivative of the clearing equations at the first orbit |
| `first_cycle/exact_stationary_uniqueness.py` (with `verify_polynomial_box.py`) | Bounds on the return, resets, all eight saving patterns and the one admissible stationary price |
| `partition_check/independent_large_cycle_audit.py`, `partition_check/stationary_partition_descartes.py` | A separate construction of the first orbit and a separate count of stationary prices |
| `stationary_check/stationary_unique_large.py` | A third count of stationary prices |
| `sign_check/spell_sign_audit.py` | Signs of the derivatives in the stationary family |

The outputs are `results/four.out`, `results/second.out` and `results/four_state_replay.out`. The four-state programs are the
same in the three papers of the series, apart from the names of the folders. They are one computation and not three.

`unique.py` and `cycle.py` are also used in Paper 1 of the series, and `benchmark_match.py` in Paper 2. The option
`--record` of `verify.py` writes the outputs to `code/logs/`.

The programs do not verify the analytical parts of the proofs: existence, the stable manifold and perturbation
arguments, the household optimality argument, the compactness arguments and the limits.

## Optional programs

No proof uses these. They need the packages of `requirements.txt` (run with z3-solver 5.4.1, NumPy 2.4.2, SciPy 1.17.1,
mpmath 1.3.0, SymPy 1.14.0).

    python3 -B code/tools/finite_test.py code/tools/separation.json --solve
    python3 -B code/tools/finite_test.py code/tools/excursion.json --solve
    python3 -B code/tools/finite_pair.py code/tools/finite_pair.json --solve
    python3 -B code/tools/cover_smoke.py
    python3 -B code/tools/share_cover.py code/tools/finite_pair.json 1/10 --stage 1
    python3 -B code/tools/sqrt_cover.py code/tools/finite_pair.json 1/10 --stage 1
    python3 -B code/tools/sqrt_test.py
    python3 -B code/tools/reversal_sharp.py
    python3 -B code/tools/benchmark_numeric.py
    python3 -B code/exploration/complocate.py
    python3 -B code/exploration/locate_extra.py

- `finite_test.py` writes one finite system of Appendix C in SMT-LIB form, or solves it with `--solve` (limit ten
  seconds; "unknown" is inconclusive). The two supplied inputs conflict with the price bounds on purpose and give
  `unsat` (`results/finite_test.out`). Parameters are integers or quoted rational numbers. `M` is a nondecreasing list
  of positive integers and its length is n. Give `r` for the two-path test or `pairs` for the one-path test;
  `stationary_labor` set to true requires a stationary initial labor distribution. An answer concerns only the one
  finite system.
- `finite_pair.py` does the same for one paired test of Theorem 35; `d` in the input is one minus depreciation. The
  supplied example gives `unsat` (`results/finite_pair.out`), which excludes two prices in the stated return box only.
- `share_cover.py` runs stages of the procedure of Section 13.7 for positive transition matrices and nonconstant
  earnings. The first stage of the small example decides nothing, as expected (`results/share_cover.out`). Later stages
  can take very long. `cover_smoke.py` tests its parts (`results/cover_smoke.out`).
- `sqrt_cover.py` runs stages of the count of Theorem 48 with the same input and keeps earlier results. Its first stage also
  decides nothing here (`results/sqrt_cover.out`). `sqrt_test.py` tests its grouping step on all subsets of eight cells
  (`results/sqrt_test.out`).
- `reversal_sharp.py` checks with SymPy the derivative and series identities in the last comparison of Section 17.6
  (`results/reversal_sharp.out`).
- `benchmark_numeric.py` checks the match of Section 6 in floating point (`results/benchmark_numeric.out`).
- `exploration/complocate.py` (with `comppar.py`) locates the second cycle of Theorem 21 with 60 digits
  (`results/complocate.out`). `compute.py` and `comprand.py` are the floating-point searches that found it; their
  outputs are not saved.
- `exploration/locate_extra.py` refines the three price pairs of Theorem 44 with 55 digits (`results/locate_extra.out`).
