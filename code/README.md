# Programs for "Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model"

Python 3.10 or later (run with 3.11.0). The six programs of `certificates/` use the standard library only. All
acceptance tests use rational arithmetic or interval arithmetic with outward rounding on multiples of 10^-24. No
data are read and nothing is random. Do not run Python with `-O`: the checks are assertions.

From the repository root, all six together (about 4 seconds; output `results/verify.out`):

    python3 -B code/verify.py

One program: `python3 -B code/certificates/<name>.py`. Do not use the isolated mode `-I` for `cycle.py`, which imports
the interval types from `unique.py` in the same folder. Run times are wall times of one run on a desktop computer.

| Program in `certificates/` | Time | Output in `results/` | What it gives |
|---|---|---|---|
| `bounds.py` | 1 s | `bounds.out` | Theorem 5: the inequality for the stated parameters. Section 3: the critical capital share 1/3 of the three-state example. Theorem 9: initial budgets, resets and the bounds of the core region |
| `unique.py` | 2 s | `unique.out` | Section 8.1: signs of the stationary clearing condition on 542 closed return intervals, over all eight saving partitions |
| `cycle.py` | 1 s | `cycle.out` | Section 8.2: existence of the two-cycle by a contraction on a box, with the saving and reset margins |
| `saddle.py` | 1 s | `saddle.out` | Theorem 7: rational derivative of the five-coordinate map, root bounds, trace and determinant |
| `audit_saddle.py` | 1 s | `audit_saddle.out` | Theorem 7: the same derivative by dual numbers and the root count by a Routh array |
| `transient.py` | 1 s | `transient.out` | Theorem 9: signs of the two determinants and the bound on the leading minor |

`unique.py` and `cycle.py` are the programs of the same name of Paper 1 of the series. The option `--record` of
`verify.py` writes the six outputs to `code/logs/`.

The programs do not verify the analytical parts of the proofs: existence, the stable manifold and perturbation
arguments, the household optimality argument and the limits.

## Optional: single finite tests of Section 5

`tools/finite_test.py` writes one finite system of Section 5 in SMT-LIB form, or solves it with `--solve` (limit ten
seconds; "unknown" is inconclusive). It needs the package z3-solver (run with 5.4.1). No proof uses it.

    python3 -B code/tools/finite_test.py code/tools/separation.json --solve
    python3 -B code/tools/finite_test.py code/tools/excursion.json --solve

The two supplied inputs conflict with the price bounds on purpose and give `unsat` (`results/finite_test.out`).
Parameters are integers or quoted rational numbers. `M` is a nondecreasing list of positive integers and its length is
n. Give `r` for the two-path test or `pairs` for the one-path test; `stationary_labor` set to true requires a
stationary initial labor distribution. An answer concerns only the one finite system.
