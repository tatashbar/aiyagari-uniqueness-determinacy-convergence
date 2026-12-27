# Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model

Tohid Atashbar. Version 1.4, 27 December 2026. Not yet peer reviewed.
Version 1.4: DOI (to come)
DOI: https://doi.org/10.5281/zenodo.25672814 (all versions). Version 1.3: https://doi.org/10.5281/zenodo.25695682

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here
for updates.

Uniqueness and Dynamics in the Aiyagari Model, Research Series, Paper 3. The series has four papers, all work in progress; for the most recent version of
each, check its GitHub repository:

- Paper 1: [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3 (this repository): [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814
- Paper 4: [Uniqueness of Transition Paths in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-transition-paths), https://doi.org/10.5281/zenodo.25695582

## What this is

A paper (`paper/stationary_uniqueness_dynamic_determinacy_and_global_convergence.pdf`, with its LaTeX source,
one file with the reference list inside), the programs behind its computer-assisted statements (`code/`), and their
saved outputs (`results/`).

Version 1.2 added Proposition 3 (the four-state economy with two cycles), cycles of any prescribed period above two, the count
of periodic prices by an index, and the curvature thresholds at the critical capital share. Version 1.3 names Paper 4 of the series and changes nothing else. Version 1.4 corrects sentences
on cited work (Angeletos and Calvet, 2005; Aiyagari, 1994) and brings the sentences on Paper 4 in line with its Version 1.1. No theorem, proof, number or program changed.

## The question

Can a unique stationary equilibrium and a unique equilibrium path from every initial law coexist with persistent
fluctuations? We establish five of the six possible combinations of stationary uniqueness, dynamic determinacy and
common convergence. The remaining case is open: whether the two uniqueness properties together imply convergence.
The five examples have positive depreciation and uncertain next earnings in at least one productivity state; two
of them are shown only for transition matrices with zero entries. We prove, with computer assistance, that one
four-state economy with a unique stationary equilibrium has at least two distinct two-period cycles, in which
capital rises by 51.25 and 53.94 percent from trough to peak and output by about 0.3 percent. A periodic price
index reveals a second cycle, and also one in a five-state economy. We construct economies with one stationary
equilibrium and cycles of any prescribed period above two; each phase also admits a converging path. With full
support every phase of a nonconstant capital cycle requires infinitely many wealth levels. For specified families,
with the other inputs fixed, we count stationary equilibrium prices outside intervals whose square roots of lengths have
arbitrarily small sum. When discounted earnings are predictable, stationary uniqueness at the critical capital share holds below a finite curvature threshold and fails above it. The threshold can be computed to any accuracy, and a possible equality case is unresolved. No fixed finite list of polynomial tests decides
any of the three properties on all rational inputs. The examples with cycles or several paths use extreme
parameters and are not calibrations. This is Paper 3 of the series "Uniqueness and Dynamics in the Aiyagari
Model", which has four papers; the footnote on page 1 lists them with their repositories. The paper has not yet
been peer reviewed.

## Results and their status

1. **Proposition 3 (Section 16.7), the main new result.** One four-state economy has exactly one stationary
   equilibrium and at least two distinct two-period cycles. Capital rises from trough to peak by 51.25 percent on
   the first and by 53.94 percent on the second; output rises by about 0.3 percent on each. Both cycles persist on
   a neighborhood that contains strictly positive transition matrices. *Computer-assisted. Stationary uniqueness
   and the first cycle are Theorem 10 of Paper 1. The existence of a second cycle follows from a degree argument
   with determinant signs from `four.py`, and separately from the interval enclosure in `second.py`, which also
   gives its location and size. The number of cycles is not determined, and no size of the neighborhood is given.*
2. **Theorems 1 to 3.** Existence of an equilibrium from every initial law with uniform bounds; a necessary and
   sufficient test for stationary uniqueness; under stationary uniqueness, convergence of capital implies
   convergence of prices and of the joint law. *Proved. The third does not establish that capital converges.*
3. **Theorems 4 to 8.** The exact set of stationary returns that earnings risk can produce; economies with three
   stationary returns and given log moments; the range of returns along a path; bounds on wealth histories and
   wealth tails. *Proved.*
4. **Theorems 9 and 11, with Section 6.** Conventional earnings moments do not guarantee stationary uniqueness:
   earnings processes that match given moments, in logs or in levels, with a continuum of stationary wealth
   distributions at one return. One of them matches the moments of the two-state annual economy of Paper 2.
   *Computer-assisted: exact rational or interval arithmetic.*
5. **Theorems 10 and 12.** When a rare low-income state changes aggregate saving. *Proved.*
6. **Theorems 13 to 17.** Sufficient conditions: all three properties under log utility, with full and with
   partial depreciation; dynamic determinacy for every income process at small discount factors, for relative risk
   aversion one, and above one with partial depreciation; stationary uniqueness and global convergence for every
   risky earnings chain at sufficiently small discount factors. *Proved; numerical examples confirmed in rational
   arithmetic.*
7. **Theorem 18.** Global convergence when households carry no savings into dates at which risk arrives. *Proved;
   example confirmed in rational arithmetic.*
8. **Theorem 19.** Dynamic determinacy without stationary uniqueness or global convergence, with uncertain next
   earnings in every state. *Proved.*
9. **Theorems 20 and 22.** In a five-state economy with a unique stationary equilibrium, a continuum of paths
   starts at the stationary law and converges back to it, also with strictly positive transition matrices. The
   return is extremely slow (computed, not proved). *Computer-assisted: exact rational or interval arithmetic. The
   size of the neighborhood is not given.*
10. **Theorems 21 and 23.** A unique steady state with local determinacy there, while each phase of a two-cycle
   admits several paths. *Computer-assisted: exact rational or interval arithmetic.*
11. **Theorem 24.** Stationary uniqueness, dynamic determinacy and global convergence can fail together.
   *Computer-assisted: exact rational or interval arithmetic.*
12. **Theorems 25 to 27 and Proposition 1.** Restrictions on two-cycles, among them that none exists at relative
   risk aversion at most one; under stationary uniqueness, a path whose capital changes vanish over a fixed number
   of dates converges if the corresponding cycles are excluded. *Proved.*
13. **Theorem 28.** With stationary labor, all paths can converge to one stationary equilibrium although two paths
   start at one initial law. *Computer-assisted: exact rational or interval arithmetic.*
14. **Theorems 29 to 32 and 38.** No fixed finite list of polynomial tests decides any of the three properties,
   and no algorithm that reads only approximations decides them for every input. *Proved, with margins checked in
   rational arithmetic; for dynamic determinacy and global convergence Theorem 38 also uses the computer-assisted
   Theorem 22. This does not show that the questions are undecidable for inputs given as fractions.*
15. **Theorems 33 to 37.** Finite procedures and tests for stationary uniqueness and for the number of stationary
   prices, outside capital-share intervals of arbitrarily small total length. *Proved; the procedures of Theorems
   33, 35 and 36 assume exact decisions of polynomial systems.*
16. **Theorems 39 and 40.** For every period of three or more there is an economy with one stationary equilibrium
   and a cycle of that period, and from each phase of the cycle there is also a path that converges to the
   stationary equilibrium. The economy varies with the period. *Proved.*
17. **Theorems 41 to 46.** The signed count of periodic prices is one, and under dynamic determinacy the index of
   a periodic price equals that of the return of the economy, under an isolation condition. The count gives a
   second two-period cycle in the five-state economy of Theorem 21 (Theorem 44). *Proved; Theorem 44 is
   computer-assisted.*
18. **Proposition 2.** In a four-state chain where households save at two dates only, and under stationary uniqueness, paths that stay near the stationary capital
   converge. *Proved.*
19. **Full support (Section 16.7).** If all transition probabilities are positive, every phase of a nonconstant
   capital cycle has infinitely many wealth levels. *Proved.*
20. **Theorems 47, 48, 53 and 54.** The set of parameters left undecided by the stationary count can be covered by
   intervals whose square roots of lengths have arbitrarily small sum, when the capital share, depreciation, risk
   aversion or the discount factor varies and the other inputs are fixed. *Proved. A program for the capital share
   is included; its first stage decides nothing in the small example.*
21. **Theorems 49 to 52.** At the critical capital share with predictable discounted earnings, stationary
   uniqueness holds below a finite level of risk aversion and fails above it. Three examples show the failure.
   *Proved, the examples in rational arithmetic. The procedure that encloses the threshold is not implemented, and
   equality can remain undecided.*
22. **Theorems 55 to 57 (appendices).** The one-state example, the example with nonstationary labor, and the
   infinite families of finite tests of Version 1.0. *Proved; Theorem 56 is computer-assisted.*

Theorems 1 to 38 have the numbers of Version 1.1. Theorems 39, 40 and 41 of Version 1.1 are now Theorems 55, 56
and 57.

## What is known and is used as such

The model is that of Aiyagari (1994). Stationary existence and uniqueness with production were studied by Acikgoz
(2018), and uniqueness of the stationary return for relative risk aversion at most one is due to Light (2020). The
role of unpredictable discounted income at the critical return is known from Chamberlain and Wilson (2000) and
Stachurski and Toda (2019). Several steady states were constructed by Walsh (arXiv 2609.03730, 2026), by Liu and Tian
(https://doi.org/10.5281/zenodo.25034754, 2026) with two income states, and in the author's earlier paper
([Multiple Stationary Equilibria with Positive Interest Rates in the Aiyagari Model](https://github.com/tatashbar/aiyagari-positive-return-multiplicity))
with three or more wage states. The low-return branch of Theorem 5 builds on Walsh (2026).
The five-state economy, its stationary uniqueness and its two-cycle, also on an open set of economies, are Theorem 2 of Paper 1.
The four-state economy, its stationary uniqueness and its first two-cycle are Theorem 10 of Paper 1.

The separation of a unique steady state from the behavior of paths is known in other models. In the deterministic
one-sector model with borrowing constraints and unequal patience, the stationary equilibrium is unique (Becker, 1980)
and there can be a two-cycle (Becker and Foias, 1987). Indeterminacy or cycles
are also known from Sorger (1994), Calvet (2001) and Angeletos and Calvet (2005), and are surveyed in part by Toda and
Walsh (2024). Tests for local determinacy are given by Auclert et al. (2026) and Hagedorn (2026), and Ndiaye (2026) studies uniqueness of
transitions in a Huggett economy. Existence of sequential equilibria in related economies is due to Miao (2006), Cao
(2020) and Höfer and Höfer (2026). The paper gives the references and says what differs here.

## Limits

The results are for positive earnings, a finite irreducible aperiodic productivity chain, constant relative risk
aversion, Cobb-Douglas production, a zero borrowing limit and no aggregate shocks. In the main results the initial
labor marginal is stationary. Whether stationary uniqueness and dynamic determinacy together imply global
convergence is not settled. The example of determinacy without stationary uniqueness and the example of common
convergence with two paths use transition matrices with zero entries; for strictly positive transition matrices
the paper does not show these two separations. The examples of cycles and of multiple paths use extreme
parameters: in the four-state economy of Proposition 3 a capital share of 1/138, full depreciation, a discount
factor of 0.16 and a stationary gross return near 0.04; elsewhere a relative risk aversion of about 8.6 with a
discount factor near 0.00003 in Theorems 20 and 22, of about 10.8 with a discount factor near 10^-7 in Theorem 21,
of 20 with discount factor 4^-19 in Theorem 24, of 10^16 with a capital share of 10^-8 in Theorem 28, and of about
74 with a discount factor of order 10^-44 in Appendix B. In Theorem 39 the discount factor is close to zero,
depreciation is close to one and relative risk aversion is large. These are counterexamples, not calibrations, and
say nothing about how often indeterminacy occurs in applied models. The four-state economy has at least two
two-period cycles; how many it has is not known, and its output moves by about 0.3 percent only. Computation indicates that the neighborhood of this economy in which both cycles persist is very small: in a floating-point calculation reported in Paper 1, which is part of no proof, both cycles remain when the uniform distribution gets a weight of 1e-10 in every row of the transition matrix, and neither was found at 3e-10. The return to the
steady state in Theorem 20 is extremely slow: the distance halves about every 68,000 periods, a computed number
and not a proved one. The sufficient conditions are conservative. Theorem 13 covers only log utility and full
depreciation and, like Theorem 14, forces a discount factor below 0.21. The finite stationary procedures leave a
set of parameters of small total length undecided, can take very long, and have not been used to classify a
calibration. The dynamic tests of Appendix C are infinite families of finite problems, not a finite decision
procedure. The neighborhoods in Theorems 22, 23, 24 and 44 and in Proposition 3 and the transition probability in
Theorem 56 exist, but their sizes are not given.

## How to check

Python 3.11 or later, standard library only, from the repository root:

    python3 code/verify.py

This runs the twenty-eight programs of `code/certificates/` and the four-state programs `code/four_state/four.py`
and `code/four_state/second.py` in less than a minute and ends with `PASS all twenty-eight core checks and
four-state comparison` (saved as `results/verify.out`). The two orbits of Proposition 3 alone:

    python3 code/four_state/second.py

The command `bash code/four_state/replay.sh` rebuilds the first orbit from the primitives and repeats the count of
stationary prices of Paper 1 (about one minute, needs SymPy; saved as `results/four_state_replay.out`).
`code/README.md` lists the programs and the statement each supports. The optional programs in `code/tools/` and
`code/exploration/` need the packages of `requirements.txt`; no proof uses them. To rebuild the paper, run
`pdflatex` three times on the file in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3
(OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling
Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and
step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to
pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the
first version of the text were obtained with Astra 6.3. With the Claude systems the twenty-eight checks and the
four-state programs of this version were run again and gave the same output, the numbers in the text were compared
with that output, and the proofs and the text, including the statements added in Version 1.2, were checked separately; for the four-state economy both cycles were rebuilt from the primitives with separately written programs. These checks left the
theorems and the numbers unchanged. They led to corrections of the text: it bounds the region of Theorem 13,
reports the slow return in the example of Theorem 20, describes earlier work on cycles, determinacy and existence,
states for which transition matrices each example in the table of Section 1 holds, names the computer-assisted result on which Theorem 38 rests, states the condition on earnings for the curvature threshold at the critical capital share, and says that the price index proves the existence of a second cycle, which the direct enclosure identifies. The author is responsible for the content and for any errors. The results have
not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model.* Version 1.4, 27 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672814 (all versions); https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
