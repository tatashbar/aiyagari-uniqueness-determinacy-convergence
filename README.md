# Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model

Tohid Atashbar. Version 1.0, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672814 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25672815

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here
for updates.

Uniqueness and Dynamics in the Aiyagari Model, Research Series, Paper 3. The series has three papers, all work in progress; for the most recent version of
each, check its GitHub repository:

- Paper 1: [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3 (this repository): [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814

## What this is

A paper (`paper/stationary_uniqueness_dynamic_determinacy_and_global_convergence.pdf`, with its LaTeX source,
one file with the reference list inside), the programs behind its computer-assisted statements (`code/`), and their
saved outputs (`results/`).

## The question

Does a unique steady state determine the transition to it? We distinguish three properties of the Aiyagari model.
Global convergence to a common stationary equilibrium implies stationary uniqueness. Every other pairwise
implication fails on a domain that includes an economy without income risk and initial laws with a nonstationary
labor mix. In one economy all equilibrium paths converge to the same wealth distribution, yet two paths begin at
one initial joint law. In another, a continuum of paths leaves the unique stationary distribution and returns to
it. We derive an exact stationary criterion that distinguishes uniqueness of prices from uniqueness of the wealth
distribution. Under stationary uniqueness, convergence of capital implies convergence of prices and of the joint
law in first Wasserstein distance. The dynamic criteria use infinite families of finite household problems. We also
give a directly checkable sufficient condition for all three properties under income risk, with log utility and
full depreciation. The examples of multiple paths use extreme parameters, with discount factors below 10^-4, and
the dynamic criteria give no finite decision procedure. This is Paper 3 of the series "Uniqueness and Dynamics in
the Aiyagari Model", which has three papers; the footnote on page 1 lists them with their repositories. The paper
has not yet been peer reviewed.

## Results and their status

1. **Theorem 1 (existence).** Every admissible initial law has an equilibrium, with uniform bounds on capital and on
   products of discounted returns. *Proved.*
2. **Theorem 2 (stationary uniqueness).** A necessary and sufficient test. For relative risk aversion at most one it is
   a threshold for the capital share; above the threshold a continuum of wealth distributions shares one return.
   *Proved.*
3. **Theorem 3 (from capital to the joint law).** Under stationary uniqueness, convergence of capital implies
   convergence of prices and of the joint law of assets and productivity. *Proved; it does not establish that capital
   converges.*
4. **Theorem 4 (tests for the dynamic properties).** Dynamic determinacy and global convergence are equivalent to
   infinite families of finite problems. *Proved; no bound on the depth of the search is known.*
5. **Theorem 5 (a sufficient region with income risk).** Explicit inequalities, for log utility and full
   depreciation, under which all three properties hold.
   *Proved; the inequality for the stated parameters is confirmed in rational arithmetic.*
6. **Theorem 6.** With one productivity state, so without income risk, dynamic determinacy holds and stationary uniqueness fails. *Proved.*
7. **Theorem 7.** In a five-state economy with a unique stationary equilibrium, a continuum of paths starts at the
   stationary law and converges back to it. The return is extremely slow (computed, not proved). *Computer-assisted: exact rational and interval arithmetic.*
8. **Theorem 8.** The same holds on an open set that includes strictly positive transition matrices.
   *Computer-assisted through Theorem 7; the size of the neighborhood is not given.*
9. **Theorem 9.** All paths can converge to one stationary equilibrium although two paths start at one initial law.
   *Computer-assisted; uses an initial labor distribution that is not stationary.*

## What is known and is used as such

The model is that of Aiyagari (1994). Stationary existence and uniqueness with production were studied by Acikgoz
(2018), and uniqueness of the stationary return for relative risk aversion at most one is due to Light (2020). The
role of unpredictable discounted income at the critical return is known from Chamberlain and Wilson (2000) and
Stachurski and Toda (2019). Several steady states were constructed by Walsh (arXiv 2609.03730, 2026), by Liu and Tian
(https://doi.org/10.5281/zenodo.25034754, 2026) with two income states, and in the author's earlier paper
([Multiple Stationary Equilibria with Positive Interest Rates in the Aiyagari Model](https://github.com/tatashbar/aiyagari-positive-return-multiplicity))
with three or more wage states. The five-state economy, its stationary uniqueness and its two-cycle, also on an open
set of economies, are Theorem 2 of Paper 1.

The separation of a unique steady state from the behavior of paths is known in other models. In the deterministic
one-sector model with borrowing constraints and unequal patience, the stationary equilibrium is unique (Becker, 1980)
and there can be a two-cycle (Becker and Foias, 1987). Indeterminacy or cycles
are also known from Sorger (1994), Calvet (2001) and Angeletos and Calvet (2005), and are surveyed in part by Toda and
Walsh (2024). Tests for local determinacy are given by Auclert et al. (2026) and Hagedorn (2026), and Ndiaye (2026) studies uniqueness of
transitions in a Huggett economy. Existence of sequential equilibria in related economies is due to Miao (2006), Cao
(2020) and Höfer and Höfer (2026). The paper gives the references and says what differs here.

## Limits

The results are for positive earnings, a finite irreducible aperiodic productivity chain, constant relative risk
aversion, Cobb-Douglas production, a zero borrowing limit and no aggregate shocks. The separating examples use
extreme parameters: a relative risk aversion of about 8.6 with a discount factor near 0.00003 and depreciation of
99 percent in the five-state example, a relative risk aversion of about 74 with a discount factor of order 10^-44
in the example of global convergence with several paths, and a single productivity state, so no income risk, in the
example of dynamic determinacy without stationary uniqueness. The example of global convergence with several paths
uses an initial labor distribution that is not stationary. These are counterexamples, not calibrations, and say
nothing about how often indeterminacy occurs in applied models. The return to the steady state in the five-state
example is extremely slow: the distance halves about every 68,000 periods, a computed number and not a proved one.
The sufficient condition of Theorem 5 covers only log utility and full depreciation and forces a discount factor
below 0.21. The dynamic tests are infinite families of finite problems, not a finite decision procedure. The
neighborhood in Theorem 8 and the transition probability in Theorem 9 exist, but their sizes are not given.

## How to check

Python 3.10 or later, standard library only, from the repository root:

    python3 code/verify.py

This runs the six programs of `code/certificates/` in a few seconds and ends with
`PASS all six computational checks` (saved as `results/verify.out`). `code/README.md` lists the programs and the
statement each supports. The optional program `code/tools/finite_test.py` needs the package z3-solver
(`requirements.txt`); no proof uses it. To rebuild the paper, run `pdflatex` three times on the file in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI),
Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio
("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and
step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to
pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the
first version of the text were obtained with Astra 6.3. With the Claude systems the programs were run again and
gave the same output, and the proofs and the text were checked separately. These checks left the theorems and the
numbers unchanged. They led to corrections of the text: it now states on which domain the implications fail, names
log utility and full depreciation where the sufficient condition is summarized, bounds the region of Theorem 5,
reports the slow return in the example of Theorem 7, and describes earlier work on cycles, determinacy and
existence. The author is responsible for the content and for any errors. The results have not yet been peer
reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model.* Version 1.0, 26 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672814 (all versions); https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
