# Multiple Stationary Equilibria with Positive Interest Rates in the Aiyagari Model

Tohid Atashbar. Version 1.1, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25306843 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25671079. Version 1.0: https://doi.org/10.5281/zenodo.25306844

Version 1.1 adds the reference to Liu and Tian and revises the sentences on the two-state case.

## What this is

A paper (`paper/aiyagari_positive_multiplicity.pdf`, with its LaTeX source), the programs behind its certified
examples and its figure (`code/`), and their saved outputs (`results/`).

## Summary

Can the Aiyagari model with production, a zero borrowing limit, CRRA utility and Cobb-Douglas technology have
several stationary equilibria, all with a positive net interest rate? It has been conjectured that multiplicity
requires negative net returns (a rental rate below depreciation). The paper shows that, with three or more wage
states, it does not.

- **Main theorem.** For every n >= 3 there are economies with n distinct positive wage states, full-support
  transitions and positive depreciation that have at least 2n-3 stationary equilibria with a positive net interest
  rate and none with a nonpositive one.
- **Mechanism.** At some interest rates the present value of future wages is known one period in advance, so total
  wealth (financial wealth plus the value of future wages) is riskless. At such hedged rates mean assets are
  bounded by a number that does not depend on risk aversion. At the rates in between, a floor on mean assets grows
  linearly with risk aversion. With n wage states, n-2 chosen rates can be made hedged.
- **Certified examples.** Three wage states (wages 1, 31/20, 37/400; discount factor 1/2; relative risk aversion
  200): at least three equilibria with positive net returns, none with a nonpositive one, for depreciation in
  [1/5000, 1/4000] and capital shares between about 0.125 and 0.133. Four wage states (risk aversion 10^4): at least
  five. The certificate uses exact rational inputs and outward-rounded interval arithmetic and does not solve the
  household problem. A numerical solution of the three-state example shows asset supply crossing the target exactly
  three times.

Limits. The examples are counterexamples, not calibrations: risk aversion is 200 and 10^4, transitions outside a
sparse pattern have probability 10^-240 and 10^-18000, depreciation is at most 1/4000, and wages differ by factors
of about 17 and 53. The theorem needs risk aversion large, these transitions rare and depreciation small. It gives
a lower bound on the number of equilibria, not the number. The construction needs at least three wage states. For
two income states, Liu and Tian (Zenodo, https://doi.org/10.5281/zenodo.25034754, posted 12 December 2026) give a
counterexample with at least three positive-return equilibria, established by a computer-assisted proof. Moderate
risk aversion is open. The closest earlier work: Walsh (arXiv 2609.03730, 2026) proves the existence of three
steady states in a two-state economy and states the conjecture; Liu and Tian (2026) give the two-state
counterexample named above;
Walsh and Young (2024) find many numerical examples, each with at least one negative-return equilibrium; the
numerical example of Acikgoz (2018) shows, as reported by Walsh and Young, two crossings at positive net returns
together with a likely third one at a negative return. The paper has a section on its limits, and its last section
lists which statements are proved, which are certified by interval arithmetic and which are only computed.

## How to run

Python 3.11.0 with mpmath (1.3.0) and NumPy (2.4.2); see `requirements.txt`. From any folder:

    python3 -I code/certify_examples.py
    python3 -I code/solve_household.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) The first prints the certificate
of Theorem 2 and Table 1 (about two minutes; saved as `results/certify_examples.out`); the second solves the
household problem of the three-state example at 39 interest rates and prints the curve of Figure 1 (eight to fifteen
minutes; saved as `results/solve_household.out`). `code/README.md` gives details. To rebuild the paper:
`pdflatex aiyagari_positive_multiplicity.tex`, three times, in `paper/`; the figure is drawn with pgfplots from
`paper/supply.dat` (the columns r and (r+delta)A(r) of `results/solve_household.out`), and the reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the
problem, directed the work at each stage, decided which results to pursue and set the standards of verification.
Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the
computations and to draft the text. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Multiple Stationary Equilibria with Positive Interest Rates in the Aiyagari Model.* Version 1.1, 26 December 2026. https://doi.org/10.5281/zenodo.25306843 (all versions); https://github.com/tatashbar/aiyagari-positive-return-multiplicity.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
