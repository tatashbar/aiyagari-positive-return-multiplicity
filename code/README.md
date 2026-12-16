# Programs for "Multiple Stationary Equilibria with Positive Interest Rates in the Aiyagari Model"

Python 3.11.0 with mpmath 1.3.0 (`certify_examples.py`) and NumPy 2.4.2 (`solve_household.py`). Each program runs
from any folder in isolated mode (`python3 -I code/<name>.py`, or the full path to the program) and prints its
output; the saved outputs in `results/` are that printed output. No data are read and nothing is random, so every
run gives the same output (each program was run twice with identical output). Run times are wall times of one run
on a desktop computer.

Theorems, propositions, lemmas and corollaries are those of the paper (they are numbered separately).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `certify_examples.py` | 2 min | `results/certify_examples.out` | proof of Theorem 2 (both examples) and Table 1: for each example, the strip bound of Lemma 3(b) on nonpositive rates; at each hedged rate the exact hedge, condition (3) and the bound of Proposition 1(b); at each sample rate the floor of Corollary 1, with the path choice that gives it; the range of capital shares; a final line `ALL CERTIFIED: True` |
| `solve_household.py` | 8-15 min | `results/solve_household.out` | Figure 1 and the computed values quoted in Section 5 and Appendix B: mean assets A(r) and (r+delta)A(r), delta = 1/4000, at 39 rates for example (i) with the sparse chain; computed only, not used in any proof |

## Notes

- `certify_examples.py` computes stationary distributions and the vectors H exactly with `fractions.Fraction`, and
  everything else with the interval type of mpmath (`mpmath.iv`) at 400 bits, so every bound it prints encloses the
  exact value. An inequality is reported as true only if it holds for every point of the intervals. Paths are
  truncated at 3000 periods, which keeps the floor of Corollary 1 valid.
- `solve_household.py` uses floating point: time iteration with an endogenous grid of 1600 saving levels on
  [0, 40], the Euler equation in logarithms (log-sum-exp), and the stationary distribution by the lottery method on
  5000 asset points. Tolerances are 1e-12 (policy) and 1e-13 (distribution). The transitions of probability
  10^-240 are left out because they cannot be represented in floating point.
- `paper/supply.dat` holds the columns r and (r+delta)A(r) of `results/solve_household.out`.
