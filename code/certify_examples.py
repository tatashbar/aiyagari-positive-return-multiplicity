"""Rigorous certificate for the explicit examples of the paper.

For each example the program checks, in outward-rounded interval arithmetic
(mpmath.iv) on exact rational inputs, the inequalities behind Theorem 2 of the paper:

  (a) the nonpositive strip:   (r+delta) A(r) <= strip bound < M_lo     for -delta < r <= 0,
  (b) each hedged rate r_h:     (r_h+delta) A(r_h) <= hedge cap < M_lo,
  (c) each sample rate s:       (s+delta) A(s) >= path lower bound > M_hi,
  (d) condition (3) of Proposition 1(b) at each hedged rate.

Stationary distributions of the perturbed chain are computed exactly with
fractions. No household problem is solved: every bound is an inequality that
holds for the true optimal policy and the true stationary distribution.

Usage:  python3 certify_examples.py            (prints the certificate)
"""
from fractions import Fraction as Fr
from itertools import product
import mpmath
from mpmath import iv

iv.prec = 400


def I(x):
    """Interval enclosing a Fraction or int."""
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    return iv.mpf(x)


def stationary(P):
    """Exact stationary distribution of an irreducible stochastic matrix (Fractions)."""
    n = len(P)
    # Solve pi (P - I) = 0, sum pi = 1 by Gaussian elimination on the transpose.
    A = [[P[i][j] - (1 if i == j else 0) for i in range(n)] for j in range(n)]
    A[-1] = [Fr(1)] * n
    b = [Fr(0)] * (n - 1) + [Fr(1)]
    M = [row[:] + [bb] for row, bb in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [v / piv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b2 for a, b2 in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def solve(A, b):
    n = len(A)
    M = [row[:] + [bb] for row, bb in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [v / piv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b2 for a, b2 in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def sparse_chain(n, q):
    P = [[Fr(0)] * n for _ in range(n)]
    P[0][0] = q
    P[0][1] = 1 - q
    for j in range(1, n):
        P[j][(j + 1) % n] = Fr(1)
    return P


def perturb(P0, eps):
    n = len(P0)
    return [[(1 - eps) * P0[i][j] + eps / n for j in range(n)] for i in range(n)]


def next_state(n, st, choice):
    if st == 0:
        return 0 if choice == "stay" else 1
    return (st + 1) % n


def path_bound(y, P, R, beta, gam, start, choice, t):
    """Return intervals (Y, Phi) for the length-t path from `start` that, at
    state 0, always stays ('stay') or always moves on ('cycle').
    Proposition 2: c_start(a) <= (a + Y)/Phi for every a >= 0."""
    n = len(y)
    Rinv = 1 / I(R)
    disc = Rinv          # R^{-1-s}
    prod = iv.mpf(1)     # prod_{u<s} theta_u
    Y = iv.mpf(0)
    Phi = iv.mpf(0)
    st = start
    bR = I(beta) * I(R)
    for s in range(t):
        Y += disc * I(y[st])
        Phi += disc * prod
        nx = next_state(n, st, choice)
        prod = prod * iv.exp(iv.log(bR * I(P[st][nx])) / gam)
        disc = disc * Rinv
        st = nx
    return Y, Phi


def lower_bound_A(y, P, pi, L, r, beta, gam, t):
    """Corollary 1: A(r) >= (L - sum pi_j Y_j/Phi_j) / (1/Phi_min - r)."""
    n = len(y)
    R = 1 + r
    per = [[path_bound(y, P, R, beta, gam, j, ch, t) for ch in ("stay", "cycle")] for j in range(n)]
    best = None
    labels = list(product(*[("stay", "cycle")] * n))
    for lab, combo in zip(labels, product(*per)):
        # lower end of the smallest Phi: a valid lower bound for Phi_min
        phimin = combo[0][1].a
        for c in combo[1:]:
            if (c[1].a < phimin) is True:
                phimin = c[1].a
        phimin = iv.mpf(phimin)
        num = I(L) - sum((I(pi[j]) * combo[j][0] / combo[j][1] for j in range(n)), iv.mpf(0))
        den = 1 / phimin - I(r)
        assert lt(iv.mpf(0), den)
        val = num / den
        if best is None or (val.a > best.a) is True:
            best = val
            best_lab = lab
    return best, best_lab


def hedge_cap(y, P0, P, pi, r, beta, gam, eps_off, Tprime_extra):
    """Proposition 1(b). Returns (cap on A(r), log-margin of condition (C))."""
    n = len(y)
    R = 1 + r
    H = solve([[(R if i == j else 0) - P0[i][j] for j in range(n)] for i in range(n)], list(y))
    # check the hedge exactly: successors of each row share H
    for j in range(n):
        vals = {H[i] for i in range(n) if P0[j][i] != 0}
        assert len(vals) == 1, "rate is not hedged"
    T = max(H)
    Delta = max(H) - min(H)
    d = min(y)
    piH = sum(pi[i] * H[i] for i in range(n))
    Tp = T + Tprime_extra
    bR = I(beta) * I(R)
    gp = iv.exp(iv.log((1 + bR) / 2) / gam)      # g'^gamma = (1+beta R)/2
    kp = I(R) - gp
    rT = I(r) * I(Tp)
    KA = rT / (gp * rT - kp * I(Delta))
    assert lt(iv.mpf(0), gp * rT - kp * I(Delta))
    KB = (rT + kp * I(Delta) / gp) / I(d)
    K = iv.mpf(KA.b) if (KA.b > KB.b) is True else iv.mpf(KB.b)
    # condition (C): beta R eps K^gamma <= 1 - beta R g'^{-gamma} = (1-beta R)/(1+beta R)
    lhs = iv.log(bR) + iv.log(I(eps_off)) + gam * iv.log(K)
    rhs = iv.log((1 - bR) / (1 + bR))
    margin = rhs - lhs
    cap = I(Tp) - I(piH) + I(eps_off) * I(Delta) / (1 - gp)
    return cap, margin, dict(H=H, T=T, Delta=Delta, Tp=Tp)


def strip_bound(y, beta, gam, delta_hi):
    """Lemma 3(b): for -delta < r <= 0, (r+delta)A(r) <= delta * sbar * D/(1-g)."""
    D = max(y)
    sbar = iv.exp((iv.log(I(beta)) + (1 - gam) * iv.log(1 - I(delta_hi))) / gam)
    assert lt(sbar, iv.mpf(1))
    g = iv.exp(iv.log(I(beta)) / gam)
    return I(delta_hi) * sbar * I(D) / (1 - g)


def fmt(x, k=6):
    from mpmath.libmp import to_str
    return f"[{to_str(x._mpi_[0], k)}, {to_str(x._mpi_[1], k)}]"


def lt(x, y):
    """True only if every point of interval x is below every point of y."""
    return (x < y) is True


def certify(name, y, q, beta, gam, eps_exp, hedges, samples, delta_lo, delta_hi, M_lo, M_hi, Textra, t):
    print("=" * 72)
    print(name)
    n = len(y)
    eps = Fr(1, 10**eps_exp)
    P0 = sparse_chain(n, q)
    P = perturb(P0, eps)
    pi = stationary(P)
    L = sum(p * w for p, w in zip(pi, y))
    eps_off = eps * Fr(n - 1, n)       # largest off-support mass of a row
    print(f"wages y = {[str(v) for v in y]}, q = {q}, beta = {beta}, gamma = {gam}")
    print(f"perturbation eps = 10^-{eps_exp}; L = {fmt(I(L), 10)}")
    print(f"delta in [{delta_lo}, {delta_hi}], target M = alpha L/(1-alpha) in [{M_lo}, {M_hi}]")
    ok = True
    sb = strip_bound(y, beta, gam, delta_hi)
    print(f"(a) nonpositive strip: (r+delta)A(r) <= {fmt(sb)}  < M_lo: {lt(sb, I(M_lo))}")
    ok &= lt(sb, I(M_lo))
    for rh in hedges:
        cap, margin, info = hedge_cap(y, P0, P, pi, rh, beta, gam, eps_off, Textra)
        prod = (I(rh) + I(delta_hi)) * cap
        print(f"(b) hedged r = {rh}: H = {[str(h) for h in info['H']]}; T = {float(info['T']):.6f}, Delta = {float(info['Delta']):.6f}, "
              f"T' = {float(info['Tp']):.6f}; A <= {fmt(cap)}; (r+delta)A <= {fmt(prod)} < M_lo: {lt(prod, I(M_lo))}; "
              f"condition (C) log-margin {fmt(margin, 4)} > 0: {lt(iv.mpf(0), margin)}")
        ok &= lt(prod, I(M_lo)) and lt(iv.mpf(0), margin)
    for s in samples:
        lb, lab = lower_bound_A(y, P, pi, L, s, beta, gam, t)
        prod = (I(s) + I(delta_lo)) * lb
        print(f"(c) sample r = {s}: paths by start state {lab}; A >= {fmt(lb)}; (r+delta)A >= {fmt(prod)} > M_hi: {lt(I(M_hi), prod)}")
        ok &= lt(I(M_hi), prod)
    a_lo = I(M_lo) / (I(L) + I(M_lo))
    a_hi = I(M_hi) / (I(L) + I(M_hi))
    print(f"capital share alpha = M/(L+M) ranges over {fmt(a_lo)} to {fmt(a_hi)}")
    print(f"CERTIFIED: {ok}  (at least {2 * n - 3} positive-return equilibria, none with r <= 0)")
    return ok


if __name__ == "__main__":
    all_ok = True
    # Example 1: three wages, gamma = 200.
    all_ok &= certify(
        "Example 1 (three wage states)",
        y=[Fr(1), Fr(31, 20), Fr(37, 400)], q=Fr(1, 2), beta=Fr(1, 2), gam=200,
        eps_exp=240, hedges=[Fr(13, 20)], samples=[Fr(143, 400), Fr(9, 10)],
        delta_lo=Fr(1, 5000), delta_hi=Fr(1, 4000), M_lo=Fr(13, 100), M_hi=Fr(7, 50),
        Textra=Fr(0), t=3000)
    # Example 2: four wages, gamma = 10^4.
    all_ok &= certify(
        "Example 2 (four wage states)",
        y=[Fr(31, 10), Fr(41, 10), Fr(1, 10), Fr(531, 100)], q=Fr(1, 2), beta=Fr(1, 2), gam=10**4,
        eps_exp=18000, hedges=[Fr(3, 10), Fr(7, 10)], samples=[Fr(1, 10), Fr(1, 2), Fr(9, 10)],
        delta_lo=Fr(1, 10**7), delta_hi=Fr(1, 10**6), M_lo=Fr(1), M_hi=Fr(5),
        Textra=Fr(0), t=3000)
    print("=" * 72)
    print("ALL CERTIFIED:", all_ok)
