"""Numerical solution of the household problem and of the stationary mean A(r).

This program is an illustration and a consistency check; it is NOT part of the
proofs. It solves the income fluctuation problem with CRRA utility and a zero
borrowing limit by the endogenous grid method (time iteration on the Euler
equation, computed in logarithms so that curvature 200 causes no overflow),
then computes the stationary distribution on an asset grid by the lottery
(Young) method and reports mean assets at wage one, A(r).

Usage:  python3 solve_household.py [example]      example = 1 (default) or 2
Outputs a table of r, A(r), (r+delta)A(r) to standard output.
"""
import sys
import numpy as np


def sparse_chain(n, q):
    P = np.zeros((n, n))
    P[0, 0] = q
    P[0, 1] = 1 - q
    for j in range(1, n):
        P[j, (j + 1) % n] = 1.0
    return P


def stationary(P):
    n = len(P)
    A = np.vstack([P.T - np.eye(n), np.ones(n)])
    b = np.zeros(n + 1)
    b[-1] = 1
    return np.linalg.lstsq(A, b, rcond=None)[0]


def solve_policy(y, P, R, beta, gam, bgrid, tol=1e-12, maxit=200000):
    """Time iteration with endogenous grid. Returns, for each state, the
    endogenous cash-on-hand grid and consumption on it (with a constrained
    segment c = x below the first point)."""
    n = len(y)
    # initial guess: consume cash on hand (one-period problem);
    # represent policy by (x_nodes[j], c_nodes[j]); start with c(x)=x
    x_nodes = [np.concatenate([[1e-12], R * bgrid + y[j] + 1.0]) for j in range(n)]
    c_nodes = [x.copy() for x in x_nodes]
    logbR = np.log(beta * R)
    with np.errstate(divide="ignore"):
        logP = np.where(P > 0, np.log(np.where(P > 0, P, 1)), -np.inf)
    for it in range(maxit):
        # consumption next period at x' = R b + y_i
        logc = np.empty((n, len(bgrid)))
        for i in range(n):
            xp = R * bgrid + y[i]
            ci = np.interp(xp, x_nodes[i], c_nodes[i])
            # linear extrapolation above the grid
            hi = xp > x_nodes[i][-1]
            if hi.any():
                slope = (c_nodes[i][-1] - c_nodes[i][-2]) / (x_nodes[i][-1] - x_nodes[i][-2])
                ci[hi] = c_nodes[i][-1] + slope * (xp[hi] - x_nodes[i][-1])
            logc[i] = np.log(ci)
        new_x, new_c = [], []
        for j in range(n):
            # log of beta R sum_i P_ji c_i^{-gam}, by log-sum-exp
            terms = logP[j][:, None] - gam * logc
            m = terms.max(axis=0)
            lse = m + np.log(np.exp(terms - m).sum(axis=0))
            lc = -(logbR + lse) / gam
            c = np.exp(lc)
            x = c + bgrid
            # constrained segment: for x below x[0], consume x
            xs = np.concatenate([[1e-12], x])
            cs = np.concatenate([[1e-12], c])
            new_x.append(xs)
            new_c.append(cs)
        diff = max(np.max(np.abs(np.interp(new_x[j], x_nodes[j], c_nodes[j]) - new_c[j])) for j in range(n))
        x_nodes, c_nodes = new_x, new_c
        if diff < tol:
            break
    return x_nodes, c_nodes, it


def stationary_mean(y, P, R, x_nodes, c_nodes, agrid, iters=400000, tol=1e-13):
    n = len(y)
    na = len(agrid)
    # next assets a' = x - c(x), x = R a + y_j
    idx = []
    wts = []
    for j in range(n):
        x = R * agrid + y[j]
        c = np.interp(x, x_nodes[j], c_nodes[j])
        hi = x > x_nodes[j][-1]
        if hi.any():
            slope = (c_nodes[j][-1] - c_nodes[j][-2]) / (x_nodes[j][-1] - x_nodes[j][-2])
            c[hi] = c_nodes[j][-1] + slope * (x[hi] - x_nodes[j][-1])
        ap = np.clip(x - c, agrid[0], agrid[-1])
        k = np.clip(np.searchsorted(agrid, ap) - 1, 0, na - 2)
        w = (ap - agrid[k]) / (agrid[k + 1] - agrid[k])
        idx.append(k)
        wts.append(w)
    mu = np.zeros((n, na))
    pi = stationary(P)
    mu[:, 0] = pi
    for it in range(iters):
        new = np.zeros_like(mu)
        for j in range(n):
            lo = np.bincount(idx[j], weights=mu[j] * (1 - wts[j]), minlength=na)
            up = np.bincount(idx[j] + 1, weights=mu[j] * wts[j], minlength=na)
            mass = lo + up
            for i in range(n):
                if P[j, i] > 0:
                    new[i] += P[j, i] * mass
        if np.abs(new - mu).sum() < tol:
            mu = new
            break
        mu = new
    return float((mu.sum(axis=0) * agrid).sum()), it


def run(example):
    if example == 1:
        y = np.array([1.0, 31 / 20, 37 / 400])
        beta, gam, delta = 0.5, 200.0, 1 / 4000
        rates = [k / 40 for k in range(1, 39)] + [143 / 400, 13 / 20]
        rates = sorted(set(rates))
        amax = 40.0
    else:
        raise SystemExit("only example 1 of the paper is solved numerically")
    n = len(y)
    P = sparse_chain(n, 0.5)
    bgrid = np.concatenate([np.linspace(0, 1, 400, endpoint=False), np.geomspace(1, amax, 1200)])
    agrid = np.concatenate([np.linspace(0, 2, 2000, endpoint=False), np.linspace(2, amax, 3000)])
    print(f"example {example}: y = {y}, beta = {beta}, gamma = {gam}, sparse chain (eps = 0)")
    print(f"{'r':>8} {'A(r)':>12} {'(r+delta)A':>12} {'policy its':>10} {'dist its':>9}")
    for r in rates:
        R = 1 + r
        xn, cn, it1 = solve_policy(y, P, R, beta, gam, bgrid)
        A, it2 = stationary_mean(y, P, R, xn, cn, agrid)
        print(f"{r:8.4f} {A:12.6f} {(r + delta) * A:12.6f} {it1:10d} {it2:9d}")


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
