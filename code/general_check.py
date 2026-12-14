"""Test the support classification (Theorem 4.1) for truncated geometric noise
pi_a proportional to delta^a, a = 0..L-1, against the independent BA solver.

Indexing: X = i means a run of length i+1, 0 <= i < N.
Check: solve the capacity problem restricted to the predicted support S, then evaluate the
dual (certificate) bound over ALL inputs at the resulting output law.  If the prediction is
right, every unused input satisfies D(W_i||Q) <= c (i+1) and the two numbers agree; we also
require every input in S to receive positive mass.
"""
import os
import sys
import math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ba_solver import capacity, channel, row_div, F_of_c

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions are the checks")


def predicted_support(N, L, delta, c):
    t = 1 / delta
    u = math.exp(-c) * t
    M = N + L - 1
    if delta > 1 or u > 1:
        return set(range(N)), "all"
    K, s = divmod(M, L)
    if s == 0:
        return set(i for i in range(N) if i % L == 0), "lattice"
    A1 = range(0, s)
    A2 = range(s, L)
    H1 = sum(delta ** a for a in A1)
    H2 = sum(delta ** a for a in A2)
    mu1 = sum(a * delta ** a for a in A1) / H1
    mu2 = sum(a * delta ** a for a in A2) / H2
    gam = H1 / H2
    alpha = u ** (mu2 - mu1)
    d = -math.log(alpha) / (1 + gam)
    U = u ** L
    T = t ** L

    def G(J, b):
        return (sum(U ** k * math.exp(-b * T ** k) for k in range(J + 1))
                - alpha * sum(U ** k * math.exp(gam * b * T ** k) for k in range(J)))

    J = max(j for j in range(1, K + 1) if G(j, d) > 0)
    a0 = (K - J) * L
    S = set(k * L for k in range(K - J))
    for k in range(J + 1):
        for off in (0, s):
            x = a0 + k * L + off
            if x < N and not (off == s and k >= J):
                S.add(x)
    return S, f"two-group J={J} K={K} s={s}"


def restricted(N, pi, S):
    W = channel(N, pi)
    cost = np.arange(1, N + 1, dtype=float)
    idx = sorted(S)
    Ws, cs = W[idx], cost[idx]
    c, P = 0.5, None
    for _ in range(80):
        lo, up, P = F_of_c(Ws, cs, c, P, 50000, 1e-14)
        Q = P @ Ws
        c_new = float(P @ row_div(Ws, Q)) / float(P @ cs)
        if abs(c_new - c) < 1e-15:
            c = c_new
            break
        c = c_new
    Q = P @ Ws
    lower = float(P @ row_div(Ws, Q)) / float(P @ cs)
    upper = float(np.max(row_div(W, Q) / cost))
    return lower, upper, P


if __name__ == "__main__":
    n, worst, minmass = 0, 0.0, 1.0
    for L in (2, 3, 4):
        for delta in (0.2, 0.35, 0.5, 0.7, 0.85, 1.0, 1.3, 2.0):
            for N in range(2, 14):
                pi = np.array([delta ** a for a in range(L)])
                pi /= pi.sum()
                lo, up, _ = capacity(N, pi, iters=3000, tol=1e-10)
                S, kind = predicted_support(N, L, delta, 0.5 * (lo + up))
                rl, ru, P = restricted(N, pi, S)
                gap = ru - rl
                assert gap < 1e-8, (L, delta, N, kind, sorted(S), gap)
                worst = max(worst, gap)
                minmass = min(minmass, float(P.min()))
                n += 1
    assert worst < 1e-12 and minmass > 1e-4, (worst, minmass)
    print(f"cases {n} (L = 2,3,4; 8 values of delta; N = 2..13): the predicted support is optimal "
          f"in every case; certificate gap below 1e-12 nats; every input on the predicted support "
          f"has mass above 1e-4")
