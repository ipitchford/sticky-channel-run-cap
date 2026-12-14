"""Independent numerical solver for capacity per unit cost of additive run channels.

Input run length x in {1,...,N} costs x symbols; the channel adds Z ~ pi on {0,...,m}.
Capacity (nats per input symbol) C_N = sup_P [a + I(P)] / E_P X, a = log(q-1).

Method: Dinkelbach outer iteration on c, inner Blahut-Arimoto with cost for
F(c) = sup_P [I(P) - c E X], with a dual upper bound max_x [D(W_x||Q) - c x]
for every iterate (so each F(c) is sandwiched).  Floating point only: this is an
exploration / cross-check tool, not a certificate.
"""
import numpy as np


def channel(N, pi):
    pi = np.asarray(pi, dtype=float)
    m = len(pi) - 1
    W = np.zeros((N, N + m))
    for i in range(N):
        W[i, i:i + m + 1] = pi
    return W


def row_div(W, Q):
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(W > 0, W * (np.log(W) - np.log(Q)), 0.0)
    return t.sum(axis=1)


def F_of_c(W, cost, c, P0=None, iters=200000, tol=1e-13):
    n = W.shape[0]
    P = np.full(n, 1.0 / n) if P0 is None else P0.copy()
    lo, up = -np.inf, np.inf
    for k in range(iters):
        Q = P @ W
        D = row_div(W, Q)
        g = D - c * cost
        lo = float(P @ g)              # I(P) - c E X  (exact for this P)
        up = float(g.max())            # dual bound for any Q
        if up - lo < tol:
            break
        P = P * np.exp(g - g.max())
        P /= P.sum()
    return lo, up, P


def capacity(N, pi, q=2, iters=200000, tol=1e-13):
    """Return (C_lower, C_upper, P) in nats per input symbol."""
    W = channel(N, pi)
    cost = np.arange(1, N + 1, dtype=float)
    a = np.log(q - 1) if q > 2 else 0.0
    c = 0.5
    P = None
    for _ in range(60):
        lo, up, P = F_of_c(W, cost, c, P, iters, tol)
        Q = P @ W
        I = float(P @ row_div(W, Q))
        c_new = (a + I) / float(P @ cost)
        if abs(c_new - c) < 1e-15:
            c = c_new
            break
        c = c_new
    # sandwich: rate of P is a lower bound; max_x (a + D(W_x||Q))/x is an upper bound
    Q = P @ W
    D = row_div(W, Q)
    # I(P) = sum_x P_x D(W_x||Q_P) exactly, so this is the rate of P
    lower = (a + float(P @ D)) / float(P @ cost)
    upper = float(np.max((a + D) / cost))
    return lower, upper, P


if __name__ == "__main__":
    print("smoke test: p, N, lower and upper bound (bits), optimal input")
    for p in (0.25, 0.45, 0.55, 0.75):
        for N in (2, 3, 4, 8):
            lo, up, P = capacity(N, [1 - p, p])
            print(p, N, f"{lo / np.log(2):.10f}", f"{up / np.log(2):.10f}", np.round(P, 6))
