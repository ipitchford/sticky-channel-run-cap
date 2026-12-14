"""Certified bounds (Arb ball arithmetic) for the least favourable addition law with
maximum addition m = 2 and mean 10/7, compared with the truncated geometric law (1,2,4)/7.

Indexing: run length i+1 (i >= 0) is received as length i+1+Z, Z in {0,1,2}.
Rates are per input symbol; printed in bits.
  upper bound for C(pi):   max_{i<N} D(W_i || y)/(i+1)  -  log(1 - e^{-a N}),  a = lower bound
  lower bound for C(pi):   I_pi(x)/l(x) for the rational input x
  lower bound for min over all laws p with the same mean:  min_p p.g / l(x),
      g_j = log pi_j - sum_i x_i log y_{i+j}   (I_p(x) >= p.g by convexity in the channel)
The input x and the near-minimising law are found numerically; any positive choice gives
valid bounds, so the solver needs no convergence guarantee.
"""
import os
import sys
from fractions import Fraction as Fr
import numpy as np
from flint import arb, ctx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ba_solver import capacity

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions carry the proof")
ctx.prec = 256
LN2 = arb(2).log()
MU = Fr(10, 7)
NCAP = 90


def dn(v, d=10):
    """Round a float down to d decimals (for printing lower bounds)."""
    import math
    return f"{math.floor(v * 10**d) / 10**d:.{d}f}"


def up_(v, d=10):
    """Round a float up to d decimals (for printing upper bounds)."""
    import math
    return f"{math.ceil(v * 10**d) / 10**d:.{d}f}"


def A(fr):
    return arb(fr.numerator) / fr.denominator


def law(t):
    """addition law (pi0, pi1, pi2) with pi2 = t and mean 10/7"""
    return [t - Fr(3, 7), MU - 2 * t, t]


def rational_vec(v, den=10**30):
    w = [Fr(max(int(round(float(x) * den)), 1), den) for x in v]
    s = sum(w)
    return [x / s for x in w]


def bounds(pi, x):
    N = len(x)
    m = len(pi) - 1
    y = [Fr(0)] * (N + m)
    for i in range(N):
        for j in range(m + 1):
            y[i + j] += x[i] * pi[j]
    logy = [A(v).log() for v in y]
    logpi = [A(v).log() for v in pi]
    ell = sum((i + 1) * x[i] for i in range(N))
    D = [sum(A(pi[j]) * (logpi[j] - logy[i + j]) for j in range(m + 1)) for i in range(N)]
    rate = sum(A(x[i]) * D[i] for i in range(N)) / A(ell)          # I_pi(x)/l(x)
    upper_N = None
    for i in range(N):
        v = D[i] / (i + 1)
        upper_N = v if upper_N is None or v.upper() > upper_N.upper() else upper_N
    a = rate.lower()
    tail = -(1 - (-(a * N)).exp()).log()
    upper = upper_N + tail
    g = [logpi[j] - sum(A(x[i]) * logy[i + j] for i in range(N)) for j in range(m + 1)]
    # consistency: pi.g = I_pi(x)
    assert abs(float(sum(A(pi[j]) * g[j] for j in range(m + 1)) / A(ell) - rate)) < 1e-40
    # vertices of {p on {0,1,2}: sum 1, mean 10/7}: supports {0,2} and {1,2}
    verts = [[Fr(2, 7), Fr(0), Fr(5, 7)], [Fr(0), Fr(4, 7), Fr(3, 7)]]
    lower_min = None
    for vtx in verts:
        val = sum(A(vtx[j]) * g[j] for j in range(m + 1)) / A(ell)
        lower_min = val if lower_min is None or val.lower() < lower_min.lower() else lower_min
    return rate, upper, lower_min


def golden(f, a, b, n=80):
    gr = (5 ** 0.5 - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(n):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    return (a + b) / 2


if __name__ == "__main__":
    def cap_of_t(t):
        pi = [t - 3 / 7, 10 / 7 - 2 * t, t]
        lo, up, _ = capacity(NCAP, pi)
        return 0.5 * (lo + up)
    tstar = golden(cap_of_t, 3 / 7 + 1e-9, 5 / 7 - 1e-9)
    t_rat = Fr(round(tstar * 10**15), 10**15)
    results = {}
    for name, pi in (("geometric (1,2,4)/7", [Fr(1, 7), Fr(2, 7), Fr(4, 7)]),
                     ("near-minimiser", law(t_rat))):
        assert sum(pi) == 1 and sum(j * pi[j] for j in range(3)) == MU and min(pi) > 0
        _, _, P = capacity(NCAP, [float(v) for v in pi])
        x = rational_vec(P)
        rate, upper, lower_min = bounds(pi, x)
        results[name] = (rate, upper, lower_min)
        print(f"{name}: law ~ {[round(float(v), 6) for v in pi]}")
        print(f"   C(pi) in [{dn(float((rate / LN2).lower()))}, {up_(float((upper / LN2).upper()))}] bits")
        if name == "near-minimiser":
            print(f"   min over all laws with mean 10/7 >= {dn(float((lower_min / LN2).lower()))} bits")
    geo_lo = results["geometric (1,2,4)/7"][0]
    nm_up = results["near-minimiser"][1]
    nm_lowmin = results["near-minimiser"][2]
    assert nm_up.upper() < geo_lo.lower(), "no separation"
    print(f"separation: geometric lower - minimum upper > {float(((geo_lo - nm_up) / LN2).lower()):.2e} bits")
    print(f"width of certified interval for the minimum: {float(((nm_up - nm_lowmin) / LN2).upper()):.2e} bits")
    g_lo, g_up = (geo_lo / LN2).lower(), (results["geometric (1,2,4)/7"][1] / LN2).upper()
    rows = [f"geometric $(1,2,4)/7$ & {dn(float(g_lo))} & {up_(float(g_up))} \\\\",
            f"near-minimiser (rational) & {dn(float((results['near-minimiser'][0] / LN2).lower()))} & "
            f"{up_(float((nm_up / LN2).upper()))} \\\\",
            f"minimum over all laws & {dn(float((nm_lowmin / LN2).lower()))} & {up_(float((nm_up / LN2).upper()))} \\\\"]
    import os
    with open(os.path.join(os.getcwd(), "tab_lf.tex"), "w") as fh:
        fh.write("\n".join(rows) + "\n")
    print("wrote tab_lf.tex")
    print("certificate OK")
