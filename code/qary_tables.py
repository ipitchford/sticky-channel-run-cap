"""Extension to alphabets of size A >= 2 (A = 4 for DNA): capped capacities.

The finite-cap support rule for Bernoulli extensions (Theorem 4 / Corollary 5 of the
manuscript) is applied with normalisation (A-1) * sum(output weights) = 1 and compared
with the independent Blahut-Arimoto solver (which includes log(A-1) per run).
Prints a table of capacities in bits per input symbol.
"""
import math
import os
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ba_solver import capacity

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions are the checks")


def rule_mass(lam, p, N):
    """Total output weight of the rule's certificate at trial price lam (nats)."""
    u = 1 - p
    r = u / p
    H = -p * math.log(p) - u * math.log(u)
    w = r * math.exp(-lam)
    s = lambda j: (-r) ** j
    G = lambda y: math.exp(-lam * (y - p) - H)

    def F(L, b):
        tot = 0.0
        for j in range(L + 1):
            e = j * math.log(w) - b * s(j)  # log of |term|
            if e > 700:  # term overflows: its sign decides
                return math.inf if j % 2 == 0 else -math.inf
            tot += (-1) ** j * math.exp(e)
        return tot

    def root(L):
        # F(L, .) decreases strictly from +inf to -inf; bracket from 0 outward, then bisect
        f0 = F(L, 0.0)
        step = 1e-12
        if f0 > 0:
            lo, hi = 0.0, step
            while F(L, hi) > 0:
                lo, hi = hi, hi * 2
        else:
            lo, hi = -step, 0.0
            while F(L, lo) < 0:
                lo, hi = lo * 2, lo
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if F(L, mid) > 0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    B = -math.log(w) / (1 + r)
    if r <= 1 or w >= 1:
        blocks = [(1, N, root(N))]
    elif N % 2 == 1:
        blocks = [(l, 1, B) for l in range(1, N + 1, 2)]
    else:
        m = max(k for k in range(2, N + 1, 2) if F(k, B) > 0)
        blocks = [(l, 1, B) for l in range(1, N - m, 2)] + [(N - m + 1, m, root(m))]
    return sum(G(l + j) * math.exp(min(-b * s(j), 700)) for (l, L, b) in blocks for j in range(L + 1)), blocks


def rule_capacity(p, N, A):
    f = lambda lam: math.log((A - 1) * rule_mass(lam, p, N)[0])
    return brentq(f, 0.1, 2.0, xtol=1e-15, rtol=1e-15, maxiter=500)


if __name__ == "__main__":
    worst, wmax, n = 0.0, 0.0, 0
    for A in (2, 3, 4):
        for N in range(2, 13):
            for p in [k / 20 for k in range(1, 20)]:
                c_rule = rule_capacity(p, N, A)
                lo, up, _ = capacity(N, [1 - p, p], q=A, iters=20000, tol=1e-12)
                # lo is the rate of an explicit input and up a dual bound: C_N lies in [lo, up]
                assert lo - 1e-12 <= c_rule <= up + 1e-12, (A, N, p, c_rule, lo, up)
                worst = max(worst, abs(c_rule - 0.5 * (lo + up)))
                wmax = max(wmax, up - lo)
                n += 1
    assert wmax < 1e-11 and worst < 1e-11, (wmax, worst)
    print(f"rule vs solver: {n} cases (A = 2,3,4; N = 2..12; p = 0.05..0.95); rule value inside "
          f"the solver bracket in every case; every bracket narrower than 1e-11 nats")
    ln2 = math.log(2)
    NINF = 60
    ps = (0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9)
    tex = []
    for A in (2, 4):
        print(f"\nA={A}: capacity in bits per input symbol (N=inf: solver at cap {NINF})")
        print("       " + "  ".join(f"p={p:<4}" for p in ps))
        tex.append(f"\\midrule\n\\multicolumn{{8}}{{@{{}}l}}{{\\textit{{alphabet size $A={A}$}}}}\\\\")
        cinf = {}
        for p in ps:
            lo, up, _ = capacity(NINF, [1 - p, p], q=A, iters=20000, tol=1e-12)
            assert up - lo < 1e-9, (A, p, up - lo)
            cinf[p] = 0.5 * (lo + up)
        for N in (1, 2, 3, 4, 6, "inf"):
            if N == 1:
                row = [math.log(A - 1)] * len(ps)
            elif N == "inf":
                row = [cinf[p] for p in ps]
            else:
                row = [rule_capacity(p, N, A) for p in ps]
            print(f"N={str(N):<4} " + "  ".join(f"{v / ln2:.4f}" for v in row))
            label = "$\\infty$" if N == "inf" else str(N)
            tex.append(f"{label} & " + " & ".join(f"{v / ln2:.4f}" for v in row) + " \\\\")
        if A == 4:
            loss = [100 * (cinf[p] - rule_capacity(p, 3, A)) / cinf[p] for p in ps]
            print("loss at N=3 relative to no cap, percent: " + "  ".join(f"{v:.3f}" for v in loss))
            tex.append("loss at $N=3$ (\\%) & " + " & ".join(f"{v:.2f}" for v in loss) + " \\\\")
    with open(os.path.join(os.getcwd(), "tab_dna.tex"), "w") as fh:
        fh.write("\\begin{tabular}{@{}l" + "r" * len(ps) + "@{}}\n\\toprule\n")
        fh.write("cap $N$ & " + " & ".join(f"$p={p}$" for p in ps) + " \\\\\n")
        fh.write("\n".join(tex) + "\n\\bottomrule\n\\end{tabular}\n")
    print("wrote tab_dna.tex")
