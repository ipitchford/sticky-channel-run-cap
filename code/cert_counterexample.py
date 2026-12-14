"""Rigorous ball-arithmetic certificate (python-flint / Arb) that the closed-form
value of Theorem 4.4 in Bouette et al. (arXiv:2608.01433v1, eq. (26)) exceeds the
capacity of the Bernoulli run channel with cap N, at eight (p, N) points where the
hypothesis of that theorem holds.  Writes tab_bpcr.tex (rows of Table 2 of the manuscript).

All quantities in bits per input symbol.
"""
import sys
from fractions import Fraction as Fr
from flint import arb, ctx

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions carry the proof")

ctx.prec = 200
LN2 = arb(2).log()


def A(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def log2(fr):
    return A(fr).log() / LN2


def capacity_bracket(p, N, P):
    """P: list of N positive Fractions summing to 1 (inputs 1..N)."""
    assert sum(P) == 1 and all(x > 0 for x in P)
    u = 1 - p
    Q = [Fr(0)] * (N + 2)
    for x in range(1, N + 1):
        Q[x] += u * P[x - 1]
        Q[x + 1] += p * P[x - 1]
    Hp = -(A(p) * log2(p) + A(u) * log2(u))
    D = []
    for x in range(1, N + 1):
        # D(W_x || Q) = -H(p) - u log Q_x - p log Q_{x+1}
        D.append(-Hp - A(u) * log2(Q[x]) - A(p) * log2(Q[x + 1]))
    mean = sum(Fr(x) * P[x - 1] for x in range(1, N + 1))
    lower = sum(A(P[x - 1]) * D[x - 1] for x in range(1, N + 1)) / A(mean)
    # rigorous upper bound: the ball whose upper endpoint is largest
    ub = None
    for x in range(1, N + 1):
        v = D[x - 1] / x
        ub = v if ub is None else (v if v.upper() > ub.upper() else ub)
    return lower, ub


def eq26(lam, p, tau):
    """Left side of eq. (26) of Bouette et al. at lam (bits), p, cap tau."""
    lam = A(lam)
    hp = -(A(p) * log2(p) + A(1 - p) * log2(1 - p))
    two = arb(2)
    return two ** (lam * A(p) - hp) * (1 - two ** (-lam * (tau + 1))) - two ** lam + 1


def eq26_root(p, tau, lo=Fr(1, 100), hi=Fr(99, 100), steps=60):
    flo = eq26(lo, p, tau)
    fhi = eq26(hi, p, tau)
    assert flo > 0 and fhi < 0, (flo, fhi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        mid = Fr(round(mid * 10**20), 10**20)
        fm = eq26(mid, p, tau)
        if fm > 0:
            lo = mid
        elif fm < 0:
            hi = mid
        else:
            raise ArithmeticError("ball contains zero; refine precision")
    return lo, hi


def rational(vals, den=10**15):
    P = [Fr(round(v * den), den) for v in vals]
    P[-1] = 1 - sum(P[:-1])
    return P


if __name__ == "__main__":
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from ba_solver import capacity
    cases = [(Fr(1, 4), 2), (Fr(1, 4), 3), (Fr(1, 4), 4), (Fr(1, 20), 2), (Fr(1, 5), 4),
             (Fr(1, 10), 5), (Fr(7, 20), 3), (Fr(3, 10), 7)]
    print("p      N  capacity (bits)                  eq.(26) root (bits)   excess >")
    rows = []
    for p, N in cases:
        _, _, Pf = capacity(N, [1 - float(p), float(p)])
        P = rational(list(Pf), 10**18)
        lo, up = capacity_bracket(p, N, P)
        rlo, rhi = eq26_root(p, N)
        # hypothesis of Theorem 4.4 of Bouette et al.: root < 1 and p <= 1/(2^root + 1)
        assert rhi < 1
        assert A(p) < 1 / (arb(2) ** A(rhi) + 1), (p, N)
        gap = A(rlo) - up
        assert gap > 0, "no separation"
        print(f"{float(p):<6} {N:<2} [{float(lo.lower()):.10f}, {float(up.upper()):.10f}]  "
              f"[{float(rlo):.10f}, {float(rhi):.10f}]  {float(gap.lower()):.3e}")
        width = max(float(up.upper()) - float(lo.lower()), float(rhi - rlo))
        assert width < 1e-12, width
        mant, ex = f"{float(gap.lower()):.3e}".split("e")
        rows.append(f"{float(p):g} & {N} & {float(lo.lower()):.10f} & {float(rhi):.10f} & "
                    f"$>{mant}\\times10^{{{int(ex)}}}$ \\\\")
    with open(os.path.join(os.getcwd(), "tab_bpcr.tex"), "w") as fh:
        fh.write("\n".join(rows) + "\n")
    print("all enclosure widths < 1e-12 bits; wrote tab_bpcr.tex")
    print("certificate OK: eq.(26) exceeds the capacity in every listed case")
