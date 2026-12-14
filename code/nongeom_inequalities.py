"""Interval-arithmetic (Arb, via python-flint) check of every numerical inequality
used in the proof of the theorem that an increasing truncated geometric noise law
is never least favourable (Section 7 of the manuscript).

Each H-dependent inequality is checked on a cover of its H-interval by closed
subintervals; Arb evaluates the expression on the whole subinterval, so the check
is rigorous (no sampling gap).
"""
import sys
from flint import arb, ctx

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions carry the proof")
ctx.prec = 120


def iv(a, b):
    """Arb ball containing [a, b] for rationals a < b given as (num, den)."""
    lo = arb(a[0]) / a[1]
    hi = arb(b[0]) / b[1]
    return arb.union(lo, hi)


def cover(a, b, n):
    """n closed pieces covering [a/den, b/den]."""
    for k in range(n):
        yield iv((a * n + k * (b - a), n), (a * n + (k + 1) * (b - a), n))


checks = []


def check(name, cond):
    assert cond, name
    checks.append(name)


one = arb(1)
# (i) L*c0 > 1.14 for every L >= 3, where e^{-c0} + e^{-c0 L} = 1. Equivalent to
# e^{-1.14/L} + e^{-1.14} > 1; the left side increases in L, so L = 3 suffices.
check("(i) e^(-0.38)+e^(-1.14) > 1", (arb("-0.38").exp() + arb("-1.14").exp()) > 1)
# (ii) for H >= 0.8: 0.2 H^2 + 1.74 H - 1.38 > 0 (increasing in H >= 0)
H = arb("0.8")
check("(ii) 0.2H^2+1.74H-1.38>0 at H=0.8", 0.2 * H * H + 1.74 * H - 1.38 > 0)
# and the algebra (1.14+H)(H+3)/(H^2+3H+6) > 0.8 <=> that quadratic > 0: check on [0.8, 40]
for J in cover(4, 200, 4000):  # H in [0.8, 40] in units of 1/5
    Hj = J / 5
    check_val = (1.14 + Hj) * (Hj + 3) / (Hj * Hj + 3 * Hj + 6)
    assert check_val > arb("0.8"), ("(ii) ratio", Hj)
checks.append("(ii') (1.14+H)(H+3)/(H^2+3H+6) > 0.8 on [0.8,40]")
# for H > 40 the ratio is >= (1.14+H)/(H+3)*... : (1.14+H)(H+3) - 0.8(H^2+3H+6) = 0.2H^2+1.74H-1.38 > 0
# (iii) e^{-0.8} / (1 - e^{-1.94}) < 0.525  (tight: 0.52473)
v = arb("-0.8").exp() / (1 - arb("-1.94").exp())
check("(iii) e^-0.8/(1-e^-1.94) < 0.525", v < arb("0.525"))
# (iv) 0.525 < 1/(1+sqrt(T)) for T = e^{-H}, H >= 0.8: worst case H = 0.8
check("(iv) 0.525 < 1/(1+e^-0.4)", arb("0.525") < 1 / (1 + arb("-0.4").exp()))
# (v) f(H) = 1 - 1/H + 1/(e^H - 1) < 0.57 at H = 0.8 (f increasing on (0, 0.8])
H = arb("0.8")
check("(v) f(0.8) < 0.57", 1 - 1 / H + 1 / (H.exp() - 1) < arb("0.57"))
# (vi) 2 sinh(H/2) <= 1.03 H on (0, 0.8]: sinh(x)/x increasing, check at 0.8
check("(vi) 2 sinh(0.4) <= 1.03*0.8", 2 * arb("0.4").sinh() <= arb("1.03") * arb("0.8"))
# (vii) 0.57*1.03 <= 0.61
check("(vii) 0.57*1.03 <= 0.61", arb("0.57") * arb("1.03") <= arb("0.61"))
# (viii) U = e^{-B} < 1/3 since B >= 1.14
check("(viii) e^-1.14 < 1/3", arb("-1.14").exp() < one / 3)
# (ix) on H in (0, 0.8]: z(H) = exp[-(1.14+H)(1-0.61H)] < 0.4 and < 1/(1+e^{-H/2}+e^{-H})
for Hj in cover(0, 4, 4000):  # [0, 0.8] in units of 1/5
    Hh = Hj / 5
    z = (-(1.14 + Hh) * (1 - 0.61 * Hh)).exp()
    assert z < arb("0.4"), ("(ix) z<0.4", Hh)
    T = (-Hh).exp()
    assert z < 1 / (1 + T.sqrt() + T), ("(ix) z<1/(1+sqrtT+T)", Hh)
checks.append("(ix) z(H) < min(0.4, 1/(1+sqrt T+T)) on [0,0.8] (rigorous cover)")
# (x) consequences: z<0.4 gives z/(1-z) < 2/3; and (1-z)/(1-zT) > sqrt(T)
for Hj in cover(0, 4, 4000):
    Hh = Hj / 5
    z = (-(1.14 + Hh) * (1 - 0.61 * Hh)).exp()
    T = (-Hh).exp()
    assert z / (1 - z) < arb(2) / 3
    if Hh.upper() <= arb("0.1"):
        # near H = 0 both sides tend to 1.  With s = sqrt T, the claim is
        # f(s) = 1 - z - s + z s^3 > 0 for 0 < s < 1; f(1) = 0 and f'(s) = 3 z s^2 - 1 < 0
        # on [0,1] when z < 1/3, so f(s) > 0.  Verify z < 1/3 rigorously here.
        assert z < arb(1) / 3, Hh
    else:
        assert (1 - z) / (1 - z * T) > T.sqrt(), Hh
checks.append("(x) z/(1-z) < 2/3 and (1-z)/(1-zT) > sqrt T on (0,0.8] (z<1/3 on (0,0.1])")
# (xi) at the large-H branch: m(0) < 0.525 < 1/(1+sqrt T) also gives E T^K > sqrt T via
# 1 - T^k <= k(1-T): E T^K >= 1 - m(0)(1-T) > sqrt T  <=> m(0) < 1/(1+sqrt T). Covered by (iv).
# (xii) U <= e^{-1.14} < 1/3 (check (viii)) implies (1-U)/(1-UT) > sqrt T for 0 < T < 1:
# with s = sqrt T, f(s) = 1 - U - s + U s^3 satisfies f(1) = 0 and f'(s) = 3 U s^2 - 1 < 0 on [0,1],
# hence f(s) > 0 on [0,1).  This is analytic given (viii); nothing further to compute.
checks.append("(xii) follows analytically from (viii)")

for c in checks:
    print("ok", c)
print("all", len(checks), "inequalities verified")
