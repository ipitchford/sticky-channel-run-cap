"""Numerical checks of the unrestricted Bernoulli capacity formula and of the
statements about its shape, its expansions and the cost of a run-length cap.

Floating/multiprecision evaluation (mpmath, 30 digits) of closed forms, compared
with the independent Blahut-Arimoto solver in ba_solver.py.  Not a certificate.
Usage: python3 -I shape_checks.py > shape_checks.txt
"""
import os
import sys
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ba_solver import capacity
from qary_tables import rule_capacity

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions are the checks")
mp.mp.dps = 30
LN2 = mp.log(2)
PHI = (1 + mp.sqrt(5)) / 2


def bisect(f, lo, hi, n=110):
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def c_unrestricted(p, A=2):
    """Capacity in nats per input symbol, alphabet size A, Bernoulli(p) extension."""
    p = mp.mpf(p)
    k = mp.log(A - 1)
    if p in (0, 1):
        return bisect(lambda c: k + mp.log(mp.e ** (-c) / (1 - mp.e ** (-c))), mp.mpf("1e-6"), 10)
    u = 1 - p
    r = u / p
    H = -p * mp.log(p) - u * mp.log(u)
    if r < 1:  # p > 1/2: Metya-Mukherjee formula
        J = int(200)

        jj = list(range(J))
        sg = [(-r) ** j for j in jj]

        def Zmin(c):
            base = [mp.e ** (-c * (j + 1 - p) - H) for j in jj]

            def derivs(b):
                t = [base[j] * mp.e ** (-b * sg[j]) for j in jj]
                return (mp.fsum(t), mp.fsum(-sg[j] * t[j] for j in jj),
                        mp.fsum(sg[j] ** 2 * t[j] for j in jj))
            # Z is strictly convex in b: bracket the stationary point, then safeguarded Newton
            lo, hi = mp.mpf(-50), mp.mpf(50)
            for _ in range(25):
                mid = (lo + hi) / 2
                if derivs(mid)[1] > 0:
                    hi = mid
                else:
                    lo = mid
            b = (lo + hi) / 2
            for _ in range(12):
                Z, d1, d2 = derivs(b)
                b_new = b - d1 / d2
                b = b_new if lo <= b_new <= hi else (lo + hi) / 2
            return derivs(b)[0]
        return bisect(lambda c: k + mp.log(Zmin(c)), mp.mpf("0.05"), mp.mpf(5), 100)
    # p <= 1/2: untilted geometric branch if it is feasible (w >= 1), else odd-length plateau
    cG = bisect(lambda c: k + (-c * (1 - p) - H) - mp.log(1 - mp.e ** (-c)), mp.mpf("1e-6"), 10)
    if r * mp.e ** (-cG) >= 1:
        return cG
    return bisect(lambda c: k + mp.log(mp.e ** (-c) / (1 - mp.e ** (-2 * c))), mp.mpf("1e-6"), 10)


def bits(x):
    return float(x / LN2)


out = []


def say(s):
    print(s)


if __name__ == "__main__":
    # 1. Bouette et al. Table 1 (bits): approximation column and rounded bound column
    table1 = {0.55: (0.6970746, 0.6970751), 0.60: (0.7051158, 0.7051163), 0.65: (0.7179734, 0.7179744),
              0.70: (0.7355886, 0.7355888), 0.75: (0.7581924, 0.7581924), 0.80: (0.7863129, 0.7863129),
              0.85: (0.8208797, 0.8208797), 0.90: (0.8635515, 0.8635517), 0.95: (0.9178513, 0.9178514),
              0.99: (0.9774431, 0.9774431)}
    say("[1] unrestricted capacity (bits/symbol): formula vs Bouette et al. Table 1 vs BA at cap 60")
    for p, (appr, ub) in table1.items():
        cf = bits(c_unrestricted(p))
        lo, up, _ = capacity(60, [1 - p, p], iters=20000, tol=1e-12)
        say(f"  p={p:.2f} formula={cf:.10f} table_approx={appr} table_bound={ub} BA60=[{lo/np.log(2):.10f},{up/np.log(2):.10f}]")
        assert abs(cf - appr) < 1e-6
        assert lo / np.log(2) <= cf + 1e-9
    # 2. plateau and shape
    say("[2] shape: strictly decreasing on (0,phi^-2), constant on [phi^-2,1/2], strictly increasing on (1/2,1)")
    p0 = float(1 / PHI ** 2)
    left = [c_unrestricted(x) for x in np.linspace(0.005, p0 - 0.002, 40)]
    mid = [c_unrestricted(x) for x in np.linspace(p0, 0.5, 12)]
    right = [c_unrestricted(x) for x in np.linspace(0.502, 0.998, 40)]
    assert all(a > b for a, b in zip(left, left[1:]))
    assert all(abs(x - mp.log(PHI)) < mp.mpf("1e-25") for x in mid)
    assert all(a < b for a, b in zip(right, right[1:]))
    say(f"  ok: 40+12+40 grid points; plateau value log2(phi) = {bits(mp.log(PHI)):.10f} bits")
    # 3. curvature at 1/2+
    a = mp.log(PHI)
    coef = 8 * a ** 2 / mp.sqrt(5)
    say(f"[3] curvature: predicted coefficient {float(coef):.10f} nats = {bits(coef):.10f} bits")
    for d in ("1e-2", "3e-3", "1e-3"):
        d = mp.mpf(d)
        ratio = (c_unrestricted(mp.mpf(1) / 2 + d) - a) / d ** 2
        say(f"  delta={float(d):.0e} (C-log phi)/delta^2 = {float(ratio):.6f} nats, rel.err {float((ratio-coef)/coef):.2e}")
    # 4. near p = 1
    say("[4] expansion near p=1: C(1-q) = log2 - (q+W)/4 + (W^2+7q^2)/32 + O(W^3), W = q log(2/q)")
    for q in ("1e-2", "3e-3", "1e-3", "3e-4"):
        q = mp.mpf(q)
        W = q * mp.log(2 / q)
        pred = LN2 - (q + W) / 4 + (W ** 2 + 7 * q ** 2) / 32
        err = c_unrestricted(1 - q) - pred
        say(f"  q={float(q):.0e} error={float(err):.3e} error/W^3={float(err / W ** 3):.4f}")
    # 5. truncation loss for Bernoulli caps
    say("[5] cost of a cap: (C - C_N) e^{C N} and the bound -log(1-e^{-CN})")
    lo_n, hi_n = 1e9, -1e9
    for p in (0.0, 0.1, 0.25, 0.3, 0.382, 0.45, 0.5, 0.55, 0.7, 0.9, 1.0):
        C = c_unrestricted(p) if 0 < p < 1 else LN2
        for N in range(1, 19):
            if p in (0.0, 1.0):
                CN = bisect(lambda c: mp.log(mp.fsum(mp.e ** (-c * x) for x in range(1, N + 1))), mp.mpf("1e-9"), 10) if N > 1 else mp.mpf(0)
                CN = float(CN)
            else:
                CN = rule_capacity(p, N, 2) if N > 1 else 0.0
            gap = float(C) - CN
            norm = gap * float(mp.e ** (C * N))
            bound = -float(mp.log(1 - mp.e ** (-C * N)))
            assert gap <= bound + 1e-10, (p, N, gap, bound)
            assert gap >= -1e-10
            assert norm >= 1 / 160 and norm <= 2.62
            lo_n, hi_n = min(lo_n, norm), max(hi_n, norm)
    say(f"  ok on 11 values of p x N=1..18: normalised gap in [{lo_n:.4f}, {hi_n:.4f}] (within [1/160, 2.62]); upper bound never violated")
    # 6. leading term for 1/2 < p < 1
    say("[6] leading term C - C_N ~ e^{-C(N+1+u)-H} / ((1-e^{-C}) E X)  for p > 1/2")
    for p in (0.6, 0.75, 0.9):
        C = c_unrestricted(p)
        u = 1 - p
        H = -p * mp.log(p) - u * mp.log(u)
        _, _, P = capacity(60, [1 - p, p], iters=20000, tol=1e-12)
        EX = float(np.dot(P, np.arange(1, 61)))
        for N in (10, 16):
            gap = float(C) - rule_capacity(p, N, 2)
            pred = float(mp.e ** (-C * (N + 1 + u) - H) / (1 - mp.e ** (-C))) / EX
            say(f"  p={p} N={N} gap={gap:.4e} predicted={pred:.4e} ratio={gap/pred:.5f}")
    say("all shape checks passed")
