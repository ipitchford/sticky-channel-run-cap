"""Figure 1 of the manuscript: binary Bernoulli sticky channel.

Left: capacity (bits per input symbol) vs p for caps N = 2, 3, 4, 6 and without a cap
(Theorem 3.1, checked against the solver at cap 80), the zero-error odd-length rate log2(phi), and
the closed form of Bouette et al. eq. (26) for N = 3 where its hypothesis holds.
Right: lengths used by the optimal input at cap N = 16 (Corollary 4.2 rule).
All curves use the closed-form rule of Corollary 4.2, checked against the independent
Blahut-Arimoto solver in qary_tables.py; here we also spot-check 12 points against it.
"""
import math
import os
import sys
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qary_tables import rule_capacity, rule_mass
from ba_solver import capacity

if sys.flags.optimize:
    raise SystemExit("refusing to run with python -O: assertions are the checks")

LN2 = math.log(2)
PHI = (1 + 5 ** 0.5) / 2
RAMP = {2: "#84b9f3", 3: "#519ced", 4: "#2370cd", 6: "#1757ac", 0: "#0e3d7e"}  # 0 = no cap
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"


def c_nocap(p):
    """Unrestricted capacity (nats), Theorem 3.1: plateau / geometric branch / MM formula."""
    u = 1 - p
    r = u / p
    H = -p * math.log(p) - u * math.log(u)
    if r < 1:
        j = np.arange(400)
        s = (-r) ** j

        def Zmin(c):
            base = np.exp(-c * (j + 1 - p) - H)
            dZ = lambda b: float(np.sum(-s * base * np.exp(-b * s)))
            b = brentq(dZ, -50, 50, xtol=1e-15)
            return float(np.sum(base * np.exp(-b * s)))
        return brentq(lambda c: math.log(Zmin(c)), 0.05, 2.0, xtol=1e-15)
    cG = brentq(lambda c: -c * (1 - p) - H - math.log(1 - math.exp(-c)), 1e-6, 10, xtol=1e-15)
    return cG if r * math.exp(-cG) >= 1 else math.log(PHI)


def eq26_bits(p, N):
    h = -p * math.log(p) - (1 - p) * math.log(1 - p)
    f = lambda c: sum(math.exp(-c * (y - p) - h) for y in range(1, N + 2)) - 1
    c = brentq(f, 1e-6, 5.0, xtol=1e-15)
    return c / LN2, (1 - p) / p * math.exp(-c) >= 1


def used_lengths(p, N):
    c = rule_capacity(p, N, 2)
    _, blocks = rule_mass(c, p, N)
    return sorted({l + j for (l, L, b) in blocks for j in range(L)})


if __name__ == "__main__":
    ps = np.round(np.linspace(0.01, 0.99, 197), 6)
    curves = {N: np.array([(rule_capacity(p, N, 2) if N else c_nocap(p)) / LN2 for p in ps])
              for N in RAMP}
    nc = max(abs(c_nocap(p) - 0.5 * sum(capacity(80, [1 - p, p])[:2])) / LN2 for p in (0.1, 0.3, 0.55, 0.8))
    assert nc < 1e-8, nc
    print("no-cap formula vs solver at cap 80, 4 points: all differences below 1e-8")
    # spot-check against the independent solver
    worst = 0.0
    for p in (0.05, 0.2, 0.4, 0.5, 0.6, 0.9):
        for N in (3, 6):
            lo, up, _ = capacity(N, [1 - p, p])
            worst = max(worst, abs(rule_capacity(p, N, 2) - 0.5 * (lo + up)) / LN2)
    assert worst < 1e-8, worst
    print("figure spot check vs solver: 12 points, all differences below 1e-8 bits")
    e26 = [(p, *eq26_bits(p, 3)) for p in ps if p <= 0.5]
    e26 = [(p, v) for p, v, ok in e26 if ok]
    gap = max(v - curves[3][list(ps).index(p)] for p, v in e26)
    print(f"eq.(26), N=3: hypothesis holds for p <= {max(p for p, _ in e26):.3f} on the grid; "
          f"largest excess over C_3 = {gap:.4f} bits")

    plt.rcParams.update({"font.size": 8.5, "font.family": "serif", "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.35, 1]})
    ax.grid(color=GRID, lw=0.6)
    ax.axhline(math.log2(PHI), color=MUTED, lw=1, ls=":")
    ax.text(0.985, math.log2(PHI) - 0.012, r"odd lengths only, $\log_2\varphi$", ha="right",
            va="top", color=MUTED, fontsize=7)
    for N, col in RAMP.items():
        ax.plot(ps, curves[N], color=col, lw=1.6, label=("no cap" if N == 0 else f"$N={N}$"))
    ax.plot([p for p, _ in e26], [v for _, v in e26], color=INK, lw=1.1, ls="--",
            label="eq. (26) of [BPCR], $N=3$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0.25, 1.08)
    ax.set_xlabel("extension probability $p$")
    ax.set_ylabel("capacity (bits per input symbol)")
    ax.legend(loc="upper center", fontsize=7, frameon=False, ncol=3)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    N16 = 16
    grid = np.zeros((N16, len(ps)))
    for k, p in enumerate(ps):
        for x in used_lengths(p, N16):
            grid[x - 1, k] = 1
    bx.imshow(grid, aspect="auto", origin="lower", cmap=matplotlib.colors.ListedColormap(["#f4f4f4", "#1757ac"]),
              extent=(ps[0] - 0.0025, ps[-1] + 0.0025, 0.5, N16 + 0.5), interpolation="nearest")
    bx.axvline(PHI ** -2, color="#c94a2a", lw=0.9, ls=":")
    bx.axvline(0.5, color="#c94a2a", lw=0.9, ls=":")
    bx.text(PHI ** -2, N16 + 0.9, r"$\varphi^{-2}$", ha="center", fontsize=7, color=INK)
    bx.text(0.5, N16 + 0.9, r"$1/2$", ha="center", fontsize=7, color=INK)
    bx.set_xlabel("extension probability $p$")
    bx.set_ylabel(f"run length used (cap $N={N16}$)")
    bx.set_yticks([1, 4, 8, 12, 16])
    bx.set_xlim(0, 1)
    for s in ("top", "right"):
        bx.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(os.getcwd(), "figure_capacity.pdf"))
    fig.savefig(os.path.join(os.getcwd(), "figure_capacity.png"), dpi=150)
    # support summary used in the text
    print("support at p=0.45, N=16:", used_lengths(0.45, 16))
    print("wrote figure_capacity.pdf and figure_capacity.png")
