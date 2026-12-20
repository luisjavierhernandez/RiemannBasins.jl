"""Figure for article 06: towers of the McMullen maps z^n + lambda/z^n.

(a) log2 beta0(K_s) against s, with lines of slope log 2 / log n;
(b) log2 N_s against s, with lines of slope 1 + log 2 / log n;
(c) raw beta1(K_s) against the persistent beta1 summed over components,
    for z^4 + 0.001/z^4.

Reads docs/articles/06_julia_shape/data/*.csv and writes
docs/articles/06_julia_shape/figures/fig_mcmullen_tower.png.
Run from the repository root:  python3 scripts/06_julia_shape/julia_shape_figure.py
"""
import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
DATA = ROOT / "docs" / "articles" / "06_julia_shape" / "data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "docs" / "articles" / "06_julia_shape" / "figures" / "fig_mcmullen_tower.png"


def read_levels(name):
    rows = {}
    for r in csv.DictReader(open(DATA / name)):
        rows.setdefault(r["case"], {})[int(r["s"])] = r
    return rows


def persistent_total(name, case):
    tot = {}
    for r in csv.DictReader(open(DATA / name)):
        if r["case"] == case:
            s = int(r["s"])
            tot[s] = tot.get(s, 0) + int(r["beta1_persistent"])
    return tot


# deepest run of each map
lv10 = read_levels("mcmullen_levels.csv")
series = [
    ("q3_l0.01", lv10["q3_l0.01"], 3, r"$z^3+0.01/z^3$", "#0072B2", "o"),
    ("q3_l0.001", read_levels("mcmullen_levels_L11.csv")["q3_l0.001"], 3,
     r"$z^3+0.001/z^3$", "#56B4E9", "s"),
    ("q4_l0.001", read_levels("mcmullen_levels_L12.csv")["q4_l0.001"], 4,
     r"$z^4+0.001/z^4$", "#D55E00", "^"),
]
SMIN = 6

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
ax_a, ax_b, ax_c = axes

for key, rows, n, label, col, mk in series:
    S = sorted(s for s in rows if s >= SMIN)
    a = math.log(2) / math.log(n)
    for ax, field, slope in ((ax_a, "beta0", a), (ax_b, "N", 1 + a)):
        y = [math.log2(int(rows[s][field])) for s in S]
        ax.plot(S, y, marker=mk, ms=4, lw=0.8, color=col, label=label)
        # reference line with the predicted slope, least-squares intercept
        c = sum(yi - slope * si for si, yi in zip(S, y)) / len(S)
        ax.plot([S[0], S[-1]], [c + slope * S[0], c + slope * S[-1]],
                ls="--", lw=0.8, color=col, alpha=0.7)

ax_a.set_xlabel("level $s$")
ax_a.set_ylabel(r"$\log_2 \beta_0(K_s)$")
ax_a.set_title("Components of $K_s$", loc="left")
ax_a.text(0.03, 0.97, r"dashed: slope $\log 2/\log n$", transform=ax_a.transAxes,
          va="top", fontsize=7, color="0.35")
ax_b.set_xlabel("level $s$")
ax_b.set_ylabel(r"$\log_2 N_s$")
ax_b.set_title("Cells of $K_s$", loc="left")
ax_b.text(0.97, 0.03, r"dashed: slope $1+\log 2/\log n$", transform=ax_b.transAxes,
          va="bottom", ha="right", fontsize=7, color="0.35")
ax_a.legend(loc="lower right", fontsize=7, frameon=False, handlelength=1.5)

# (c) raw versus persistent beta1 for z^4 + 0.001/z^4
rows = series[2][1]
pers = persistent_total("mcmullen_components_L12.csv", "q4_l0.001")
S = sorted(s for s in rows if s >= 5)
ax_c.semilogy(S, [max(int(rows[s]["beta1"]), 0.8) for s in S], marker="o", ms=4,
              lw=0.8, color="0.55", label=r"raw $\beta_1(K_s)$")
Sp = [s for s in S if s in pers and pers[s] > 0]
ax_c.semilogy(Sp, [pers[s] for s in Sp], marker="^", ms=4, lw=1.2, color="#D55E00",
              label=r"persistent $\beta_1$")
ax_c.semilogy(S, [int(rows[s]["beta0"]) for s in S], ls=":", lw=1.0, color="k",
              label=r"$\beta_0(K_s)$")
ax_c.set_xlabel("level $s$")
ax_c.set_ylabel("count")
ax_c.set_title(r"$\beta_1$ for $z^4+0.001/z^4$", loc="left")
ax_c.legend(loc="upper left", fontsize=7, frameon=False, handlelength=1.5)

for ax, letter in zip(axes, "abc"):
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom")
for ax in axes:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.margins(0.05)
fig.tight_layout(w_pad=1.2)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=300)
print("wrote", OUT)
