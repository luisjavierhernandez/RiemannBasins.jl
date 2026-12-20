"""Figure for article 05, hyperbolic experiments (fig_pressure_escape.png).

Reads the CSV files written by scripts/05_uncertainty_exponent/hyperbolic_experiments.jl from
docs/articles/05_uncertainty_exponent/data/ and writes
docs/articles/05_uncertainty_exponent/figures/fig_pressure_escape.png.

Run from anywhere:  python scripts/05_uncertainty_exponent/hyperbolic_figure.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ART = Path(__file__).resolve().parent.parent.parent / "docs" / "articles" / "05_uncertainty_exponent"
DATA, FIGS = ART / "data", ART / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

P = {k: pd.read_csv(DATA / f"E_{k}_pressure.csv") for k in ("rabbit", "newton_z3")}
E = {k: pd.read_csv(DATA / f"E_{k}_escape.csv") for k in ("rabbit", "newton_z3")}
S = pd.read_csv(DATA / "E_hyperbolic_summary.csv").set_index("case")

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left",
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
cols = {"newton_z3": "#1f4e79", "rabbit": "#c55a11"}
names = {"newton_z3": "Newton $z^3-1$", "rabbit": "rabbit"}

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8))
for k in ("newton_z3", "rabbit"):
    a.plot(P[k].t, P[k].P_n, color=cols[k], lw=1.3)
    a.plot([S.loc[k, "delta_pressure"]], [0], "o", color=cols[k], ms=4)
a.axhline(0, color="0.6", lw=0.7)
a.axvline(1.3934, color="0.45", lw=0.8, ls=":")
a.axvline(2.0, color="0.75", lw=0.6)
a.text(1.43, 0.62, "1.3934\n(McMullen)", color="0.35", fontsize=7, va="top")
a.text(2.04, 0.95, "$t=2$", color="0.35", fontsize=7)
a.text(0.62, 0.98, names["newton_z3"], color=cols["newton_z3"], fontsize=8)
a.text(0.05, 0.28, names["rabbit"], color=cols["rabbit"], fontsize=8)
a.set_xlabel("$t$")
a.set_ylabel("pressure $P(t)$")
a.set_title(r"Zero of the pressure: $\delta=\dim_H J$")
a.margins(x=0.02)
a.text(-0.18, 1.02, "a", transform=a.transAxes, fontweight="bold", fontsize=10)

for k in ("newton_z3", "rabbit"):
    e = E[k]
    e = e[(e.area_E_n > 0) & ((k != "newton_z3") | (e.n <= 36))]   # grid resolution floor
    b.semilogy(e.n, e.area_E_n, "o", color=cols[k], ms=3, mfc="white", mew=1)
    p2 = S.loc[k, "P2"]
    a15 = float(E[k].set_index("n").area_E_n.loc[15])
    nn = np.arange(5, 46)
    b.semilogy(nn, a15 * np.exp(p2 * (nn - 15)), "--", color=cols[k], lw=1)
b.text(6, 1.5e-3, names["newton_z3"], color=cols["newton_z3"], fontsize=8)
b.text(34, 0.25, names["rabbit"], color=cols["rabbit"], fontsize=8)
b.set_xlabel("iterations $n$")
b.set_ylabel(r"area of $E_n$ (sr)")
b.set_title(r"Not yet captured: decay like $e^{nP(2)}$")
b.set_xlim(-1, 52)
b.text(-0.18, 1.02, "b", transform=b.transAxes, fontweight="bold", fontsize=10)

fig.tight_layout()
fig.savefig(FIGS / "fig_pressure_escape.png")
print("wrote", FIGS / "fig_pressure_escape.png")
