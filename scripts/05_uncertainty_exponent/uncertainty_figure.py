"""Figure for article 05: convergence of basin measures (fig_uncertainty_convergence.png).

Reads the CSV files written by scripts/05_uncertainty_exponent/uncertainty_experiments.jl from
docs/articles/05_uncertainty_exponent/data/ and writes
docs/articles/05_uncertainty_exponent/figures/fig_uncertainty_convergence.png
and data/fits.csv.

Run from anywhere:  python scripts/05_uncertainty_exponent/uncertainty_figure.py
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

t1 = pd.read_csv(DATA / "E1_newton_z3_tower.csv")
u1 = pd.read_csv(DATA / "E1_newton_z3_uniform.csv")
t2 = pd.read_csv(DATA / "E2_newton_lambda_c_tower.csv")
u2 = pd.read_csv(DATA / "E2_newton_lambda_c_uniform.csv")

exact = 4 * np.pi / 3
u1["err_max"] = (u1[["mu_root1", "mu_root2", "mu_root3"]] - exact).abs().max(axis=1)


def slope(s, y):
    return -np.polyfit(s, np.log2(y), 1)[0]


rows = []
for name, t in (("E1 Newton z^3-1", t1), ("E2 Newton lambda_c (N^2)", t2)):
    sel = t.s >= 7
    a = slope(t.s[sel], t.A[sel])
    d = -slope(t.s[sel], t.N_mixed[sel])
    rows.append((name, a, d, 2 - d))
pd.DataFrame(rows, columns=["case", "alpha_from_A_s_7_11", "dim_from_Nmixed_7_11",
                            "two_minus_dim"]).to_csv(DATA / "fits.csv", index=False)

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "axes.titlelocation": "left",
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
blue, orange = "#1f4e79", "#c55a11"
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8))

a.semilogy(t1.s, t1.A, "o-", color=blue, lw=1.2, ms=4)
a.semilogy(u1.s, u1.err_max, "s", mfc="white", mec=orange, mew=1.2, ms=4.5)
c = np.polyfit(t1.s[t1.s >= 7], np.log2(t1.A[t1.s >= 7]), 1)
ss = np.arange(4, 12)
a.semilogy(ss, 2 ** np.polyval(c, ss) / 4, "--", color="0.45", lw=1)
a.text(11.35, t1.A.iloc[-1], r"gap $A_s$", color=blue, va="center", fontsize=8)
a.text(11.35, 2 ** np.polyval(c, 11) / 4, rf"slope $\alpha={-c[0]:.2f}$", color="0.35",
       va="center", fontsize=8)
a.text(9.35, u1.err_max.iloc[-1], "centre error", color=orange, va="center", fontsize=8)
a.set_xlim(1.6, 14.6)
a.set_xticks(range(2, 12, 2))
a.set_xlabel("subdivision level $s$")
a.set_ylabel("area (sr)")
a.set_title(r"Newton on $z^3-1$: the gap decays like $2^{-\alpha s}$")
a.text(-0.18, 1.02, "a", transform=a.transAxes, fontweight="bold", fontsize=10)

pf = lambda x: 100 * x / (4 * np.pi)
b.fill_between(t2.s, pf(t2.lower_cycle), pf(t2.upper_cycle), color=blue, alpha=0.18, lw=0)
b.plot(t2.s, pf(t2.lower_cycle), color=blue, lw=1, label="certified bounds")
b.plot(t2.s, pf(t2.upper_cycle), color=blue, lw=1)
b.plot(u2.s, pf(u2.mu_cycle), "s-", mfc="white", mec=orange, color=orange, mew=1.2,
       ms=4.5, lw=0.8, label="centre estimate")
b.set_ylim(0, 12)
b.set_xlim(4.6, 11.4)
b.set_xlabel("subdivision level $s$")
b.set_ylabel(r"$P_{\mathrm{fail}}$ (%)")
b.set_title(r"Period-2 centre $\lambda_c$: bounds close slowly")
b.legend(loc="upper left", bbox_to_anchor=(0.02, 0.62))
b.text(-0.18, 1.02, "b", transform=b.transAxes, fontweight="bold", fontsize=10)

fig.tight_layout()
fig.savefig(FIGS / "fig_uncertainty_convergence.png")
print("wrote", FIGS / "fig_uncertainty_convergence.png", "and", DATA / "fits.csv")
