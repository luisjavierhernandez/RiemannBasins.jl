"""Figures of the carpet example of article 06 (run scripts/06_julia_shape/julia_shape_carpet.jl first).

  python3 scripts/06_julia_shape/julia_shape_carpet_figures.py

fig_hole_contacts.png: cells of K_s between close pairs of holes of K_6, followed
to level 10, for Newton's method on z^3 - 1 and for z^3 + (i/8)/z^3.
fig_carpet_plane.png: escape-time picture of z^3 + (i/8)/z^3.
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
ART = ROOT / "docs" / "articles" / "06_julia_shape"
DATA, FIG = ART / "data", ART / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight"})

# --- contacts between holes
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True, sharex=True)
specs = [("newton", "Newton's method on z³ − 1", "#0072B2"), ("carpet", "z³ + (i/8)/z³ (Sierpiński carpet)", "#D55E00")]
for ax, (name, title, col), let in zip(axs, specs, "ab"):
    d = pd.read_csv(DATA / f"contact_{name}_s6.csv")
    gcols = [c for c in d.columns if c.startswith("gap_s")]
    lev = np.array([int(c[5:]) for c in gcols])
    rng = np.random.default_rng(1)
    for _, r in d.iterrows():
        g = r[gcols].to_numpy(dtype=float); ok = g > 0; jit = rng.uniform(-0.12, 0.12)
        ax.plot(lev[ok], g[ok] + jit, color=col, lw=0.8, alpha=0.6, marker="o", ms=2.5)
        if (~ok).any():
            k = np.argmax(~ok)
            ax.plot(lev[k - 1], g[k - 1] + jit, marker="x", color="0.2", ms=5, mew=1)
    ax.set_title(f"{title}: {len(d)} pairs", loc="left")
    ax.set_xlabel("level s"); ax.set_xticks(lev)
    ax.text(-0.18, 1.02, let, transform=ax.transAxes, fontweight="bold", fontsize=10)
axs[0].set_ylabel("cells of K_s between the two holes")
axs[1].text(0.98, 0.04, "×: another hole appears between them\nat the next level", transform=axs[1].transAxes,
            ha="right", va="bottom", fontsize=7, color="0.25")
axs[0].set_ylim(0, 10.5); axs[0].set_xlim(5.7, 10.3)
fig.tight_layout(); fig.savefig(FIG / "fig_hole_contacts.png"); plt.close(fig)

# --- escape-time picture
lam = 0.125j; n = 1400; L = 1.35
x = -L + 2 * L * (np.arange(n) + 0.5) / n
Z = x[None, :] + 1j * x[::-1, None]
E = np.zeros(Z.shape, dtype=np.int16); act = np.ones(Z.shape, bool)
with np.errstate(all="ignore"):
    for k in range(1, 61):
        Z[act] = Z[act] ** 3 + lam / Z[act] ** 3
        esc = act & (np.abs(Z) > 4); E[esc] = k; act &= ~esc
base = ["#f3d27a", "#e6a04a", "#56b4e9", "#009e73", "#cc79a7", "#0072b2", "#d55e00", "#999999"]
img = np.zeros((n, n, 3))
for k in range(1, 61):
    m = E == k
    if m.any():
        c = base[min(k - 1, len(base) - 1)]
        img[m] = [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]
img[(E >= 12) | (E == 0)] = (0.12, 0.12, 0.15)
fig, ax = plt.subplots(figsize=(3.5, 3.5))
ax.imshow(img, extent=(-L, L, -L, L), interpolation="nearest")
ax.set_xlabel("Re z"); ax.set_ylabel("Im z"); ax.set_title("z³ + (i/8)/z³", loc="left")
fig.tight_layout(); fig.savefig(FIG / "fig_carpet_plane.png"); plt.close(fig)
print("written to", FIG)
