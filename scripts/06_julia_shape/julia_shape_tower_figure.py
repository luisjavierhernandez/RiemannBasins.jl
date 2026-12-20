"""Figure for article 06: the tower K_s of z^4 + 0.001/z^4 in logarithmic
coordinates (arg z, log|z|), at the levels written by
scripts/06_julia_shape/julia_shape_tower_rasters.jl.  Each component of K_s has its own
colour; white is the certified Fatou set.

Writes docs/articles/06_julia_shape/figures/fig_tower_log_coordinates.png.
Run from the repository root:  python3 scripts/06_julia_shape/julia_shape_tower_figure.py
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
DATA = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "docs" / "articles" / "06_julia_shape" / "data"
OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else ROOT / "docs" / "articles" / "06_julia_shape" / "figures" / "fig_tower_log_coordinates.png"

meta = list(csv.DictReader(open(DATA / "tower_raster.csv")))

# white for the Fatou set, then Okabe-Ito colours (no yellow, no black), cycled
okabe = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#555555"]
colours = ["#FFFFFF"] + [okabe[k % len(okabe)] for k in range(255)]
cmap = ListedColormap(colours)

fig, axes = plt.subplots(1, len(meta), figsize=(7.2, 4.2), sharey=True)
for ax, m, letter in zip(axes, meta, "abcdef"):
    s, w, h = int(m["level"]), int(m["width"]), int(m["height"])
    img = np.fromfile(DATA / f"tower_raster_s{s}.u8", dtype=np.uint8).reshape(h, w)
    ext = [float(m["theta_min"]), float(m["theta_max"]),
           float(m["rho_min"]), float(m["rho_max"])]
    ax.imshow(img, cmap=cmap, vmin=0, vmax=255, extent=ext, aspect="auto",
              interpolation="nearest")
    ax.set_title(f"$s={s}$: {m['ncomp']} components\n"
                 f"raw $\\beta_1={m['beta1_raw']}$, persistent {m['beta1_persistent']}",
                 loc="left", fontsize=8)
    ax.set_xticks([0, math.pi / 4, math.pi / 2])
    ax.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$"])
    ax.set_xlabel(r"$\arg z$")
    ax.text(-0.12, 1.13, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom")
axes[0].set_ylabel(r"$\log|z|$")
fig.tight_layout(w_pad=1.0)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=300)
print("wrote", OUT)
