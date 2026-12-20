# RiemannBasins.jl

**Visualisation of attraction basins of rational maps on the Riemann sphere**

`RiemannBasins.jl` is a Julia package for computing and visualising the basins
of attraction of rational maps on the projective line **P¹(ℂ)** — the Riemann
sphere. Unlike tools that work only in the affine complex plane ℂ, this package
uses **homogeneous coordinates** throughout, so the point at infinity and its
basin are always visible.

Key features:

- Full projective arithmetic on P¹(ℂ); an augmented super-zero `[0:0]`
  absorbs numerical indeterminations without exceptions.
- **Period-p cycle basins** via symbolic polynomial composition of f^p.
- **Perceptually uniform colorisation** in the LCHab colour space: every basin
  has identical perceived lightness, and convergence speed is encoded by
  lightness modulation (banding).
- **Colorblind-safe palette** (Okabe–Ito 2008) available with `colorblind=true`.
- 2-D basin portraits in one or both stereographic charts.
- 3-D relief surfaces (Plots.jl/GR and GLMakie).
- Animated GIFs over one-parameter families.

---

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/luisjavierhernandez/RiemannBasins.jl")
```

GLMakie is optional: the OpenGL functions (`basin_relief_3d_makie`,
`basin_sphere_portrait_3d`) are a package extension that loads when GLMakie
is in the environment. Install it once with `Pkg.add("GLMakie")` and call
`using GLMakie` before using them.

---

## Quick start

```julia
using RiemannBasins

# Newton's method for z³ − 1:  f(z) = (2z³ + 1) / (3z²)
# Coefficients in ascending order [a₀, a₁, …, aₙ]
num = complex([1.0, 0.0, 0.0, 2.0])   # 1 + 2z³
den = complex([0.0, 0.0, 3.0, 0.0])   # 3z²

basin_portrait(num, den; bands = 8.0)              # standard affine chart
two_chart_portrait(num, den; bands = 8.0)          # both stereographic charts
basin_portrait_pcycle(num, den, 2; bands = 8.0)    # basins of period-2 cycles
using GLMakie                                       # optional, see Installation
basin_relief_3d_makie(num, den; relief_scale = 0.01)  # 3-D relief (GLMakie)
```

Add `colorblind = true` to any function for the Okabe–Ito accessible palette.

---

## Main functions

| Function | Description |
|---|---|
| `basin_portrait` | Basin portrait in the standard affine chart |
| `two_chart_portrait` | Simultaneous portrait in both stereographic charts |
| `basin_portrait_pcycle` | Basins of an attracting cycle of period p |
| `basin_relief_3d_makie` | 3-D relief surface via GLMakie |
| `basin_relief_3d` | 3-D relief surface via Plots.jl/GR |
| `animate_basins` | Animated GIF over a one-parameter family |
| `fixed_points` | Fixed points of f in P¹(ℂ) |
| `chordal_metric` | Chordal (spherical) distance between two points |
| `okabe_ito_colors` | Okabe–Ito palette for up to eight categories |
| `cubical_tower` | Certified cubical tower K_s ⊃ K_{s+1} ⊃ … approximating the Julia set from outside |
| `tower_summary` | Box-dimension and uncertainty-exponent estimates, certified basin-area bounds |
| `tower_betti`, `tower_persistence` | Betti numbers of the tower (Euler and Alexander duality) and their persistence |
| `tower_component_betti` | First Betti number of each component of the tower, with a persistence filter |
| `uncertainty_fraction` | Uncertainty exponent from random pairs of points on the sphere |
| `tower_sphere_portrait` | Pictures of the tower on the sphere (needs a Makie backend) |
| `tower_raster`, `tower_soundness`, `tower_growth` | Raster of the tower in an affine or log chart; empirical test of the certificate; growth exponents |
| `tower_sphere_html` | Self-contained HTML page (three.js) with the tower on a rotatable sphere and a level slider, for talks |
| `cubical_tower(...; certificate = :rigorous)` | Computer-assisted proof that the certified cells lie in the Fatou set (J ⊂ K_s, rigorous basin bounds); needs `using IntervalArithmetic` |
| `cubical_tower(...; certificate = :rigorous, parabolic = [z₀])` | Verified parabolic petals at exact parabolic points z₀ (g′(z₀) = 1): parabolic basins are certified too |
| `topological_pressure`, `pressure_tree` | Pressure P(t) of −t log f^# from preimage trees |
| `bowen_dimension` | Zero of the pressure: dim_H J for hyperbolic maps |
| `escape_rate` | Area of the points not yet captured after n steps and its decay rate (≈ P(2)) |

---

## Examples

The `Examples/` folder contains ready-to-run scripts:

| Script | Content |
|---|---|
| `3rootsNewton.jl` | Newton's method for z³ − 1 |
| `newton_two_charts.jl` | Two-chart portrait |
| `halley_z3minus1.jl` | Halley's method for z³ − 1 |
| `halley_two_charts.jl` | Halley two-chart portrait |
| `relief_3d.jl` | 3-D relief surface |
| `newton_animation.jl` | Animated basin over a parameter family |
| `lch_and_makie.jl` | LCHab colorisation and GLMakie demo |

### Reproducing the articles

The folder `scripts/` holds the scripts behind the figures, tables and data of
the articles written with the package, one subfolder per article
(`01_pcycle_basins`, `02_fatou_hopf`, `04_cubic_failure`,
`05_uncertainty_exponent`, `06_julia_shape`), plus `scripts/package/` for the
figures and HTML pages of the manual. Run them from the repository root, e.g.

```
julia --project -t auto scripts/06_julia_shape/julia_shape_carpet.jl
```

---

## Documentation

The user manual is `docs/manual.pdf` (source `docs/manual.tex`).

A detailed article (in Spanish) describing the mathematics and the package is
available as `docs/articles/00_gaceta_cuencas_atractoras/cuencas_atractoras_gaceta.tex` (submitted to *La Gaceta de la Real
Sociedad Matemática Española*).

A software paper describing the package is available as `paper.md`
(prepared for submission to the *Journal of Open Source Software*).

---

## Citation

If you use `RiemannBasins.jl` in your research, please cite:

```bibtex
@software{RiemannBasins2026,
  author = {Hern{\'a}ndez Paricio, Luis Javier},
  title  = {{RiemannBasins.jl}: Visualisation of Attraction Basins of
             Rational Maps on the {Riemann} Sphere},
  year   = {2026},
  doi    = {10.5281/zenodo.24771940},
  url    = {https://github.com/luisjavierhernandez/RiemannBasins.jl}
}
```

---

## Acknowledgements

This version of the package builds on an earlier version and on joint work with
V. Álvarez-Aparicio, J. M. García-Calcines, J. M. Gutiérrez-Jiménez and
M. T. Rivas-Rodríguez, and on published results such as J. Milnor,
*Dynamics in One Complex Variable*. Development was assisted by Claude (Anthropic).

---

## License

MIT © 2026 Luis Javier Hernández Paricio — see [LICENSE](LICENSE).
