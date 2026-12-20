# Áreas de cuencas recalculadas (celdas con peso exacto)

Generado por `scripts/01_pcycle_basins/recompute_measures.jl`. Claves: 1..r = ciclos atractores (o puntos fijos si p=1), última = ∞, 0 = sin converger.

## Subdivisión n = 5  (M = 6144 celdas)

| Mapa | p | áreas [sr] (clave => área) | H_norm |
|---|---|---|---|
| z^2 | 1 | 2 => 6.283, 3 => 6.283 | 1.000 |
| z^2-1 (basilica) | 2 | 1 => 3.284, 2 => 9.282 | 0.829 |
| Newton z^3-1 | 1 | 1 => 4.206, 2 => 4.206, 3 => 4.153 | 1.000 |
| Halley z^3-1 | 1 | 1 => 4.192, 2 => 4.192, 3 => 4.183 | 1.000 |
| Airplane | 3 | 1 => 0.159, 2 => 12.407 | 0.098 |
| Rabbit | 3 | 1 => 2.865, 2 => 9.701 | 0.775 |
| Period-5 | 5 | 1 => 2.937, 2 => 9.630 | 0.784 |
| (z^2-1)/(z^2+1) | 2 | 1 => 12.566 | 0.000 |

## Subdivisión n = 6  (M = 24576 celdas)

| Mapa | p | áreas [sr] (clave => área) | H_norm |
|---|---|---|---|
| z^2 | 1 | 2 => 6.283, 3 => 6.283 | 1.000 |
| z^2-1 (basilica) | 2 | 1 => 3.283, 2 => 9.283 | 0.829 |
| Newton z^3-1 | 1 | 1 => 4.190, 2 => 4.190, 3 => 4.187 | 1.000 |
| Halley z^3-1 | 1 | 1 => 4.194, 2 => 4.194, 3 => 4.178 | 1.000 |
| Airplane | 3 | 1 => 0.164, 2 => 12.402 | 0.100 |
| Rabbit | 3 | 1 => 2.922, 2 => 9.644 | 0.782 |
| Period-5 | 5 | 1 => 2.892, 2 => 9.675 | 0.778 |
| (z^2-1)/(z^2+1) | 2 | 1 => 12.566 | 0.000 |

