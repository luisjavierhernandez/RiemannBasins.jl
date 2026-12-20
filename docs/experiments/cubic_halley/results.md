# Experimento 7 — Halley sobre p_λ(z) = (z−1)(z²+z+λ)

Generado por `scripts/04_cubic_failure/cubic_halley.jl` (10 hilos).

Puntos críticos libres c± = ±√((λ−1)/6). Rama principal de √: c₊ y c₋ se intercambian al cruzar λ ∈ (−∞, 1); por eso los planos individuales tienen un corte en el eje real λ < 1 y el plano combinado no.

## Comprobaciones en λ = 0.3 + 1.1im

Puntos críticos calculados por el paquete (5):

- (1.0 + 0.0im, -0.590030704646476 - 0.36542710750488744im)
- (-0.22432128763608408 - 0.4086400699312018im, 1.0 + 0.0im)
- (0.22432128763608408 + 0.40864006993120183im, 1.0 + 0.0im)
- (0.22496061117761088 - 0.7586618915342365im, 1.0 + 0.0im)
- (0.9999999926930405 - 1.3331902503371428e-8im, 1.0 + 0.0im)

c₊ = 0.2243212876360842 + 0.4086400699312018im, c₋ = -0.2243212876360842 - 0.4086400699312018im

## Ventana newton_window: [-2,3]×[-2.5,2.5], paso 1/128

| plano | malos | área | fracción | indeterminados |
|---|---|---|---|---|
| c₊ | 5 | 0.00031 | 1.22e-05 | 0 |
| c₋ | 5 | 0.00031 | 1.22e-05 | 3 |
| combinado | 9 | 0.00055 | 2.19e-05 | 3 |

Periodos de los ciclos ajenos (combinado):

- periodo 1: 1 parámetros
- periodo 2: 4 parámetros
- periodo 6: 3 parámetros
- periodo 8: 1 parámetros

Caja de los malos: Re ∈ [0.320, 1.922], Im ∈ [-0.250, 0.250]

Parámetros con c₊ y c₋ malos simultáneamente: 1

## Ventana wide: [-6,6]×[-6,6], paso 1/64

| plano | malos | área | fracción | indeterminados |
|---|---|---|---|---|
| c₊ | 3 | 0.00073 | 5.07e-06 | 0 |
| c₋ | 16 | 0.00391 | 2.71e-05 | 3 |
| combinado | 18 | 0.00439 | 3.04e-05 | 3 |

Periodos de los ciclos ajenos (combinado):

- periodo 1: 1 parámetros
- periodo 2: 13 parámetros
- periodo 6: 3 parámetros
- periodo 8: 1 parámetros

Caja de los malos: Re ∈ [0.781, 2.016], Im ∈ [-3.312, 3.312]

Parámetros con c₊ y c₋ malos simultáneamente: 1

