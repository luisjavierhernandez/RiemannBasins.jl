# Experimento 1 — Newton sobre p_λ(z) = (z−1)(z²+z+λ)

Generado por `scripts/04_cubic_failure/cubic_newton.jl` (10 hilos).

## Área del conjunto malo en [-2,3]×[-2.5,2.5]

| expprecision | paso | píxeles | malos | área | fracción | indeterminados |
|---|---|---|---|---|---|---|
| 6 | 1/64 | 103041 | 40 | 0.00977 | 3.88e-04 | 3 |
| 7 | 1/128 | 410881 | 144 | 0.00879 | 3.50e-04 | 18 |
| 8 | 1/256 | 1640961 | 546 | 0.00833 | 3.33e-04 | 86 |

Periodos de los ciclos ajenos (n = 8):

- periodo 1: 2 parámetros
- periodo 2: 373 parámetros
- periodo 3: 72 parámetros
- periodo 4: 45 parámetros
- periodo 5: 4 parámetros
- periodo 6: 20 parámetros
- periodo 8: 8 parámetros
- periodo 9: 6 parámetros
- periodo 10: 4 parámetros
- periodo 12: 4 parámetros
- periodo 15: 1 parámetros
- periodo 16: 2 parámetros
- periodo 18: 4 parámetros
- periodo 20: 1 parámetros

## Copia de periodo 2 (centro λ ≈ 0.319448 +1.633170i)

Ventana ±0.06: 60516 píxeles, área mala 0.003497 (fracción 0.242).

## Plano dinámico en el centro de la copia

Áreas esféricas (n = 6, pesos exactos, parada certificada) de las cuencas de los puntos fijos de N_λ (claves de `basin_measure`):

- clave 0: 0.2274 sr
- clave 1: 1.6706 sr
- clave 2: 5.3462 sr
- clave 3: 5.3223 sr

Cuenca del 2-ciclo ajeno (`basin_measure_pcycle`, clave 1): 0.2274 sr = 1.81% de la esfera.
