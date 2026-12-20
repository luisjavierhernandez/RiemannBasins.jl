# Experimento 13 — P_fail con normalización intrínseca (revisión M1)

Generado por `scripts/04_cubic_failure/cubic_normalisation.jl` (10 hilos).

## A. Representantes del centro de periodo 2 de Newton (n = 9)

| representante | módulos de las raíces | CGS | max | rms |
|---|---|---|---|---|
| 0.319448 +1.633170i | 1.0000, 1.0000, 1.6641 | 1.7971% | 1.0752% | 1.3950% |
| 0.319448 -1.633170i | 1.0000, 1.0000, 1.6641 | 1.7971% | 1.0752% | 1.3950% |
| 0.361103 -0.000000i | 0.6009, 0.6009, 1.0000 | 1.0718% | 1.0718% | 1.3941% |

## B. Dependencia de la escala en el centro de Newton (n = 8)

Conjugación por z ↦ R z con R = s·max|r_j| (s = 1: normalización :max).

| s | P_fail |
|---|---|
| 0.25 | 6.5451% |
| 0.35 | 3.7572% |
| 0.50 | 2.2629% |
| 0.70 | 1.5061% |
| 1.00 | 1.0685% |
| 1.40 | 0.8222% |
| 2.00 | 0.6554% |
| 2.80 | 0.5833% |
| 4.00 | 0.5199% |
| 8.00 | 0.4786% |

## C. Newton: máximo 2D en la componente de periodo 2

Malla 11×11 (n = 8, solo malos) y refinamiento 5×5 (n = 9). La componente es la misma en las tres copias; se recorre la de λc.

| método | norma | malos | máx n=8 | máx n=9 | centro n=9 |
|---|---|---|---|---|---|
| Newton | max | 121 | 1.0820% en 0.32585+1.62997i | 1.0904% en 0.327448+1.629970i | 1.0752% |
| Newton | rms | 121 | 1.4180% en 0.32265+1.62997i | 1.4146% en 0.324248+1.629170i | 1.3950% |

## D. Halley: clases de centros de periodo 2 (n = 9)

| clase | representante | CGS | max | rms |
|---|---|---|---|---|
| I | -1.979246 +2.681935i | 0.1124% | 0.0692% | 0.0867% |
| I | -0.769960 +0.838368i | 0.0969% | 0.0698% | 0.0870% |
| I | 0.262054 +0.028179i | 0.0696% | 0.0696% | 0.0878% |
| II | 0.114351 +0.737735i | 0.1485% | 0.1195% | 0.1478% |
| II | 0.320846 +0.132943i | 0.1184% | 0.1184% | 0.1475% |
| II | 2.004762 +3.294965i | 0.2133% | 0.1173% | 0.1467% |
| III | 0.778186 +0.248160i | 0.1767% | 0.1767% | 0.1895% |
| III | 1.498899 +0.000000i | 0.2310% | 0.1751% | 0.1898% |

Máximo 2D (clase III, copia de λ = 1.4989, la mayor de la clase):

| método | norma | malos | máx n=8 | máx n=9 | centro n=9 |
|---|---|---|---|---|---|
| Halley III | max | 47 | 0.1762% en 1.50090+0.00000i | 0.1765% en 1.500899-0.000500i | 0.1751% |
| Halley III | rms | 47 | 0.1951% en 1.50090+0.00000i | 0.1927% en 1.500399+0.000000i | 0.1898% |
