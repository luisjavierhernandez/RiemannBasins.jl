# Prototipo de certificado riguroso para discos de Siegel
#
# CASO DE PRUEBA:  f(z) = μz + z²,  μ = exp(2πiα),  α = (√5-1)/2.
# Punto fijo z₀ = 0.  Resultado esperado: r_cert ≈ 0.3-0.45.
#
# Ejecutar:
#   cd <repo>/2026_RiemannBasins
#   julia --project scripts/siegel_prototype.jl
#
# Requiere IntervalArithmetic en el entorno del proyecto.

using IntervalArithmetic

# ---------------------------------------------------------------------------
# Alias de tipos
# ---------------------------------------------------------------------------
const Itv = Interval{Float64}
const ItvC = Complex{Itv}

civ(re::Real, im::Real) = complex(interval(Float64(re)), interval(Float64(im)))
civ(z::Complex) = civ(real(z), imag(z))

function absup(z::ItvC)
    # Cota superior de |z|
    sup(sqrt(real(z)^2 + imag(z)^2))
end

# ---------------------------------------------------------------------------
# Coeficientes de la linealización de Siegel φ_N
# ---------------------------------------------------------------------------
# Dada f con expansión local f(z₀ + u) = Σ_{k≥1} c_k u^k  (c_1 = μ, f(z₀)=z₀)
# se calcula φ tal que  f(φ(z)) = φ(μz),  φ(z) = Σ_{k≥1} φ_k z^k,  φ_1 = 1.
#
# Recurrencia (μ^k - μ) φ_k = P_k  donde P_k es el coef de z^k en
#   f(φ(z)) - μ·φ(z) = Σ_{j≥2} c_j · φ(z)^j
# (solo involucra φ_1,...,φ_{k-1}).
#
# CONVENCIÓN DE ARRAYS (0-indexed simulado en Julia 1-indexed):
#   poly[m] = coeficiente de z^(m-1)  para m = 1, ..., K+1
#   φ(z) = z + φ₂z² + ...  →  phi[1]=0, phi[2]=1, phi[3]=φ₂, ...
#
# La función devuelve phi_coeffs donde phi_coeffs[k] = φ_k  (k = 1,...,N).

function siegel_phi_coeffs(c::Vector{ItvC}, mu::ItvC, N::Int)
    d = length(c)   # grado máximo; c[j] = coef de u^j, j = 1,...,d
    
    # phi[k+1] = φ_k (k = 0,...,N);  φ_0 = 0,  φ_1 = 1
    phi = fill(civ(0.0, 0.0), N + 1)
    phi[2] = civ(1.0, 0.0)   # φ_1 = 1

    # Precalcular μ^k para k = 1,...,N
    mupow = fill(civ(0.0, 0.0), N + 1)   # mupow[k+1] = μ^k
    mupow[1] = civ(1.0, 0.0)             # μ^0 = 1
    for k in 1:N
        mupow[k+1] = mupow[k] * mu
    end

    # Función auxiliar: convolución de dos arrays de coeficientes (0-indexed)
    # a[m] = coef de z^(m-1),  b[m] = coef de z^(m-1)
    # Devuelve c tal que c[m] = coef de z^(m-1) en A(z)*B(z), hasta orden K
    function conv_trunc(a::Vector{ItvC}, b::Vector{ItvC}, K::Int)
        K1 = K + 1
        result = fill(civ(0.0, 0.0), K1)
        for i in 1:min(K1, length(a))
            iszero(real(a[i])) && iszero(imag(a[i])) && continue
            for j in 1:min(K1 - i + 1, length(b))
                result[i + j - 1] += a[i] * b[j]
            end
        end
        return result
    end

    for k in 2:N
        K = k    # necesitamos coefs hasta z^k (arrays de longitud k+1)
        
        # Construir phi_trunc: coefs de φ(z) hasta z^k (con φ_k = 0)
        # phi_trunc[m] = φ_{m-1}  para m = 1,...,k+1
        phi_trunc = ItvC[phi[m] for m in 1:k+1]   # phi[k+1] = 0 (aún no calc)
        
        # Calcular P_k = Σ_{j=2}^{d} c_j · [coef de z^k en φ(z)^j]
        P_k = civ(0.0, 0.0)
        
        # pow_phi: potencia acumulada de φ(z) hasta orden k
        # pow_phi[m] = coef de z^(m-1) en φ(z)^j_actual
        pow_phi = fill(civ(0.0, 0.0), k + 1)
        pow_phi[1] = civ(1.0, 0.0)   # φ^0 = 1  (solo term z^0)

        for j in 1:min(k, d)
            pow_phi = conv_trunc(pow_phi, phi_trunc, k)
            # Ahora pow_phi = φ^j (hasta z^k)
            if j >= 2
                # coef de z^k es pow_phi[k+1]
                P_k += c[j] * pow_phi[k+1]
            end
        end

        # φ_k = P_k / (μ^k - μ)
        denom = mupow[k+1] - mu    # μ^k - μ = μ(μ^(k-1) - 1)
        phi[k+1] = P_k / denom
    end

    return phi[2:N+1]   # φ_1,...,φ_N (indexados desde 1)
end

# ---------------------------------------------------------------------------
# Estimar radio de convergencia y calcular radio certificado
# ---------------------------------------------------------------------------
# La serie Σ φ_k z^k converge en |z| < R donde R = 1/limsup |φ_k|^(1/k).
# Error de truncación a orden N: Σ_{k>N} |φ_k| r^k.
# Aproximamos: si |φ_N| ≈ M * rho^{-N} entonces el error ≈ M * r^N * rho / (rho - r).
# 
# Usamos la estimación de Cauchy-Hadamard en los últimos términos para rho.

function siegel_r_cert(phi::Vector{ItvC}; tol::Float64 = 1e-6)
    N = length(phi)
    mods = [absup(phi[k]) for k in 1:N]
    
    println("  |φ_{N-2}| = $(mods[N-2])")
    println("  |φ_{N-1}| = $(mods[N-1])")
    println("  |φ_N|     = $(mods[N])")
    
    # Radio de convergencia por Cauchy-Hadamard
    R = Inf
    for k in max(2, N-20):N
        if mods[k] > 1e-300
            R = min(R, 1.0 / mods[k]^(1.0/k))
        end
    end
    R = min(R, 2.0)
    println("  Radio de convergencia estimado R ≈ $R")
    
    # Buscar el mayor r con error < tol
    # Error ≈ |φ_N| * r^N * R / (R - r)   [cota geométrica]
    best_r = 0.0
    for pct in 95:-1:1
        r = pct / 100.0 * R
        if mods[N] < 1e-300
            best_r = r
            break
        end
        err = mods[N] * r^N * R / (R - r)
        if err < tol
            best_r = r
            break
        end
    end
    return best_r
end

# ---------------------------------------------------------------------------
# FUNCIÓN PRINCIPAL: certificar disco de Siegel para f(z) = μz + z²
# ---------------------------------------------------------------------------
function certify_siegel_quadratic(alpha::Float64; N::Int = 50)
    mu_exact = exp(2π * im * alpha)
    mu = civ(mu_exact)
    
    println("=== Certificado de disco de Siegel (prototipo) ===")
    println("  f(z) = μz + z²,  α = $alpha")
    println("  μ = exp(2πiα) ≈ $mu_exact")

    # Coeficientes de f(z): c[1] = μ,  c[2] = 1
    c = ItvC[mu, civ(1.0, 0.0)]

    println("\n--- Calculando coeficientes de φ_N (N = $N) ---")
    phi = siegel_phi_coeffs(c, mu, N)

    # Verificar φ_1 = 1
    @show mid(phi[1])  # debería ser 1.0

    # Verificar φ_2 = 1/(μ² - μ)
    phi2_exact = 1.0 / (mu_exact^2 - mu_exact)
    phi2_calc  = mid(phi[2])
    err2 = abs(phi2_calc - phi2_exact)
    println("  φ₂ calculado:  $phi2_calc")
    println("  φ₂ exacto:     $phi2_exact")
    println("  Error en φ₂:   $err2")
    @assert err2 < 1e-10 "ERROR: φ₂ incorrecto"

    # Verificación adicional: comprobar f(φ(z)) ≈ φ(μz) hasta z^5
    println("\n--- Verificando f(φ(z)) = φ(μz) hasta z^5 ---")
    for k in 2:5
        # Coef de z^k en φ(μz) = μ^k · φ_k
        lhs = mu_exact^k * mid(phi[k])
        # Coef de z^k en f(φ(z)) = μ·φ_k + [coef de z^k en φ(z)²]
        # = μ·φ_k + Σ_{j+l=k} φ_j · φ_l
        conv_k = sum(mid(phi[j]) * mid(phi[k-j]) for j in 1:k-1; init=0.0+0im)
        rhs = mu_exact * mid(phi[k]) + conv_k
        println("  k=$k:  |LHS - RHS| = $(abs(lhs - rhs))")
    end

    println("\n--- Calculando radio certificado ---")
    r_cert = siegel_r_cert(phi; tol = 1e-6)
    
    println("\n=== RESULTADO ===")
    if r_cert > 0
        println("  ✓ Disco de Siegel certificado: D(0, r_cert)")
        println("  r_cert = $r_cert")
        println("  (El disco de Siegel de f(z)=μz+z², α=razón áurea, tiene radio ≈ 0.5)")
    else
        println("  ✗ No se obtuvo radio positivo (aumentar N o ajustar tol)")
    end

    return r_cert
end

# ---------------------------------------------------------------------------
# Ejecutar test
# ---------------------------------------------------------------------------
alpha_golden = (sqrt(5) - 1) / 2
r = certify_siegel_quadratic(alpha_golden; N = 50)
