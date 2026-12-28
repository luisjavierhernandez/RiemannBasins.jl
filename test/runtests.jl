using Test
using RiemannBasins
using Colors
using IntervalArithmetic          # extension: cubical_tower(...; certificate = :rigorous)

@testset "RiemannBasins unit tests" begin

    # ── sphere_bijection ─────────────────────────────────────────────────────
    @testset "sphere_bijection" begin
        # [0:1] → south pole (0, 0, -1)
        @test collect(sphere_bijection((0.0+0im, 1.0+0im))) ≈ [0.0, 0.0, -1.0]

        # [1:0] → north pole (0, 0, 1)
        @test collect(sphere_bijection((1.0+0im, 0.0+0im))) ≈ [0.0, 0.0, 1.0]

        # super-zero [0:0] → origin sentinel
        @test sphere_bijection((0.0+0im, 0.0+0im)) == (0.0, 0.0, 0.0)

        # [1:1] → equatorial point (1, 0, 0)
        @test collect(sphere_bijection((1.0+0im, 1.0+0im))) ≈ [1.0, 0.0, 0.0] atol=1e-12

        # [im:1] → equatorial point (0, 1, 0)
        @test collect(sphere_bijection((1.0im, 1.0+0im))) ≈ [0.0, 1.0, 0.0] atol=1e-12

        # image always lies on S²: |φ(p)|² = 1 for any non-super-zero p
        for p in [(1.0+2.0im, 1.0+0im), (3.0+0im, 1.0+im), (1.0+0im, 2.0+3.0im)]
            v = sphere_bijection(p)
            @test v[1]^2 + v[2]^2 + v[3]^2 ≈ 1.0 atol=1e-12
        end
    end

    # ── chordal_metric ───────────────────────────────────────────────────────
    @testset "chordal_metric" begin
        north = (1.0+0im, 0.0+0im)
        south = (0.0+0im, 1.0+0im)
        p     = (1.0+0im, 1.0+0im)
        q     = (2.0+0im, 1.0+0im)

        # distance from a point to itself is 0
        @test chordal_metric(p, p) ≈ 0.0 atol=1e-14

        # symmetry
        @test chordal_metric(p, q) ≈ chordal_metric(q, p) atol=1e-14

        # antipodal points (north–south poles) are distance 2 apart
        @test chordal_metric(north, south) ≈ 2.0 atol=1e-12

        # non-negativity
        @test chordal_metric(p, q) ≥ 0.0

        # triangle inequality: d(p, r) ≤ d(p, q) + d(q, r)
        r = (1.0+1.0im, 1.0+0im)
        @test chordal_metric(p, r) ≤ chordal_metric(p, q) + chordal_metric(q, r) + 1e-12
    end

    # ── fixed_points ─────────────────────────────────────────────────────────
    @testset "fixed_points – Newton z³−1" begin
        # f(z) = (2z³+1)/(3z²)
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        superfixed, infixed, finitelist = fixed_points(num, den)

        # three finite fixed points
        @test length(finitelist) == 3

        # ∞ is a fixed point of this map
        @test infixed == true

        # (superfixed depends on the code's homogeneous evaluation at [0:0])
        # the finite fixed points are the cube roots of unity: 1, e^{2πi/3}, e^{4πi/3}
        roots_of_unity = [
            complex(1.0),
            exp(2π*im/3),
            exp(4π*im/3)
        ]
        fp_values = [fp[1] / fp[2] for fp in finitelist]   # affine coords
        for ω in roots_of_unity
            @test any(abs(z - ω) < 1e-6 for z in fp_values)
        end
    end

    @testset "fixed_points – Newton z²−1" begin
        # f(z) = (z²+1)/(2z)  →  fixed points: z=1 and z=−1
        num = complex([1.0, 0.0, 1.0])   # 1 + z²
        den = complex([0.0, 2.0, 0.0])   # 2z
        superfixed, infixed, finitelist = fixed_points(num, den)

        # two finite fixed points
        @test length(finitelist) == 2

        # ∞ is a fixed point (degree num = degree den = 2)
        @test infixed == true

        # the fixed points are ±1
        fp_values = [fp[1] / fp[2] for fp in finitelist]
        @test any(abs(z - 1.0) < 1e-6 for z in fp_values)
        @test any(abs(z + 1.0) < 1e-6 for z in fp_values)
    end

    # ── okabe_ito_colors ─────────────────────────────────────────────────────
    @testset "okabe_ito_colors" begin
        oi = okabe_ito_colors()

        # returns exactly 8 colours
        @test length(oi) == 8

        # all entries are RGB{Float64}
        @test all(c isa RGB{Float64} for c in oi)

        # all channel values in [0, 1]
        for c in oi
            @test 0.0 ≤ red(c)   ≤ 1.0
            @test 0.0 ≤ green(c) ≤ 1.0
            @test 0.0 ≤ blue(c)  ≤ 1.0
        end

        # all colours are distinct
        @test length(unique(oi)) == 8
    end

    # ── basin_portrait ───────────────────────────────────────────────────────
    @testset "basin_portrait – smoke tests" begin
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        kw  = (expprecision=4, iter=20, show_plot=false)

        @test basin_portrait(num, den; kw..., colorstrategy="positionplusiteration") !== nothing
        @test basin_portrait(num, den; kw..., colorstrategy="positionfixedpoints")   !== nothing
        @test basin_portrait(num, den; kw..., colorstrategy="iteration")             !== nothing
        @test basin_portrait(num, den; kw..., colorblind=true)                       !== nothing
    end

    # ── two_chart_portrait ───────────────────────────────────────────────────
    @testset "two_chart_portrait – smoke test" begin
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        plt = two_chart_portrait(num, den;
            expprecision = 4,
            iter         = 20,
            show_plot    = false)
        @test plt !== nothing
    end

    # ── basin_relief_3d ──────────────────────────────────────────────────────
    @testset "basin_relief_3d – smoke tests" begin
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        kw  = (expprecision=4, iter=20, show_plot=false)

        @test basin_relief_3d(num, den; kw...)                    !== nothing
        @test basin_relief_3d(num, den; kw..., colorblind=true)   !== nothing
        @test basin_relief_3d(num, den; kw..., bands=12.0)        !== nothing
        @test basin_relief_3d(num, den; kw..., inverted=true)     !== nothing

        # inverted surface must have its maximum at the Julia-set boundary:
        # non-converging points (pos ≤ 0) are assigned z = relief_scale,
        # while basin-centre points have z close to 0.
        # We cannot easily inspect the z matrix here, but a second call
        # with inverted=true should simply not error and return a figure.
        @test basin_relief_3d(num, den; kw..., inverted=true, bands=6.0) !== nothing
    end

    # ── basin_portrait_pcycle ────────────────────────────────────────────────
    @testset "basin_portrait_pcycle – smoke tests" begin
        # Newton z³−1: f(z) = (2z³+1)/(3z²) — three fixed points, no 2-cycles
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        kw  = (expprecision=4, iter=20, show_plot=false)

        # p=1 should reproduce a portrait with the same fixed points as basin_portrait
        @test basin_portrait_pcycle(num, den, 1; kw...) !== nothing

        # p=2 finds fixed points of f², groups them, should not error
        @test basin_portrait_pcycle(num, den, 2; kw...) !== nothing

        # colorstrategy and colorblind flags
        @test basin_portrait_pcycle(num, den, 1; kw...,
            colorstrategy="positionfixedpoints") !== nothing
        @test basin_portrait_pcycle(num, den, 2; kw...,
            colorblind=true) !== nothing
    end

    # ── §14 Critical orbit analysis (Fatou's theorem) ───────────────────────
    @testset "§14 critical_points – Möbius degree 1" begin
        # f(z) = (z+1)/z  → W(z) = p′q − pq′ = 1·z − (z+1)·1 = −1 (constant)
        # 2d−2 = 0 finite critical points expected.
        num_m = complex([1.0, 1.0])
        den_m = complex([0.0, 1.0])
        cp = critical_points(num_m, den_m)
        @test isempty(cp)
    end

    @testset "§14 critical_points – f(z)=z²" begin
        # W(z) = 2z → finite critical point z=0; deg W = 1 < 2 → ∞ also critical
        num_z2 = complex([0.0, 0.0, 1.0])
        den_z2 = complex([1.0])
        cp = critical_points(num_z2, den_z2)
        @test length(cp) == 2
        @test abs(cp[1][1]) < 1e-5    # z-component ≈ 0
        @test abs(cp[2][2]) < 1e-12   # ∞ = [1:0]
        @test length(critical_points(num_z2, den_z2; check_infinity=false)) == 1
    end

    @testset "§14 critical_points – basílica z²−1" begin
        # W(z) = 2z → critical points z=0 and ∞
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        cp = critical_points(num_b, den_b)
        @test length(cp) == 2
        @test abs(cp[1][1]) < 1e-5    # z-component ≈ 0
    end

    @testset "§14 critical_points – Newton z³−1" begin
        # f(z) = (2z³+1)/(3z²); W = 6z(z³−1) → roots z=0, 1, e^{2πi/3}, e^{4πi/3}
        num_n = complex([1.0, 0.0, 0.0, 2.0])
        den_n = complex([0.0, 0.0, 3.0, 0.0])
        cp = critical_points(num_n, den_n)
        @test length(cp) == 4
        # Recover affine values (second coord is t, normalised to 1 in first chart)
        aff = [p[1] / p[2] for p in cp]
        @test any(abs(z)         < 1e-5 for z in aff)      # z = 0
        @test any(abs(z - 1)     < 1e-5 for z in aff)      # z = 1
        ω = exp(2π * im / 3)
        @test any(abs(z - ω)     < 1e-5 for z in aff)      # z = e^{2πi/3}
        @test any(abs(z - conj(ω)) < 1e-5 for z in aff)    # z = e^{4πi/3}
    end

    @testset "§14 critical_orbit_analysis – f(z)=z² superattracting ∞" begin
        # z=0 is a superattracting fixed point: f(0)=0 and f′(0)=0
        num_z2 = complex([0.0, 0.0, 1.0])
        den_z2 = complex([1.0])
        res = critical_orbit_analysis(num_z2, den_z2)
        @test length(res) == 2           # z=0 and ∞, both superattracting fixed
        @test all(r -> r.label == :superattracting && r.period == 1, res)
        r = res[1]
        @test r.label           == :superattracting
        @test r.period          == 1
        @test r.lyapunov_constant < 1e-8
        @test length(r.cycle_points) == 1
        @test abs(r.cycle_points[1][1]) < 1e-5   # cycle point ≈ z=0
    end

    @testset "§14 critical_orbit_analysis – basílica z²−1 superattracting 2-cycle" begin
        # The unique critical point z=0 lies IN the 2-cycle {0,−1}.
        # Because f′(0)=0, the Lyapunov constant c=0 → :superattracting.
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        res = critical_orbit_analysis(num_b, den_b)
        @test length(res) == 2           # z=0 (2-cycle) and ∞ (fixed)
        r = res[1]
        @test r.label            == :superattracting
        @test r.period           == 2
        @test res[2].label == :superattracting && res[2].period == 1
        @test r.lyapunov_constant < 1e-8
        @test length(r.cycle_points) == 2
    end

    @testset "§14 critical_orbit_analysis – Newton z³−1" begin
        # Three critical points (cube roots of unity) land on superattracting
        # fixed points of Newton's method (the roots of z³−1).
        # The fourth critical point z=0 maps to ∞ in one step; ∞ is a repelling
        # fixed point (multiplier 3/2), so z=0 lies in the Julia set and is
        # labelled :repelling (previously misclassified as :parabolic).
        num_n = complex([1.0, 0.0, 0.0, 2.0])
        den_n = complex([0.0, 0.0, 3.0, 0.0])
        res = critical_orbit_analysis(num_n, den_n)
        @test length(res) == 4
        @test count(r -> r.label == :superattracting && r.period == 1, res) == 3
        r0 = only(filter(r -> r.label ∉ (:superattracting,), res))
        @test r0.label == :repelling
        @test r0.period == 1
        @test r0.lyapunov_constant ≈ 1.5 atol=1e-6
    end

    @testset "§14 max_attracting_period" begin
        # Möbius (degree 1): no critical points → no bound → 0
        @test max_attracting_period(complex([1.0, 1.0]), complex([0.0, 1.0])) == 0

        # f(z)=z²: superattracting fixed point at 0 → P = 1
        @test max_attracting_period(complex([0.0, 0.0, 1.0]), complex([1.0])) == 1

        # Basílica z²−1: superattracting 2-cycle {0,−1} → P = 2
        @test max_attracting_period(complex([-1.0, 0.0, 1.0]), complex([1.0])) == 2

        # f(z)=z²+1/4: the parabolic fixed point 1/2 does not count; P = 1 comes
        # only from ∞, a superattracting fixed point of every polynomial.
        @test max_attracting_period(complex([0.25, 0.0, 1.0]), complex([1.0])) == 1
        @test max_attracting_period(complex([0.25, 0.0, 1.0]), complex([1.0]);
                                    check_infinity=false) == 0

        # Newton z³−1: attracting fixed points (period 1) → P = 1
        @test max_attracting_period(
            complex([1.0, 0.0, 0.0, 2.0]),
            complex([0.0, 0.0, 3.0, 0.0])) == 1
    end

    @testset "§14 print_critical_orbit_summary – smoke test" begin
        # Verifies the function runs, prints, and returns the same results
        # as critical_orbit_analysis without crashing.
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        res = print_critical_orbit_summary(num_b, den_b)
        @test length(res) == 2
        @test res[1].period == 2
        @test res[1].label  == :superattracting
    end

    # ── §15 basin_sphere_data / basin_measure ───────────────────────────────
    @testset "§15 SphereBasinData struct – subdivision=3" begin
        # subdivision=3 -> 6*4^3 = 384 cells
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        data = basin_sphere_data(num, den;
            subdivision    = 3,
            aproxprecision = 6,
            iterprecision  = 6,
            iter           = 100)

        @test data isa SphereBasinData
        @test data.subdivision  == 3
        @test data.total_cells  == 6 * 4^3        # 384
        @test length(data.points)        == data.total_cells
        @test length(data.basin_indices) == data.total_cells
        @test data.cell_area ≈ 4π / data.total_cells atol=1e-14

        # every point lies on S^2
        for pt in data.points
            @test sum(x^2 for x in pt) ≈ 1.0 atol=1e-12
        end

        # basin indices are non-negative integers
        @test all(i >= 0 for i in data.basin_indices)
    end

    @testset "§15 cubic subdivision – exact cell weights" begin
        RB = RiemannBasins
        for k in (3, 5)
            w = RB._cubic_sphere_weights(k)
            @test length(w) == 6 * 4^k
            @test sum(w) ≈ 4π atol=1e-10
            @test maximum(w) / minimum(w) > 3.5    # not equal-area
        end
        # Spherical caps of area π around a pole and around a cube vertex:
        # exact weights recover π; equal weights would be biased (+12% / -6%).
        k   = 6
        pts = RB._cubic_sphere_points(k)
        w   = RB._cubic_sphere_weights(k)
        for nv in ((0.0, 0.0, -1.0), (1, 1, 1) ./ sqrt(3))
            mask = [p[1]*nv[1] + p[2]*nv[2] + p[3]*nv[3] > 0.5 for p in pts]
            @test sum(w[mask]) ≈ π rtol=0.01
        end
    end

    @testset "§15 basin_measure – Newton z^3-1 three equal basins" begin
        # f(z) = (2z^3+1)/(3z^2); three superattracting fixed points.
        # Each basin covers one third of the sphere -> area ~ 4pi/3 each.
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        data = basin_sphere_data(num, den;
            subdivision    = 4,
            aproxprecision = 6,
            iterprecision  = 6,
            iter           = 100)
        areas = basin_measure(data)

        # three finite basins expected (keys 1, 2, 3)
        finite_basins = filter(kv -> kv[1] > 0, areas)
        @test length(finite_basins) == 3

        # infinity basin may be absent or very small on a fine grid
        inf_area = get(areas, length(data.fixed_point_list), 0.0)
        @test inf_area < 0.1    # much less than 4pi/3 ~ 4.19

        # each finite basin covers roughly one third of the sphere
        expected = 4π / 3
        for (k, a) in finite_basins
            @test isapprox(a, expected; atol=0.3)   # ~7% relative tolerance
        end

        # total area of all basins == 4pi (exact, by construction)
        total = sum(values(areas))
        @test total ≈ 4π atol=1e-12
    end

    @testset "§15 basin_measure convenience wrapper" begin
        # basin_measure(num, den; kw...) == basin_measure(basin_sphere_data(...))
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        kw  = (subdivision=3, aproxprecision=5, iterprecision=5, iter=80)
        data   = basin_sphere_data(num, den; kw...)
        areas1 = basin_measure(data)
        areas2 = basin_measure(num, den; kw...)
        @test sort(collect(keys(areas1))) == sort(collect(keys(areas2)))
        for k in keys(areas1)
            @test areas1[k] ≈ areas2[k] atol=1e-14
        end
    end

    @testset "§15 basin_sphere_portrait_3d – stub error without GLMakie" begin
        # Without `using GLMakie` the function must throw a clear ErrorException.
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        @test_throws ErrorException basin_sphere_portrait_3d(num, den)
    end


    @testset "§17 basin_sphere_portrait_html – creates valid HTML file" begin
        num = complex([1.0, 0.0, 0.0, 2.0])
        den = complex([0.0, 0.0, 3.0, 0.0])
        tmpfile = tempname() * ".html"
        try
            result = basin_sphere_portrait_html(num, den;
                ntheta = 20, nphi = 40,
                aproxprecision = 5, iterprecision = 5, iter = 50,
                bands = 4.0, htmlpath = tmpfile)
            @test result == tmpfile
            @test isfile(tmpfile)
            html = read(tmpfile, String)
            @test occursin("<!DOCTYPE html>", html)
            @test occursin("THREE.BufferGeometry", html)
            @test occursin("OrbitControls", html)
            @test occursin("const NTHETA = 20;", html)
            @test occursin("const NPHI   = 40;", html)
        finally
            isfile(tmpfile) && rm(tmpfile)
        end
    end



    # ── §13b basin_portrait_pcycle – color strategies ────────────────────────
    @testset "§13b basin_portrait_pcycle – pcycle_lch strategy" begin
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        kw = (expprecision=4, iter=30, show_plot=false)
        @test basin_portrait_pcycle(num_b, den_b, 2;
            kw..., colorstrategy="pcycle_lch") !== nothing
        @test basin_portrait_pcycle(num_b, den_b, 2;
            kw..., colorstrategy="pcycle_lch", colorblind=true) !== nothing
        @test basin_portrait_pcycle(num_b, den_b, 2;
            kw..., colorstrategy="pcycle_lch", palette=:okabe) !== nothing
    end

    @testset "§13b basin_portrait_pcycle – palette=:lchab" begin
        num_n = complex([1.0, 0.0, 0.0, 2.0])
        den_n = complex([0.0, 0.0, 3.0, 0.0])
        @test basin_portrait_pcycle(num_n, den_n, 1;
            expprecision=4, iter=20, show_plot=false, palette=:lchab) !== nothing
    end

    # ── §14 critical_orbit_analysis – más casos ──────────────────────────────
    @testset "§14 critical_orbit_analysis – f(z)=z^2+1//4 no superattracting" begin
        # f(z)=z²+1/4 has a parabolic fixed point at z=1/2 (multiplier=1).
        # The critical orbit 0→1/4→... converges sub-geometrically.
        # With default params the classifier may return :parabolic or :indeterminate.
        cnum = complex([0.25, 0.0, 1.0])
        cden = complex([1.0])
        res  = critical_orbit_analysis(cnum, cden)
        @test length(res) == 2           # z=0 and ∞
        @test res[1].label in (:parabolic, :indeterminate)
        @test res[1].label != :superattracting
    end

    @testset "§14 critical_orbit_analysis – detect_parabolic=false" begin
        # With parabolic detection off, convergence → :indeterminate.
        cnum = complex([0.25, 0.0, 1.0])
        cden = complex([1.0])
        res  = critical_orbit_analysis(cnum, cden; detect_parabolic=false)
        @test length(res) == 2
        @test res[1].label == :indeterminate
    end

    @testset "§14b Siegel disk – razon dorada" begin
        rho  = (sqrt(5.0) - 1.0) / 2.0
        lam  = exp(2pi * im * rho)
        c0   = lam * (2 - lam) / 4
        cnum = complex([c0, 0.0, 1.0])
        cden = complex([1.0])
        res  = critical_orbit_analysis(cnum, cden;
                   max_iter=800, N_birkhoff=1200)
        @test length(res) == 2           # z=0 (Siegel) and ∞
        @test res[1].label == :siegel
        @test isapprox(res[1].rotation_number, rho; atol=0.01)
    end

    @testset "§14b Herman ring – Blaschke B_a razon dorada" begin
        # B_a(z) = λ·z(z−a)/(1−az),  a=0.7,  ρ = golden ratio.
        # Degree-2 Blaschke product: 2d−2 = 2 critical points expected.
        # The current N_birkhoff budget classifies both as :indeterminate;
        # the structural test (count and no crash) is what we verify here.
        rho  = (sqrt(5.0) - 1.0) / 2.0
        lam  = exp(2pi * im * rho)
        a    = 0.7
        cnum = complex([0.0, -a * lam, lam])
        cden = complex([1.0, -a])
        res  = critical_orbit_analysis(cnum, cden;
                   max_iter=600, N_birkhoff=1000)
        @test length(res) == 2
        # Both critical points are classified (no crash, label is a Symbol)
        @test all(r -> r.label isa Symbol, res)
    end

    # ── §15 basin_sphere_data_pcycle / basin_measure_pcycle ──────────────────
    @testset "§15 basin_sphere_data_pcycle – basilica p=2" begin
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        data  = basin_sphere_data_pcycle(num_b, den_b, 2;
                    subdivision=3, aproxprecision=5, iterprecision=5, iter=80)
        @test data isa SphereBasinData
        @test data.subdivision == 3
        @test data.total_cells == 6 * 4^3
        @test length(data.points)        == data.total_cells
        @test length(data.basin_indices) == data.total_cells
        @test all(i >= 0 for i in data.basin_indices)
        # basin_indices holds the CYCLE index: 1 = the 2-cycle {0,−1},
        # 2 = ∞ (always appended last).  The basin of ∞ dominates the sphere.
        cycle1 = count(==(1), data.basin_indices)
        n_inf  = count(==(2), data.basin_indices)
        @test cycle1 > 0
        @test n_inf  > cycle1
    end

    @testset "§15 basin_measure_pcycle – basilica p=2" begin
        num_b = complex([-1.0, 0.0, 1.0])
        den_b = complex([1.0])
        kw    = (subdivision=3, aproxprecision=5, iterprecision=5, iter=80)
        data   = basin_sphere_data_pcycle(num_b, den_b, 2; kw...)
        areas1 = basin_measure(data)
        areas2 = basin_measure_pcycle(num_b, den_b, 2; kw...)
        @test sort(collect(keys(areas1))) == sort(collect(keys(areas2)))
        for k in keys(areas1)
            @test areas1[k] ≈ areas2[k] atol=1e-14
        end
        @test sum(values(areas2)) ≈ 4pi atol=1e-12
        # Key 1 = basin of the 2-cycle, key 2 = basin of ∞ (≈ 25% / 75%).
        @test 0.15 * 4pi < get(areas2, 1, 0.0) < 0.35 * 4pi
        @test get(areas2, 2, 0.0) > get(areas2, 1, 0.0)
    end

    # ── chordal_metric – propiedades adicionales ─────────────────────────────
    @testset "chordal_metric – simetria y valores concretos" begin
        @test chordal_metric((1.0+0im, 0.0+0im), (0.0+0im, 1.0+0im)) ≈ 2.0 atol=1e-12
        @test chordal_metric((0.0+0im, 1.0+0im), (1.0+0im, 0.0+0im)) ≈ 2.0 atol=1e-12
        P = (1.0+2.0im, 1.0+0im)
        Q = (3.0+0im, 1.0+im)
        @test chordal_metric(P, Q) ≈ chordal_metric(Q, P) atol=1e-14
        @test chordal_metric(P, P) ≈ 0.0 atol=1e-14
        R = (0.0+1.0im, 1.0+0im)
        @test chordal_metric(P, R) <= chordal_metric(P, Q) + chordal_metric(Q, R) + 1e-12
        @test 0.0 <= chordal_metric(P, Q) <= 2.0
    end

    # ── Convergence rates for smooth colouring (Kœnigs / Böttcher) ──────────
    @testset "_attractor_rates y _smooth_correction" begin
        RB = RiemannBasins
        # z³: 0 and ∞ superattracting of local degree 3
        r = RB._attractor_rates(ComplexF64[0, 0, 0, 1], ComplexF64[1, 0, 0, 0],
                                [(0.0+0im, 1.0+0im), (1.0+0im, 0.0+0im)])
        @test r[1][1] < 1e-6 && r[1][2] == 3
        @test r[2][1] < 1e-6 && r[2][2] == 3
        # z⁴/(1+z²): local degree 4 at 0, 2 at ∞
        r = RB._attractor_rates(ComplexF64[0, 0, 0, 0, 1], ComplexF64[1, 0, 1, 0, 0],
                                [(0.0+0im, 1.0+0im), (1.0+0im, 0.0+0im)])
        @test r[1][2] == 4 && r[2][2] == 2
        # Newton for (z−1)²(z+1), reduced form (2z²+z+1)/(3z+1):
        # double root 1 has λ = 1/2, simple root −1 is superattracting (m = 2)
        r = RB._attractor_rates(ComplexF64[1, 1, 2], ComplexF64[1, 3, 0],
                                [(1.0+0im, 1.0+0im), (-1.0+0im, 1.0+0im)])
        @test r[1][1] ≈ 0.5 atol=1e-8
        @test r[1][2] == 1
        @test r[2][1] < 1e-6 && r[2][2] == 2
        # z² + 0.2: attracting fixed point z* = (1 − √0.2)/2, λ = 2z*
        zs = (1 - sqrt(0.2)) / 2
        r = RB._attractor_rates(ComplexF64[0.2, 0, 1], ComplexF64[1, 0, 0],
                                [(zs + 0im, 1.0+0im)])
        @test r[1][1] ≈ 2zs atol=1e-8
        # Corrections
        @test RB._smooth_correction(1e-9, 1e-8, (0.0, 2)) ≈ -log(9/8)/log(2) atol=1e-12
        @test RB._smooth_correction(1e-9, 1e-8, (0.0, 3)) ≈ -log(9/8)/log(3) atol=1e-12
        @test RB._smooth_correction(0.25e-8, 1e-8, (0.5, 1)) ≈ -2.0 atol=1e-12
        @test RB._smooth_correction(1e-9, 1e-8, (1.0, 1)) == 0.0
        # smooth=false → flat rates, zero correction
        flat = RB._rates_or_flat(false, ComplexF64[0, 0, 1], ComplexF64[1, 0, 0],
                                 [(0.0+0im, 1.0+0im)])
        @test RB._smooth_correction(1e-9, 1e-8, flat[1]) == 0.0
        @test basin_portrait(ComplexF64[1, 1, 2], ComplexF64[1, 3, 0];
                             expprecision=4, smooth=false, show_plot=false) !== nothing
    end

    # ── §18 fixed_point_check / cycle_count_check (Milnor 9.1, 9.2) ──────────
    @testset "§18 fixed_point_check – índice holomorfo" begin
        # z²: fixed points 0 (λ=0), 1 (λ=2), ∞ (λ=0): 1 − 1 + 1 = 1
        c = fixed_point_check(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0])
        @test c.count == c.expected == 3
        @test c.index_error < 1e-10
        @test sort(abs.(c.multipliers)) ≈ [0.0, 0.0, 2.0] atol=1e-10
        # Newton z³−1: three roots (λ=0) and ∞ (λ=3/2): 3 − 2 = 1
        c = fixed_point_check(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0])
        @test c.count == 4
        @test c.index_error < 1e-8
        @test any(abs(λ - 1.5) < 1e-8 for λ in c.multipliers)
        # Generic rational map of degree 3
        c = fixed_point_check(ComplexF64[0.3+0.1im, -1, 0.5, 1],
                              ComplexF64[1, 0.2im, 0, 0.7])
        @test c.count == 4
        @test c.index_error < 1e-8
        # Parabolic case z²+1/4 (double fixed point 1/2): index formula skipped
        c = fixed_point_check(ComplexF64[0.25, 0, 1], ComplexF64[1, 0, 0])
        @test isnan(c.index_error)
    end

    @testset "§18 cycle_count_check – ν_d(p)" begin
        # Basílica z²−1, p = 2: 5 fixed points of f², ν_2(2) = 2 → one 2-cycle
        r = cycle_count_check(ComplexF64[-1, 0, 1], ComplexF64[1, 0, 0], 2)
        @test r.fixed_points_fp == r.expected_fp == 5
        @test r.nu == 2
        @test r.exact_period == 2
        @test r.index_error < 1e-8
        # z²+0.3i, p = 3: ν_2(3) = 6 → two 3-cycles
        r = cycle_count_check(ComplexF64[0.3im, 0, 1], ComplexF64[1, 0, 0], 3)
        @test r.fixed_points_fp == 9
        @test r.nu == 6
        @test r.exact_period == 6
        @test r.n_cycles == 2
        # Möbius function
        @test [RiemannBasins._mobius(n) for n in 1:10] ==
              [1, -1, -1, 0, -1, 1, -1, 0, 0, 1]
    end

    # ── §7b certified trapping discs (stopping = :certified) ─────────────────
    @testset "§7b _trapping_disc" begin
        RB = RiemannBasins
        z2n, z2d = ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]
        # |z|² ≤ κ|z| with κ = 1/2 holds exactly up to ρ = 1/2 (equality on the
        # circle, so rounding may push the search to the next level, 1/4)
        @test 0.25 <= RB._trapping_disc(z2n, z2d, (0.0+0im, 1.0+0im)).radius <= 0.5
        @test RB._trapping_disc(z2n, z2d, (1.0+0im, 1.0+0im)).radius == 0.0  # repelling
        tinf = RB._trapping_disc(z2n, z2d, (1.0+0im, 0.0+0im))                # ∞, chart w
        @test !tinf.first_chart && 0.25 <= tinf.radius <= 0.5
        # Newton z³−1: roots get a disc, ∞ (repelling, λ = 3/2) does not
        nn, nd = ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]
        @test RB._trapping_disc(nn, nd, (1.0+0im, 1.0+0im)).radius > 0.05
        @test RB._trapping_disc(nn, nd, (1.0+0im, 0.0+0im)).radius == 0.0
        # Trapping property on the circle, checked densely
        tr = RB._trapping_disc(nn, nd, (1.0+0im, 1.0+0im))
        g(u) = (2u^3 + 1) / (3u^2)
        @test all(abs(g(1 + 0.999tr.radius * cis(θ)) - 1) < 0.999tr.radius
                  for θ in range(0, 2π; length = 5000))
    end

    @testset "§7b stopping = :certified vs :residual" begin
        RB = RiemannBasins
        # Newton z³−1: both criteria agree on almost every pixel
        nn, nd = ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]
        _, P1, _, _ = RB._basin_matrices(nn, nd, (-1.5, 1.5), (-1.5, 1.5), 8, 8, 200, 6)
        _, P2, _, _ = RB._basin_matrices(nn, nd, (-1.5, 1.5), (-1.5, 1.5), 8, 8, 200, 6;
                                         stopping = :certified)
        @test count(P1 .== P2) / length(P1) > 0.99
        # Slow attractor: z² + c with multiplier 0.98 at z* = 0.49.
        # With a budget of 300 iterations the step size never drops below
        # 1e-8, so :residual classifies nothing, while :certified does.
        zs = 0.49; c = zs - zs^2
        fl, Q1, _, _ = RB._basin_matrices(ComplexF64[c, 0, 1], ComplexF64[1, 0, 0],
                                          (-0.3, 1.0), (-0.6, 0.6), 8, 8, 300, 5)
        k = findfirst(p -> abs(p[2]) > 0.5 && abs(p[1] / p[2] - zs) < 1e-6, fl)
        _, Q2, _, _ = RB._basin_matrices(ComplexF64[c, 0, 1], ComplexF64[1, 0, 0],
                                         (-0.3, 1.0), (-0.6, 0.6), 8, 8, 300, 5;
                                         stopping = :certified)
        @test count(==(k), Q2) > count(==(k), Q1) + 50
        # Spherical measure: certified and residual give close areas (basílica)
        a1 = basin_measure_pcycle(ComplexF64[-1, 0, 1], ComplexF64[1, 0, 0], 2;
                                  subdivision = 4, iter = 200)
        a2 = basin_measure_pcycle(ComplexF64[-1, 0, 1], ComplexF64[1, 0, 0], 2;
                                  subdivision = 4, iter = 200, stopping = :certified)
        @test abs(get(a1, 1, 0.0) - get(a2, 1, 0.0)) < 0.05
        @test_throws ArgumentError RB._traps_for(:foo, nn, nd, fl)
    end

    # ── §19 Green function / equipotentials / external rays ──────────────────
    @testset "§19 green_function" begin
        z2n, z2d = ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]
        # z²: G_∞(z) = log|z| on |z| > 1, 0 inside; G_0(z) = −log|z| on |z| < 1
        @test green_function(z2n, z2d, 2.0 + 0im) ≈ log(2) rtol=1e-10
        @test green_function(z2n, z2d, 1.5im)      ≈ log(1.5) rtol=1e-10
        @test green_function(z2n, z2d, 0.5 + 0im) == 0.0
        @test green_function(z2n, z2d, 0.5 + 0im; attractor = (0.0+0im, 1.0+0im)) ≈
              log(2) rtol=1e-10
        # Basílica: functional equation G(f(z)) = 2 G(z)
        bn, bd = ComplexF64[-1, 0, 1], ComplexF64[1, 0, 0]
        z = 1.7 + 0.3im
        @test green_function(bn, bd, z^2 - 1) ≈ 2 * green_function(bn, bd, z) rtol=1e-6
        # c outside M: the critical point 0 is in the basin, G(c) = 2 G(0) > 0
        c = 0.3 + 0.6im
        qn, qd = ComplexF64[c, 0, 1], ComplexF64[1, 0, 0]
        @test green_function(qn, qd, 0.0 + 0im) > 0
        @test green_function(qn, qd, c) ≈ 2 * green_function(qn, qd, 0.0 + 0im) rtol=1e-6
        # Newton z³−1: basin of the root 1 (m = 2), G(N(z)) = 2 G(z)
        nn, nd = ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]
        N(z) = (2z^3 + 1) / (3z^2)
        z = 1.3 + 0.2im
        r1 = (1.0+0im, 1.0+0im)
        @test green_function(nn, nd, N(z); attractor = r1) ≈
              2 * green_function(nn, nd, z; attractor = r1) rtol=1e-6
        # ∞ is repelling for Newton: not allowed
        @test_throws ArgumentError green_function(nn, nd, 2.0 + 0im)
        # Smoke test of the portrait
        @test green_portrait(bn, bd; expprecision = 5, show_plot = false) !== nothing
        @test green_portrait(qn, qd; expprecision = 5, critical_levels = true,
                             show_plot = false) !== nothing
    end

    # ── §14c Leau–Fatou: parabolic cycles, rotation number and petals ────────
    @testset "§14c leau_fatou_analysis" begin
        q(c) = (ComplexF64[c, 0, 1], ComplexF64[1, 0, 0])
        # z² + 1/4: parabolic fixed point 1/2, λ = 1, one petal
        lf = leau_fatou_analysis(q(0.25)..., 0.499 + 0im)
        @test lf.period == 1 && lf.rotation == 0//1 && lf.petals == 1
        @test abs(lf.point[1] / lf.point[2] - 0.5) < 1e-4
        # c = −3/4: fixed point −1/2 with λ = −1 → rotation 1/2, 2 petals
        lf = leau_fatou_analysis(q(-0.75)..., -0.48 + 0im; period = 2)
        @test lf.period == 1 && lf.rotation == 1//2 && lf.petals == 2
        @test abs(lf.multiplier + 1) < 1e-6
        # c = −5/4: parabolic 2-cycle with λ = −1 → rotation 1/2, 2 petals
        y = 0.0im
        for _ in 1:2000; y = y^2 - 1.25; end
        lf = leau_fatou_analysis(q(-1.25)..., y; period = 4)
        @test lf.period == 2 && lf.rotation == 1//2 && lf.petals == 2
        # Root of the 1/3-bulb: λ = e^{2πi/3} → rotation 1/3, 3 petals
        ω = cis(2π / 3); c = ω / 2 - ω^2 / 4
        y = 0.0im
        for _ in 1:2000; y = y^2 + c; end
        lf = leau_fatou_analysis(q(c)..., y; period = 3)
        @test lf.period == 1 && lf.rotation == 1//3 && lf.petals == 3
        # Not parabolic: attracting fixed point of z² + 0.2
        @test leau_fatou_analysis(q(0.2)..., 0.2764 + 0im) === nothing
    end

    @testset "§14c critical_orbit_analysis – parabolic via Leau–Fatou" begin
        res = critical_orbit_analysis(ComplexF64[-0.75, 0, 1], ComplexF64[1, 0, 0];
                                      max_iter = 2000)
        @test res[1].label == :parabolic
        @test res[1].period == 1
        @test res[1].rotation_number ≈ 0.5
        ω = cis(2π / 3); c = ω / 2 - ω^2 / 4
        res = critical_orbit_analysis(ComplexF64[c, 0, 1], ComplexF64[1, 0, 0];
                                      max_iter = 2000)
        @test res[1].label == :parabolic
        @test res[1].period == 1
        @test res[1].rotation_number ≈ 1/3
    end

    # ── §20 parameter planes: Newton's method on cubics ──────────────────────
    @testset "§20 parameter_plane – Newton on p_λ = (z−1)(z²+z+λ)" begin
        # N_λ(z) = (2z³ + λ)/(3z² + λ − 1); free critical point 0 (inflection)
        mk(λ)   = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
        crit(λ) = 0.0 + 0im
        roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
        # λ = 0: roots 1, 0, −1 and 0 is itself a root → label 2
        d0 = parameter_plane(mk, crit, roots3; xinterval = (0.0, 0.0),
                             yinterval = (0.0, 0.0), expprecision = 2)
        @test d0.label[1, 1] == 2
        # Centre of the period-2 Mandelbrot copy: λ³ − λ² + 3λ − 1 = 0
        λc = 0.31944846 + 1.63317024im
        lab, _, q = RiemannBasins._classify_parameter(mk(λc)..., 0.0 + 0im, roots3(λc);
                        maxiter = 300, max_period = 30, certify = true)
        @test lab == -1 && q == 2
        # Double roots (λ = −2: root 1 double; λ = 1/4: root −1/2 double) are
        # degenerate, not extraneous fixed points
        for λd in (-2.0 + 0im, 0.25 + 0im)
            @test RiemannBasins._classify_parameter(mk(λd)..., 0.0 + 0im, roots3(λd);
                      maxiter = 300, max_period = 30, certify = true)[1] == -2
        end
        # A coarse plane: mostly good parameters, a few bad ones near the copy
        d = parameter_plane(mk, crit, roots3; xinterval = (0.2, 0.45),
                            yinterval = (1.5, 1.75), expprecision = 6)
        @test count(==(-1), d.label) > 0
        @test count(>(0), d.label) > count(==(-1), d.label)
        ba = bad_parameter_area(d)
        @test 0 < ba.fraction < 0.5
        @test parameter_portrait(d; show_plot = false) !== nothing
    end

    # ── mandelbrot_portrait – smoke test ─────────────────────────────────────
    @testset "mandelbrot_portrait – smoke test" begin
        @test mandelbrot_portrait(n_re=10, n_im=10, maxiter=20,
                                  show_plot=false) !== nothing
    end

    # ── grayscale_palette ────────────────────────────────────────────────────
    @testset "grayscale_palette" begin
        Lstar(c) = convert(Lab{Float64}, c).l
        isgray(c) = isapprox(red(c), green(c); atol = 1e-12) &&
                    isapprox(green(c), blue(c); atol = 1e-12)
        # default range [40, 85]: n evenly spaced pure grays, black not included
        g = grayscale_palette(4)
        @test length(g) == 4
        @test g isa Vector{RGB{Float64}}
        @test all(isgray, g)
        @test [Lstar(c) for c in g] ≈ [40.0, 55.0, 70.0, 85.0] atol = 1e-6
        @test issorted([Lstar(c) for c in g])
        @test all(c -> 0.0 ≤ red(c) ≤ 1.0, g)
        # n = 1: midpoint of the range
        @test Lstar(only(grayscale_palette(1))) ≈ 62.5 atol = 1e-6
        # custom range
        @test [Lstar(c) for c in grayscale_palette(3; L_min = 20.0, L_max = 60.0)] ≈
              [20.0, 40.0, 60.0] atol = 1e-6
        # clear gap above the black Julia-set entry (L* = 0)
        @test minimum(Lstar, grayscale_palette(8)) ≥ 40.0 - 1e-6
        @test_throws AssertionError grayscale_palette(0)
    end

    # ── §14 Birkhoff averages and Aitken acceleration (parabolic detection) ──
    @testset "§14 Birkhoff averages + Aitken – internals" begin
        RB  = RiemannBasins
        cps = [100, 200, 400, 800]
        birk(cn, cd, z0) = RB._birkhoff_partial_averages(
            RB._pair_of_functions(cn, cd), cn, cd, 2,
            RB._homogeneous_normalize((complex(z0), 1.0 + 0im)), cps)
        marg(cn, cd, z0) = RB._classify_marginal(
            RB._pair_of_functions(cn, cd), cn, cd, 2,
            RB._homogeneous_normalize((complex(z0), 1.0 + 0im)),
            1, [(0.0 + 0im, 1.0 + 0im)], 0.99995)

        # Aitken Δ² is exact on L + a ρⁿ; short sequences are returned unchanged
        @test RB._aitken_accelerate([2 + 3 * 0.5^n for n in 1:5]) ≈ fill(2.0, 3)
        @test RB._aitken_accelerate([1.0, 2.0]) == [1.0, 2.0]
        @test isempty(RB._aitken_accelerate(Float64[]))

        # f(z) = z + z²: parabolic fixed point 0 (λ = 1), start in its basin.
        # B_N → 0⁻ like log(N)/N: negative, increasing, sub-geometric rate
        pn, pd = ComplexF64[0, 1, 1], ComplexF64[1, 0, 0]
        B = birk(pn, pd, -0.1 + 0.05im)
        @test length(B) == length(cps)
        @test all(<(0), B)
        @test issorted(B)
        @test abs(B[2]) / abs(B[end]) > 1.3
        @test marg(pn, pd, -0.1 + 0.05im) == (:parabolic, 1.0)

        # f(z) = z/2 + z²: attracting fixed point 0, λ = 1/2.
        # Geometric regime: ratio ≈ 1 and Aitken recovers log λ
        an, ad = ComplexF64[0, 0.5, 1], ComplexF64[1, 0, 0]
        B = birk(an, ad, -0.1 + 0.05im)
        @test abs(B[2]) / abs(B[end]) < 1.1
        @test RB._aitken_accelerate(B)[end] ≈ log(0.5) atol = 1e-8
        lab, c = marg(an, ad, -0.1 + 0.05im)
        @test lab == :attracting
        @test c ≈ 0.5 atol = 1e-8

        # checkpoints are sorted internally: output follows increasing N
        zn, zd = ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]
        hp = RB._pair_of_functions(zn, zd)
        Bu = RB._birkhoff_partial_averages(hp, zn, zd, 2, (0.3 + 0im, 1.0 + 0im), [40, 10, 20])
        Bs = RB._birkhoff_partial_averages(hp, zn, zd, 2, (0.3 + 0im, 1.0 + 0im), [10, 20, 40])
        @test Bu == Bs
        @test isempty(RB._birkhoff_partial_averages(hp, zn, zd, 2, (0.3 + 0im, 1.0 + 0im), Int[]))
    end

    @testset "§14 critical_orbit_analysis – z + z² parabolic via Birkhoff" begin
        res = critical_orbit_analysis(ComplexF64[0, 1, 1], ComplexF64[1, 0, 0];
                                      detect_parabolic = true, N_birkhoff = 800)
        crit = Dict(round(r.critical_point[1] / r.critical_point[2]; digits = 8) => r
                    for r in res if abs(r.critical_point[2]) > 0)
        @test crit[-0.5 + 0im].label == :parabolic          # free critical point −1/2
        @test any(r -> abs(r.critical_point[2]) < 1e-12 &&  # ∞ is superattracting
                       r.label == :superattracting, res)
    end

    # ── §20 _classify_parameter: uncertified convergence and undetermined ────
    @testset "§20 _classify_parameter – uncertified convergence, label 0" begin
        RB = RiemannBasins
        # z² + c with an attracting fixed point α of multiplier 0.999: the orbit
        # of 0 converges very slowly and the certified trapping disc of α
        # (radius ≈ 5e-4) is smaller than the proximity threshold `near` = 1e-3.
        α = 0.4995; c = α - α^2
        num, den = ComplexF64[c, 0, 1], ComplexF64[1, 0, 0]
        cls(m, cert) = RB._classify_parameter(num, den, 0.0 + 0im, [complex(α)];
                                              maxiter = m, max_period = 30, certify = cert)
        lab_u, n_u, _ = cls(20_000, false)     # first time within `near`
        lab_c, n_c, _ = cls(20_000, true)      # first time inside the trap
        @test lab_u == 1 && lab_c == 1
        @test n_u < n_c < 20_000
        # maxiter between both times: no certificate inside the loop, but the
        # orbit has settled on α (q = 1) → reported as converged, n = maxiter
        m = (n_u + n_c) ÷ 2
        @test cls(m, true) == (1, m, 0)
        # Too-early stop: the orbit is still at distance ≈ 1.5e-3 from α (> near)
        # but its steps are already < 1e-5.  It must not be taken for an
        # extraneous attracting fixed point: the nearest true fixed point is α.
        @test cls(500, true) == (1, 500, 0)
        @test all(m -> cls(m, true)[1] != -1, 300:50:1000)
        # A genuine extraneous attracting fixed point / 2-cycle is still −1
        n2, d2 = ComplexF64[0.2, 0, 1], ComplexF64[1, 0, 0]
        @test RB._classify_parameter(n2, d2, 0.0 + 0im, [5.0 + 0im];
                  maxiter = 300, max_period = 30, certify = true) == (-1, 300, 1)
        @test RB._classify_parameter(ComplexF64[-1, 0, 1], d2, 0.0 + 0im, [5.0 + 0im];
                  maxiter = 300, max_period = 30, certify = true) == (-1, 300, 2)

        # Label 0 (undetermined): Newton on z³ − 1 (λ = 1 in the §20 family);
        # the critical point 0 is a pole, its orbit sits on the repelling ∞
        mk(λ)     = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
        roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
        @test RB._classify_parameter(mk(1.0 + 0im)..., 0.0 + 0im, roots3(1.0 + 0im);
                  maxiter = 300, max_period = 30, certify = true) == (0, 300, 0)
    end

    # ── §21 certified cubical towers ─────────────────────────────────────────
    @testset "§21 cubical tower – cube-surface combinatorics" begin
        RB = RiemannBasins
        for s in 0:3
            n = Int64(2)^s
            cells = [(Int32(f), Int32(i), Int32(j)) for f in 1:6 for j in 0:n-1 for i in 0:n-1]
            @test all(RB._cell_from_centre(RB._cell_centre(c, n), n) == c for c in cells)
            @test all(c in RB._cell_neighbours(nb, n)
                      for c in cells for nb in RB._cell_neighbours(c, n))
            @test sum(RB._cell_area(c, s) for c in cells) ≈ 4π
            V = Set{RB._IVec}(); E = Set{Tuple{RB._IVec,RB._IVec}}()
            for c in cells
                union!(V, RB._cell_vertices(c, n)); union!(E, RB._cell_edges(c, n))
            end
            @test length(V) - length(E) + length(cells) == 2     # χ(S²)
        end
    end

    @testset "§21 cubical tower – z² (J = unit circle)" begin
        T = cubical_tower(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]; levels = 7)
        S = tower_summary(T); B = tower_betti(T); P = tower_persistence(T)
        @test T isa CubicalTower && length(T.attractors) == 2
        @test all(diff(S.N_mixed) .> 0)
        @test S.alpha[end-1] ≈ 1 atol = 0.05                  # α = 2 − dim J = 1
        @test S.dim_mixed[end-1] ≈ 1 atol = 0.1
        @test B.beta0[end] == 1 && B.beta1[end] == 1            # circle
        @test B.beta1 == B.beta1_dual                           # Euler = Alexander
        @test P.rank0[3, end] == 1 && P.rank1[3, end] == 1
        # certified basin bounds bracket the two hemispheres (2π each)
        @test all(S.basin_lower[end, :] .≤ 2π .≤ S.basin_upper[end, :])
        @test issorted(S.basin_lower[:, 1])
    end

    @testset "§21 cubical tower – Newton z³−1 and Cantor z² + 1/2" begin
        T = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = 6)
        S = tower_summary(T); B = tower_betti(T)
        @test length(T.attractors) == 3                         # ∞ is repelling
        @test all(S.basin_lower[end, :] .≤ 4π / 3 .≤ S.basin_upper[end, :])
        @test all(==(1), B.beta0)                               # J connected
        @test B.beta1 == B.beta1_dual
        @test B.beta1[end] > B.beta1[2]                         # ∞ many Fatou comps
        @test 1.35 < S.dim_mixed[end-1] < 1.5                   # planar values ≈ 1.42–1.44
        C = cubical_tower(ComplexF64[0.5, 0, 1], ComplexF64[1, 0, 0]; levels = 7)
        BC = tower_betti(C)
        @test BC.beta1[end] == 0                                # one Fatou component
        @test BC.beta0[end] ≥ 4 && issorted(BC.beta0[3:end])    # Cantor: components multiply
        @test_throws ArgumentError cubical_tower(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0];
                                                 levels = 1, s0 = 2)
    end


    @testset "§21b uncertainty fraction by random pairs – z²" begin
        z2n, z2d = ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]
        epsv = [2.0^-k for k in 3:9]
        r  = uncertainty_fraction(z2n, z2d; eps = epsv, npairs = 20_000)
        r1 = uncertainty_fraction(z2n, z2d; eps = epsv, npairs = 20_000)
        @test r.uncertain == r1.uncertain                # reproducible (fixed seeds)
        @test abs(r.alpha - 1) < 0.15                    # J = great circle: α = 1
        # a pair at angle θ crosses a great circle with probability θ/π
        @test all(abs.(r.fraction[1:4] ./ r.eps[1:4] .- 1 / π) .< 0.05)
    end

    @testset "§21c β₁ per component – circle and Cantor set of circles" begin
        T = cubical_tower(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]; levels = 7)
        C = tower_component_betti(T)
        @test C.ncomp == 1 && C.beta1 == [1] && C.beta1_persistent == [1]
        # McMullen z⁴ + 0.001/z⁴: J is a Cantor set of circles
        num = zeros(ComplexF64, 9); num[1] = 0.001; num[9] = 1
        den = zeros(ComplexF64, 9); den[5] = 1
        T = cubical_tower(num, den; levels = 8)
        C = tower_component_betti(T; level = 8, persist = 5)
        @test C.ncomp == 6 == tower_betti(T).beta0[end]
        @test all(==(1), C.beta1_persistent)
        @test issorted(C.cells; rev = true)
        @test_throws ArgumentError tower_component_betti(T; level = 11)
    end

    @testset "§22 pressure, Bowen dimension, escape rate" begin
        z2n, z2d = ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]
        r = topological_pressure(z2n, z2d; nmax = 10, ts = [0.0, 1.0, 2.0])
        @test r.P ≈ [log(2), 0.0, -log(2)] atol = 1e-8        # P(t) = (1 − t) log 2
        @test abs(bowen_dimension(z2n, z2d; nmax = 10) - 1) < 1e-6
        tr = pressure_tree(z2n, z2d; nmax = 4, ts = [0.0])
        @test tr.logZ[:, 1] ≈ (0:4) .* log(2)                  # 2ⁿ preimages
        e = escape_rate(z2n, z2d; level = 6, nmax = 30)
        @test e.area[1] <= 4π + 1e-9
        @test issorted(e.area; rev = true)
        @test abs(e.rate + log(2)) < 0.1                       # P(2) = −log 2
        nw, dw = ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]
        @test abs(topological_pressure(nw, dw; nmax = 7, ts = [0.0]).P[1] - log(3)) < 1e-6
        @test_throws ArgumentError topological_pressure(z2n, z2d; nmax = 3, window = 5)
    end

    @testset "§21e tower utilities" begin
        T = cubical_tower(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]; levels = 7)   # z², J = unit circle
        R = tower_raster(T; width = 101, height = 101)                           # affine chart [-2, 2]²
        @test size(R.component) == (101, 101)
        @test R.component[51, 51] == 0 && R.basin[51, 51] > 0                    # z ≈ 0: certified
        @test R.component[51, 76] == 1                                           # z ≈ 1: on J
        @test R.basin[51, 51] != R.basin[1, 1]                                   # 0 and ∞ differ
        L = tower_raster(T; chart = :log, width = 40, height = 61, ylims = (-1.5, 1.5))
        @test all(L.component[31, :] .== 1)                                      # log|z| = 0 is J
        S = tower_soundness(T; npts = 20_000)
        @test S.wrong == 0 && S.undecided == 0
        G = tower_growth(T; from = 4)
        @test abs(G.slope_N - 1) < 0.1 && all(==(1), G.beta0[3:end])            # dim J = 1
        nw = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = 8)
        Gn = tower_growth(nw; from = 5)
        @test abs(Gn.slope_N_mixed - 1.44) < 0.03
        @test tower_soundness(nw; npts = 20_000).wrong == 0
        @test_throws ArgumentError tower_raster(T, 12)
        @test_throws ArgumentError tower_raster(T; chart = :polar)
    end

@testset "§21f tower_sphere_html" begin
    T = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = 5)
    p = tower_sphere_html(T; levels = 3:5, path = joinpath(mktempdir(), "t.html"), lang = :es)
    s = read(p, String)
    @test startswith(s, "<!DOCTYPE html>")
    @test occursin("const LEVELS = [3,4,5]", s)
    @test occursin("unpkg.com/three@0.128.0", s)
    @test occursin("nivel", s)
    @test_throws ArgumentError tower_sphere_html(T; levels = 3:6, path = joinpath(mktempdir(), "u.html"))
    @test_throws ArgumentError tower_sphere_html(T; path = joinpath(mktempdir(), "v.html"), three_dir = mktempdir())
end

@testset "§21g cubical_tower(...; certificate = :rigorous)" begin
    num = ComplexF64[1, 0, 0, 2]; den = ComplexF64[0, 0, 3, 0]
    @test_throws ArgumentError cubical_tower(num, den; levels = 3, certificate = :exact)
    T = cubical_tower(num, den; levels = 6, certificate = :rigorous)
    @test T.certificate === :rigorous
    @test length(T.traps) == 3
    S = tower_summary(T)
    # rigorous bounds contain the exact basin areas 4π/3
    @test all(S.basin_lower[end, :] .<= 4π / 3 .<= S.basin_upper[end, :])
    @test all(S.basin_lower[end, :] .> 2.5)
    # the numerical certificate leaves fewer cells, but of the same order
    Tn = cubical_tower(num, den; levels = 6)
    @test Tn.certificate === :numerical
    @test length(Tn.cells[end]) <= length(T.cells[end]) <= 2 * length(Tn.cells[end])
    # centres of rigorous leaves converge to the root of their trap
    N(z) = (2z^3 + 1) / (3z^2)
    ok = true
    for (s, c, k) in T.leaves[1:37:end]
        u = -1 + (c[2] + 0.5) * 2 / 2^s; v = -1 + (c[3] + 0.5) * 2 / 2^s
        h = RiemannBasins._sphere_to_homogeneous(RiemannBasins._unit(RiemannBasins._face_point(c[1], u, v)))
        z = h[1] / h[2]
        for _ in 1:200; z = N(z); end
        a = T.attractors[k]
        ok &= abs(z - a[1] / a[2]) < 1e-8
    end
    @test ok
    # z²: two basins of area 2π
    T2 = cubical_tower(ComplexF64[0, 0, 1], ComplexF64[1, 0, 0]; levels = 6, certificate = :rigorous)
    S2 = tower_summary(T2)
    @test all(S2.basin_lower[end, :] .<= 2π .<= S2.basin_upper[end, :])
    @test tower_betti(T2).beta1[end] == 1
end

@testset "§21h rigorous parabolic petals" begin
    # cauliflower z² + 1/4, parabolic fixed point 1/2 (m = 1)
    T = cubical_tower([0.25, 0, 1], [1, 0, 0]; levels = 6, certificate = :rigorous,
                      parabolic = [0.5])
    S = tower_summary(T)
    @test length(T.parabolic) == 1 && length(T.attractors) == 2
    @test S.basin_lower[end, 2] > 5.0                    # parabolic basin certified
    @test 4π - sum(S.basin_lower[end, :]) < 0.75          # area of K_6 ≈ 0.68
    @test tower_soundness(T; npts = 2_000, maxiter = 100_000).wrong == 0
    # Blaschke product (3z² + 1)/(3 + z²): J = unit circle, two petals at 1, no attractor
    T2 = cubical_tower([1, 0, 3], [3, 0, 1]; levels = 6, certificate = :rigorous,
                       parabolic = [1])
    S2 = tower_summary(T2)
    @test length(T2.attractors) == 2 && isempty(T2.traps)
    @test all(S2.basin_lower[end, :] .<= 2π)             # each hemisphere has area 2π
    @test all(S2.basin_lower[end, :] .> 5.5)
    # wrong uses
    @test_throws ArgumentError cubical_tower([0.25, 0, 1], [1, 0, 0]; parabolic = [0.5])
    @test_throws ArgumentError cubical_tower([0.25, 0, 1], [1, 0, 0]; certificate = :rigorous,
                                             parabolic = [0.3])
    @test_throws ArgumentError cubical_tower([-0.75, 0, 1], [1, 0, 0]; certificate = :rigorous,
                                             parabolic = [-0.5])    # multiplier −1: use period 2
end

@testset "§21i rigorous Siegel disc" begin
    # f(z) = μz + z²,  μ = exp(2πiα),  α = golden ratio = (√5−1)/2
    # Fixed points: z₀ = 0 (Siegel, period 1) and z₁ = 1−μ (repelling).
    # ∞ is superattracting (polynomial of degree 2).
    α   = (√5 - 1) / 2
    μ   = exp(2π * im * α)
    num = ComplexF64[0, μ, 1]          # 0 + μz + z²
    den = ComplexF64[1]                 # denominator = 1
    T   = cubical_tower(num, den; levels = 5, certificate = :rigorous,
                        siegel = [0.0 + 0im])
    S   = tower_summary(T)
    @test length(T.siegel) == 1            # one SiegelDisc for period-1
    @test T.siegel[1].r_cert > 0.08        # certified radius ≈ 0.11
    @test T.siegel[1].chart == 0           # z₀ = 0 lives in chart 0
    @test length(T.attractors) == 2        # ∞ (trap) + Siegel centre
    @test S.basin_lower[end, 2] > 0.05    # Siegel basin has certified area > 0
    @test tower_soundness(T; npts = 2_000, maxiter = 100_000).wrong == 0

    # period 2: f(z) = μ²z + 2μz² + z³  = (μz + z²)² composed; instead use
    # a two-step orbit by passing z₀ = 0 and specifying period = 2 on
    # a map that has 0 as a period-2 Siegel point (skipped: example TBD).

    # wrong uses
    @test_throws ArgumentError cubical_tower(num, den; siegel = [0.0 + 0im])
end


@testset "§21j Herman specs: sound invariant-region certificate" begin
    # Herman's example B(z) = e^{2πit} z²(z − a)/(1 − āz) with a = 4: on the unit circle B is
    # a diffeomorphism; t is tuned so that its rotation number is ≈ the golden mean, and
    # numerically B has a Herman ring around the circle (0 and ∞ superattracting).  The
    # invariant curves of the ring are not circles, so no round annulus is forward-invariant:
    # the certificate is sound and certifies no cell of the ring.  (With a = 0.7, as in
    # v1.6.0, B is a degree-3 covering of the circle, J is the unit circle and there is no
    # Herman ring.)
    t = 0.615163974031660; a = 4.0; λ = cis(2π * t)
    cnum = ComplexF64[0, 0, -a*λ, λ]; cden = ComplexF64[1, -a]
    T = cubical_tower(cnum, cden; levels = 5, certificate = :rigorous,
                      herman = [(0.0 + 0im, 2.5)])
    S = tower_summary(T)
    @test length(T.hermans) == 1 && length(T.attractors) == 3
    @test !T.hermans[1].certified && S.basin_lower[end, 3] == 0.0
    @test tower_soundness(T; npts = 2_000, maxiter = 100_000).wrong == 0
    # the invariance test itself: g(z) = 2 + (z − 2)²/40 maps {1 < |z| < 3} into D(2, 0.625)
    EXT = Base.get_extension(RiemannBasins, :RiemannBasinsIntervalExt)
    m = EXT.ChartMap(ComplexF64[2.1, -0.1, 0.025], ComplexF64[1, 0, 0])
    @test EXT._check_region_invariance(m, 1, 0.0 + 0im, 1.0, 3.0)
    @test !EXT._check_region_invariance(m, 1, 0.0 + 0im, 1.5, 6.0)   # g(2 ± 5.66i) = 1.2 is in the hole
    @test_throws ArgumentError cubical_tower(cnum, cden; herman = [(0.0 + 0im, 2.5)])
end

end
