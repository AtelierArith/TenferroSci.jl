using Test
using TenferroSci
using TenferroSci: Df64

# Reference values: `test/gen_reference.py`, mpmath at 120 decimal digits.
# The arguments are the shortest round-tripping `Float64` representations, so
# Julia parses them back to exactly the values the Rust side receives.
struct ReferenceRow
    name::String
    a::Float64
    b::Union{Nothing,Float64}
    value::BigFloat
end

function read_reference()
    rows = ReferenceRow[]
    for line in eachline(joinpath(@__DIR__, "reference_values.csv"))
        startswith(line, '#') && continue
        isempty(strip(line)) && continue
        f = split(line, ',')
        name = String(f[1])
        a = parse(Float64, f[2])
        b = isempty(f[3]) ? nothing : parse(Float64, f[3])
        value = parse(BigFloat, f[4])
        push!(rows, ReferenceRow(name, a, b, value))
    end
    return rows
end

at_big_precision(f) = setprecision(f, BigFloat, 512)

const ROWS = at_big_precision(read_reference)

# `Float64` parity with `scipy.special`, through the xsf port. The tolerances
# are loose enough for the few documented xsf behaviours (binom's large-k
# branch, stirling2's Temme branch) and tight enough to catch an argument or
# result mix-up at the FFI boundary.
const F64_TOL = Dict(
    "gamma" => 5e-14,
    "lgamma" => 5e-14,
    "gammasgn" => 0.0,          # exact
    "rgamma" => 5e-14,
    "digamma" => 5e-14,
    "zeta" => 2e-13,
    "beta" => 2e-13,
    "lbeta" => 2e-13,
    "poch" => 1e-11,
    "lgam1p" => 1e-13,
    "binom" => 1e-8,            # xsf's documented large-k branch
    "zetac" => 1e-12,
    "trigamma" => 5e-14,
    "digammainv" => 1e-11,
    "gen_harmonic" => 1e-11,
    "stirling2" => 1e-5,        # xsf's Temme approximation at n = 220
)

# The double-double path is checked against mpmath. 5e-27 leaves three digits
# of margin over the ~1e-29 tolerances asserted by tenferro-sci-rs. Results
# below about 1e-292 have a subnormal low word, so there the relative accuracy
# falls towards `Float64`'s (see the `specials` crate documentation); such a
# result is checked at the `Float64` level instead.
const DD_TOL = 5e-27
const DD_SUBNORMAL_TOL = 1e-14
dd_tolerance(want) = abs(want) < big"1e-292" ? DD_SUBNORMAL_TOL : DD_TOL

call_f64(name, a, b) = b === nothing ? getfield(TenferroSci, Symbol(name))(a) :
                      getfield(TenferroSci, Symbol(name))(a, b)
call_dd(name, a, b) = b === nothing ? getfield(TenferroSci, Symbol(name))(Df64(a)) :
                     getfield(TenferroSci, Symbol(name))(Df64(a), Df64(b))
call_mf2(name, a, b) = b === nothing ? getfield(TenferroSci, Symbol(name))(Float64x2(a)) :
                      getfield(TenferroSci, Symbol(name))(Float64x2(a), Float64x2(b))

function relative_error(got::BigFloat, want::BigFloat)
    want == 0 && return iszero(got) ? BigFloat(0) : BigFloat(Inf)
    return abs(got - want) / abs(want)
end

@testset "Float64 against mpmath" begin
    for row in ROWS
        got = call_f64(row.name, row.a, row.b)
        want = row.value
        @test isfinite(got) || !isfinite(want)
        err = relative_error(BigFloat(got), want)
        @test err <= F64_TOL[row.name]
    end
end

@testset "Df64 against mpmath" begin
    for row in ROWS
        got = call_dd(row.name, row.a, row.b)
        want = row.value
        err = at_big_precision() do
            relative_error(big(got), want)
        end
        @test err <= dd_tolerance(want)
    end
end

@testset "special values" begin
    @test isnan(gamma(-1.0))
    @test gamma(0.0) == Inf
    @test gamma(-0.0) == -Inf
    @test lgamma(0.0) == Inf
    @test gammasgn(-0.5) == -1.0
    @test gammasgn(-1.5) == 1.0
    @test rgamma(-3.0) == 0.0
    @test zetac(1.0) == Inf
    @test zetac(Inf) == 0.0
    @test digamma(0.0) == -Inf
    @test digamma(-0.0) == Inf
    @test stirling2(5.0, 0.0) == 0.0
    @test stirling2(0.0, 0.0) == 1.0
    @test gen_harmonic(4.0, -1.0) == 10.0
    @test binom(10.0, 3.0) == 120.0

    @test isnan(gamma(Df64(-1.0)))
    @test isinf(gamma(Df64(0.0)))
    @test zetac(Df64(1.0)) == Df64(Inf)
    @test gammasgn(Df64(-0.5)) == Df64(-1.0)
    @test rgamma(Df64(-3.0)) == Df64(0.0)
end

@testset "Julia-facing argument types" begin
    @test gamma(5) == 24.0
    @test gamma(Float32(2.5)) == gamma(2.5)
    @test zeta(2, 1) == zeta(2.0, 1.0)
    @test stirling2(5, 3) == 25.0

    # BigFloat is not silently rounded to Float64.
    @test_throws MethodError gamma(big"2.5")
    @test big(Df64(big"2.5")) == 2.5

    # Mixed real / Df64 promotes to the double-double path.
    @test zeta(Df64(2.0), 1) == zeta(Df64(2.0), Df64(1.0))
    @test beta(Df64(2.0), 3.0) == beta(Df64(2.0), Df64(3.0))
    @test poch(3.0, Df64(4.0)) == poch(Df64(3.0), Df64(4.0))
end

@testset "Df64" begin
    d = Df64(2.5)
    @test d.hi == 2.5
    @test d.lo == 0.0
    @test big(d) == 2.5
    @test Float64(d) == 2.5
    @test isfinite(d) && !isinf(d) && !isnan(d) && !iszero(d)
    @test signbit(Df64(-1.0, 0.0))

    # A two-sum normalises an arbitrary finite pair.
    e = Df64(1.0, 1e-20)
    @test e.hi == 1.0
    @test e.lo == 1e-20

    # Non-finite values keep a zero low word.
    @test Df64(NaN).lo == 0.0
    @test Df64(Inf).lo == 0.0
    @test Df64(1.0, Inf) == Df64(Inf)
    @test Df64(floatmax(), floatmax()) == Df64(Inf)

    # 1/3 needs more than 53 bits; the double-double holds about 32 digits.
    third = Df64(1 // 3)
    @test abs(big(third) - big(1) / 3) / (big(1) / 3) < 1e-30
end

@testset "Float64x2 interface" begin
    for row in ROWS
        got = call_mf2(row.name, row.a, row.b)
        @test got isa Float64x2
        err = at_big_precision() do
            relative_error(BigFloat(got), row.value)
        end
        @test err <= dd_tolerance(row.value)
    end

    # The two-limb representations convert exactly.
    for (hi, lo) in ((1.0, 1e-20), (2.5, 0.0), (1e-300, 1e-320))
        d = Df64(hi, lo)
        @test Df64(Float64x2(d)) === d
    end
    # The Float64x2 methods convert to Df64 internally and back, so their
    # result is bit-identical to converting the Df64 result.
    let d = gamma(Df64(2.5)), mf = gamma(Float64x2(2.5))
        @test getfield(mf, :_limbs) == (d.hi, d.lo)
    end
    @test isnan(Df64(Float64x2(Df64(NaN))))

    # Mixed arguments promote to the double-double path.
    @test zeta(Float64x2(2), 1) isa Float64x2
    @test beta(Float64x2(2), Df64(3)) isa Float64x2
    @test zeta(Df64(2), Float64x2(1)) isa Float64x2

    # Special values survive the conversion.
    @test isinf(gamma(Float64x2(0)))
    @test isnan(gamma(Float64x2(-1)))
end

@testset "Optimization" begin
    target = [1.0, -2.0]
    fg(x) = (sum(abs2, x - target) / 2, x - target)
    for method in (:bfgs, :lbfgs, :lbfgsb, :cg)
        x0 = zeros(2)
        result = minimize(fg, x0; method)
        @test result.converged
        @test result.termination == :GradTol
        @test result.x ≈ target atol = 1e-6
        @test result.value < 1e-12
        @test maximum(abs, result.gradient) < 1e-5
        @test result.evaluations > result.iterations
        @test x0 == zeros(2)
    end
    # Bounded L-BFGS-B clamps target [1.0, -2.0] into [0.0, 0.5] x [-1.0, 1.0]
    b_res = minimize(fg, [0.2, 0.0]; method = :lbfgsb, bounds = [(0.0, 0.5), (-1.0, 1.0)])
    @test b_res.converged
    @test b_res.x ≈ [0.5, -1.0] atol = 1e-6

    # Derivative-free Nelder-Mead
    nm_res = minimize(x -> sum(abs2, x - target), [0.0, 0.0]; method = :nelder_mead, xatol = 1e-8, fatol = 1e-8)
    @test nm_res.converged
    @test nm_res.x ≈ target atol = 1e-6
    nm_b = minimize(x -> sum(abs2, x - target), [0.2, 0.0]; method = :nelder_mead, bounds = [(0.0, 0.5), (-1.0, 1.0)], xatol = 1e-8, fatol = 1e-8)
    @test nm_b.converged
    @test nm_b.x ≈ [0.5, -1.0] atol = 1e-5

    @test_throws ArgumentError minimize(fg, zeros(2); method = :unknown)
    @test_throws DimensionMismatch minimize(x -> (0.0, [0.0]), zeros(2))
    @test minimize(fg, zeros(2)).converged

    # Scalar minimization
    ms_brent = minimize_scalar(x -> (x - 0.25)^2; method = :brent, bracket = (-1.0, 1.0))
    @test ms_brent.converged
    @test ms_brent.x ≈ 0.25 atol = 1e-7
    ms_gold = minimize_scalar(x -> (x - 0.25)^2; method = :golden, bracket = (-1.0, 1.0))
    @test ms_gold.converged
    @test ms_gold.x ≈ 0.25 atol = 1e-7
    ms_bnd = minimize_scalar(x -> (x - 0.25)^2; method = :bounded, bounds = (0.0, 1.0), tol = 1e-9)
    @test ms_bnd.converged
    @test ms_bnd.x ≈ 0.25 atol = 1e-7

    # Scalar root finding
    for method in (:bisect, :brentq, :brenth, :ridder, :toms748)
        rs = root_scalar(x -> x^2 - 2.0; method, bracket = (0.0, 2.0))
        @test rs.converged
        @test rs.root ≈ sqrt(2.0) atol = 1e-10
    end
    rs_sec = root_scalar(x -> x^2 - 2.0; method = :secant, x0 = 1.0, x1 = 2.0)
    @test rs_sec.converged
    @test rs_sec.root ≈ sqrt(2.0) atol = 1e-8
    rs_newt = root_scalar(x -> x^2 - 2.0; method = :newton, x0 = 1.5, fprime = x -> 2x)
    @test rs_newt.converged
    @test rs_newt.root ≈ sqrt(2.0) atol = 1e-10
    rs_hal = root_scalar(x -> x^2 - 2.0; method = :halley, x0 = 1.5, fprime = x -> 2x, fprime2 = _ -> 2.0)
    @test rs_hal.converged
    @test rs_hal.root ≈ sqrt(2.0) atol = 1e-10

    # Vector root finding
    r_hybr = root(x -> [x[1] + x[2] - 3.0, x[1] - x[2] - 1.0], [0.0, 0.0]; method = :hybr)
    @test r_hybr.converged
    @test r_hybr.x ≈ [2.0, 1.0] atol = 1e-8
    r_lm = root(x -> [x[1] - 2.0, 2.0 * (x[1] - 2.0)], [0.0]; method = :lm)
    @test r_lm.converged
    @test r_lm.x ≈ [2.0] atol = 1e-8

    # Nonlinear least squares & curve fitting
    lsq = least_squares(x -> [x[1] + x[2] - 3.0, x[1] - x[2] - 1.0, 0.5 * (x[1] - 2.0)], [0.0, 0.0])
    @test lsq.converged
    @test lsq.x ≈ [2.0, 1.0] atol = 1e-8
    @test lsq.cost < 1e-16

    xd = [0.0, 1.0, 2.0, 3.0, 4.0]
    yd = 2.5 .* xd .+ 1.25
    cf = curve_fit((xs, p) -> p[1] .* xs .+ p[2], xd, yd, [1.0, 0.0])
    @test cf.converged
    @test cf.popt ≈ [2.5, 1.25] atol = 1e-8
    @test size(cf.pcov) == (2, 2)

    cf_sig = curve_fit((xs, p) -> p[1] .* xs, [1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0, 8.0], [1.0]; sigma = 0.5, absolute_sigma = true)
    @test cf_sig.converged
    @test cf_sig.popt ≈ [2.0] atol = 1e-8
    @test cf_sig.pcov[1, 1] ≈ 0.25 / 30.0 atol = 1e-10

    # Linear sum assignment (1-based Julia indices)
    cost = [4.0 1.0 3.0; 2.0 0.0 5.0; 3.0 2.0 2.0]
    lsa = linear_sum_assignment(cost)
    @test lsa.row_ind == [1, 2, 3]
    @test lsa.col_ind == [2, 1, 3]
    @test lsa.total ≈ 5.0
    lsa_max = linear_sum_assignment([1.0 9.0; 4.0 2.0; 3.0 3.0]; maximize = true)
    @test lsa_max.row_ind == [1, 2]
    @test lsa_max.col_ind == [2, 1]
    @test lsa_max.total ≈ 13.0
end

@testset "Interpolation" begin
    f(x) = 1 / (1 + 25x^2)
    x = collect(range(-1.1, 0.9; length = 60))
    fit = aaa(x, f.(x))
    @test fit.converged
    @test fit.max_error < 1e-11
    @test fit(0.25) ≈ f(0.25)
    points = [-0.75, 0.0, 0.25]
    @test fit(points) ≈ f.(points)
    @test isempty(fit(Float64[]))
    @test !aaa(x, f.(x); max_terms = 1).converged
    @test_throws DimensionMismatch aaa(x, [1.0])
    @test_throws ArgumentError aaa(x, f.(x); max_terms = 0)
    @test_throws ArgumentError aaa(Float64[], Float64[])

    # CubicSpline, PchipInterpolator, Akima1DInterpolator
    xs = [0.0, 1.0, 2.0, 3.0, 4.0]
    ys = xs .^ 3
    cs = CubicSpline(xs, ys)
    @test cs(2.5) ≈ 2.5^3 atol = 1e-12
    @test derivative(cs, 1)(2.5) ≈ 3 * 2.5^2 atol = 1e-11
    @test integrate(cs, 0.0, 4.0) ≈ 64.0 atol = 1e-11
    @test antiderivative(cs)(4.0) ≈ 64.0 atol = 1e-11

    pchip = PchipInterpolator([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 1.5, 2.0])
    @test pchip([0.0, 3.0]) ≈ [0.0, 2.0] atol = 1e-14
    @test 1.0 <= pchip(1.5) <= 1.5

    ak = Akima1DInterpolator([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 1.5, 2.0]; method = :makima)
    @test ak(1.0) ≈ 1.0 atol = 1e-14
    @test isnan(ak(-1.0))

    # Floater-Hormann and Barycentric polynomial interpolation
    fh = FloaterHormannInterpolator([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 4.0, 9.0]; d = 3)
    @test fh(0.5) ≈ 0.25 atol = 1e-13
    bary = BarycentricInterpolator([0.0, 1.0, 2.0], [0.0, 1.0, 4.0])
    @test bary(0.5) ≈ 0.25 atol = 1e-13
    @test derivative(bary, 0.5, 1) ≈ 1.0 atol = 1e-13
    @test derivative(bary, [0.5, 1.5], 2) ≈ [2.0, 2.0] atol = 1e-13

    # B-splines
    bs = BSpline([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [-1.0, 2.0, 0.0, -1.0], 2)
    @test bs(2.5) ≈ 1.375 atol = 1e-14
    @test bs(2.5; nu = 1) ≈ 0.5 atol = 1e-14
    @test bs.degree == 2

    ispl = make_interp_spline(xs, ys; k = 3)
    @test ispl(2.5) ≈ 2.5^3 atol = 1e-12
    @test integrate(ispl, 0.0, 4.0) ≈ 64.0 atol = 1e-11

    xl = collect(range(0.0, 1.0; length = 11))
    tl = [0.0, 0.0, 0.0, 0.0, 0.4, 0.7, 1.0, 1.0, 1.0, 1.0]
    lsq_s = make_lsq_spline(xl, 2.0 .* xl .+ 1.0, tl; k = 3)
    @test lsq_s(0.55) ≈ 2.1 atol = 1e-12

    sm_s = make_smoothing_spline([0.0, 1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 0.0, 1.0, 0.0, 1.0]; lam = 0.0)
    @test sm_s(2.0) ≈ 0.0 atol = 1e-12
    sm_gcv = make_smoothing_spline(collect(0.0:1.0:8.0), sin.(0.0:1.0:8.0))
    @test isfinite(sm_gcv(3.5))

    # RegularGridInterpolator and interpn (row-major conversion check!)
    gx = [0.0, 1.0]
    gy = [0.0, 2.0, 4.0]
    gvals = [0.0 2.0 4.0; 1.0 3.0 5.0] # f(x, y) = x + y
    rgi = RegularGridInterpolator((gx, gy), gvals)
    @test rgi((0.5, 1.0)) ≈ 1.5 atol = 1e-14
    @test rgi([1.0, 4.0]) ≈ 5.0 atol = 1e-14
    @test rgi([[0.5, 1.0], [1.0, 4.0]]) ≈ [1.5, 5.0] atol = 1e-14
    @test rgi([0.5 1.0; 1.0 4.0]) ≈ [1.5, 5.0] atol = 1e-14
    @test interpn((gx, gy), gvals, [0.5, 2.0]; method = :slinear) ≈ 2.5 atol = 1e-14
    @test interpn((gx, gy), gvals, [0.2, 3.9]; method = :nearest) ≈ 4.0 atol = 1e-14
    @test_throws ArgumentError rgi((2.0, 1.0))
end

@testset "Additional special functions" begin
    # Error functions & normal distribution (f64 and Float64x2)
    @test erf(0.0) == 0.0
    @test erf(1.0) + erfc(1.0) ≈ 1.0 atol = 1e-15
    @test erfinv(erf(0.75)) ≈ 0.75 atol = 1e-14
    @test erfcinv(erfc(0.75)) ≈ 0.75 atol = 1e-14
    @test erfcx(1.0) ≈ exp(1.0) * erfc(1.0) atol = 1e-15
    @test ndtr(0.0) ≈ 0.5 atol = 1e-15
    @test ndtri(ndtr(1.25)) ≈ 1.25 atol = 1e-14
    @test isapprox(BigFloat(erf(Float64x2(1.0)) + erfc(Float64x2(1.0))), big(1.0); atol = 1e-30)
    @test voigt_profile(0.0, 1.0, 0.0) ≈ 1 / sqrt(2pi) atol = 1e-14
    @test owens_t(0.0, 1.0) ≈ 0.125 atol = 1e-14

    # Incomplete gamma and beta
    @test gammainc(1.0, 2.0) ≈ 1.0 - exp(-2.0) atol = 1e-15
    @test gammaincc(1.0, 2.0) ≈ exp(-2.0) atol = 1e-15
    @test gammaincinv(1.0, 0.5) ≈ log(2.0) atol = 1e-14
    @test gammainccinv(1.0, 0.5) ≈ log(2.0) atol = 1e-14
    @test betainc(2.0, 4.0, 0.25) ≈ 0.3671875 atol = 1e-14
    @test betaincc(2.0, 4.0, 0.25) ≈ 0.6328125 atol = 1e-14
    @test betaincinv(2.0, 4.0, betainc(2.0, 4.0, 0.3)) ≈ 0.3 atol = 1e-14
    @test isapprox(BigFloat(gammaincc(Float64x2(1.0), Float64x2(2.0))), exp(big(-2.0)); rtol = 1e-29)

    # Bessel & Kelvin
    @test j0(0.0) == 1.0
    @test j1(0.0) == 0.0
    @test i0(0.0) == 1.0
    @test jv(0.5, pi / 2) ≈ sqrt(2 / (pi * pi / 2)) atol = 1e-14
    @test yn(2, 1.0) ≈ -1.6506826068162546 atol = 1e-14
    @test kn(0, 1.0) ≈ k0(1.0) atol = 1e-14
    @test iv_ratio(1.0, 2.0) ≈ i1(2.0) / i0(2.0) atol = 1e-14
    @test ber(0.0) == 1.0 && bei(0.0) == 0.0

    # Elliptic, Jacobi, Carlson, AGM
    @test ellipk(0.0) ≈ pi / 2 atol = 1e-15
    @test ellipe(0.0) ≈ pi / 2 atol = 1e-15
    @test agm(1.0, 1.0) == 1.0
    @test elliprf(1.0, 1.0, 1.0) ≈ 1.0 atol = 1e-15
    sn, cn, dn, ph = ellipj(0.5, 0.0)
    @test sn ≈ sin(0.5) atol = 1e-15
    @test cn ≈ cos(0.5) atol = 1e-15
    @test dn ≈ 1.0 atol = 1e-15
    @test ph ≈ 0.5 atol = 1e-15
    sn_dd, cn_dd, _, _ = ellipj(Float64x2(0.5), Float64x2(0.25))
    @test isapprox(BigFloat(sn_dd^2 + cn_dd^2), big(1.0); atol = 1e-29)

    # Exponential / trig / elementary / tuple-return helpers
    @test exprel(0.0) == 1.0
    @test expn(1, 1.0) ≈ exp1(1.0) atol = 1e-15
    @test lambertw(exp(1.0), 0) ≈ 1.0 atol = 1e-14
    @test expit(0.0) == 0.5
    @test logit(0.5) == 0.0
    @test xlogy(0.0, 0.0) == 0.0
    @test powm1(1.0, 5.0) == 0.0
    @test wrightomega(1.0) ≈ 1.0 atol = 1e-14
    si, ci = sici(1.0)
    @test isfinite(si) && isfinite(ci)
    fs, fc = fresnel(0.0)
    @test fs == 0.0 && fc == 0.0
    @test TenferroSci.Specials.sinpi(0.5) == 1.0
    @test TenferroSci.Specials.cospi(0.5) == 0.0

    # Hypergeometric
    @test hyp0f1(0.5, -0.25) ≈ cos(1.0) atol = 1e-14
    @test hyp1f1(1.0, 2.0, 1.0) ≈ exp(1.0) - 1.0 atol = 1e-14
    @test hyperu(1.0, 1.0, 1.0) ≈ exp(1.0) * exp1(1.0) atol = 1e-14
    @test hyp2f1(1.0, 1.0, 2.0, 0.5) ≈ -log(0.5) / 0.5 atol = 1e-14

    # Orthogonal polynomials & Gauss quadrature roots
    @test eval_legendre(2.0, 0.5) ≈ (3 * 0.25 - 1) / 2 atol = 1e-15
    @test eval_chebyt(3.0, 0.5) ≈ cos(3 * acos(0.5)) atol = 1e-14
    @test eval_hermite(2, 1.0) ≈ 2.0 atol = 1e-14
    @test eval_jacobi(2.0, 0.0, 0.0, 0.5) ≈ eval_legendre(2.0, 0.5) atol = 1e-14
    rl = roots_legendre(2)
    @test rl.nodes ≈ [-1 / sqrt(3), 1 / sqrt(3)] atol = 1e-14
    @test rl.weights ≈ [1.0, 1.0] atol = 1e-14
    @test rl.mu ≈ 2.0 atol = 1e-14
    @test length(roots_hermite(4).nodes) == 4

    # Distributions, polygamma, multigammaln, convenience helpers
    @test chdtr(2.0, 2.0) ≈ 1.0 - exp(-1.0) atol = 1e-14
    @test pdtr(0.0, 1.0) ≈ exp(-1.0) atol = 1e-14
    @test bdtr(1.0, 2, 0.5) ≈ 0.75 atol = 1e-14
    @test nbdtr(0, 1, 0.5) ≈ 0.5 atol = 1e-14
    @test stdtr(1.0, 0.0) ≈ 0.5 atol = 1e-14
    @test kolmogorov(0.0) == 1.0
    @test smirnov(1, 0.5) ≈ 0.5 atol = 1e-14
    @test polygamma(1, 1.0) ≈ pi^2 / 6 atol = 1e-13
    @test multigammaln(2.0, 1) ≈ lgamma(2.0) atol = 1e-14
    @test logsumexp([0.0, 0.0]) ≈ log(2.0) atol = 1e-14
    @test softmax([0.0, 0.0]) ≈ [0.5, 0.5] atol = 1e-14
    @test log_softmax([0.0, 0.0]) ≈ [-log(2.0), -log(2.0)] atol = 1e-14
    @test softplus(0.0) ≈ log(2.0) atol = 1e-14
    @test comb(5.0, 2.0) == 10.0
    @test perm(5.0, 2.0) == 20.0
    @test factorial2(5.0) == 15.0
    @test factorialk(5.0, 2) == 15.0
    @test TenferroSci.Specials.factorial(5.0) == 120.0
    @test huber(1.0, 0.5) ≈ 0.125 atol = 1e-15
end

@testset "Numerical integration" begin
    @testset "sampled data" begin
        x = [0.0, 0.5, 1.0, 1.5, 2.0]
        y = x .^ 2

        @test trapezoid(y; dx = 0.5) ≈ 2.75 atol = 1e-14
        @test trapezoid(y; x) ≈ 2.75 atol = 1e-14
        @test trapezoid([1.0, 2.0, 3.0]; x = [4.0, 6.0, 8.0]) ≈ 8.0 atol = 1e-14
        @test trapezoid([5.0]) == 0.0
        @test_throws DimensionMismatch trapezoid(y; x = [0.0, 1.0])

        ct_noinit = cumulative_trapezoid(y; x)
        @test length(ct_noinit) == length(y) - 1
        @test ct_noinit[end] ≈ 2.75 atol = 1e-14
        ct_init = cumulative_trapezoid([-2.0, -1.0, 0.0, 1.0, 2.0]; x = [-2.0, -1.0, 0.0, 1.0, 2.0], initial = 0.0)
        @test ct_init == [0.0, -1.5, -2.0, -1.5, 0.0]
        @test_throws ArgumentError cumulative_trapezoid(Float64[])
        @test_throws ArgumentError cumulative_trapezoid(y; initial = 1.0)
        @test_throws DimensionMismatch cumulative_trapezoid(y; x = [0.0])

        @test simpson(y; dx = 0.5) ≈ 8 / 3 atol = 1e-14
        @test simpson(y; x) ≈ 8 / 3 atol = 1e-14
        xe = [1.0, 2.0, 4.0, 8.0]
        @test simpson(xe .^ 2; x = xe) ≈ 511 / 3 atol = 1e-13
        @test simpson([42.0]) == 0.0
        @test simpson([1.0, 3.0]; dx = 2.0) ≈ 4.0 atol = 1e-14
        @test_throws ArgumentError simpson(Float64[])
        @test_throws DimensionMismatch simpson(y; x = [0.0])

        cs = cumulative_simpson([0.0, 1.0, 4.0, 9.0]; x = [0.0, 1.0, 2.0, 3.0], initial = 0.0)
        @test length(cs) == 4
        @test cs[1] == 0.0
        @test cs[end] ≈ 9.0 atol = 1e-13
        cs_noinit = cumulative_simpson(y; dx = 0.5)
        @test length(cs_noinit) == length(y) - 1
        @test cs_noinit[end] ≈ 8 / 3 atol = 1e-13
        @test_throws ArgumentError cumulative_simpson(Float64[])
        @test_throws ArgumentError cumulative_simpson([0.0, 1.0, 2.0]; x = [0.0, 2.0, 1.0])
        @test_throws DimensionMismatch cumulative_simpson(y; x = [0.0])

        @test romb(y; dx = 0.5) ≈ 8 / 3 atol = 1e-14
        @test romb(collect(0.0:16.0); dx = 1.0) ≈ 128.0 atol = 1e-14
        @test_throws ArgumentError romb([1.0, 2.0, 3.0, 4.0])
    end

    @testset "quadrature rules" begin
        rule = kronrod(3)
        @test length(rule.kronrod_nodes) == 4
        @test length(rule.kronrod_weights) == 4
        @test length(rule.gauss_nodes) == 2
        @test length(rule.gauss_weights) == 2
        @test rule.kronrod_nodes[end] == 0.0
        weight_sum = 2 * sum(rule.kronrod_weights[1:3]) + rule.kronrod_weights[4]
        @test weight_sum ≈ 2.0 atol = 1e-14
        @test rule.gauss_nodes[1] ≈ -sqrt(3 / 5) atol = 1e-14
        @test_throws ArgumentError kronrod(0)
        @test_throws ArgumentError kronrod(-1)
        @test_throws ArgumentError kronrod(513)

        nc2 = newton_cotes(2)
        @test nc2.weights ≈ [1 / 3, 4 / 3, 1 / 3] atol = 1e-15
        @test nc2.error_coefficient ≈ -1 / 90 atol = 1e-15
        nc3_order = newton_cotes(3)
        nc3_pos = newton_cotes([0.0, 1.0, 2.0, 3.0])
        @test nc3_order.weights ≈ nc3_pos.weights atol = 1e-15
        @test nc3_order.error_coefficient ≈ nc3_pos.error_coefficient atol = 1e-15
        @test_throws ArgumentError newton_cotes(0)
        @test_throws ArgumentError newton_cotes(Float64[])
    end

    @testset "fixed_quad and quad" begin
        scale = 3.0
        @test fixed_quad(x -> scale * x^8, 0.0, 1.0; n = 5) ≈ scale / 9 atol = 1e-14
        @test_throws ArgumentError fixed_quad(sin, 0.0, Inf; n = 5)
        @test_throws ArgumentError fixed_quad(sin, 0.0, 1.0; n = 0)
        @test_throws ArgumentError fixed_quad(sin, 0.0, 1.0; n = 1001)

        q1 = quad(sin, 0.0, pi)
        @test q1.converged
        @test q1.ier == :Success
        @test q1.ier_code == 0
        @test q1.value ≈ 2.0 atol = 1e-12
        @test q1.neval == 21
        @test q1.last == 1

        # Improper integral (QAGI): Euler-Mascheroni constant
        q_inf = quad(x -> -exp(-x) * log(x), 0.0, Inf)
        @test q_inf.converged
        @test q_inf.value ≈ Float64(Base.MathConstants.eulergamma) atol = 1e-8

        # Break points (QAGP) and full_output
        q_pts = quad(x -> abs(x - 0.3), 0.0, 1.0; points = [0.3], full_output = true)
        @test q_pts.converged
        @test q_pts.value ≈ 0.29 atol = 1e-12
        @test length(q_pts.alist) == q_pts.last
        @test length(q_pts.blist) == q_pts.last
        @test length(q_pts.rlist) == q_pts.last
        @test length(q_pts.elist) == q_pts.last
        @test length(q_pts.iord) == q_pts.last

        # Closure and Julia exception propagation through callback
        k = 2.5
        @test quad(x -> k * x, 0.0, 2.0).value ≈ 5.0 atol = 1e-14
        @test_throws ErrorException quad(x -> error("boom"), 0.0, 1.0)
        @test_throws ArgumentError quad(sin, 0.0, 1.0; limit = 0)
        @test_throws ArgumentError quad(sin, 0.0, Inf; points = [1.0])
    end

    @testset "tanhsinh and nsum" begin
        ts = tanhsinh(x -> exp(-x^2), -Inf, Inf)
        @test ts.success
        @test ts.status == :Converged
        @test ts.integral ≈ sqrt(pi) atol = 1e-12
        @test ts.maxlevel isa Int
        @test ts.nfev > 0

        ts_log = tanhsinh(x -> -x^2, 0.0, Inf; log = true)
        @test ts_log.success
        @test ts_log.integral ≈ log(sqrt(pi) / 2) atol = 1e-11

        @test_throws ArgumentError tanhsinh(sin, 0.0, 1.0; maxlevel = 25)
        @test_throws ArgumentError tanhsinh(sin, 0.0, 1.0; rtol = -1.0)

        ns = nsum(k -> inv(k^2), 1.0, Inf)
        @test ns.success
        @test ns.status == :Converged
        @test ns.sum ≈ pi^2 / 6 atol = 1e-10
        @test ns.nfev > 0

        ns_fin = nsum(k -> k, 1.0, 10.0; step = 2.0)
        @test ns_fin.success
        @test ns_fin.sum ≈ 25.0 atol = 1e-14

        ns_log = nsum(k -> -2.0 * log(k), 1.0, Inf; log = true)
        @test ns_log.success
        @test ns_log.sum ≈ log(pi^2 / 6) atol = 1e-10

        @test_throws ArgumentError nsum(k -> inv(k^2), 1.0, Inf; rtol = NaN)
    end

    @testset "nquad, dblquad, and tplquad" begin
        # Area between sin and cos on [0, pi/4]: sqrt(2) - 1
        d1 = dblquad((y, x) -> 1.0, 0.0, pi / 4, sin, cos)
        @test d1.converged
        @test d1.value ≈ sqrt(2.0) - 1.0 atol = 1e-12
        @test d1.neval > 0
        @test length(d1.levels) == 2

        # Constant limits
        d2 = dblquad((y, x) -> x * y, 0.0, 2.0, 0.0, 1.0)
        @test d2.converged
        @test d2.value ≈ 1.0 atol = 1e-13

        # Unit 3-simplex volume: 1/6 (checks qfun(x, y) order!)
        t1 = tplquad((z, y, x) -> 1.0, 0.0, 1.0, 0.0, x -> 1.0 - x, 0.0, (x, y) -> 1.0 - x - y)
        @test t1.converged
        @test t1.value ≈ 1 / 6 atol = 1e-12
        @test length(t1.levels) == 3

        # General nquad with dependent bounds
        nq = nquad((x0, x1, x2) -> x0 + x1 + x2, ((x1, x2) -> (0.0, x1), x2 -> (0.0, x2), (0.0, 1.0)))
        @test nq.converged
        @test nq.value ≈ 0.25 atol = 1e-12

        @test_throws ArgumentError nquad(x -> x, ())
        @test_throws ErrorException dblquad((y, x) -> error("nquad boom"), 0.0, 1.0, 0.0, 1.0)
    end
end

@testset "Krylov solvers" begin
    @testset "eigsolve (real and complex)" begin
        A = [2.0 -1.0 0.0; -1.0 2.0 -1.0; 0.0 -1.0 2.0]
        x0 = [1.0, 1.0, 0.5]
        res_sa = eigsolve(A, x0, 2, :SA; krylovdim = 3, maxiter = 10, tol = 1e-12)
        @test res_sa.converged >= 2
        @test length(res_sa.values) >= 2
        @test res_sa.values[1] ≈ 2 - sqrt(2) atol = 1e-12
        @test res_sa.values[2] ≈ 2.0 atol = 1e-12
        @test res_sa.normres[1] <= 1e-11
        @test A * res_sa.vectors[1] ≈ res_sa.values[1] * res_sa.vectors[1] atol = 1e-11

        res_la = eigsolve(A, x0, 1, :LA; krylovdim = 3, maxiter = 10, tol = 1e-12)
        @test res_la.converged >= 1
        @test res_la.values[1] ≈ 2 + sqrt(2) atol = 1e-12

        # Complex Hermitian matrix
        H = ComplexF64[
            2.0 (-1.0 + 0.5im) 0.0
            (-1.0 - 0.5im) 3.0 (-0.5im)
            0.0 (0.5im) 1.0
        ]
        z0 = ComplexF64[1.0 + 0.2im, -0.5 + 0.3im, 0.7 - 0.1im]
        res_h = eigsolve(H, z0, 1, :LM; krylovdim = 3, maxiter = 10, tol = 1e-12)
        @test res_h.converged >= 1
        v = res_h.vectors[1]
        @test v isa Vector{ComplexF64}
        @test H * v ≈ res_h.values[1] * v atol = 1e-11

        # Rank-2 tensor linear map (diagonal operator on 2x3 array)
        weights = [1.0 4.0 9.0; 2.0 5.0 10.0]
        res_t = eigsolve(X -> weights .* X, ones(2, 3), 2, :SA; krylovdim = 6, tol = 1e-12)
        @test res_t.converged >= 2
        @test res_t.values[1] ≈ 1.0 atol = 1e-12
        @test res_t.values[2] ≈ 2.0 atol = 1e-12
        @test size(res_t.vectors[1]) == (2, 3)

        @test_throws ArgumentError eigsolve(A, x0, 1, :LI)
        @test_throws ArgumentError eigsolve(A, x0, 1, :UNKNOWN)
        @test_throws DimensionMismatch eigsolve(A, [1.0, 2.0], 1, :SA)
        @test_throws ErrorException eigsolve(x -> error("op boom"), x0, 1, :SA)
    end

    @testset "linsolve (CG and GMRES, real and complex)" begin
        # SPD system for CG and GMRES
        A = [4.0 -1.0 0.0; -1.0 4.0 -1.0; 0.0 -1.0 4.0]
        x_true = [1.0, 2.0, -1.5]
        b = A * x_true

        sol_cg = linsolve(A, b; method = :cg, tol = 1e-12)
        @test sol_cg.converged
        @test sol_cg.x ≈ x_true atol = 1e-11
        @test sol_cg.normres < 1e-11

        sol_gmres = linsolve(A, b; method = :gmres, tol = 1e-12)
        @test sol_gmres.converged
        @test sol_gmres.x ≈ x_true atol = 1e-11
        @test sol_gmres.normres < 1e-11

        # Shifted nonsymmetric system (a0 * I + a1 * B) * x = b
        B = [3.0 1.0 -0.5; -0.2 2.5 0.4; 0.3 -0.7 4.0]
        a0, a1 = 1.5, 2.0
        b_shift = (a0 * [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0] + a1 * B) * x_true
        sol_shift = linsolve(B, b_shift; method = :gmres, a0, a1, tol = 1e-12)
        @test sol_shift.converged
        @test sol_shift.x ≈ x_true atol = 1e-11

        # Complex Hermitian positive definite (CG) and non-Hermitian (GMRES)
        Hc = ComplexF64[
            5.0 (1.0 - 0.5im) 0.0
            (1.0 + 0.5im) 6.0 (0.5im)
            0.0 (-0.5im) 4.0
        ]
        zc_true = ComplexF64[1.0 + 0.5im, -0.5 + 1.0im, 2.0 - 0.25im]
        bc = Hc * zc_true
        sol_ccg = linsolve(Hc, bc; method = :cg, tol = 1e-12)
        @test sol_ccg.converged
        @test sol_ccg.x isa Vector{ComplexF64}
        @test sol_ccg.x ≈ zc_true atol = 1e-11

        Nc = ComplexF64[
            4.0 (0.5 + 1.0im) -0.2
            (-0.3im) 3.5 (0.4 - 0.2im)
            0.25 (-0.5 + 0.1im) 5.0
        ]
        sol_cgmres = linsolve(Nc, Nc * zc_true; method = :gmres, tol = 1e-12)
        @test sol_cgmres.converged
        @test sol_cgmres.x ≈ zc_true atol = 1e-11

        # Closure on rank-2 array
        diag2 = [2.0 3.0; 4.0 5.0]
        b2 = [4.0 9.0; 8.0 15.0]
        sol_arr = linsolve(X -> diag2 .* X, b2; method = :cg, tol = 1e-12)
        @test sol_arr.converged
        @test sol_arr.x ≈ b2 ./ diag2 atol = 1e-11

        @test_throws ArgumentError linsolve(A, b; method = :unknown)
        @test_throws DimensionMismatch linsolve(A, b, [0.0, 0.0])
        @test_throws ErrorException linsolve(x -> error("lin boom"), b; method = :gmres)
    end
end

@testset "TenferroSpecial tensor ops and AD" begin
    TS = TenferroSci.TenferroSpecial
    x = [0.5 1.0; 1.5 2.0]
    @test TS.lgamma(x) ≈ lgamma.(x) atol = 1e-14
    @test TS.digamma(x) ≈ digamma.(x) atol = 1e-14
    @test TS.polygamma(1, x) ≈ trigamma.(x) atol = 1e-13
    @test TS.i0e(x) ≈ i0e.(x) atol = 1e-14
    @test TS.i1e(x) ≈ i1e.(x) atol = 1e-14

    # Float32 preserves element type and shape
    x32 = Float32[0.5 1.0; 2.0 3.0]
    y32 = TS.lgamma(x32)
    @test y32 isa Matrix{Float32}
    @test size(y32) == (2, 2)
    @test y32 ≈ Float32.(lgamma.(Float64.(x32))) rtol = 1e-6

    # JVP and VJP via semantic_ad_rules
    cot = [2.0 -1.0; 0.5 3.0]
    @test TS.vjp(:lgamma, x, cot) ≈ cot .* digamma.(x) atol = 1e-13
    @test TS.jvp(:lgamma, x, cot) ≈ cot .* digamma.(x) atol = 1e-13
    @test TS.vjp(:digamma, x, cot) ≈ cot .* trigamma.(x) atol = 1e-13
    @test TS.vjp(:polygamma, x, cot; n = 1) ≈ cot .* polygamma.(2, x) atol = 1e-12
    @test TS.vjp(:i0e, x, cot) ≈ cot .* (i1e.(x) .- sign.(x) .* i0e.(x)) atol = 1e-13
    @test TS.vjp(:i1e, [0.0, 1.5], [1.0, 2.0]) ≈ [0.5, 2.0 * (i0e(1.5) - i1e(1.5) / 1.5 - i1e(1.5))] atol = 1e-13

    @test TS.vjp(:lgamma, Float32[1.0, 2.0], Float32[1.0, 1.0]) isa Vector{Float32}
    @test_throws ArgumentError TS.vjp(:unknown, x, cot)
    @test_throws DimensionMismatch TS.vjp(:lgamma, x, [1.0])
end

module CrateImports
using TenferroSci.Specials
using TenferroSci.Optimize
using TenferroSci.Interpolate
using TenferroSci.Integrate
using TenferroSci.TenferroKrylov
end

module TenferroSpecialImports
using TenferroSci.TenferroSpecial
end

@testset "Crate-specific imports" begin
    @test !isdefined(TenferroSci, :Minimize)
    @test CrateImports.gamma === TenferroSci.gamma
    @test CrateImports.Float64x2 === TenferroSci.Float64x2
    @test TenferroSci.Specials.Df64 === TenferroSci.Df64
    @test CrateImports.minimize === TenferroSci.minimize
    @test CrateImports.minimize_scalar === TenferroSci.minimize_scalar
    @test CrateImports.root_scalar === TenferroSci.root_scalar
    @test CrateImports.root === TenferroSci.root
    @test CrateImports.least_squares === TenferroSci.least_squares
    @test CrateImports.curve_fit === TenferroSci.curve_fit
    @test CrateImports.linear_sum_assignment === TenferroSci.linear_sum_assignment
    @test CrateImports.aaa === TenferroSci.aaa
    @test CrateImports.CubicSpline === TenferroSci.CubicSpline
    @test CrateImports.make_interp_spline === TenferroSci.make_interp_spline
    @test CrateImports.RegularGridInterpolator === TenferroSci.RegularGridInterpolator
    @test CrateImports.erf === TenferroSci.erf
    @test CrateImports.hyp2f1 === TenferroSci.hyp2f1
    @test CrateImports.roots_legendre === TenferroSci.roots_legendre
    @test CrateImports.trapezoid === TenferroSci.trapezoid
    @test CrateImports.cumulative_trapezoid === TenferroSci.cumulative_trapezoid
    @test CrateImports.simpson === TenferroSci.simpson
    @test CrateImports.cumulative_simpson === TenferroSci.cumulative_simpson
    @test CrateImports.romb === TenferroSci.romb
    @test CrateImports.quad === TenferroSci.quad
    @test CrateImports.fixed_quad === TenferroSci.fixed_quad
    @test CrateImports.kronrod === TenferroSci.kronrod
    @test CrateImports.newton_cotes === TenferroSci.newton_cotes
    @test CrateImports.tanhsinh === TenferroSci.tanhsinh
    @test CrateImports.nsum === TenferroSci.nsum
    @test CrateImports.nquad === TenferroSci.nquad
    @test CrateImports.dblquad === TenferroSci.dblquad
    @test CrateImports.tplquad === TenferroSci.tplquad
    @test CrateImports.eigsolve === TenferroSci.eigsolve
    @test CrateImports.linsolve === TenferroSci.linsolve
    @test TenferroSpecialImports.lgamma === TenferroSci.TenferroSpecial.lgamma
    @test TenferroSpecialImports.vjp === TenferroSci.TenferroSpecial.vjp
end
