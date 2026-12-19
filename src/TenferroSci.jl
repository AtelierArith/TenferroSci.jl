"""
    TenferroSci

Special functions, unconstrained optimization, rational approximation,
numerical integration, and Krylov solvers from
[tenferro-sci-rs](https://github.com/tensor4all/tenferro-sci-rs),
called through [RustCall.jl](https://github.com/AtelierArith/RustCall.jl).

The Rust facade wraps the upstream `tsci-specials`, `tsci-optimize`,
`tsci-interpolate`, `tsci-integrate`, `tenferro-krylov`, and `tenferro-special`
crates. The special-function bindings offer two evaluation strategies:

* `Float64` uses kernels ported from SciPy's xsf, so the results agree with
  `scipy.special` to within a few ulp.
* The double-double path (about 32 significant digits) uses
  precision-adaptive algorithms written from DLMF. Pass `Float64x2` from
  MultiFloats.jl (re-exported here) — converted to `Df64` internally, with the
  result converted back — or `TenferroSci.Df64` directly.

```julia
julia> gamma(5.0)
24.0

julia> zeta(2.0, 1.0) ≈ pi^2 / 6
true

julia> y = gamma(Float64x2(2.5)); big(y)
1.3293403881791370204736256125058588870981620920917903461603558...

julia> isapprox(big(y), big"1.3293403881791370204736256125058588870981620920917903461603558"; rtol=1e-30)
true
```

Domain errors and overflow are values, not exceptions: the result is `NaN`
outside the domain and at poles whose sign is undefined, and `±Inf` at poles
with a definite sign or on overflow, as in SciPy.

The `Float64` methods accept `Float64`, `Float32`, `Float16`, integers,
rationals and irrationals. `BigFloat` is refused rather than silently rounded
to 53 bits; use `Df64` for about 32 digits, or `SpecialFunctions.jl` when you
need `BigFloat`.

The exported names are `scipy.special` names. `Base` exports none of them
except through `SpecialFunctions.jl`, so qualify the call when both packages
are loaded.

# Scope

Load individual crates' Julia APIs with `using TenferroSci.Specials`,
`using TenferroSci.Optimize`, `using TenferroSci.Interpolate`,
`using TenferroSci.Integrate`, `using TenferroSci.TenferroKrylov`, or
`using TenferroSci.TenferroSpecial`.

`TenferroSci.Optimize` exposes `minimize` (`:bfgs`, `:lbfgs`, `:lbfgsb`, `:cg`,
`:nelder_mead`), `minimize_scalar`, `root_scalar`, `root`, `least_squares`,
`curve_fit`, and `linear_sum_assignment`. `TenferroSci.Interpolate` exposes
`aaa`, `CubicSpline`, `PchipInterpolator`, `Akima1DInterpolator`,
`FloaterHormannInterpolator`, `BarycentricInterpolator`, `BSpline`,
`make_interp_spline`, `make_lsq_spline`, `make_smoothing_spline`,
`RegularGridInterpolator`, and `interpn`. `TenferroSci.Integrate` exposes
`trapezoid`, `cumulative_trapezoid`, `simpson`, `cumulative_simpson`, `romb`,
`quad`, `fixed_quad`, `kronrod`, `newton_cotes`, `tanhsinh`, `nsum`, `nquad`,
`dblquad`, and `tplquad`.
`TenferroSci.TenferroKrylov` exposes `eigsolve` (Lanczos) and `linsolve`
(CG and restarted GMRES) for real and complex arrays.
`TenferroSci.TenferroSpecial` exposes tensor-valued `lgamma`, `digamma`,
`polygamma`, `i0e`, `i1e` and their autodiff `jvp`/`vjp` rules. `TenferroSci.Specials`
exposes the real special-function families (gamma, incomplete gamma/beta,
error/Fresnel/normal, Bessel/Kelvin, elliptic/Jacobi/Carlson, hypergeometric,
orthogonal polynomials, statistical distributions, convenience helpers, and
Gauss quadrature roots).
"""
module TenferroSci

using RustCall

# The crate is scanned, built and bound while this package is precompiled.
# `submodule` names the generated module `TenferroSci.Bindings`; the bindings
# are implementation detail, the public API is defined below.
@rust_crate joinpath(@__DIR__, "..", "rust", "tenferro_sci_ffi") submodule = "Bindings"

include("crates/Specials.jl")
include("crates/Optimize.jl")
include("crates/Interpolate.jl")
include("crates/Integrate.jl")
include("crates/TenferroKrylov.jl")
include("crates/TenferroSpecial.jl")

using .Specials: Df64
using .Specials
using .Optimize
using .Interpolate: AaaApproximation
using .Interpolate
using .Integrate
using .TenferroKrylov

public Specials, Optimize, Interpolate, Integrate, TenferroKrylov, TenferroSpecial

export gamma, lgamma, gammasgn, rgamma, digamma, zeta, beta, lbeta, poch,
    lgam1p, binom, zetac, trigamma, digammainv, gen_harmonic, stirling2,
    Float64x2,
    ellipk, ellipkm1, ellipe, ellipkinc, ellipeinc, ellipj,
    elliprc, elliprd, elliprf, elliprg, elliprj, agm,
    cosm1, log1pmx, exprel, exp1, expi, scaled_exp1, expn, sici, shichi,
    spence, lambertw, xlogy, xlog1py, logit, expit, log_expit,
    sindg, cosdg, tandg, cotdg, radian, powm1,
    erf, erfc, erfcx, erfi, dawsn, voigt_profile, erfinv, erfcinv,
    ndtr, log_ndtr, ndtri, ndtri_exp, owens_t, fresnel,
    ber, bei, ker, kei, berp, beip, kerp, keip,
    j0, j1, y0, y1, i0, i0e, i1, i1e, k0, k0e, k1, k1e, kn, yn,
    jv, jve, iv_ratio, iv_ratio_c, besselpoly,
    hyp0f1, hyp1f1, hyperu, hyp2f1,
    gammainc, gammaincc, gammaincinv, gammainccinv,
    betainc, betaincc, betaincinv, betainccinv,
    polygamma, multigammaln, wrightomega,
    eval_jacobi, eval_sh_jacobi, eval_gegenbauer, eval_chebyt, eval_chebyu,
    eval_chebyc, eval_chebys, eval_sh_chebyt, eval_sh_chebyu,
    eval_legendre, eval_sh_legendre, eval_laguerre, eval_genlaguerre,
    eval_hermite, eval_hermitenorm, pmv,
    chdtr, chdtrc, chdtri, pdtr, pdtrc, pdtri,
    bdtr, bdtrc, bdtri, nbdtr, nbdtrc, nbdtri,
    fdtr, fdtrc, fdtri, gdtr, gdtrc, stdtr, stdtrit, stdtridf,
    kolmogorov, kolmogc, kolmogp, kolmogi, kolmogci,
    smirnov, smirnovc, smirnovp, smirnovi, smirnovci,
    logsumexp, softmax, log_softmax, softplus,
    comb, perm, factorial2, factorialk,
    entr, rel_entr, kl_div, huber, pseudo_huber, diric,
    roots_legendre, roots_chebyt, roots_chebyu, roots_hermite,
    roots_hermitenorm, roots_laguerre, roots_genlaguerre,
    roots_jacobi, roots_gegenbauer,
    minimize, minimize_scalar, root_scalar, root, least_squares, curve_fit,
    linear_sum_assignment,
    aaa, CubicSpline, PchipInterpolator, Akima1DInterpolator,
    FloaterHormannInterpolator, BarycentricInterpolator, BSpline,
    make_interp_spline, make_lsq_spline, make_smoothing_spline,
    RegularGridInterpolator, interpn, derivative, antiderivative, integrate,
    trapezoid, cumulative_trapezoid, simpson, cumulative_simpson, romb,
    quad, fixed_quad, kronrod, newton_cotes, tanhsinh, nsum,
    nquad, dblquad, tplquad,
    eigsolve, linsolve

end # module TenferroSci
