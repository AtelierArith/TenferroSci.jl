"""
    TenferroSci

Special functions, unconstrained optimization, rational approximation,
numerical integration, and Krylov solvers from
[tenferro-sci-rs](https://github.com/tensor4all/tenferro-sci-rs),
called through [RustCall.jl](https://github.com/AtelierArith/RustCall.jl).

The Rust facade wraps the upstream `tsci-specials`, `tsci-optimize`,
`tsci-interpolate`, `tsci-integrate`, and `tenferro-krylov` crates. The
special-function bindings offer two evaluation strategies:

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
`using TenferroSci.Integrate`, or `using TenferroSci.TenferroKrylov`.

`minimize` supports BFGS and L-BFGS. `aaa` fits barycentric rational
approximations to real samples. `TenferroSci.Integrate` exposes `trapezoid`,
`cumulative_trapezoid`, `simpson`, `cumulative_simpson`, `romb`, `quad`,
`fixed_quad`, `kronrod`, `newton_cotes`, `tanhsinh`, and `nsum`.
`TenferroSci.TenferroKrylov` exposes `eigsolve` (Lanczos) and `linsolve`
(CG and restarted GMRES) for real and complex arrays.

The following special functions are available:

`gamma`, `lgamma`, `gammasgn`, `rgamma`, `digamma`, `zeta`, `beta`, `lbeta`,
`poch`, `lgam1p`, `binom`, `zetac`, `trigamma`, `digammainv`, `gen_harmonic`,
`stirling2`.

The other families in `tsci-specials` (`erf`, Bessel, elliptic, orthogonal
polynomials, `fermi_dirac`, `bose_einstein`, …) are not bound yet.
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

using .Specials: gamma, lgamma, gammasgn, rgamma, digamma, zeta, beta, lbeta, poch,
    lgam1p, binom, zetac, trigamma, digammainv, gen_harmonic, stirling2, Float64x2, Df64
using .Optimize: minimize
using .Interpolate: aaa, AaaApproximation
using .Integrate: trapezoid, cumulative_trapezoid, simpson, cumulative_simpson, romb,
    quad, fixed_quad, kronrod, newton_cotes, tanhsinh, nsum
using .TenferroKrylov: eigsolve, linsolve

public Specials, Optimize, Interpolate, Integrate, TenferroKrylov

export gamma, lgamma, gammasgn, rgamma, digamma, zeta, beta, lbeta, poch,
    lgam1p, binom, zetac, trigamma, digammainv, gen_harmonic, stirling2,
    Float64x2, minimize, aaa,
    trapezoid, cumulative_trapezoid, simpson, cumulative_simpson, romb,
    quad, fixed_quad, kronrod, newton_cotes, tanhsinh, nsum,
    eigsolve, linsolve

end # module TenferroSci
