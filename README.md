# TenferroSci.jl

Julia bindings for special functions, unconstrained optimization, rational
approximation, numerical integration, and Krylov solvers from
[tenferro-sci-rs](https://github.com/tensor4all/tenferro-sci-rs), called through
[RustCall.jl](https://github.com/AtelierArith/RustCall.jl).

Special functions come from [`tsci-specials`](https://github.com/tensor4all/tenferro-sci-rs/tree/main/crates/tsci-specials),
which provides two evaluation paths for the supported functions:

* `Float64` uses kernels ported from SciPy's xsf, so results agree with
  `scipy.special` to within a few ulp.
* `Float64x2` (from MultiFloats.jl, about 32 significant digits) selects the
  double-double path, which uses precision-adaptive algorithms written from
  DLMF. Internally the value is the two-limb `TenferroSci.Df64`; the upstream
  test suite checks that path against mpmath with tolerances around 1e-29.

This package exposes both paths with the same names as `scipy.special`.

The Rust facade pins tenferro-sci-rs v0.18.0 and uses tenferro-rs v0.17.0.

## Status

`TenferroSci.Specials` binds the real `tsci-specials` families in both `Float64`
and `Float64x2` / `Df64` (where upstream provides generic double-double
implementations):

* Gamma & polygamma: `gamma`, `lgamma`, `gammasgn`, `rgamma`, `digamma`,
  `trigamma`, `digammainv`, `polygamma`, `multigammaln`, `zeta`, `zetac`,
  `beta`, `lbeta`, `poch`, `lgam1p`, `binom`, `gen_harmonic`, `stirling2`,
  `wrightomega`
* Incomplete gamma & beta: `gammainc`, `gammaincc`, `gammaincinv`,
  `gammainccinv`, `betainc`, `betaincc`, `betaincinv`, `betainccinv`
* Error functions, Fresnel & normal distribution: `erf`, `erfc`, `erfcx`,
  `erfi`, `dawsn`, `erfinv`, `erfcinv`, `ndtr`, `log_ndtr`, `ndtri`,
  `ndtri_exp`, `fresnel`, `owens_t`, `voigt_profile`
* Bessel & Kelvin: `j0`, `j1`, `y0`, `y1`, `i0`, `i0e`, `i1`, `i1e`, `k0`,
  `k0e`, `k1`, `k1e`, `kn`, `yn`, `jv`, `jve`, `iv_ratio`, `iv_ratio_c`,
  `besselpoly`, `ber`, `bei`, `ker`, `kei`, `berp`, `beip`, `kerp`, `keip`
* Elliptic & AGM: `ellipk`, `ellipkm1`, `ellipe`, `ellipkinc`, `ellipeinc`,
  `ellipj`, `elliprc`, `elliprd`, `elliprf`, `elliprg`, `elliprj`, `agm`
* Hypergeometric: `hyp0f1`, `hyp1f1`, `hyperu`, `hyp2f1`
* Orthogonal polynomials & Gauss quadrature roots: `eval_jacobi`,
  `eval_sh_jacobi`, `eval_gegenbauer`, `eval_chebyt`, `eval_chebyu`,
  `eval_chebyc`, `eval_chebys`, `eval_sh_chebyt`, `eval_sh_chebyu`,
  `eval_legendre`, `eval_sh_legendre`, `eval_laguerre`, `eval_genlaguerre`,
  `eval_hermite`, `eval_hermitenorm`, `pmv`, `roots_legendre`, `roots_chebyt`,
  `roots_chebyu`, `roots_hermite`, `roots_hermitenorm`, `roots_laguerre`,
  `roots_genlaguerre`, `roots_jacobi`, `roots_gegenbauer`
* Statistical distributions: `chdtr`, `chdtrc`, `chdtri`, `pdtr`, `pdtrc`,
  `pdtri`, `bdtr`, `bdtrc`, `bdtri`, `nbdtr`, `nbdtrc`, `nbdtri`, `fdtr`,
  `fdtrc`, `fdtri`, `gdtr`, `gdtrc`, `stdtr`, `stdtrit`, `stdtridf`,
  `kolmogorov`, `kolmogc`, `kolmogp`, `kolmogi`, `kolmogci`, `smirnov`,
  `smirnovc`, `smirnovp`, `smirnovi`, `smirnovci`
* Exponential, trig, elementary & convenience helpers: `cosm1`, `log1pmx`,
  `exprel`, `exp1`, `expi`, `scaled_exp1`, `expn`, `sici`, `shichi`, `spence`,
  `lambertw`, `xlogy`, `xlog1py`, `logit`, `expit`, `log_expit`, `sindg`,
  `cosdg`, `tandg`, `cotdg`, `radian`, `powm1`, `logsumexp`, `softmax`,
  `log_softmax`, `softplus`, `comb`, `perm`, `factorial2`, `factorialk`,
  `entr`, `rel_entr`, `kl_div`, `huber`, `pseudo_huber`, `diric` (plus
  `TenferroSci.Specials.{sinpi,cospi,exp2,exp10,cbrt,expm1,log1p,factorial}`,
  kept non-exported to avoid colliding with `Base`).

The Rust facade pins `tsci-specials`, `tsci-optimize`, `tsci-interpolate`,
`tsci-integrate`, `tenferro-krylov`, and `tenferro-special` to the same
upstream commit in `rust/tenferro_sci_ffi/Cargo.toml`.

## Julia modules

| Julia import | Rust crate | API |
| --- | --- | --- |
| `using TenferroSci.Specials` | `tsci-specials` | Real special functions (`Float64` / `Float64x2`), distributions, orthogonal polynomials, Gauss roots |
| `using TenferroSci.Optimize` | `tsci-optimize` | `minimize` (`:bfgs`, `:lbfgs`, `:lbfgsb`, `:cg`, `:nelder_mead`), `minimize_scalar`, `root_scalar`, `root`, `least_squares`, `curve_fit`, `linear_sum_assignment` |
| `using TenferroSci.Interpolate` | `tsci-interpolate` | `aaa`, `CubicSpline`, `PchipInterpolator`, `Akima1DInterpolator`, `FloaterHormannInterpolator`, `BarycentricInterpolator`, `BSpline`, `make_interp_spline`, `make_lsq_spline`, `make_smoothing_spline`, `RegularGridInterpolator`, `interpn` |
| `using TenferroSci.Integrate` | `tsci-integrate` | `trapezoid`, `cumulative_trapezoid`, `simpson`, `cumulative_simpson`, `romb`, `quad`, `fixed_quad`, `kronrod`, `newton_cotes`, `tanhsinh`, `nsum`, `nquad`, `dblquad`, `tplquad` |
| `using TenferroSci.TenferroKrylov` | `tenferro-krylov` | `eigsolve` (Lanczos) and `linsolve` (CG, GMRES) |
| `using TenferroSci.TenferroSpecial` | `tenferro-special` | Tensor `lgamma`, `digamma`, `polygamma`, `i0e`, `i1e` (`Float32` / `Float64`) and `jvp` / `vjp` AD |

The same functions are also available through `using TenferroSci`.

## Optimization, interpolation, integration, and Krylov solvers

```julia
using TenferroSci.Optimize
using TenferroSci.Interpolate
using TenferroSci.Integrate
using TenferroSci.TenferroKrylov

fg(x) = (sum(abs2, x) / 2, x)
result = minimize(fg, [2.0, -1.0]; method = :lbfgs)
result.x           # minimizer estimate
result.termination # upstream stopping reason

x = range(-1.0, 1.0; length = 41)
f(x) = inv(1 + 25x^2)
fit = aaa(x, f.(x))
fit(0.25)
fit([-0.25, 0.0, 0.25])
fit.converged

q = quad(sin, 0.0, pi)
q.value            # ≈ 2.0
ts = tanhsinh(x -> exp(-x^2), -Inf, Inf)
ts.integral        # ≈ sqrt(pi)
s = nsum(k -> inv(k^2), 1.0, Inf)
s.sum              # ≈ pi^2 / 6

A = [2.0 -1.0 0.0; -1.0 2.0 -1.0; 0.0 -1.0 2.0]
eig = eigsolve(A, [1.0, 1.0, 0.5], 2, :SA)
eig.values         # ≈ [2 - sqrt(2), 2.0]
sol = linsolve(A, [1.0, 0.0, 1.0]; method = :cg)
sol.x              # ≈ [1.0, 1.0, 1.0]
```

`minimize` takes a function returning the objective value and gradient. It
supports `:bfgs` (default) and `:lbfgs` with the upstream SciPy-compatible
defaults. `aaa` fits real samples and returns a callable approximation with
convergence status and maximum residual. `TenferroSci.Integrate` provides
sampled-data integration (`trapezoid`, `cumulative_trapezoid`, `simpson`,
`cumulative_simpson`, `romb`), Gauss-Kronrod and Newton-Cotes rules
(`kronrod`, `newton_cotes`), fixed-order and QUADPACK adaptive quadrature
(`fixed_quad`, `quad`), double-exponential quadrature (`tanhsinh`), and
series summation (`nsum`). `TenferroSci.TenferroKrylov` provides thick-restart
Lanczos (`eigsolve`) and CG / restarted GMRES (`linsolve`) over `Float64` and
`ComplexF64` arrays of arbitrary rank, accepting either a matrix or a linear-map
callable.

## Installation

Julia 1.12 or later is required (RustCall.jl uses Julia's `@rust_crate`
precompilation support). RustCall.jl 0.10.7 or later is required. The Rust
facade requires Rust 1.96 or later. RustCall.jl can provision a Rust toolchain
through Julia artifacts when one is unavailable on `PATH`.

```julia
using Pkg
Pkg.develop(url = "https://github.com/atelierarith/TenferroSci.jl")
```

The first load scans and compiles the Rust crate. Later loads use RustCall's
cache; editing the Rust sources triggers a rebuild.

## Usage

```julia
julia> using TenferroSci

julia> gamma(5.0)
24.0

julia> zeta(2.0, 1.0) ≈ pi^2 / 6
true

julia> beta(2.0, 3.0)
0.08333333333333333

julia> stirling2(10.0, 7.0)
5880.0
```

### High precision

The high-precision interface is `Float64x2` from
[MultiFloats.jl](https://github.com/dzhang314/MultiFloats.jl), re-exported by
this package. The argument is converted to the internal `Df64` type, the
double-double method of the special function runs, and the result is converted
back to `Float64x2`. Both conversions are exact — the two types are the same
two-limb pair `hi + lo` — so the result keeps the ~32 digits of the Rust
algorithms and supports MultiFloats' correctly rounded arithmetic:

```julia
julia> using TenferroSci

julia> x = Float64x2(2.5);

julia> y = gamma(x);

julia> y isa Float64x2
true

julia> y * y / x
3.5000000000000000000000000000000000

julia> isapprox(BigFloat(y), big"1.3293403881791370204736256125058588870981620920917903461603558"; rtol = 1e-30)
true
```

`TenferroSci.Df64`, `Float64x2`, `Float64` and integers can be mixed in binary
calls; the result is a `Float64x2` when either argument is:

```julia
julia> zeta(Float64x2(2), 1)
Float64x2(1.6449340668482264)
```

Only `Float64x2` is accepted. The Rust algorithms are two-limb, so a
`Float64x3` or `Float64x4` must be rounded explicitly with `Float64x2(x)`, and
the result then has about 32 digits, not 48 or 64. Conversion preserves `Inf`
and `NaN`; MultiFloats itself turns `Inf` into `NaN` in arithmetic, so do not
continue arithmetic from a special value.

#### Internal representation: `TenferroSci.Df64`

`Df64` is the two-limb type used at the Rust boundary. It is not exported, but
remains available as `TenferroSci.Df64` for callers that want the raw
representation:

```julia
julia> x = TenferroSci.Df64(2.5);

julia> y = gamma(x);

julia> big(y)
1.329340388179137020473625612505858887098162092091790346160355...

julia> isapprox(big(y), big"1.3293403881791370204736256125058588870981620920917903461603558"; rtol = 1e-30)
true
```

`Df64` is not a subtype of `Real` and has no arithmetic of its own. It supports
the functions here, conversion with `big`, `Float64` and `Float64x2`, and
`isnan`, `isinf`, `isfinite`, `iszero`, `signbit`. It is an immutable pair
`hi + lo`; the constructor normalises any finite pair with a two-sum.

The `Float64` methods accept `Float64`, `Float32`, `Float16`, integers,
rationals and irrationals. `BigFloat` is refused rather than silently rounded
to 53 bits; use `Float64x2`/`Df64` for about 32 digits, or
`SpecialFunctions.jl` when you need `BigFloat`.

Domain errors and overflow are values, not exceptions, following SciPy: `NaN`
outside the domain and at poles whose sign is undefined, `±Inf` at poles with a
definite sign and on overflow.

When `SpecialFunctions.jl` is also loaded, qualify calls: both packages export
the same `scipy.special` names.

## How it works

```
Julia: TenferroSci.gamma(x)
        │  Float64 → f64 method
        │  Float64x2 → Df64 → *_dd method → Float64x2
        ▼
Rust:  rust/tenferro_sci_ffi/src/lib.rs   (#[julia] wrappers, concrete types)
        │
        ▼
       tsci_specials::gamma::<f64>  or  tsci_specials::gamma::<xprec::Df64>
```

`tsci-specials` is generic over `Real`, but `#[julia]` cannot bind a generic Rust
function: an `extern "C"` entry point needs concrete types. The wrapper crate
therefore instantiates each function twice, once for `f64` and once for
`xprec::Df64`.

The double-double functions return an owned `Dd` with
`#[rustcall_owned_return(Dd)]`; the Julia wrapper reads `hi` and `lo` and lets
the handle be collected. Each `Df64` call therefore performs one Rust
allocation; the arithmetic itself dominates.

The generated low-level module is available as `TenferroSci.Bindings` — for
example `TenferroSci.Bindings.gamma(2.5)` calls the raw `f64` binding without
the Julia conversion layer. It is implementation detail and may change.

## Testing

```julia
using Pkg
Pkg.test()
```

`test/reference_values.csv` holds mpmath values at 120 decimal digits for 79
argument sets (`uv run test/gen_reference.py` regenerates it). The test suite
checks the `Float64` path against them with xsf-level tolerances and the `Df64`
path with 5e-27 relative tolerance, plus the special values, argument
conversion, and the `Df64` constructor.

These tests cover the FFI boundary (argument order, `hi`/`lo` packing, return
values). The algorithms themselves are validated upstream in tenferro-sci-rs
against SciPy's xsref tables and mpmath; see the `tsci-specials` crate documentation.

Rust side:

```bash
cd rust/tenferro_sci_ffi
cargo fmt --check
cargo clippy --release -- -D warnings
cargo build --release
```

## Roadmap

* Bind the remaining `tsci-specials` families (error functions, Bessel
  functions, incomplete gamma/beta, elliptic integrals, orthogonal polynomials,
  distributions, hypergeometric functions, and the families re-exported from
  `few_special_functions`).
* Bind the remaining `tsci-optimize` and `tsci-interpolate` routines (`lbfgsb`,
  `cg`, `nelder_mead`, `root`, `least_squares`, `curve_fit`, splines, grid
  interpolation, …).
* Support `Float64x3`/`Float64x4` natively. The Rust algorithms truncate at the
  scalar type's epsilon, so this needs a three- or four-limb Rust type
  implementing `tsci_specials::Real`; until then, round to `Float64x2` explicitly.
* Once tenferro-sci-rs adds `tenferro-optimize`, `tenferro-integrate`,
  `tenferro-interpolate`, and the other crates, bind them the same way.

## License

The Julia package and the FFI crate are MIT OR Apache-2.0. The ported code in
`tsci-specials` keeps its upstream licenses (xsf/Cephes BSD-3-Clause, BSL-1.0, MIT);
see the upstream crate.
