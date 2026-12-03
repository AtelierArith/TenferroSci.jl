# TenferroSci.jl

Julia bindings for special functions, unconstrained optimization, and rational approximation from
[tenferro-sci-rs](https://github.com/tensor4all/tenferro-sci-rs), called through
[RustCall.jl](https://github.com/AtelierArith/RustCall.jl).

Special functions come from [`specials`](https://github.com/tensor4all/tenferro-sci-rs/tree/main/crates/specials),
which provides two evaluation paths for the supported functions:

* `Float64` uses kernels ported from SciPy's xsf, so results agree with
  `scipy.special` to within a few ulp.
* `Float64x2` (from MultiFloats.jl, about 32 significant digits) selects the
  double-double path, which uses precision-adaptive algorithms written from
  DLMF. Internally the value is the two-limb `TenferroSci.Df64`; the upstream
  test suite checks that path against mpmath with tolerances around 1e-29.

This package exposes both paths with the same names as `scipy.special`.

## Status

The gamma family of `specials` is bound:

`gamma`, `lgamma`, `gammasgn`, `rgamma`, `digamma`, `zeta`, `beta`, `lbeta`,
`poch`, `lgam1p`, `binom`, `zetac`, `trigamma`, `digammainv`, `gen_harmonic`,
`stirling2`.

The other families re-exported by `specials` (`fermi_dirac`, `bose_einstein`,
`debye`, `coulomb`, `whittaker`, …) are not bound yet. See
[Roadmap](#Roadmap).

The Rust facade pins `specials`, `minimize`, and `interpolate` to the same upstream
commit in `rust/tenferro_sci_ffi/Cargo.toml`.

## Julia modules

| Julia import | Rust crate | API |
| --- | --- | --- |
| `using TenferroSci.Specials` | `specials` | Special functions and `Float64x2` |
| `using TenferroSci.Minimize` | `minimize` | `minimize` with BFGS and L-BFGS |
| `using TenferroSci.Interpolate` | `interpolate` | `aaa` rational approximation |

The same functions are also available through `using TenferroSci`.

## Optimization and interpolation

```julia
using TenferroSci.Minimize
using TenferroSci.Interpolate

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
```

`minimize` takes a function returning the objective value and gradient. It
supports `:bfgs` (default) and `:lbfgs` with the upstream SciPy-compatible
defaults. `aaa` fits real samples and returns a callable approximation with
convergence status and maximum residual. Both interfaces use Float64 arithmetic.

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
       specials::gamma::<f64>  or  specials::gamma::<xprec::Df64>
```

`specials` is generic over `Real`, but `#[julia]` cannot bind a generic Rust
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
against SciPy's xsref tables and mpmath; see the `specials` crate documentation.

Rust side:

```bash
cd rust/tenferro_sci_ffi
cargo fmt --check
cargo clippy --release -- -D warnings
cargo build --release
```

## Roadmap

* Bind the remaining `specials` families re-exported from
  `few_special_functions` (Fermi–Dirac, Bose–Einstein, Debye, Coulomb,
  Whittaker, Marcum Q, …).
* Follow upstream as it adds error functions, Bessel functions, incomplete
  gamma/beta, elliptic integrals and the rest of the SciPy special-function
  set.
* Support `Float64x3`/`Float64x4` natively. The Rust algorithms truncate at the
  scalar type's epsilon, so this needs a three- or four-limb Rust type
  implementing `specials::Real`; until then, round to `Float64x2` explicitly.
* Once tenferro-sci-rs publishes `tenferro-krylov`, `tenferro-optimize` and the
  other crates, bind them the same way.

## License

The Julia package and the FFI crate are MIT OR Apache-2.0. The ported code in
`specials` keeps its upstream licenses (xsf/Cephes BSD-3-Clause, BSL-1.0, MIT);
see the upstream crate.
