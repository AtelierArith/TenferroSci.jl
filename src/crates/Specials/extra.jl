# Additional `tsci-specials` families: error functions, incomplete gamma/beta,
# Bessel & Kelvin, elliptic integrals & Jacobi/Carlson forms, hypergeometric,
# orthogonal polynomials, statistical distributions, convenience helpers, and
# Gauss quadrature roots.

import RustCall

function _unwrap_special(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

@inline _dd3(f, a::Df64, b::Df64, c::Df64) = unpack_dd(f(a.hi, a.lo, b.hi, b.lo, c.hi, c.lo))
@inline _dd4(f, a::Df64, b::Df64, c::Df64, d::Df64) =
    unpack_dd(f(a.hi, a.lo, b.hi, b.lo, c.hi, c.lo, d.hi, d.lo))

const DDInput = Union{F64Input,Df64}
const MF2Input = Union{F64Input,Df64,MF2}

_to_df64(x::Df64) = x
_to_df64(x::MF2) = Df64(x)
_to_df64(x::F64Input) = Df64(x)

function _unpack_pair_f64(handle)
    try
        return (handle.first, handle.second)
    finally
        finalize(handle)
    end
end

function _unpack_pair_dd(handle)
    try
        return (Df64(handle.first_hi, handle.first_lo), Df64(handle.second_hi, handle.second_lo))
    finally
        finalize(handle)
    end
end

function _unpack_quad_f64(handle)
    try
        return (handle.sn, handle.cn, handle.dn, handle.ph)
    finally
        finalize(handle)
    end
end

function _unpack_quad_dd(handle)
    try
        return (
            Df64(handle.sn_hi, handle.sn_lo),
            Df64(handle.cn_hi, handle.cn_lo),
            Df64(handle.dn_hi, handle.dn_lo),
            Df64(handle.ph_hi, handle.ph_lo),
        )
    finally
        finalize(handle)
    end
end

const EXTRA_UNARY_GENERIC = (
    :ellipk, :ellipkm1, :ellipe,
    :cosm1, :log1pmx, :exprel, :exp1, :expi, :scaled_exp1, :spence,
    :logit, :expit, :log_expit,
    :sinpi, :cospi, :sindg, :cosdg, :tandg, :cotdg,
    :exp2, :exp10, :cbrt, :expm1, :log1p,
    :erf, :erfc, :erfcx, :erfi, :dawsn, :erfinv, :erfcinv,
    :ndtr, :log_ndtr, :ndtri, :ndtri_exp,
    :ber, :bei, :ker, :kei, :berp, :beip, :kerp, :keip,
    :j0, :j1, :y0, :y1, :i0, :i0e, :i1, :i1e, :k0, :k0e, :k1, :k1e,
)

for fn in EXTRA_UNARY_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(x::F64Input) = Bindings.$fn(Float64(x))
        $fn(x::Df64) = _dd1(Bindings.$dd_fn, x)
        $fn(x::MF2) = MF2($fn(Df64(x)))
    end
end

const EXTRA_BINARY_GENERIC = (
    :ellipkinc, :ellipeinc, :elliprc, :agm,
    :xlogy, :xlog1py,
    :gammainc, :gammaincc, :gammaincinv, :gammainccinv,
    :jv, :jve, :iv_ratio, :iv_ratio_c,
    :hyp0f1,
    :chdtr, :chdtrc, :chdtri, :pdtr, :pdtrc,
    :eval_chebyt, :eval_chebyu, :eval_chebyc, :eval_chebys,
    :eval_sh_chebyt, :eval_sh_chebyu, :eval_legendre, :eval_sh_legendre, :eval_laguerre,
)

for fn in EXTRA_BINARY_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(a::F64Input, b::F64Input) = Bindings.$fn(Float64(a), Float64(b))
        $fn(a::Df64, b::Df64) = _dd2(Bindings.$dd_fn, a, b)
        $fn(a::Df64, b::F64Input) = $fn(a, Df64(b))
        $fn(a::F64Input, b::Df64) = $fn(Df64(a), b)
        $fn(a::MF2, b::MF2) = MF2($fn(Df64(a), Df64(b)))
        $fn(a::MF2, b::DDInput) = MF2($fn(Df64(a), _to_df64(b)))
        $fn(a::DDInput, b::MF2) = MF2($fn(_to_df64(a), Df64(b)))
    end
end

const EXTRA_TERNARY_GENERIC = (
    :elliprd, :elliprf, :elliprg,
    :radian, :besselpoly,
    :hyp1f1, :hyperu,
    :betainc, :betaincc, :betaincinv, :betainccinv,
    :eval_gegenbauer, :eval_genlaguerre, :pmv,
    :fdtr, :fdtrc, :fdtri, :gdtr, :gdtrc,
)

for fn in EXTRA_TERNARY_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(a::F64Input, b::F64Input, c::F64Input) =
            Bindings.$fn(Float64(a), Float64(b), Float64(c))
        $fn(a::Df64, b::Df64, c::Df64) = _dd3(Bindings.$dd_fn, a, b, c)
        function $fn(a::MF2Input, b::MF2Input, c::MF2Input)
            res = $fn(_to_df64(a), _to_df64(b), _to_df64(c))
            return (a isa MF2 || b isa MF2 || c isa MF2) ? MF2(res) : res
        end
    end
end

const EXTRA_QUATERNARY_GENERIC = (
    :elliprj, :eval_jacobi, :eval_sh_jacobi, :hyp2f1,
)

for fn in EXTRA_QUATERNARY_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(a::F64Input, b::F64Input, c::F64Input, d::F64Input) =
            Bindings.$fn(Float64(a), Float64(b), Float64(c), Float64(d))
        $fn(a::Df64, b::Df64, c::Df64, d::Df64) = _dd4(Bindings.$dd_fn, a, b, c, d)
        function $fn(a::MF2Input, b::MF2Input, c::MF2Input, d::MF2Input)
            res = $fn(_to_df64(a), _to_df64(b), _to_df64(c), _to_df64(d))
            return (a isa MF2 || b isa MF2 || c isa MF2 || d isa MF2) ? MF2(res) : res
        end
    end
end

const EXTRA_INT_REAL_GENERIC = (
    :expn, :kn, :yn, :eval_hermite, :eval_hermitenorm, :pdtri,
)

for fn in EXTRA_INT_REAL_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(n::Integer, x::F64Input) = Bindings.$fn(Int64(n), Float64(x))
        $fn(n::Integer, x::Df64) = unpack_dd(Bindings.$dd_fn(Int64(n), x.hi, x.lo))
        $fn(n::Integer, x::MF2) = MF2($fn(n, Df64(x)))
    end
end

lambertw(x::F64Input, k::Integer = 0) = Bindings.lambertw(Float64(x), Int64(k))
lambertw(x::Df64, k::Integer = 0) = unpack_dd(Bindings.lambertw_dd(x.hi, x.lo, Int64(k)))
lambertw(x::MF2, k::Integer = 0) = MF2(lambertw(Df64(x), k))

const EXTRA_REAL_INT_REAL_GENERIC = (:bdtr, :bdtrc, :bdtri)

for fn in EXTRA_REAL_INT_REAL_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(k::F64Input, n::Integer, p::F64Input) = Bindings.$fn(Float64(k), Int64(n), Float64(p))
        $fn(k::Df64, n::Integer, p::Df64) =
            unpack_dd(Bindings.$dd_fn(k.hi, k.lo, Int64(n), p.hi, p.lo))
        function $fn(k::MF2Input, n::Integer, p::MF2Input)
            res = $fn(_to_df64(k), n, _to_df64(p))
            return (k isa MF2 || p isa MF2) ? MF2(res) : res
        end
    end
end

const EXTRA_INT_INT_REAL_GENERIC = (:nbdtr, :nbdtrc, :nbdtri)

for fn in EXTRA_INT_INT_REAL_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(k::Integer, n::Integer, p::F64Input) = Bindings.$fn(Int64(k), Int64(n), Float64(p))
        $fn(k::Integer, n::Integer, p::Df64) =
            unpack_dd(Bindings.$dd_fn(Int64(k), Int64(n), p.hi, p.lo))
        $fn(k::Integer, n::Integer, p::MF2) = MF2($fn(k, n, Df64(p)))
    end
end

const EXTRA_PAIR_GENERIC = (:sici, :shichi, :fresnel)

for fn in EXTRA_PAIR_GENERIC
    dd_fn = Symbol(fn, :_dd)
    @eval begin
        $fn(x::F64Input) = _unpack_pair_f64(Bindings.$fn(Float64(x)))
        $fn(x::Df64) = _unpack_pair_dd(Bindings.$dd_fn(x.hi, x.lo))
        function $fn(x::MF2)
            a, b = $fn(Df64(x))
            return (MF2(a), MF2(b))
        end
    end
end

ellipj(u::F64Input, m::F64Input) = _unpack_quad_f64(Bindings.ellipj(Float64(u), Float64(m)))
ellipj(u::Df64, m::Df64) = _unpack_quad_dd(Bindings.ellipj_dd(u.hi, u.lo, m.hi, m.lo))
function ellipj(u::MF2Input, m::MF2Input)
    sn, cn, dn, ph = ellipj(_to_df64(u), _to_df64(m))
    return (u isa MF2 || m isa MF2) ? (MF2(sn), MF2(cn), MF2(dn), MF2(ph)) : (sn, cn, dn, ph)
end

const EXTRA_UNARY_F64 = (
    :wrightomega, :kolmogorov, :kolmogc, :kolmogp, :kolmogi, :kolmogci,
    :softplus, :entr, :factorial,
)

for fn in EXTRA_UNARY_F64
    @eval $fn(x::F64Input) = Bindings.$fn(Float64(x))
end

const EXTRA_BINARY_F64 = (
    :owens_t, :powm1, :stdtr, :stdtrit, :stdtridf,
    :perm, :rel_entr, :kl_div, :huber, :pseudo_huber, :diric,
)

for fn in EXTRA_BINARY_F64
    @eval $fn(a::F64Input, b::F64Input) = Bindings.$fn(Float64(a), Float64(b))
end

voigt_profile(x::F64Input, sigma::F64Input, gamma::F64Input) =
    Bindings.voigt_profile(Float64(x), Float64(sigma), Float64(gamma))

const EXTRA_INT_F64 = (:smirnov, :smirnovc, :smirnovp, :smirnovi, :smirnovci)

for fn in EXTRA_INT_F64
    @eval $fn(n::Integer, x::F64Input) = Bindings.$fn(Int64(n), Float64(x))
end

function polygamma(n::Integer, x::F64Input)
    n >= 0 || throw(ArgumentError("polygamma order n must be non-negative"))
    return Bindings.polygamma(UInt(n), Float64(x))
end

function multigammaln(a::F64Input, d::Integer)
    d >= 0 || throw(ArgumentError("multigammaln dimension d must be non-negative"))
    return _unwrap_special(Bindings.multigammaln(Float64(a), UInt(d)))
end

comb(n::F64Input, k::F64Input; repetition::Bool = false) =
    Bindings.comb(Float64(n), Float64(k), repetition)

factorial2(n::F64Input) = _unwrap_special(Bindings.factorial2(Float64(n)))
factorialk(n::F64Input, k::Integer) = _unwrap_special(Bindings.factorialk(Float64(n), Int64(k)))

logsumexp(values::AbstractVector{<:Real}) = Bindings.logsumexp(collect(Float64, values))

function softmax(values::AbstractVector{<:Real})
    v = collect(Float64, values)
    out = Vector{Float64}(undef, length(v))
    _unwrap_special(Bindings.specials_softmax(v, out))
    return out
end

function log_softmax(values::AbstractVector{<:Real})
    v = collect(Float64, values)
    out = Vector{Float64}(undef, length(v))
    _unwrap_special(Bindings.specials_log_softmax(v, out))
    return out
end

function _gauss_rule(family_code::Int32, n::Integer, alpha::Real = 0.0, beta::Real = 0.0)
    n >= 0 || throw(ArgumentError("quadrature order n must be non-negative"))
    rule = _unwrap_special(
        Bindings.GaussRuleOutput(family_code, UInt(n), Float64(alpha), Float64(beta)),
    )
    try
        k = Int(Bindings.len(rule))
        nodes = Vector{Float64}(undef, k)
        weights = Vector{Float64}(undef, k)
        Bindings.copy_rule(rule, nodes, weights)
        return (; nodes, weights, mu = Bindings.mu(rule))
    finally
        finalize(rule)
    end
end

roots_legendre(n::Integer) = _gauss_rule(Int32(0), n)
roots_chebyt(n::Integer) = _gauss_rule(Int32(1), n)
roots_chebyu(n::Integer) = _gauss_rule(Int32(2), n)
roots_hermite(n::Integer) = _gauss_rule(Int32(3), n)
roots_hermitenorm(n::Integer) = _gauss_rule(Int32(4), n)
roots_laguerre(n::Integer) = _gauss_rule(Int32(5), n)
roots_genlaguerre(n::Integer, alpha::Real) = _gauss_rule(Int32(6), n, alpha)
roots_jacobi(n::Integer, alpha::Real, beta::Real) = _gauss_rule(Int32(7), n, alpha, beta)
roots_gegenbauer(n::Integer, alpha::Real) = _gauss_rule(Int32(8), n, alpha)
