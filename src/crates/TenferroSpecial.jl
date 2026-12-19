module TenferroSpecial

using ..TenferroSci: Bindings
import RustCall

export lgamma, digamma, polygamma, i0e, i1e, jvp, vjp

function _unwrap_or_argerror(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

function _op_code(op::Symbol)
    op === :lgamma && return Int32(0)
    op === :digamma && return Int32(1)
    op === :polygamma && return Int32(2)
    op === :i0e && return Int32(3)
    op === :i1e && return Int32(4)
    throw(ArgumentError("op must be :lgamma, :digamma, :polygamma, :i0e, or :i1e"))
end

function _eval_tensor(op_code::Int32, order::Integer, x::AbstractArray{Float64})
    order >= 0 || throw(ArgumentError("order must be non-negative"))
    shape = size(x)
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    x_flat = collect(Float64, vec(x))
    out_flat = Vector{Float64}(undef, length(x_flat))
    _unwrap_or_argerror(
        Bindings.tenferro_special_eval_f64(op_code, UInt(order), x_flat, shape_vec, out_flat),
    )
    return reshape(out_flat, shape)
end

function _eval_tensor(op_code::Int32, order::Integer, x::AbstractArray{Float32})
    order >= 0 || throw(ArgumentError("order must be non-negative"))
    shape = size(x)
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    x_flat = collect(Float32, vec(x))
    out_flat = Vector{Float32}(undef, length(x_flat))
    _unwrap_or_argerror(
        Bindings.tenferro_special_eval_f32(op_code, UInt(order), x_flat, shape_vec, out_flat),
    )
    return reshape(out_flat, shape)
end

_eval_tensor(op_code::Int32, order::Integer, x::AbstractArray{<:Real}) =
    _eval_tensor(op_code, order, collect(Float64, x))

"""
    TenferroSpecial.lgamma(x::AbstractArray)

Elementwise `ln|Γ(x)|` evaluated via `tenferro-special` on a `Float64` or
`Float32` tensor, preserving shape and element type.
"""
lgamma(x::AbstractArray{<:Real}) = _eval_tensor(Int32(0), 0, x)

"""
    TenferroSpecial.digamma(x::AbstractArray)

Elementwise digamma function `ψ(x)` evaluated via `tenferro-special` on a
`Float64` or `Float32` tensor, preserving shape and element type.
"""
digamma(x::AbstractArray{<:Real}) = _eval_tensor(Int32(1), 0, x)

"""
    TenferroSpecial.polygamma(n::Integer, x::AbstractArray)

Elementwise polygamma function `ψ⁽ⁿ⁾(x)` for integer `n >= 0` evaluated via
`tenferro-special` on a `Float64` or `Float32` tensor, preserving shape and
element type.
"""
polygamma(n::Integer, x::AbstractArray{<:Real}) = _eval_tensor(Int32(2), n, x)

"""
    TenferroSpecial.i0e(x::AbstractArray)

Elementwise exponentially scaled modified Bessel function `exp(-|x|) I_0(x)`
evaluated via `tenferro-special` on a `Float64` or `Float32` tensor.
"""
i0e(x::AbstractArray{<:Real}) = _eval_tensor(Int32(3), 0, x)

"""
    TenferroSpecial.i1e(x::AbstractArray)

Elementwise exponentially scaled modified Bessel function `exp(-|x|) I_1(x)`
evaluated via `tenferro-special` on a `Float64` or `Float32` tensor.
"""
i1e(x::AbstractArray{<:Real}) = _eval_tensor(Int32(4), 0, x)

function _ad_tensor(
    op::Symbol,
    x::AbstractArray{Float64},
    direction::AbstractArray{Float64},
    is_vjp::Bool,
    n::Integer,
)
    n >= 0 || throw(ArgumentError("order n must be non-negative"))
    size(x) == size(direction) ||
        throw(DimensionMismatch("direction size $(size(direction)) must match x size $(size(x))"))
    shape = size(x)
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    x_flat = collect(Float64, vec(x))
    d_flat = collect(Float64, vec(direction))
    out_flat = Vector{Float64}(undef, length(x_flat))
    _unwrap_or_argerror(
        Bindings.tenferro_special_ad_f64(
            _op_code(op), UInt(n), is_vjp, x_flat, d_flat, shape_vec, out_flat,
        ),
    )
    return reshape(out_flat, shape)
end

function _ad_tensor(
    op::Symbol,
    x::AbstractArray{Float32},
    direction::AbstractArray{Float32},
    is_vjp::Bool,
    n::Integer,
)
    n >= 0 || throw(ArgumentError("order n must be non-negative"))
    size(x) == size(direction) ||
        throw(DimensionMismatch("direction size $(size(direction)) must match x size $(size(x))"))
    shape = size(x)
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    x_flat = collect(Float32, vec(x))
    d_flat = collect(Float32, vec(direction))
    out_flat = Vector{Float32}(undef, length(x_flat))
    _unwrap_or_argerror(
        Bindings.tenferro_special_ad_f32(
            _op_code(op), UInt(n), is_vjp, x_flat, d_flat, shape_vec, out_flat,
        ),
    )
    return reshape(out_flat, shape)
end

function _ad_tensor(
    op::Symbol,
    x::AbstractArray{<:Real},
    direction::AbstractArray{<:Real},
    is_vjp::Bool,
    n::Integer,
)
    T = promote_type(eltype(x), eltype(direction)) === Float32 ? Float32 : Float64
    return _ad_tensor(op, collect(T, x), collect(T, direction), is_vjp, n)
end

"""
    jvp(op::Symbol, x::AbstractArray, tangent::AbstractArray; n=0)

Evaluate the Jacobian-vector product of `tenferro-special`'s `op`
(`:lgamma`, `:digamma`, `:polygamma`, `:i0e`, or `:i1e`) at `x` along `tangent`
using upstream `tenferro_special::semantic_ad_rules`.
"""
jvp(op::Symbol, x::AbstractArray{<:Real}, tangent::AbstractArray{<:Real}; n::Integer = 0) =
    _ad_tensor(op, x, tangent, false, n)

"""
    vjp(op::Symbol, x::AbstractArray, cotangent::AbstractArray; n=0)

Evaluate the vector-Jacobian product of `tenferro-special`'s `op`
(`:lgamma`, `:digamma`, `:polygamma`, `:i0e`, or `:i1e`) at `x` for `cotangent`
using upstream `tenferro_special::semantic_ad_rules`.
"""
vjp(op::Symbol, x::AbstractArray{<:Real}, cotangent::AbstractArray{<:Real}; n::Integer = 0) =
    _ad_tensor(op, x, cotangent, true, n)

end # module TenferroSpecial
