module Interpolate

using ..TenferroSci: Bindings
import RustCall

export aaa

"""
    aaa(x, y; rtol=eps(Float64)^0.75, max_terms=100, clean_up=true, clean_up_tol=1e-13)

Fit an AAA barycentric rational approximation to real samples in Float64
arithmetic. Call the fit with a scalar or a vector to evaluate it.
The fit exposes `converged` and `max_error`, the maximum absolute residual on
the samples. If the iteration limit is reached, the best fit is returned
with `converged == false`.
"""
function aaa(
    x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
    rtol::Real = eps(Float64)^0.75, max_terms::Integer = 100,
    clean_up::Bool = true, clean_up_tol::Real = 1e-13,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    result = Bindings.AaaFit(
        collect(Float64, x), collect(Float64, y), Float64(rtol),
        UInt(max_terms), clean_up, Float64(clean_up_tol),
    )
    RustCall.is_ok(result) || throw(ArgumentError(result.value))
    fit = RustCall.unwrap(result)
    return AaaApproximation(fit, Bindings.converged(fit), Bindings.max_error(fit))
end

struct AaaApproximation
    fit::Bindings.AaaFit
    converged::Bool
    max_error::Float64
end

(fit::AaaApproximation)(x::Real) = Bindings.eval_one(fit.fit, Float64(x))

function (fit::AaaApproximation)(x::AbstractVector{<:Real})
    result = zeros(length(x))
    Bindings.evaluate(fit.fit, collect(Float64, x), result)
    return result
end

end # module Interpolate
