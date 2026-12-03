module Minimize

using ..TenferroSci: Bindings

export minimize

"""
    minimize(fg, x0; method=:bfgs)

Minimize a real objective from `x0` with upstream BFGS or L-BFGS
(`method=:lbfgs`), using SciPy-compatible default settings.
`fg(x)` returns `(value, gradient)` with one gradient entry per coordinate.
The optimizer uses Float64 arithmetic.

Return a named tuple containing `x`, `value`, `gradient`, `termination`,
`converged`, `iterations`, and `evaluations`. If the first evaluation is
nonfinite, the returned gradient is the upstream placeholder.
"""
function minimize(fg, x0::AbstractVector{<:Real}; method::Symbol = :bfgs)
    method in (:bfgs, :lbfgs) || throw(ArgumentError("method must be :bfgs or :lbfgs"))
    point = collect(Float64, x0)
    state = Bindings.Minimizer(point, method === :lbfgs)
    try
        while true
            status = Bindings.next_point(state, point)
            if !isempty(status)
                termination = Symbol(status)
                return _minimum_result(state, point, termination)
            end
            value, gradient = fg(copy(point))
            length(gradient) == length(point) ||
                throw(DimensionMismatch("gradient length must match x0"))
            Bindings.tell(state, Float64(value), collect(Float64, gradient))
        end
    finally
        finalize(state)
    end
end

function _minimum_result(state, x, termination)
    result = Bindings.result(state)
    gradient = zeros(length(x))
    try
        Bindings.copy_result(result, x, gradient)
        return (;
            x, value = result.value, gradient, termination,
            converged = termination in (:GradTol, :StepTol, :FTol),
            iterations = Int(result.iterations),
            evaluations = Int(result.evaluations),
        )
    finally
        finalize(result)
    end
end

end # module Minimize
