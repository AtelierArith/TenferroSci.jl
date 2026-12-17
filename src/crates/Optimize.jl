module Optimize

using ..TenferroSci: Bindings
import RustCall

export minimize, minimize_scalar, root_scalar, root, least_squares, curve_fit,
    linear_sum_assignment

function _unwrap_or_argerror(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

function _pack_bounds(bounds, n::Int)
    if bounds === nothing
        return (false, Float64[], Float64[])
    end
    length(bounds) == n ||
        throw(DimensionMismatch("bounds length $(length(bounds)) must match x0 length $n"))
    lower = Vector{Float64}(undef, n)
    upper = Vector{Float64}(undef, n)
    for (i, b) in enumerate(bounds)
        lo, hi = b
        lower[i] = lo === nothing ? -Inf : Float64(lo)
        upper[i] = hi === nothing ? Inf : Float64(hi)
    end
    return (true, lower, upper)
end

"""
    minimize(fg, x0; method=:bfgs, bounds=nothing, xatol=1e-4, fatol=1e-4, maxiter=nothing, maxfev=nothing, adaptive=false)

Minimize a real objective from `x0` in `Float64` arithmetic using SciPy-compatible
defaults.

Supported `method` values:

* `:bfgs` (default), `:lbfgs`, `:lbfgsb`, `:cg`: `fg(x)` returns `(value, gradient)`.
  `:lbfgsb` accepts per-coordinate `bounds` as `(lower, upper)` pairs (`nothing` or `±Inf`
  for unbounded sides).
* `:nelder_mead`: derivative-free simplex search; `fg(x)` returns a scalar objective value
  (and also accepts optional `bounds`, `xatol`, `fatol`, `maxiter`, `maxfev`, `adaptive`).

Return a named tuple containing `x`, `value`, `termination`, `converged`,
`iterations`, and `evaluations` (plus `gradient` for gradient-based methods).
"""
function minimize(
    fg,
    x0::AbstractVector{<:Real};
    method::Symbol = :bfgs,
    bounds = nothing,
    xatol::Real = 1e-4,
    fatol::Real = 1e-4,
    maxiter::Union{Nothing,Integer} = nothing,
    maxfev::Union{Nothing,Integer} = nothing,
    adaptive::Bool = false,
)
    point = collect(Float64, x0)
    if method === :nelder_mead
        return _minimize_nelder_mead(
            fg, point; bounds, xatol, fatol, maxiter, maxfev, adaptive,
        )
    end
    method_code = if method === :bfgs
        Int32(0)
    elseif method === :lbfgs
        Int32(1)
    elseif method === :lbfgsb
        Int32(2)
    elseif method === :cg
        Int32(3)
    else
        throw(
            ArgumentError(
                "method must be :bfgs, :lbfgs, :lbfgsb, :cg, or :nelder_mead",
            ),
        )
    end
    if bounds !== nothing && method !== :lbfgsb
        throw(ArgumentError("bounds are only supported for method=:lbfgsb and :nelder_mead"))
    end
    has_bounds, lower, upper = _pack_bounds(bounds, length(point))
    state = _unwrap_or_argerror(
        Bindings.Minimizer(point, method_code, has_bounds, lower, upper),
    )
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
            _unwrap_or_argerror(
                Bindings.tell(state, Float64(value), collect(Float64, gradient)),
            )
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
            x,
            value = result.value,
            gradient,
            termination,
            converged = termination in (:GradTol, :StepTol, :FTol),
            iterations = Int(result.iterations),
            evaluations = Int(result.evaluations),
        )
    finally
        finalize(result)
    end
end

function _minimize_nelder_mead(
    f,
    point::Vector{Float64};
    bounds,
    xatol::Real,
    fatol::Real,
    maxiter::Union{Nothing,Integer},
    maxfev::Union{Nothing,Integer},
    adaptive::Bool,
)
    maxiter === nothing || maxiter >= 0 || throw(ArgumentError("maxiter must be non-negative"))
    maxfev === nothing || maxfev >= 0 || throw(ArgumentError("maxfev must be non-negative"))
    has_bounds, lower, upper = _pack_bounds(bounds, length(point))
    state = _unwrap_or_argerror(
        Bindings.NelderMeadMinimizer(
            point,
            Float64(xatol),
            Float64(fatol),
            maxiter !== nothing,
            maxiter === nothing ? UInt(0) : UInt(maxiter),
            maxfev !== nothing,
            maxfev === nothing ? UInt(0) : UInt(maxfev),
            adaptive,
            has_bounds,
            lower,
            upper,
        ),
    )
    try
        while true
            status = Bindings.next_point(state, point)
            if !isempty(status)
                termination = Symbol(status)
                x = Vector{Float64}(undef, length(point))
                Bindings.copy_x(state, x)
                return (;
                    x,
                    value = Bindings.value(state),
                    termination,
                    converged = termination === :Converged,
                    iterations = Int(Bindings.iterations(state)),
                    evaluations = Int(Bindings.evaluations(state)),
                )
            end
            Bindings.tell(state, Float64(f(copy(point))))
        end
    finally
        finalize(state)
    end
end

"""
    minimize_scalar(f; method=:brent, bracket=nothing, bounds=nothing, tol=nothing, maxiter=nothing)

Minimize a scalar real function `f(x)` using `:brent` (default), `:golden`, or
`:bounded`, matching `scipy.optimize.minimize_scalar`.

Pass `bracket=(a, b)` or `bracket=(a, b, c)` for `:brent` / `:golden` (defaults
to `(0.0, 1.0)`), or `bounds=(a, b)` for `:bounded`.

Return a named tuple `(; x, fun, iterations, function_calls, termination, converged)`.
"""
function minimize_scalar(
    f;
    method::Symbol = :brent,
    bracket = nothing,
    bounds = nothing,
    tol::Union{Nothing,Real} = nothing,
    maxiter::Union{Nothing,Integer} = nothing,
)
    maxiter === nothing || maxiter >= 0 || throw(ArgumentError("maxiter must be non-negative"))
    method_code = if method === :brent
        Int32(0)
    elseif method === :golden
        Int32(1)
    elseif method === :bounded
        Int32(2)
    else
        throw(ArgumentError("method must be :brent, :golden, or :bounded"))
    end

    input_code, a, b, c = if method === :bounded
        bounds === nothing && throw(ArgumentError("bounds=(a, b) is required for method=:bounded"))
        length(bounds) == 2 || throw(ArgumentError("bounds must have length 2"))
        (Int32(2), Float64(bounds[1]), Float64(bounds[2]), 0.0)
    else
        br = bracket === nothing ? (0.0, 1.0) : bracket
        if length(br) == 2
            (Int32(0), Float64(br[1]), Float64(br[2]), 0.0)
        elseif length(br) == 3
            (Int32(1), Float64(br[1]), Float64(br[2]), Float64(br[3]))
        else
            throw(ArgumentError("bracket must have length 2 or 3"))
        end
    end

    state = _unwrap_or_argerror(
        Bindings.ScalarMinimizer(
            method_code,
            input_code,
            a,
            b,
            c,
            tol !== nothing,
            tol === nothing ? 0.0 : Float64(tol),
            maxiter !== nothing,
            maxiter === nothing ? UInt(0) : UInt(maxiter),
        ),
    )
    try
        while !Bindings.is_done(state)
            x = Bindings.next_x(state)
            _unwrap_or_argerror(Bindings.tell(state, Float64(f(x))))
        end
        return (;
            x = Bindings.x(state),
            fun = Bindings.fun(state),
            iterations = Int(Bindings.iterations(state)),
            function_calls = Int(Bindings.function_calls(state)),
            termination = Symbol(Bindings.termination_name(state)),
            converged = Bindings.success(state),
        )
    finally
        finalize(state)
    end
end

"""
    root_scalar(f; method=:brentq, bracket=nothing, x0=nothing, x1=nothing, fprime=nothing, fprime2=nothing, xtol=nothing, rtol=nothing, maxiter=nothing)

Find a root of a scalar real function `f(x) = 0`, matching `scipy.optimize.root_scalar`.

Supported methods:

* Bracketing (`bracket=(a, b)`): `:bisect`, `:brentq` (default), `:brenth`, `:ridder`, `:toms748`.
* Open (`x0`, optional `x1`): `:secant`, `:newton` (requires `fprime`), `:halley` (requires `fprime` and `fprime2`).

Return a named tuple `(; root, function_value, iterations, function_calls, termination, converged)`.
"""
function root_scalar(
    f;
    method::Symbol = :brentq,
    bracket = nothing,
    x0::Union{Nothing,Real} = nothing,
    x1::Union{Nothing,Real} = nothing,
    fprime = nothing,
    fprime2 = nothing,
    xtol::Union{Nothing,Real} = nothing,
    rtol::Union{Nothing,Real} = nothing,
    maxiter::Union{Nothing,Integer} = nothing,
)
    maxiter === nothing || maxiter >= 0 || throw(ArgumentError("maxiter must be non-negative"))
    method_code = if method === :bisect
        Int32(0)
    elseif method === :brentq
        Int32(1)
    elseif method === :brenth
        Int32(2)
    elseif method === :ridder
        Int32(3)
    elseif method === :toms748
        Int32(4)
    elseif method === :newton
        Int32(5)
    elseif method === :secant
        Int32(6)
    elseif method === :halley
        Int32(7)
    else
        throw(
            ArgumentError(
                "method must be :bisect, :brentq, :brenth, :ridder, :toms748, :newton, :secant, or :halley",
            ),
        )
    end

    is_bracket = method_code <= 4
    input_code, a, b = if is_bracket
        bracket === nothing && throw(ArgumentError("bracket=(a, b) is required for method=:$method"))
        length(bracket) == 2 || throw(ArgumentError("bracket must have length 2"))
        (Int32(0), Float64(bracket[1]), Float64(bracket[2]))
    else
        x0 === nothing && throw(ArgumentError("x0 is required for method=:$method"))
        if x1 === nothing
            (Int32(1), Float64(x0), 0.0)
        else
            (Int32(2), Float64(x0), Float64(x1))
        end
    end
    if method === :newton && fprime === nothing
        throw(ArgumentError("fprime is required for method=:newton"))
    end
    if method === :halley && (fprime === nothing || fprime2 === nothing)
        throw(ArgumentError("fprime and fprime2 are required for method=:halley"))
    end

    state = _unwrap_or_argerror(
        Bindings.ScalarRootSolver(
            method_code,
            input_code,
            a,
            b,
            xtol !== nothing,
            xtol === nothing ? 0.0 : Float64(xtol),
            rtol !== nothing,
            rtol === nothing ? 0.0 : Float64(rtol),
            maxiter !== nothing,
            maxiter === nothing ? UInt(0) : UInt(maxiter),
        ),
    )
    try
        while true
            kind = Bindings.next_kind(state)
            kind < 0 && break
            x = Bindings.next_x(state)
            val = if kind == 0
                Float64(f(x))
            elseif kind == 1
                Float64(fprime(x))
            else
                Float64(fprime2(x))
            end
            _unwrap_or_argerror(Bindings.tell(state, val))
        end
        return (;
            root = Bindings.root(state),
            function_value = Bindings.has_function_value(state) ? Bindings.function_value(state) : nothing,
            iterations = Int(Bindings.iterations(state)),
            function_calls = Int(Bindings.function_calls(state)),
            termination = Symbol(Bindings.termination_name(state)),
            converged = Bindings.converged(state),
        )
    finally
        finalize(state)
    end
end

function _make_vector_residual_callback(f, x0::Vector{Float64}, m_known::Union{Nothing,Int})
    cached_y0 = m_known === nothing ? collect(Float64, f(copy(x0))) : nothing
    m = m_known === nothing ? length(cached_y0) : m_known
    cache_used = Ref(false)
    cb = function (x_ptr::Ptr{Float64}, n::Csize_t, out_ptr::Ptr{Float64}, out_len::Csize_t)
        x_view = unsafe_wrap(Array, x_ptr, (Int(n),); own = false)
        y = if cached_y0 !== nothing && !cache_used[] && x_view == x0
            cache_used[] = true
            cached_y0
        else
            f(copy(x_view))
        end
        length(y) == Int(out_len) || throw(
            DimensionMismatch("residual length $(length(y)) does not match expected $(Int(out_len))"),
        )
        out_view = unsafe_wrap(Array, out_ptr, (Int(out_len),); own = false)
        @inbounds for i in 1:Int(out_len)
            out_view[i] = Float64(y[i])
        end
        return Int32(1)
    end
    return (cb, m)
end

"""
    root(f, x0; method=:hybr, xtol=1.49012e-8, ftol=1.49012e-8, gtol=0.0, max_nfev=nothing)

Find a root of a vector function `f(x) = 0` using MINPACK Powell hybrid
(`method=:hybr`, default) or Levenberg-Marquardt (`method=:lm`), matching
`scipy.optimize.root`.

Return a named tuple `(; x, fun, status, status_code, converged, nfev, function_evaluations)`.
"""
function root(
    f,
    x0::AbstractVector{<:Real};
    method::Symbol = :hybr,
    xtol::Real = 1.49012e-8,
    ftol::Real = 1.49012e-8,
    gtol::Real = 0.0,
    max_nfev::Union{Nothing,Integer} = nothing,
)
    max_nfev === nothing || max_nfev >= 0 || throw(ArgumentError("max_nfev must be non-negative"))
    method_code = if method === :hybr
        Int32(0)
    elseif method === :lm
        Int32(1)
    else
        throw(ArgumentError("method must be :hybr or :lm"))
    end
    x0f = collect(Float64, x0)
    cb, m = _make_vector_residual_callback(f, x0f, method === :hybr ? length(x0f) : nothing)
    out = _unwrap_or_argerror(
        Bindings.VectorRootOutput(
            cb,
            x0f,
            UInt(m),
            method_code,
            Float64(xtol),
            Float64(ftol),
            Float64(gtol),
            max_nfev !== nothing,
            max_nfev === nothing ? UInt(0) : UInt(max_nfev),
        ),
    )
    try
        x = Vector{Float64}(undef, Int(Bindings.x_len(out)))
        fun = Vector{Float64}(undef, Int(Bindings.fun_len(out)))
        Bindings.copy_result(out, x, fun)
        return (;
            x,
            fun,
            status = Symbol(Bindings.status_name(out)),
            status_code = Int(Bindings.status_code(out)),
            converged = Bindings.success(out),
            nfev = Int(Bindings.nfev(out)),
            function_evaluations = Int(Bindings.function_evaluations(out)),
        )
    finally
        finalize(out)
    end
end

"""
    least_squares(f, x0; ftol=1e-8, xtol=1e-8, gtol=1e-8, max_nfev=nothing)

Solve a nonlinear least-squares problem `min 0.5 * sum(abs2, f(x))` using
MINPACK Levenberg-Marquardt, matching `scipy.optimize.least_squares(method="lm")`.

Return a named tuple `(; x, fun, cost, optimality, status, status_code, converged, nfev, function_evaluations)`.
"""
function least_squares(
    f,
    x0::AbstractVector{<:Real};
    ftol::Real = 1e-8,
    xtol::Real = 1e-8,
    gtol::Real = 1e-8,
    max_nfev::Union{Nothing,Integer} = nothing,
)
    max_nfev === nothing || max_nfev >= 0 || throw(ArgumentError("max_nfev must be non-negative"))
    x0f = collect(Float64, x0)
    cb, m = _make_vector_residual_callback(f, x0f, nothing)
    out = _unwrap_or_argerror(
        Bindings.LeastSquaresOutput(
            cb,
            x0f,
            UInt(m),
            Float64(ftol),
            Float64(xtol),
            Float64(gtol),
            max_nfev !== nothing,
            max_nfev === nothing ? UInt(0) : UInt(max_nfev),
        ),
    )
    try
        x = Vector{Float64}(undef, Int(Bindings.x_len(out)))
        fun = Vector{Float64}(undef, Int(Bindings.fun_len(out)))
        Bindings.copy_result(out, x, fun)
        return (;
            x,
            fun,
            cost = Bindings.cost(out),
            optimality = Bindings.optimality(out),
            status = Symbol(Bindings.status_name(out)),
            status_code = Int(Bindings.status_code(out)),
            converged = Bindings.success(out),
            nfev = Int(Bindings.nfev(out)),
            function_evaluations = Int(Bindings.function_evaluations(out)),
        )
    finally
        finalize(out)
    end
end

"""
    curve_fit(f, xdata, ydata, p0; sigma=nothing, absolute_sigma=false, nan_policy=:raise, ftol=1e-8, xtol=1e-8, gtol=1e-8, max_nfev=nothing)

Fit a parametric model `y ≈ f(xdata, params)` by nonlinear least squares
(Levenberg-Marquardt), matching `scipy.optimize.curve_fit(method="lm")`.

`f(xs, p)` receives the active `xdata` vector and parameter vector `p` and
returns predicted `y` values of the same length as `xs`. `sigma` may be
`nothing`, a positive scalar, a 1-D vector of standard deviations, or a 2-D
symmetric positive-definite covariance matrix. `nan_policy` is `:raise`
(default) or `:omit`.

Return a named tuple `(; popt, pcov, covariance_indeterminate, fvec, chisq, optimality, status, converged, nfev, function_evaluations, n_observations)`.
"""
function curve_fit(
    f,
    xdata::AbstractVector{<:Real},
    ydata::AbstractVector{<:Real},
    p0::AbstractVector{<:Real};
    sigma = nothing,
    absolute_sigma::Bool = false,
    nan_policy::Symbol = :raise,
    ftol::Real = 1e-8,
    xtol::Real = 1e-8,
    gtol::Real = 1e-8,
    max_nfev::Union{Nothing,Integer} = nothing,
)
    max_nfev === nothing || max_nfev >= 0 || throw(ArgumentError("max_nfev must be non-negative"))
    nan_policy in (:raise, :omit) || throw(ArgumentError("nan_policy must be :raise or :omit"))
    sigma_kind, sigma_scalar, sigma_buf = if sigma === nothing
        (Int32(0), 0.0, Float64[])
    elseif sigma isa Real
        (Int32(1), Float64(sigma), Float64[])
    elseif sigma isa AbstractVector{<:Real}
        (Int32(2), 0.0, collect(Float64, sigma))
    elseif sigma isa AbstractMatrix{<:Real}
        (Int32(3), 0.0, collect(Float64, vec(sigma)))
    else
        throw(ArgumentError("sigma must be nothing, a Real, a vector, or a matrix"))
    end

    cb = function (
        x_ptr::Ptr{Float64},
        m::Csize_t,
        p_ptr::Ptr{Float64},
        n::Csize_t,
        out_ptr::Ptr{Float64},
    )
        xs = copy(unsafe_wrap(Array, x_ptr, (Int(m),); own = false))
        ps = copy(unsafe_wrap(Array, p_ptr, (Int(n),); own = false))
        y = f(xs, ps)
        length(y) == Int(m) || throw(
            DimensionMismatch("model output length $(length(y)) does not match xdata length $(Int(m))"),
        )
        out_view = unsafe_wrap(Array, out_ptr, (Int(m),); own = false)
        @inbounds for i in 1:Int(m)
            out_view[i] = Float64(y[i])
        end
        return Int32(1)
    end

    out = _unwrap_or_argerror(
        Bindings.CurveFitOutput(
            cb,
            collect(Float64, xdata),
            collect(Float64, ydata),
            collect(Float64, p0),
            sigma_kind,
            sigma_scalar,
            sigma_buf,
            absolute_sigma,
            nan_policy === :omit,
            Float64(ftol),
            Float64(xtol),
            Float64(gtol),
            max_nfev !== nothing,
            max_nfev === nothing ? UInt(0) : UInt(max_nfev),
        ),
    )
    try
        n = Int(Bindings.n_params(out))
        m = Int(Bindings.n_observations(out))
        popt = Vector{Float64}(undef, n)
        pcov_flat = Vector{Float64}(undef, n * n)
        fvec = Vector{Float64}(undef, m)
        Bindings.copy_result(out, popt, pcov_flat, fvec)
        return (;
            popt,
            pcov = reshape(pcov_flat, n, n),
            covariance_indeterminate = Bindings.covariance_indeterminate(out),
            fvec,
            chisq = Bindings.chisq(out),
            optimality = Bindings.optimality(out),
            status = Symbol(Bindings.status_name(out)),
            converged = Bindings.success(out),
            nfev = Int(Bindings.nfev(out)),
            function_evaluations = Int(Bindings.function_evaluations(out)),
            n_observations = m,
        )
    finally
        finalize(out)
    end
end

"""
    linear_sum_assignment(cost_matrix; maximize=false)

Solve the rectangular linear sum assignment problem for a 2-D real cost matrix,
matching `scipy.optimize.linear_sum_assignment`.

Return a named tuple `(; row_ind, col_ind, total)` with 1-based Julia indices.
"""
function linear_sum_assignment(cost_matrix::AbstractMatrix{<:Real}; maximize::Bool = false)
    nrows, ncols = size(cost_matrix)
    cost = collect(Float64, vec(cost_matrix))
    out = _unwrap_or_argerror(
        Bindings.LinearSumAssignmentOutput(cost, UInt(nrows), UInt(ncols), maximize),
    )
    try
        k = Int(Bindings.len(out))
        rows_u = Vector{Csize_t}(undef, k)
        cols_u = Vector{Csize_t}(undef, k)
        Bindings.copy_indices(out, rows_u, cols_u)
        row_ind = Int.(rows_u) .+ 1
        col_ind = Int.(cols_u) .+ 1
        total = isempty(row_ind) ? 0.0 : sum(Float64(cost_matrix[r, c]) for (r, c) in zip(row_ind, col_ind))
        return (; row_ind, col_ind, total)
    finally
        finalize(out)
    end
end

end # module Optimize
