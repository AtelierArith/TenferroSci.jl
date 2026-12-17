module TenferroKrylov

using ..TenferroSci: Bindings
import RustCall

export eigsolve, linsolve

function _unwrap_or_argerror(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

function _which_code(which::Symbol)
    which in (:LM, :LargestMagnitude) && return Int32(0)
    which in (:LA, :LR, :LargestReal) && return Int32(1)
    which in (:SA, :SR, :SmallestReal) && return Int32(2)
    which in (:LI, :LargestImag) && return Int32(3)
    which in (:SI, :SmallestImag) && return Int32(4)
    throw(
        ArgumentError(
            "which must be one of :LM, :LA/:LR, :SA/:SR, :LI, :SI " *
            "(or :LargestMagnitude, :LargestReal, :SmallestReal, :LargestImag, :SmallestImag)",
        ),
    )
end

function _prepare_operator(A, shape::Tuple)
    if A isa AbstractMatrix
        length(shape) == 1 || throw(
            DimensionMismatch(
                "matrix operator requires a 1-D vector input, got shape $shape",
            ),
        )
        n = shape[1]
        size(A) == (n, n) || throw(
            DimensionMismatch(
                "matrix operator size $(size(A)) does not match vector length $n",
            ),
        )
        return x -> A * x
    end
    return A
end

function _pack_c64(arr::AbstractArray)
    out = Vector{Float64}(undef, 2 * length(arr))
    i = 1
    @inbounds for v in arr
        z = ComplexF64(v)
        out[i] = real(z)
        out[i + 1] = imag(z)
        i += 2
    end
    return out
end

function _unpack_c64(raw::Vector{Float64}, shape::Tuple, offset::Int = 0)
    n = prod(shape; init = 1)
    arr = Array{ComplexF64}(undef, shape)
    @inbounds for i in 1:n
        arr[i] = ComplexF64(raw[offset + 2i - 1], raw[offset + 2i])
    end
    return arr
end

function _make_f64_callback(apply, shape::Tuple)
    return function (x_ptr::Ptr{Float64}, y_ptr::Ptr{Float64}, _n::Csize_t)
        x_view = unsafe_wrap(Array, x_ptr, shape; own = false)
        y_val = apply(copy(x_view))
        size(y_val) == shape || throw(
            DimensionMismatch("operator returned size $(size(y_val)), expected $shape"),
        )
        y_out = unsafe_wrap(Array, y_ptr, shape; own = false)
        @inbounds for i in eachindex(y_out, y_val)
            y_out[i] = Float64(y_val[i])
        end
        return Int32(1)
    end
end

function _make_c64_callback(apply, shape::Tuple)
    return function (x_ptr::Ptr{Float64}, y_ptr::Ptr{Float64}, _n::Csize_t)
        x_view = unsafe_wrap(Array, Ptr{ComplexF64}(x_ptr), shape; own = false)
        y_val = apply(copy(x_view))
        size(y_val) == shape || throw(
            DimensionMismatch("operator returned size $(size(y_val)), expected $shape"),
        )
        y_out = unsafe_wrap(Array, Ptr{ComplexF64}(y_ptr), shape; own = false)
        @inbounds for i in eachindex(y_out, y_val)
            y_out[i] = ComplexF64(y_val[i])
        end
        return Int32(1)
    end
end

"""
    eigsolve(A, x0, howmany=1, which=:LM; krylovdim=nothing, maxiter=100, tol=1e-12)

Compute `howmany` eigenpairs of a Hermitian linear operator `A` starting from
`x0` using thick-restart Lanczos from `tenferro-krylov` on the serial CPU
engine.

`A` may be a square `AbstractMatrix` (for 1-D `x0`) or a callable `A(x)` that
returns an array of the same size as `x0`. Both real (`Float64`) and complex
(`ComplexF64`) arrays of arbitrary rank are supported.

`which` selects the target part of the real spectrum: `:LM`
(`:LargestMagnitude`), `:LA` / `:LR` (`:LargestReal`), or `:SA` / `:SR`
(`:SmallestReal`).

Return a named tuple `(; values, vectors, converged, numiter, numops, normres, max_imag)`.
"""
function eigsolve(
    A,
    x0::AbstractArray{<:Number},
    howmany::Integer = 1,
    which::Symbol = :LM;
    krylovdim::Union{Nothing,Integer} = nothing,
    maxiter::Integer = 100,
    tol::Real = 1e-12,
)
    howmany >= 0 || throw(ArgumentError("howmany must be non-negative"))
    maxiter >= 0 || throw(ArgumentError("maxiter must be non-negative"))
    which_code = _which_code(which)
    shape = size(x0)
    apply = _prepare_operator(A, shape)
    kdim = krylovdim === nothing ?
        max(Int(howmany), min(length(x0), max(30, 2 * Int(howmany) + 1))) :
        Int(krylovdim)
    kdim >= 0 || throw(ArgumentError("krylovdim must be non-negative"))
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    is_complex = (eltype(x0) <: Complex) || (A isa AbstractMatrix && eltype(A) <: Complex)

    if is_complex
        cb = _make_c64_callback(apply, shape)
        res = _unwrap_or_argerror(
            Bindings.KrylovEigResultC64(
                cb,
                _pack_c64(x0),
                shape_vec,
                UInt(howmany),
                which_code,
                UInt(kdim),
                UInt(maxiter),
                Float64(tol),
            ),
        )
        try
            n_pairs = Int(Bindings.n_pairs(res))
            vec_len = Int(Bindings.vec_len(res))
            values = Vector{Float64}(undef, n_pairs)
            normres = Vector{Float64}(undef, n_pairs)
            Bindings.copy_values(res, values, normres)
            raw_vecs = Vector{Float64}(undef, 2 * n_pairs * vec_len)
            Bindings.copy_vectors(res, raw_vecs)
            vectors = [
                _unpack_c64(raw_vecs, shape, 2 * (k - 1) * vec_len) for k in 1:n_pairs
            ]
            return (;
                values,
                vectors,
                converged = Int(Bindings.converged(res)),
                numiter = Int(Bindings.numiter(res)),
                numops = Int(Bindings.numops(res)),
                normres,
                max_imag = Bindings.max_imag(res),
            )
        finally
            finalize(res)
        end
    else
        cb = _make_f64_callback(apply, shape)
        res = _unwrap_or_argerror(
            Bindings.KrylovEigResultF64(
                cb,
                collect(Float64, vec(x0)),
                shape_vec,
                UInt(howmany),
                which_code,
                UInt(kdim),
                UInt(maxiter),
                Float64(tol),
            ),
        )
        try
            n_pairs = Int(Bindings.n_pairs(res))
            vec_len = Int(Bindings.vec_len(res))
            values = Vector{Float64}(undef, n_pairs)
            normres = Vector{Float64}(undef, n_pairs)
            Bindings.copy_values(res, values, normres)
            raw_vecs = Vector{Float64}(undef, n_pairs * vec_len)
            Bindings.copy_vectors(res, raw_vecs)
            vectors = [
                reshape(raw_vecs[((k - 1) * vec_len + 1):(k * vec_len)], shape)
                for k in 1:n_pairs
            ]
            return (;
                values,
                vectors,
                converged = Int(Bindings.converged(res)),
                numiter = Int(Bindings.numiter(res)),
                numops = Int(Bindings.numops(res)),
                normres,
                max_imag = Bindings.max_imag(res),
            )
        finally
            finalize(res)
        end
    end
end

"""
    linsolve(A, b, x0=nothing; method=:gmres, a0=0.0, a1=1.0, krylovdim=nothing, maxiter=100, tol=1e-12)

Solve `(a0 * I + a1 * A) * x = b` using restarted GMRES (`method=:gmres`,
default) or conjugate gradients (`method=:cg`, for Hermitian positive definite
`a0 * I + a1 * A`) from `tenferro-krylov` on the serial CPU engine.

`A` may be a square `AbstractMatrix` (for 1-D `b`) or a callable `A(x)` that
returns an array of the same size as `b`. Both real (`Float64`) and complex
(`ComplexF64`) arrays of arbitrary rank are supported. `tol` is an absolute
residual norm bound (`‖b - a0*x - a1*A(x)‖ < tol`).

Return a named tuple `(; x, residual, converged, numiter, numops, normres)`.
"""
function linsolve(
    A,
    b::AbstractArray{<:Number},
    x0::Union{Nothing,AbstractArray{<:Number}} = nothing;
    method::Symbol = :gmres,
    a0::Number = 0.0,
    a1::Number = 1.0,
    krylovdim::Union{Nothing,Integer} = nothing,
    maxiter::Integer = 100,
    tol::Real = 1e-12,
)
    method in (:gmres, :cg) || throw(ArgumentError("method must be :gmres or :cg"))
    maxiter >= 0 || throw(ArgumentError("maxiter must be non-negative"))
    shape = size(b)
    if x0 !== nothing && size(x0) != shape
        throw(DimensionMismatch("x0 size $(size(x0)) does not match b size $shape"))
    end
    apply = _prepare_operator(A, shape)
    kdim = krylovdim === nothing ? max(1, min(length(b), 30)) : Int(krylovdim)
    kdim >= 0 || throw(ArgumentError("krylovdim must be non-negative"))
    shape_vec = Csize_t[Csize_t(d) for d in shape]
    use_gmres = method === :gmres
    is_complex = (eltype(b) <: Complex) ||
        (x0 !== nothing && eltype(x0) <: Complex) ||
        (A isa AbstractMatrix && eltype(A) <: Complex) ||
        (a0 isa Complex) ||
        (a1 isa Complex)

    if is_complex
        cb = _make_c64_callback(apply, shape)
        b_flat = _pack_c64(b)
        x0_flat = x0 === nothing ? zeros(Float64, length(b_flat)) : _pack_c64(x0)
        a0_c = ComplexF64(a0)
        a1_c = ComplexF64(a1)
        res = _unwrap_or_argerror(
            Bindings.KrylovLinResultC64(
                cb,
                b_flat,
                x0_flat,
                shape_vec,
                use_gmres,
                real(a0_c),
                imag(a0_c),
                real(a1_c),
                imag(a1_c),
                UInt(kdim),
                UInt(maxiter),
                Float64(tol),
            ),
        )
        try
            raw_x = Vector{Float64}(undef, length(b_flat))
            raw_r = Vector{Float64}(undef, length(b_flat))
            Bindings.copy_solution(res, raw_x, raw_r)
            return (;
                x = _unpack_c64(raw_x, shape),
                residual = _unpack_c64(raw_r, shape),
                converged = Int(Bindings.converged(res)) > 0,
                numiter = Int(Bindings.numiter(res)),
                numops = Int(Bindings.numops(res)),
                normres = Bindings.normres(res),
            )
        finally
            finalize(res)
        end
    else
        cb = _make_f64_callback(apply, shape)
        b_flat = collect(Float64, vec(b))
        x0_flat = x0 === nothing ? zeros(Float64, length(b_flat)) : collect(Float64, vec(x0))
        res = _unwrap_or_argerror(
            Bindings.KrylovLinResultF64(
                cb,
                b_flat,
                x0_flat,
                shape_vec,
                use_gmres,
                Float64(a0),
                Float64(a1),
                UInt(kdim),
                UInt(maxiter),
                Float64(tol),
            ),
        )
        try
            raw_x = Vector{Float64}(undef, length(b_flat))
            raw_r = Vector{Float64}(undef, length(b_flat))
            Bindings.copy_solution(res, raw_x, raw_r)
            return (;
                x = reshape(raw_x, shape),
                residual = reshape(raw_r, shape),
                converged = Int(Bindings.converged(res)) > 0,
                numiter = Int(Bindings.numiter(res)),
                numops = Int(Bindings.numops(res)),
                normres = Bindings.normres(res),
            )
        finally
            finalize(res)
        end
    end
end

end # module TenferroKrylov
