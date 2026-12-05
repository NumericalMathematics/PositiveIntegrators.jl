#####################################################################
### Helper functions
#####################################################################

### add_small_constant ##############################################
# add_small_constant is used in out-of-place implementations to add
# the safety parameter small_constant to avoid divisions by zero.
add_small_constant(v, small_constant) = v .+ small_constant

function add_small_constant(v::SVector{N, T}, small_constant::T) where {N, T}
    v + SVector{N, T}(ntuple(i -> small_constant, N))
end

### p_prototype ######################################################
# p_prototype is used to allocate memory for production matrices
# in in-place implementations.
p_prototype(u, f) = zeros(eltype(u), length(u), length(u))

p_prototype(u, f::ConservativePDSFunction) = _p_prototype(f.p_prototype)
p_prototype(u, f::PDSFunction) = _p_prototype(f.p_prototype)
_p_prototype(prototype) = zero(prototype)

function _p_prototype(prototype::AbstractSparseMatrix)
    # We need to ensure that we store all structural nonzeros that
    # are required for the linear system. In particular, we need to
    # store the diagonal entries.
    p = copy(prototype)
    fill!(nonzeros(p), one(eltype(p)))
    return p + spdiagm(0 => ones(eltype(p), size(p, 1)))
end

### evaluate_pds ######################################################
# evaluate_pds is used in out-of-place implementations to evaluate
# the production and destruction terms
@inline function evaluate_pds(f::PDSFunction, u, p, t)
    P = f.p(u, p, t)
    d = f.d(u, p, t)
    return P, d
end

@inline function evaluate_pds(f::ConservativePDSFunction, u, p, t)
    P = f.p(u, p, t)
    return P, nothing
end

@inline function evaluate_pds!(P, d, f::PDSFunction, u, p, t)
    f.p(P, u, p, t)
    f.d(d, u, p, t)
    return nothing
end

@inline function evaluate_pds!(P, d::Nothing, f::ConservativePDSFunction, u, p, t)
    f.p(P, u, p, t)
    return nothing
end

### lincomb and lincomb! ###############################################
# These functions are used to compute linear combinations of production
# matrices and/or destruction vectors.

# out-of-place versions
# --- Base cases (End of recursion) ---
# For PDSFunctions (with destruction vectors)
@inline lincomb(c1::Number, P1, d1::AbstractArray) = (c1 .* P1, c1 .* d1)

# For ConservativePDSFunctions (without destruction vectors)
@inline lincomb(c1::Number, P1, d1::Nothing) = (c1 .* P1, nothing)

# --- Recursive steps ---
# For PDSFunctions: Processes triplets (coeff, P, d)
@muladd @inline function lincomb(c1::Number, P1, d1::AbstractArray, c2, P2, d2, args...)
    P_tail, d_tail = lincomb(c2, P2, d2, args...)
    return (c1 .* P1 .+ P_tail, c1 .* d1 .+ d_tail)
end

# For ConservativePDSFunctions: Processes triplets (coeff, P, nothing)
@muladd @inline function lincomb(c1::Number, P1, d1::Nothing, c2, P2, d2, args...)
    P_tail, _ = lincomb(c2, P2, d2, args...)
    return (c1 .* P1 .+ P_tail, nothing)
end

# in-place version for general arrays
@muladd @generated function lincomb!(dest::AbstractArray, pairs...)
    n = length(pairs) ÷ 2
    expr = :(pairs[1] * pairs[2])
    for i in 2:n
        expr = :($expr + pairs[$(2 * i - 1)] * pairs[$(2 * i)])
    end
    return quote
        @.. broadcast=false dest=$expr
        return dest
    end
end

# in-place version for destruction terms of conservative PDS
@inline function lincomb!(dest::Nothing, pairs...)
    return nothing
end

# in-place version for sparse matrices
@muladd @generated function lincomb!(dest::SparseMatrixCSC, pairs...)
    n = length(pairs) ÷ 2
    nz_names = [Symbol("nz_", i) for i in 1:n]
    setup_block = Expr(:block)
    # We need to keep the structural nonzeros of the production terms.
    # However, this is not guaranteed by broadcasting, see
    # https://github.com/JuliaSparse/SparseArrays.jl/issues/190
    for i in 1:n
        push!(setup_block.args, :($(nz_names[i]) = nonzeros(pairs[$(2 * i)])))
    end
    expr = :(pairs[1] * $(nz_names[1]))
    for i in 2:n
        expr = :($expr + pairs[$(2 * i - 1)] * $(nz_names[i]))
    end
    return quote
        $setup_block
        nz_dest = nonzeros(dest)
        @.. broadcast=false nz_dest=$expr
        return dest
    end
end

# We use MPRKMutableCache as supertype for all MPRK scheme caches
abstract type MPRKMutableCache <: OrdinaryDiffEqMutableCache end
get_fsalfirstlast(cache::MPRKMutableCache, rate_prototype) = (nothing, nothing)

### Rejection of step attempts ##################################################################
# OrdinaryDiffEqCore retries a step rejected by `force_stepfail` with a smaller
# time step if `adaptive = true` and stops with `ReturnCode.ConvergenceFailure`
# otherwise. It does not count such a rejection in `stats.nreject`.
# After a rejection, `integrator.u` equals the last accepted value `uprev`, which is
# saved as the final value if the solve stops. In-place methods store stages in `u`,
# and out-of-place methods may have assigned `u` in an earlier attempt that the error
# test rejected.
# Each rejection divides the time step by `failfactor` (default 2). The solve stops if
# the time step falls below `dtmin` (`ReturnCode.DtLessThanMin`) or becomes too small
# to advance the time (`ReturnCode.Unstable`).
function reject_step!(integrator)
    integrator.force_stepfail = true
    integrator.stats.nreject += 1
    if isinplace(integrator.f)
        integrator.u .= integrator.uprev
    else
        integrator.u = integrator.uprev
    end
    return nothing
end

# Store the error estimate `EEst = internalnorm(atmp, t)` of the current step attempt,
# computed from the scaled error components `atmp`. If a component of `atmp` is not
# finite, `EEst` is set to infinity without evaluating `internalnorm`: the default
# `internalnorm` uses fast-math operations, which allow the compiler to assume finite
# values, and user-defined norms need not accept non-finite values. `set_EEst!`
# converts `Inf` to the type of the error estimate. The step size controller rejects an
# attempt with `EEst = Inf` like any attempt with `EEst > 1`; the default
# `PIController` reduces the time step by the maximal factor allowed by `qmin`.
function set_error_estimate!(integrator, atmp, t)
    if all(isfinite, atmp)
        set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    else
        set_EEst!(integrator, Inf)
    end
    return nothing
end
