### build_mprk_matrix ############################################################
# These functions build the system matrix M = diag(σ) + B of the weight form of the
# Patankar step, see "Patankar linear systems" in `patankar_solve.jl`.
# A caller that has already scaled the denominators σ can supply the same column
# scales for B. These scales do not apply to the production terms in the right-hand side.

@inline scale_rate(x, ::Nothing, j) = x
@inline scale_rate(x, scales, j) = x * scales[j]

check_scales(::Nothing, n) = nothing
function check_scales(scales, n)
    Base.require_one_based_indexing(scales)
    @assert length(scales) == n
    return nothing
end

# out-of-place for dense matrices
function build_mprk_matrix(P, σ, dt, d = nothing, scales = nothing)
    # re-use the in-place version implemented below
    M = similar(P)

    build_mprk_matrix!(M, P, σ, dt, d, scales)

    return M
end

# out-of-place for sparse matrices
function build_mprk_matrix(P::AbstractSparseMatrix, σ, dt, d = nothing, scales = nothing)
    # M must store all diagonal entries, but P need not store them. For example,
    # broadcasting drops stored zeros of the production terms, see
    # https://github.com/JuliaSparse/SparseArrays.jl/issues/190
    M = _p_prototype(P)

    build_mprk_matrix!(M, P, σ, dt, d, scales)

    return M
end

# out-of-place for StaticMatrix
@inline function sum_offdiagonal_col(P::StaticMatrix{N, N, T}, j) where {N, T}
    res = zero(T)
    for i in 1:N
        if i != j
            res += P[i, j]
        end
    end
    return res
end
@muladd @inline function build_mprk_matrix(P::StaticMatrix{N, N, T}, σ, dt,
                                           d = nothing, scales = nothing) where {N, T}
    check_scales(scales, N)
    M = SMatrix{N, N, T}((i == j) ?
                         # diagonal: sum over P[k, i] where k != i
                         add_denominator(σ[i], dt,
                                         sum_offdiagonal_col(P, i) +
                                         (d === nothing ? zero(T) : d[i]), scales, i) :
                         # off-diagonal
                         -scale_rate(dt * P[i, j], scales, j)
                         for i in 1:N, j in 1:N)
    any(isinf, σ) || return M
    # see `set_unit_column!`
    return SMatrix{N, N, T}(isinf(σ[j]) ?
                            (i == j ?
                             unit_diagonal(σ[j], M[j, j],
                                           all(k -> k == j || isfinite(M[k, j]), 1:N)) :
                             zero(T)) : M[i, j]
                            for i in 1:N, j in 1:N)
end

# in-place for dense arrays
@muladd function build_mprk_matrix!(M, P, σ, dt, d = nothing, scales = nothing)
    # M[i,i] = σ[i] + dt * (d[i] + sum_j≠i P[j,i]) * r[i]
    # M[i,j] = -dt * P[i,j] * r[j]
    # with the column scales r = scales (r = 1 for scales === nothing)
    Base.require_one_based_indexing(M, P, σ)
    @assert size(M, 1) == size(M, 2) == size(P, 1) == size(P, 2) == length(σ)
    if !isnothing(d)
        Base.require_one_based_indexing(d)
        @assert length(σ) == length(d)
    end
    check_scales(scales, length(σ))

    zeroM = zero(eltype(P))

    # Accumulate each diagonal locally while writing the rest of its column.
    @inbounds for j in axes(P, 2)
        Bjj = convert(eltype(M), isnothing(d) ? zeroM : scale_rate(dt * d[j], scales, j))
        for i in axes(P, 1)
            if i != j
                Pij = P[i, j]
                if !iszero(Pij)
                    dtP = scale_rate(dt * Pij, scales, j)
                    M[i, j] = -dtP
                    Bjj = convert(eltype(M), Bjj + dtP)
                else
                    M[i, j] = zeroM
                end
            end
        end
        M[j, j] = add_denominator(σ[j], Bjj)
    end

    set_unit_columns!(M, σ)

    return nothing
end

# in-place optimized version for Tridiagonal matrices
@muladd function build_mprk_matrix!(M::Tridiagonal, P::Tridiagonal, σ, dt, d = nothing,
                                    scales = nothing)
    # M[i,i] = σ[i] + dt * (d[i] + sum_j≠i P[j,i]) * r[i]
    # M[i,j] = -dt * P[i,j] * r[j]
    # with the column scales r = scales (r = 1 for scales === nothing)
    Base.require_one_based_indexing(M.dl, M.d, M.du,
                                    P.dl, P.d, P.du, σ)
    @assert length(M.dl) + 1 == length(M.d) == length(M.du) + 1 ==
            length(P.dl) + 1 == length(P.d) == length(P.du) + 1 == length(σ)
    if !isnothing(d)
        Base.require_one_based_indexing(d)
        @assert length(σ) == length(d)
    end
    check_scales(scales, length(σ))

    if isnothing(d)
        fill!(M.d, zero(eltype(M.d)))
    else
        for i in eachindex(M.d, d)
            M.d[i] = scale_rate(dt * d[i], scales, i)
        end
    end

    for i in eachindex(M.dl, P.dl)
        dtP = scale_rate(dt * P.dl[i], scales, i)
        M.dl[i] = -dtP
        M.d[i] += dtP
    end

    for i in eachindex(M.du, P.du)
        dtP = scale_rate(dt * P.du[i], scales, i + 1)
        M.du[i] = -dtP
        M.d[i + 1] += dtP
    end

    add_denominators!(M, σ)

    set_unit_columns!(M, σ)

    return nothing
end

# in-place optimized version for sparse matrices in compressed sparse column format;
# other sparse matrices use the generic version above
@muladd function build_mprk_matrix!(M::AbstractSparseMatrixCSC, P::AbstractSparseMatrixCSC,
                                    σ, dt, d = nothing, scales = nothing)
    # M[i,i] = σ[i] + dt * (d[i] + sum_j≠i P[j,i]) * r[i]
    # M[i,j] = -dt * P[i,j] * r[j]
    # with the column scales r = scales (r = 1 for scales === nothing)
    # M must store all diagonal entries. P need not store them unless M === P,
    # as in the in-place Patankar steps.
    Base.require_one_based_indexing(M, P, σ)
    @assert size(M, 1) == size(M, 2) == size(P, 1) == size(P, 2) == length(σ)
    if !isnothing(d)
        Base.require_one_based_indexing(d)
        @assert length(σ) == length(d)
    end
    check_scales(scales, length(σ))

    if M === P
        # M overwrites P in place. Column j of M depends only on column j of P,
        # so a single pass over the stored entries suffices.
        vals = nonzeros(M)
        rows = rowvals(M)
        for j in axes(M, 2)
            val = zero(eltype(M))
            idx_diag = 0
            for idx in nzrange(M, j)
                if rows[idx] == j
                    idx_diag = idx
                else
                    val += vals[idx]
                    vals[idx] = -scale_rate(dt * vals[idx], scales, j)
                end
            end
            idx_diag == 0 && throw_missing_entry(j, j)
            if isnothing(d)
                vals[idx_diag] = add_denominator(σ[j], dt, val, scales, j)
            else
                vals[idx_diag] = add_denominator(σ[j], dt, d[j] + val, scales, j)
            end
            isinf(σ[j]) && set_unit_column!(M, j, σ[j])
        end
        return nothing
    end

    M_rows = rowvals(M)
    M_vals = nonzeros(M)
    P_rows = rowvals(P)
    P_vals = nonzeros(P)
    n = size(M, 2)

    # Diagonal entries
    for j in 1:n
        for idx_M in nzrange(M, j)
            # First, we look for the index corresponding to the
            # diagonal entry of M
            i = M_rows[idx_M]
            if i != j
                continue
            end

            # Next, we sum over all production terms in the
            # i-th column of P except for the diagonal entry
            val = zero(eltype(P))
            for idx_P in nzrange(P, i)
                if P_rows[idx_P] != i
                    val += P_vals[idx_P]
                end
            end

            # Finally, we set the diagonal entry of M
            if isnothing(d)
                M_vals[idx_M] = add_denominator(σ[i], dt, val, scales, i)
            else
                M_vals[idx_M] = add_denominator(σ[i], dt, d[i] + val, scales, i)
            end
        end
    end

    # Fill remaining entries
    for j in 1:n
        iter_M = iterate(nzrange(M, j))
        iter_P = iterate(nzrange(P, j))

        while iter_M !== nothing
            idx_M = first(iter_M)
            i = M_rows[idx_M]

            if iter_P === nothing
                # If there are no more nonzeros in P, we set the
                # entry in M to zero unless we are on the diagonal,
                # where we do nothing since we have already set the
                # diagonal entries.
                if i != j
                    M_vals[idx_M] = zero(eltype(P))
                end
            else
                idx_P = first(iter_P)
                i_P = P_rows[idx_P]
                if i_P < i
                    throw(ArgumentError("The production matrix has more non-zero entries than the MPRK matrix."))
                elseif i_P == i
                    # P has a nonzero entry at this position
                    if i != j
                        M_vals[idx_M] = -scale_rate(dt * P_vals[idx_P], scales, j)
                    end
                    iter_P = iterate(nzrange(P, j), last(iter_P))
                else
                    # P has a zero entry at this position
                    if i != j
                        M_vals[idx_M] = zero(eltype(P))
                    end
                end
            end

            iter_M = iterate(nzrange(M, j), last(iter_M))

            if (iter_M === nothing) && (iter_P !== nothing)
                throw(ArgumentError("The production matrix has more non-zero entries than the MPRK matrix."))
            end
        end
    end

    set_unit_columns!(M, σ)

    return nothing
end

# Set the columns j of M with σ[j] = Inf to oneunit(σ[j]) * e_j: if the entries of
# column j of B are finite, column j of the classical matrix is the unit vector e_j for
# σ[j] = Inf, and x[j] = w[j] (see `finite_denominator`). If column j of B has non-finite
# entries, the classical matrix has the indeterminate entries ±Inf / Inf; then M[j, j] is
# set to NaN, so that the solve fails (see `add_denominator` and `unit_diagonal`).
function set_unit_columns!(M, σ)
    Base.require_one_based_indexing(M, σ)
    size(M, 1) == size(M, 2) == length(σ) ||
        throw(DimensionMismatch("$(size(M)) matrix, but $(length(σ)) denominators"))
    any(isinf, σ) || return nothing
    for j in eachindex(σ)
        if isinf(σ[j])
            set_unit_column!(M, j, σ[j])
        end
    end
    return nothing
end

# The diagonal entry σj + Bjj of M with the denominator σj and Bjj = B[j, j]. For
# σj = Inf, the sum is Inf also for Bjj = Inf; then NaN is returned, so that
# `unit_diagonal` detects the non-finite entry of B. The method with three arguments
# computes σj + dt * b with a fused multiply-add.
@inline function add_denominator(σj, Bjj)
    Mjj = σj + Bjj
    # Mjj - Mjj is NaN since Mjj is Inf or NaN if the condition holds
    return ifelse(isinf(σj) & !isfinite(Bjj), Mjj - Mjj, Mjj)
end
@muladd @inline function add_denominator(σj, dt, b)
    Mjj = σj + dt * b
    return ifelse(isinf(σj) & !isfinite(dt * b), Mjj - Mjj, Mjj)
end

@inline add_denominator(σj, dt, b, ::Nothing, j) = add_denominator(σj, dt, b)
@inline function add_denominator(σj, dt, b, scales, j)
    return add_denominator(σj, scale_rate(dt * b, scales, j))
end

# Add the denominators σ to the diagonal entries B[j, j] stored in M with
# `add_denominator`
function add_denominators!(M, σ)
    Base.require_one_based_indexing(M, σ)
    size(M, 1) == size(M, 2) == length(σ) ||
        throw(DimensionMismatch("$(size(M)) matrix, but $(length(σ)) denominators"))
    for j in eachindex(σ)
        M[j, j] = add_denominator(σ[j], M[j, j])
    end
    return nothing
end

function add_denominators!(M::Tridiagonal, σ)
    for j in eachindex(M.d, σ)
        M.d[j] = add_denominator(σ[j], M.d[j])
    end
    return nothing
end

function add_denominators!(M::AbstractSparseMatrixCSC, σ)
    Base.require_one_based_indexing(σ)
    size(M, 1) == size(M, 2) == length(σ) ||
        throw(DimensionMismatch("$(size(M)) matrix, but $(length(σ)) denominators"))
    vals = nonzeros(M)
    for j in axes(M, 2)
        idx = stored_index(M, j, j)
        vals[idx] = add_denominator(σ[j], vals[idx])
    end
    return nothing
end

# The index in `nonzeros(M)` of the stored entry M[i, j] of a sparse matrix M in
# compressed sparse column format
@inline function stored_index(M::AbstractSparseMatrixCSC, i, j)
    rows = rowvals(M)
    for idx in nzrange(M, j)
        rows[idx] == i && return idx
    end
    throw_missing_entry(i, j)
end

@noinline function throw_missing_entry(i, j)
    if i == j
        throw(ArgumentError("The MPRK matrix does not store the diagonal entry in column $j."))
    end
    throw(ArgumentError("The MPRK matrix does not store the entry ($i, $j)."))
end

# The diagonal entry of the unit column j for σ[j] = σj = Inf: oneunit(σj) if the
# column was finite apart from the denominator, i.e., the off-diagonal entries are finite
# and the diagonal entry Mjj = `add_denominator(σj, B[j, j])` is not NaN, and NaN
# otherwise.
@inline function unit_diagonal(σj, Mjj, offdiagonal_finite)
    if offdiagonal_finite & !isnan(Mjj)
        return oneunit(σj)
    end
    # NaN of the type of σj, since σj = Inf
    return σj - σj
end

# Set column j of M to `unit_diagonal` * e_j
@inline function set_unit_column!(M, j, σj)
    offdiagonal_finite = true
    for i in axes(M, 1)
        if i != j
            offdiagonal_finite &= isfinite(M[i, j])
            M[i, j] = zero(eltype(M))
        end
    end
    M[j, j] = unit_diagonal(σj, M[j, j], offdiagonal_finite)
    return nothing
end

@inline function set_unit_column!(M::Tridiagonal, j, σj)
    # column j contains du[j - 1], d[j], and dl[j]
    offdiagonal_finite = true
    if j > firstindex(M.d)
        offdiagonal_finite &= isfinite(M.du[j - 1])
        M.du[j - 1] = zero(eltype(M.du))
    end
    if j < lastindex(M.d)
        offdiagonal_finite &= isfinite(M.dl[j])
        M.dl[j] = zero(eltype(M.dl))
    end
    M.d[j] = unit_diagonal(σj, M.d[j], offdiagonal_finite)
    return nothing
end

@inline function set_unit_column!(M::AbstractSparseMatrixCSC, j, σj)
    rows = rowvals(M)
    vals = nonzeros(M)
    offdiagonal_finite = true
    idx_diag = 0
    for idx in nzrange(M, j)
        if rows[idx] == j
            idx_diag = idx
        else
            offdiagonal_finite &= isfinite(vals[idx])
            vals[idx] = zero(eltype(vals))
        end
    end
    idx_diag == 0 && throw_missing_entry(j, j)
    vals[idx_diag] = unit_diagonal(σj, vals[idx_diag], offdiagonal_finite)
    return nothing
end
