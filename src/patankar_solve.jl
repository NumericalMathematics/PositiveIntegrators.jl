### Patankar linear systems ###################################################################
# A Patankar step solves a linear system for the new values x. Its classical form is
#   (I + B diag(1 ./ σ)) x = b,
# where σ contains the Patankar weight denominators and B holds dt times the production
# and destruction terms (multiplied by the coefficients of the scheme), i.e.,
# B[i, j] = -dt * P[i, j] for i ≠ j and B[j, j] = dt * (d[j] + sum_{i ≠ j} P[i, j]) for
# an MPRK stage. All schemes solve the equivalent system for the Patankar weights
# w = x ./ σ instead,
#   M w = b,  M = diag(σ) + B,  x = σ .* w.
# M is assembled without divisions by σ, so tiny denominators do not create huge or
# infinite entries. For nonnegative production and destruction terms and σ > 0, M has a
# positive diagonal, nonpositive off-diagonal entries, and column sums ≥ σ[j] > 0. Thus,
# M is a nonsingular M-matrix and w ≥ 0 for b ≥ 0. For σ[j] = Inf, column j is set to
# the limit e_j of the classical matrix (see `set_unit_column!`).
#
# Optional positive column scales r (argument `scales` of `basic_patankar_step`,
# `basic_patankar_step!`, `build_mprk_matrix`, and `build_mprk_matrix!`; `nothing` means
# r = 1) multiply the columns of B. The caller passes the scaled denominators σ .* r
# instead of σ, so that the builders assemble
#   M diag(r) = diag(σ .* r) + B diag(r),
# whose solution is w ./ r with the unchanged x = (σ .* r) .* (w ./ r) = σ .* w. The
# right-hand side b is not scaled. MPRK104 uses r[j] = 1 / σ[j] for large auxiliary
# denominators and number types with partials (see `mprk104_auxiliary_column`); then
# column j is the column e_j + B[:, j] / σ[j] of the classical matrix, whose partials
# remain finite although those of σ[j] can overflow.
#
# Before the solve, columns of M are multiplied by powers of two s[j], and
# x = (σ .* s) .* y with the solution y of the scaled system (see `scale_columns!`):
# - Sparse matrices: all columns. Sparse LU factorizations (e.g., KLU and UMFPACK) can
#   return inaccurate solutions with a successful return code if the column norms differ
#   by many orders of magnitude, also if no diagonal entry is extreme.
# - Dense, `Tridiagonal`, and static matrices: only the columns selected by
#   `needs_scaling`, which prevents the overflow of w[j] for tiny σ[j]. LU
#   factorizations with partial pivoting choose the same pivots for the scaled and the
#   unscaled matrix, so that the scaling changes the results only where the unscaled
#   solve overflows or underflows.
#
# A solve consists of three steps:
# 1. A builder (`build_mprk_matrix`, `build_mprk_matrix!`, or the MPDeC builders)
#    assembles M including the unit columns.
# 2. `scale_columns!` (or `scale_columns` out of place) scales the columns of M,
#    computes the factors finite_denominator(σ[j]) * s[j], and checks that the entries
#    of M are finite.
#    Number types with partials use a different scaling and different factors for
#    some columns, see "Number types with partials" below.
# 3. `patankar_solve!` (or `patankar_solve`) solves the scaled system for y and computes
#    x[j] = finite_denominator(σ[j]) * s[j] * y[j].
# A solve is successful if the entries of M are finite, the linear solver reports
# success, and x is finite and, for dt > 0, nonnegative (see `isvalid_solution`). If the
# entries of M are not finite, the linear solver is not called, since some linear solvers
# (e.g., `SVDFactorization`) throw an exception for them. `stats.nsolve` counts the
# calls of the linear solver (see `count_linear_solve!`).

# Count a call of the linear solver in the statistics `stats` of the integrator; tests
# of internal functions pass `nothing`.
count_linear_solve!(stats) = (stats.nsolve += 1; nothing)
count_linear_solve!(::Nothing) = nothing

# Linear solvers that do not set a return code report `ReturnCode.Default`.
function linsolve_successful(linres)
    return SciMLBase.successful_retcode(linres.retcode) ||
           linres.retcode == SciMLBase.ReturnCode.Default
end

# LinearSolve's default solver for `Tridiagonal` matrices throws an exception if the LU
# factorization fails: on Julia 1.10, its QR fallback writes entries outside the band, and
# on newer Julia versions, it uses `ldiv!`, which throws a `SingularException`.
# `LUFactorization` reports the failure with a return code instead.
linsolve_algorithm(linsolve, M) = linsolve
linsolve_algorithm(::Nothing, M::Tridiagonal) = LUFactorization()

# The factor of w[j] in x[j]: the Patankar weight denominator σ[j], or oneunit(σ[j]) for
# the unit column of σ[j] = Inf
@inline finite_denominator(σ) = ifelse(isinf(σ), oneunit(σ), σ)

# The type of the primal values `SciMLBase.value` of numbers of type T, e.g., Float64 for
# dual numbers of ForwardDiff.jl with Float64 values. The coefficients and small constants
# of the schemes use this type.
primal_type(::Type{T}) where {T} = typeof(SciMLBase.value(zero(T)))

### Power-of-two column scaling ############################################################
# The scaling is determined by the primal values `SciMLBase.value(c)`, e.g., of dual
# numbers of ForwardDiff.jl, which are floating-point numbers. Number types whose primal
# values are not floating-point numbers (e.g., Unitful.jl quantities) are not scaled.

# The power of two s with 1 ≤ s * c < 2 for the maximum c ≥ 0 of the absolute values of
# the entries in a column, and one if c is zero or not finite. The exponent is bounded
# such that s is finite for subnormal c. s has the type of the primal value of c.
column_scale(c) = _column_scale(SciMLBase.value(c))

function _column_scale(c::AbstractFloat)
    if iszero(c) || !isfinite(c)
        return one(c)
    end
    # ldexp(x, n) = x * 2^n
    return ldexp(one(c), min(-exponent(c), exponent(floatmax(c))))
end
_column_scale(c) = one(c)

# The bounds 2^-e and 2^e with e = exponent(floatmax) ÷ 2 of the diagonal entries of
# unscaled columns of dense, `Tridiagonal`, and static matrices; `nothing` if the primal
# values of T are not floating-point numbers
@inline extreme_bounds(::Type{T}) where {T} = _extreme_bounds(primal_type(T))

@inline function _extreme_bounds(::Type{T}) where {T <: AbstractFloat}
    e = exponent(floatmax(T)) ÷ 2
    # ldexp(x, n) = x * 2^n
    return ldexp(one(T), -e), ldexp(one(T), e)
end
_extreme_bounds(::Type) = nothing

# Whether the absolute value of the diagonal entry c lies outside the range of
# `extreme_bounds`. A NaN entry gives a NaN solution, which is rejected anyway.
@inline function is_extreme(c, (lo, hi))
    a = abs(c)
    return (a < lo) | (a > hi)
end
is_extreme(c, ::Nothing) = false

# The lower bound 2^-e * ‖b‖₁ of the denominators σ[j] of unscaled columns of dense,
# `Tridiagonal`, and static matrices for the right-hand side b; `nothing` if the primal
# values are not floating-point numbers
denominator_bound(b, (lo, hi)) = sum(abs, b) * lo
denominator_bound(b, ::Nothing) = nothing

# Whether the denominator σj is below the bound σ_lo of `denominator_bound`, so that the
# weight w[j] can exceed 2^e; false for σj = Inf. A NaN bound gives a NaN solution, which
# is rejected anyway.
@inline is_small_denominator(σj, σ_lo) = σj < σ_lo
is_small_denominator(σj, ::Nothing) = false

# Whether column j of a dense, `Tridiagonal`, or static matrix with the diagonal entry
# Mjj and the denominator σj is scaled: Mjj lies outside the `bounds` of `extreme_bounds`
# or σj is below the bound σ_lo of `denominator_bound`. Unit columns from σj = Inf are not
# scaled. Since M⁻¹ ≥ 0 and the column sums of M are ≥ finite_denominator(σ[j]), the
# weights satisfy
#   sum_j finite_denominator(σ[j]) * |w[j]| ≤ ‖b‖₁,
# so that |w[j]| ≤ 2^e if σ[j] ≥ 2^-e * ‖b‖₁. Unscaled columns with finite σ[j] thus have
# |M[j, j] * w[j]| ≤ 2^(2e) < floatmax.
@inline function needs_scaling(Mjj, σj, bounds, σ_lo)
    return (is_extreme(Mjj, bounds) & !isinf(σj)) | is_small_denominator(σj, σ_lo)
end

# The power of two s[j] for column j of a dense, `Tridiagonal`, or static matrix:
# `column_scale(abs(Mjj))` if `needs_scaling`, and one otherwise. The diagonal entry has
# the maximal absolute value of its column, since the off-diagonal entries are
# nonpositive and the column sums are positive.
@inline function diagonal_column_scale(Mjj, σj, bounds, σ_lo)
    if needs_scaling(Mjj, σj, bounds, σ_lo)
        return column_scale(abs(Mjj))
    end
    return one(primal_type(typeof(Mjj)))
end

### Number types with partials #############################################################
# Number types with partials (e.g., dual numbers of ForwardDiff.jl): if column j is
# dominated by the denominator σ[j], the factor finite_denominator(σ[j]) * s[j] and the
# diagonal entry of the scaled column j have the relative partials ∂σ[j] / σ[j], which
# cancel in x[j] = factor * y[j]. For σ[j] ≈ floatmin (e.g., a component without outflow
# that vanishes), this cancellation is catastrophic, although the partials of the
# classical matrix are moderate. Thus, such columns are scaled additionally by the ratio
# r[j] = v[j] / σ[j] of the primal value v[j] = value(σ[j]) and σ[j], whose primal value
# is one. This gives the factor s[j] * v[j] without partials, and the scaled column
# s[j] * r[j] * M[:, j] is the column of the classical matrix multiplied by s[j] * v[j],
# so that its partials are those of the classical matrix. The diagonal entry is computed
# as s[j] * (M[j, j] - σ[j]) * r[j] + s[j] * v[j], so that the partials of σ[j] cancel
# exactly if column j of B has no partials. Zero entries without partials, in particular
# M[j, j] - σ[j] = B[j, j] = 0 for a component without outflow, are not multiplied by
# r[j], whose partials -v[j] * ∂σ[j] / σ[j]^2 overflow for σ[j] ≈ floatmin. Since
# v[j] ≤ value(M[j, j]) ≤ 2 * v[j], the subtraction of the primal values is exact, and the
# primal values of the scaled matrix and of the factor agree with those of the weight
# form (and thus with a solve with the primal number type) unless
# s[j] * (M[j, j] - σ[j]) is subnormal.
# The weight form is kept for columns dominated by B, whose classical matrix has large
# partials of the order of ∂σ[j] * B[:, j] / σ[j]^2. Partials of σ[j] that are not
# finite (e.g., from u^s with 0 < s < 1 at u = 0) are not removed.

# Whether numbers of type T have partials, i.e., their primal values have a different type
@inline has_partials(::Type{T}) where {T} = primal_type(T) !== T

# Whether column j with the diagonal entry Mjj and the denominator σj is dominated by σj:
# v ≤ value(Mjj) ≤ 2 * v for the normal floating-point number v = value(σj)
@inline function is_denominator_dominated(Mjj, σj)
    v = SciMLBase.value(σj)
    m = SciMLBase.value(Mjj)
    return (floatmin(v) <= v) & (v <= m) & (m <= 2 * v) & isfinite(m)
end

@inline denominator_ratio(σj) = SciMLBase.value(σj) / σj

# Entries of a column dominated by its denominator scaled by s * r with r =
# `denominator_ratio(σj)`; zeros without partials stay zero, also if the partials of r
# overflow
@inline ratio_scaled(Mij, r, s) = iszero(Mij) ? Mij : (Mij * r) * s
@inline function ratio_scaled_diagonal(Mjj, σj, r, s)
    return ratio_scaled(Mjj - σj, r, s) + s * SciMLBase.value(σj)
end

# The scaling of column j with the diagonal entry Mjj and the denominator σj of a matrix
# with element type T: (true, `denominator_ratio(σj)`) if T has partials and the column
# is dominated by σj, and (false, one(σj)) otherwise
@inline function denominator_scaling(Mjj, σj, ::Type{T}) where {T}
    if has_partials(T) && is_denominator_dominated(Mjj, σj)
        return true, denominator_ratio(σj)
    end
    return false, one(σj)
end

# The entry Mij of column j scaled by the power of two s and, if the column is
# `dominated` by its denominator σj, by the ratio r (see `denominator_scaling`)
@inline function scaled_entry(Mij, is_diagonal, σj, s, dominated, r)
    dominated || return Mij * s
    return is_diagonal ? ratio_scaled_diagonal(Mij, σj, r, s) : ratio_scaled(Mij, r, s)
end

# The factor of y[j] in x[j] for column j scaled by s
@inline function scaled_factor(σj, s, dominated)
    return dominated ? oftype(σj, s * SciMLBase.value(σj)) : finite_denominator(σj) * s
end

### Scaling and solution of Patankar systems ###############################################
# Multiply the columns of the Patankar matrix M with the right-hand side b by the powers
# of two s[j], store the factors finite_denominator(σ[j]) * s[j] in x (see
# `scaled_factor` for number types with partials), and return whether the entries of M
# are finite (see "Patankar linear systems" above).
# The scaling does not bound the solution y of the scaled system in all cases: for a
# scaled column j, y[j] ≈ M[j, j] * w[j] can overflow if ‖b‖₁ is close to floatmax and
# σ[j] is subnormal (the exponent of s[j] is bounded) or much smaller than M[j, j], which
# makes the solve fail. The factor finite_denominator(σ[j]) * s[j] ≈ σ[j] / M[j, j]
# underflows if σ[j] / M[j, j] < floatmin, which gives x[j] = 0.
# The methods are inlined since the call overhead is measurable for small systems.
# Dense and `Tridiagonal` matrices: the columns selected by `needs_scaling`. Only the
# diagonal entries are checked: for nonnegative production and destruction terms, each
# off-diagonal entry of a column is added with the opposite sign to the diagonal entry of
# the same column, so that a non-finite entry of a column makes its diagonal entry
# non-finite (Inf or NaN). This also holds for the MPDeC builders, which place the terms
# of negative coefficients at transposed positions.
@inline function scale_columns!(x, M::AbstractMatrix, σ, b)
    Base.require_one_based_indexing(x, M, σ)
    length(x) == length(σ) == size(M, 1) == size(M, 2) ||
        throw(DimensionMismatch("$(size(M)) matrix, but $(length(σ)) denominators and $(length(x)) outputs"))
    bounds = extreme_bounds(eltype(M))
    σ_lo = denominator_bound(b, bounds)
    finite = true
    for j in axes(M, 2)
        Mjj = M[j, j]
        finite &= isfinite(Mjj)
        s = diagonal_column_scale(Mjj, σ[j], bounds, σ_lo)
        dominated, r = denominator_scaling(Mjj, σ[j], eltype(M))
        if dominated || !isone(s)
            for i in axes(M, 1)
                M[i, j] = scaled_entry(M[i, j], i == j, σ[j], s, dominated, r)
            end
        end
        x[j] = scaled_factor(σ[j], s, dominated)
    end
    return finite
end

@inline function scale_columns!(x, M::Tridiagonal, σ, b)
    (; dl, d, du) = M
    Base.require_one_based_indexing(x, d, σ)
    length(x) == length(σ) == length(d) ||
        throw(DimensionMismatch("$(length(d)) columns, but $(length(σ)) denominators and $(length(x)) outputs"))
    bounds = extreme_bounds(eltype(M))
    σ_lo = denominator_bound(b, bounds)
    finite = true
    for j in eachindex(d)
        finite &= isfinite(d[j])
        s = diagonal_column_scale(d[j], σ[j], bounds, σ_lo)
        dominated, r = denominator_scaling(d[j], σ[j], eltype(M))
        if dominated || !isone(s)
            # column j contains du[j - 1], d[j], and dl[j]
            if j > firstindex(d)
                du[j - 1] = scaled_entry(du[j - 1], false, σ[j], s, dominated, r)
            end
            d[j] = scaled_entry(d[j], true, σ[j], s, dominated, r)
            if j < lastindex(d)
                dl[j] = scaled_entry(dl[j], false, σ[j], s, dominated, r)
            end
        end
        x[j] = scaled_factor(σ[j], s, dominated)
    end
    return finite
end

# Sparse matrices: all columns, with s[j] = `column_scale` of the maximal absolute entry
# of column j; all stored entries are checked
@inline function scale_columns!(x, M::AbstractSparseMatrixCSC, σ, b)
    Base.require_one_based_indexing(x, σ)
    length(x) == length(σ) == size(M, 1) == size(M, 2) ||
        throw(DimensionMismatch("$(size(M)) matrix, but $(length(σ)) denominators and $(length(x)) outputs"))
    vals = nonzeros(M)
    rows = rowvals(M)
    finite = true
    for j in axes(M, 2)
        c = abs(zero(eltype(M)))
        for idx in nzrange(M, j)
            # `max` returns NaN if an argument is NaN
            c = max(c, abs(vals[idx]))
        end
        finite &= isfinite(c)
        s = column_scale(c)
        # Number types with partials use a separate path, which reads the diagonal entry;
        # a path shared with Float64 is measurably slower for Float64.
        if has_partials(eltype(M))
            dominated, r = denominator_scaling(M[j, j], σ[j], eltype(M))
            if dominated
                for idx in nzrange(M, j)
                    vals[idx] = scaled_entry(vals[idx], rows[idx] == j, σ[j], s, true, r)
                end
                x[j] = scaled_factor(σ[j], s, true)
                continue
            end
        end
        if !isone(s)
            for idx in nzrange(M, j)
                vals[idx] *= s
            end
        end
        x[j] = finite_denominator(σ[j]) * s
    end
    return finite
end

# Out-of-place versions returning the scaled matrix, the factors
# finite_denominator.(σ) .* s, and whether the entries of M are finite; M can be
# modified.
function scale_columns(M, σ, b)
    factors = similar(σ)
    finite = scale_columns!(factors, M, σ, b)
    return M, factors, finite
end

@inline function scale_columns(M::StaticMatrix{N, N}, σ, b) where {N}
    bounds = extreme_bounds(eltype(M))
    σ_lo = denominator_bound(b, bounds)
    Mdiag = diag(M)
    finite = all(isfinite, Mdiag)
    s = diagonal_column_scale.(Mdiag, σ, Ref(bounds), Ref(σ_lo))
    scaling = denominator_scaling.(Mdiag, σ, eltype(M))
    dominated = first.(scaling)
    r = last.(scaling)
    factors = scaled_factor.(σ, s, dominated)
    if !any(dominated) && all(isone, s)
        return M, factors, finite
    end
    M_scaled = SMatrix{N, N, eltype(M)}(scaled_entry(M[i, j], i == j, σ[j], s[j],
                                                     dominated[j], r[j])
                                        for i in 1:N, j in 1:N)
    return M_scaled, factors, finite
end

# Check whether an entry of the solution of a Patankar system is finite and, if
# `nonnegative` is true, nonnegative. For dt > 0, the exact solution is nonnegative,
# since M is a nonsingular M-matrix. This can be lost in floating point arithmetic: if
# σ[j] is smaller than the rounding error of the diagonal entry σ[j] + B[j, j], the
# column sum σ[j] > 0 of M vanishes. If this happens in all columns, M is numerically
# singular, and the linear solver can return large negative values with a successful
# return code. For an integration backward in time (dt < 0), M is in general not an
# M-matrix and negative values are valid, so the callers pass `nonnegative = dt > 0`.
@inline isvalid_solution(x, nonnegative) = isfinite(x) & (!nonnegative | (x >= zero(x)))

# Solve the Patankar system M w = rhs and return x = finite_denominator.(σ) .* w and
# whether the solve was successful. M can be modified. If `nonnegative` is true, solutions
# with negative entries are not successful (see `isvalid_solution`).
@inline function patankar_solve(M, rhs, σ, linsolve, stats, nonnegative = true)
    M_scaled, factors, finite_matrix = scale_columns(M, σ, rhs)
    if !finite_matrix
        # Some linear solvers (e.g., `SVDFactorization`) throw for non-finite entries.
        # The returned x only has the type of a solution (the weights are unitless);
        # its values are not used if the solve fails.
        return factors .* (rhs ./ oneunit(eltype(rhs))), false
    end
    count_linear_solve!(stats)
    sol = solve(LinearProblem(M_scaled, rhs), linsolve_algorithm(linsolve, M_scaled))
    x = factors .* sol.u
    return x, linsolve_successful(sol) && all(xi -> isvalid_solution(xi, nonnegative), x)
end

# In-place version: solve the Patankar system M w = b with the linear solver cache
# `linsolve`, store x = finite_denominator.(σ) .* w in x, and return whether the solve
# was successful. M is overwritten. x may alias σ, since `scale_columns!` writes x[j]
# after its last read of σ[j], but x must not alias M or b. If the entries of M are not
# finite, the linear solver is not called, and x contains the factors of
# `scale_columns!`.
@inline function patankar_solve!(x, M, b, σ, linsolve, stats, nonnegative = true)
    # x stores the factors finite_denominator(σ[j]) * s[j] until y is known
    finite_matrix = scale_columns!(x, M, σ, b)
    # Some linear solvers (e.g., `SVDFactorization`) throw for non-finite entries.
    finite_matrix || return false
    linsolve.A = M
    # b must be assigned also if it is the array `linsolve.b` that the callers fill in
    # place: the cache of LinearSolve.jl for dual numbers of ForwardDiff.jl
    # (`DualLinearCache`) splits b into primal values and partials only when b is
    # assigned, so it would solve with an outdated right-hand side otherwise.
    linsolve.b = b
    count_linear_solve!(stats)
    sol = solve!(linsolve)
    y = sol.u
    # Compute x and check its entries in a single loop without branches. This is
    # significantly faster than `x .*= y` followed by a check with `all`, which branches
    # on each entry to stop at the first invalid value.
    valid = true
    for i in eachindex(x, y)
        xi = x[i] * y[i]
        x[i] = xi
        valid &= isvalid_solution(xi, nonnegative)
    end
    return linsolve_successful(sol) && valid
end

### basic_patankar_step, basic_patankar_step! ##################################################
# These functions implement the core Patankar step by building and solving the linear system.
# They also return whether the linear solve succeeded; if it did not, the calling
# `perform_step!` rejects the step with `reject_step!`. The calls of the linear solver
# are counted in `stats.nsolve`, see `count_linear_solve!`.

# out-of-place implementations
# Version for PDSFunctions (non-conservative PDS)
@muladd function basic_patankar_step(v, P, σ, dt, linsolve, stats, d::AbstractVector,
                                     P2 = P, scales = nothing)
    rhs = v + dt * diag(P2)
    M = build_mprk_matrix(P, σ, dt, d, scales)
    return patankar_solve(M, rhs, σ, linsolve, stats, dt > zero(dt))
end

# Version for ConservativePDSFunctions (conservative PDS)
function basic_patankar_step(v, P, σ, dt, linsolve, stats, d::Nothing, P2 = P,
                             scales = nothing)
    M = build_mprk_matrix(P, σ, dt, nothing, scales)
    return patankar_solve(M, v, σ, linsolve, stats, dt > zero(dt))
end

# in-place implementations
# non-conservative PDS
@muladd @inline function add_diagonal!(b, P, dt)
    @inbounds for i in eachindex(b)
        b[i] = b[i] + dt * P[i, i]
    end
    return nothing
end

# in-place version for PDSProblems; u may alias σ but not `linsolve.b`
@inline function basic_patankar_step!(u, v, P, d::AbstractArray, σ, dt, linsolve, stats,
                                      scales = nothing)
    b = linsolve.b
    b .= v

    add_diagonal!(b, P, dt)

    return build_and_solve!(u, P, σ, dt, d, linsolve, stats, scales)
end

# in-place version for ConservativePDSProblems; u may alias σ but not `linsolve.b`
@inline function basic_patankar_step!(u, v, P, d::Nothing, σ, dt, linsolve, stats,
                                      scales = nothing)
    b = linsolve.b
    b .= v

    return build_and_solve!(u, P, σ, dt, d, linsolve, stats, scales)
end

# Build the Patankar system in place of P and solve it with `patankar_solve!` for the
# right-hand side `linsolve.b`
@inline function build_and_solve!(u, P, σ, dt, d, linsolve, stats, scales = nothing)
    build_mprk_matrix!(P, P, σ, dt, d, scales)
    return patankar_solve!(u, P, linsolve.b, σ, linsolve, stats, dt > zero(dt))
end
