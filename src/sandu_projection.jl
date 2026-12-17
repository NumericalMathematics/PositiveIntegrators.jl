# Sandu's positive projection, implemented as a discrete callback.
#
# A projection solves the quadratic program
#     min 1/2 Σᵢ gᵢ (zᵢ - uᵢ)²   s.t.   AT z = b,   z ≥ eps,
# with positive weights g. For few linear invariants (rows of AT) it is solved
# efficiently via its dual problem: for fixed multipliers λ, the minimizer of the
# Lagrangian over z ≥ eps is
#     zᵢ(λ) = max(epsᵢ, uᵢ + (ATᵀ λ)ᵢ / gᵢ),
# and the dual function φ(λ) is concave and piecewise quadratic with gradient
#     ∇φ(λ) = b - AT z(λ).
# It is maximized by a semismooth Newton method. The generalized Hessian of -φ is
#     H = Σ_{i free} AT[:, i] AT[:, i]ᵀ / gᵢ,
# where the free components are those with zᵢ(λ) > epsᵢ. H is only an m×m matrix,
# where m is the number of linear invariants, so a Newton iteration costs O(m² n).
# As globalization, an exact line search finds a root of the directional derivative
# ψ(t) = dᵀ ∇φ(λ + t d), which is piecewise linear and nonincreasing. The line search
# uses ψ instead of φ, since differences of φ suffer from cancellation.
# Once the free components are identified correctly, the Newton step is exact, so the
# method typically terminates after one or a few iterations.

mutable struct SanduProjection{T}
    AT::Matrix{T} # linear invariants, rows scaled to a maximal absolute value of 1
    b::Vector{T}  # right-hand side, scaled accordingly
    eps::Vector{T} # lower bounds of z
    u::Vector{T}  # state to be projected
    g::Vector{T}  # weights
    z::Vector{T}  # projection z(λ)
    v::Vector{T}  # ATᵀ λ
    λ::Vector{T}  # multipliers of the linear invariants
    λt::Vector{T} # trial multipliers
    r::Vector{T}  # dual gradient b - AT z
    d::Vector{T}  # search direction
    H::Matrix{T}  # generalized Hessian of the negative dual function
    F::Matrix{T}  # workspace for the Cholesky factorization
    verbose::Bool
    cnt::Int      # number of projections
end

"""
    SanduProjection(AT, b, eps = nothing; [save = true, verbose = false])

A projection method which ensures conservation of prescribed linear invariants and positivity.
If the current approximation ``\\mathbf{u}`` has negative components then a projection ``\\mathbf{z}`` is computed such that
```math
\\min \\lVert \\mathbf{z} - \\mathbf{u} \\rVert_{\\mathbf{G}},\\quad \\mathbf{A}^T\\mathbf{z}=\\mathbf{b},\\quad \\mathbf{z}≥ \\mathbf{0},
```
is satisfied, where the matrix ``\\mathbf{A^T}`` and the vector ``\\mathbf{b}`` define the linear invariants.
The ``G``-norm is defined by ``\\lVert \\mathbf{u}\\rVert_{\\mathbf{G}} = \\sqrt{\\mathbf{u}^T\\mathbf{G}\\mathbf{u}}``,
and assuming ``\\mathbf{u} = (u_1,\\dots, u_s)^T``,
the positive definite diagonal matrix ``\\mathbf{G}`` is given by
```math
\\mathbf{G(\\mathbf{u})}=\\operatorname{diag}\\biggl(\\frac{1}{s(\\mathtt{abstol}+\\mathtt{reltol}\\lvert u_i \\rvert)^2}\\biggr),
```
where `abstol` and `reltol` denote the absolute and relative tolerances of the adaptive step size control, respectively.
See Sandu (2001) for details.

The quadratic program is solved by a semismooth Newton method applied to its dual
problem, whose unknowns are the multipliers of the linear invariants. Thus, the cost
of a projection grows only linearly with the number of components of ``\\mathbf{u}``
for a fixed number of linear invariants. No optimization package is needed.

To use this callback one must also specify `save_everystep = false`.

!!! compat "Deprecated"
    The previous form `SanduProjection(model, AT, b, eps = nothing; ...)` with a
    JuMP.jl model `model` is deprecated. The `model` is ignored.

## Arguments

  - `AT`: The matrix ``\\mathbf{A}^T`` defining the linear invariants.
  - `b`: The vector ``\\mathbf{b}`` defining the linear invariants.
  - `eps`: It may be helpful that feasible solutions are bounded away from 0. To achieve this one can specify the optional parameter `eps`. The positivity constraint is then replaced by ``\\mathbf{z} ≥ \\mathtt{eps}``, where `eps` can either be a scalar or a vector.

## Keyword Arguments

  - `save`: If the keyword argument `save` is set to `false` only the initial value and the last approximation will be saved.
            The default value is `true`.
  - `verbose`: Prints the time and the number of Newton iterations of each projection.
               The default value is `false`.

## References

- Adrian Sandu.
  "Positive numerical integration methods for chemical kinetic systems."
  Journal of Computational Physics 170 (2001): 589-602.
  [DOI: 10.1006/jcph.2001.6750](https://doi.org/10.1006/jcph.2001.6750)
"""
function SanduProjection(AT::AbstractMatrix, b::AbstractVector, eps = nothing;
                         save = true, verbose = false)
    m, s = size(AT)
    length(b) == m ||
        throw(DimensionMismatch("AT has $m rows, but b has length $(length(b))"))
    T = float(promote_type(eltype(AT), eltype(b)))

    epsv = zeros(T, s)
    if eps isa Number
        fill!(epsv, eps)
    elseif !isnothing(eps)
        length(eps) == s ||
            throw(DimensionMismatch("AT has $s columns, but eps has length $(length(eps))"))
        copyto!(epsv, eps)
    end

    # Scale the linear invariants. This does not change the projection but makes
    # the stopping criterion and the Newton systems independent of the scaling of
    # the rows of AT.
    ATs = Matrix{T}(AT)
    bs = Vector{T}(b)
    for k in 1:m
        scale = maximum(abs, view(ATs, k, :))
        iszero(scale) && throw(ArgumentError("row $k of AT is zero"))
        for i in 1:s
            ATs[k, i] /= scale
        end
        bs[k] /= scale
    end

    affect! = SanduProjection{T}(ATs, bs, epsv, zeros(T, s), zeros(T, s), zeros(T, s),
                                 zeros(T, s), zeros(T, m), zeros(T, m), zeros(T, m),
                                 zeros(T, m), zeros(T, m, m), zeros(T, m, m),
                                 verbose, 0)

    return DiscreteCallback(Returns(true), affect!; save_positions = (false, save),
                            initialize = initialize_sandu_projection!)
end

# Deprecated: the first argument used to be a JuMP.jl model
function SanduProjection(model, AT::AbstractMatrix, b::AbstractVector, args...; kwargs...)
    Base.depwarn("`SanduProjection(model, AT, b, ...)` is deprecated, use " *
                 "`SanduProjection(AT, b, ...)` instead. The `model` is ignored.",
                 :SanduProjection)
    return SanduProjection(AT, b, args...; kwargs...)
end

function initialize_sandu_projection!(c, u, t, integrator)
    return initialize_sandu_projection!(c.affect!)
end

function initialize_sandu_projection!(proj::SanduProjection)
    proj.cnt = 0
    return nothing
end

function (proj::SanduProjection)(integrator)
    if isnegative(integrator.u)
        proj.cnt += 1
        iter = sandu_project!(proj, integrator.u, integrator.opts.abstol,
                              integrator.opts.reltol)
        if proj.verbose
            println("SanduProjection at t = ", integrator.t, ": ", iter,
                    " Newton iteration(s)")
        end
        if integrator.u isa StaticArray
            integrator.u = similar_type(integrator.u)(proj.z)
        else
            copyto!(integrator.u, proj.z)
        end
    end
    return nothing
end

# Compute the projection of `u` into `proj.z` and return the number of Newton
# iterations. This is also a function barrier, since the types of
# `integrator.opts.abstol` and `reltol` are not always inferred.
function sandu_project!(proj::SanduProjection, u, atol, rtol)
    (; g) = proj
    s = length(u)
    length(proj.u) == s ||
        throw(DimensionMismatch("the state has length $s, but AT has $(length(proj.u)) columns"))
    copyto!(proj.u, u)
    @. g = 1 / (s * (atol + rtol * abs(proj.u))^2)
    return sandu_newton!(proj)
end

# Semismooth Newton method for the dual problem, see the comments at the top of
# this file. Returns the number of Newton iterations.
function sandu_newton!(proj::SanduProjection{T}; maxiter = 100) where {T}
    (; AT, u, g, eps, v, λ, r, d, H, F) = proj
    m, n = size(AT)
    fill!(λ, 0)
    sandu_primal!(proj, λ)
    for iter in 0:maxiter
        sandu_converged(proj) && return iter

        # generalized Hessian of the negative dual function
        fill!(H, 0)
        for i in 1:n
            if u[i] + v[i] / g[i] > eps[i]
                for l in 1:m, k in 1:m
                    H[k, l] += AT[k, i] * AT[l, i] / g[i]
                end
            end
        end
        hmax = maximum(diag(H))

        # search direction
        if iszero(hmax)
            # no free component: gradient step
            copyto!(d, r)
        else
            # H is only positive semidefinite: add a small shift if necessary
            δ = zero(T)
            while true
                copyto!(F, H)
                for k in 1:m
                    F[k, k] += δ
                end
                C = cholesky!(Symmetric(F); check = false)
                if issuccess(C)
                    copyto!(d, r)
                    ldiv!(C, d)
                    break
                end
                δ = iszero(δ) ? Base.eps(T) * hmax : 100 * δ
            end
        end

        # line search: root of the nonincreasing, piecewise linear function
        # ψ(t) = dᵀ ∇φ(λ + t d) with ψ(0) > 0
        ψ0 = dot(d, r)
        t1 = one(T)
        ψ1 = sandu_slope!(proj, t1)
        # extend the step while the maximum along d is not bracketed
        # (only possible for a singular H)
        while ψ1 > 0 && t1 < 1.0e8
            t1 *= 2
            ψ1 = sandu_slope!(proj, t1)
        end
        if ψ1 < 0
            # Illinois variant of the regula falsi on [t0, t1] with ψ(t0) > 0 > ψ(t1)
            t0 = zero(T)
            side = 0
            for _ in 1:50
                t = (t0 * ψ1 - t1 * ψ0) / (ψ1 - ψ0)
                ψ = sandu_slope!(proj, t)
                if ψ > 0
                    t0, ψ0 = t, ψ
                    side == -1 && (ψ1 /= 2)
                    side = -1
                elseif ψ < 0
                    t1, ψ1 = t, ψ
                    side == 1 && (ψ0 /= 2)
                    side = 1
                else
                    break
                end
                abs(t1 - t0) <= 4 * Base.eps(T) * t1 && break
            end
        end
        # z, v, and r belong to the last evaluated trial multipliers
        copyto!(λ, proj.λt)
    end
    error("SanduProjection: the Newton method did not converge in $maxiter iterations. " *
          "The constraints AT * z = b, z ≥ eps may be infeasible.")
end

# z = z(λ), v = ATᵀ λ, and the dual gradient r = b - AT z
function sandu_primal!(proj::SanduProjection, λ)
    (; AT, b, eps, u, g, z, v, r) = proj
    mul!(v, transpose(AT), λ)
    for i in eachindex(z, u, g, v, eps)
        z[i] = max(eps[i], u[i] + v[i] / g[i])
    end
    mul!(r, AT, z)
    @. r = b - r
    return nothing
end

# directional derivative ψ(t) = dᵀ ∇φ(λ + t d) of the dual function
function sandu_slope!(proj::SanduProjection, t)
    (; λ, λt, d, r) = proj
    @. λt = λ + t * d
    sandu_primal!(proj, λt)
    return dot(d, r)
end

# relative residuals of the linear invariants
# A free component zᵢ = uᵢ + vᵢ / gᵢ has a rounding error of the size eps(|uᵢ|) also
# if |zᵢ| ≪ |uᵢ|, e.g., for a large negative uᵢ. Thus, |uᵢ| is included in the scale.
function sandu_converged(proj::SanduProjection{T}) where {T}
    (; AT, b, eps, u, z, r) = proj
    m, n = size(AT)
    tol = 8 * Base.eps(T)
    for k in 1:m
        scale = abs(b[k])
        for i in 1:n
            zi = z[i] > eps[i] ? abs(z[i]) + abs(u[i]) : abs(z[i])
            scale += abs(AT[k, i]) * zi
        end
        abs(r[k]) > tol * scale && return false
    end
    return true
end

"""
    get_numsteps_SanduProjection(proj)

For a `SanduProjection` `proj`, this function returns the number of the performed projection steps.
"""
function get_numsteps_SanduProjection(proj)
    return proj.affect!.cnt
end
