module ClarabelExt

using Clarabel: Clarabel
using LinearAlgebra: I
using SparseArrays: SparseMatrixCSC, sparse, spdiagm, nonzeros
using StaticArrays: StaticArray, similar_type
using SciMLBase: DiscreteCallback
using PositiveIntegrators

# The quadratic program
#     min 1/2 zᵀ G z - (G u)ᵀ z,   Aᵀ z = b,   z ≥ eps,
# with G = diag(g) is solved with Clarabel.jl in its standard form
#     min 1/2 zᵀ P z + qᵀ z,   A z + s = bc,   s ∈ K,
# with P = G, q = -G u, A = [Aᵀ; -I], bc = [b; -eps], and K = {0}ᵐ × ℝⁿ₊.
# The data are allocated once; only the nonzero values of P and q change.
# A new `Clarabel.Solver` is set up for each projection, since the equilibration
# of the problem data is computed when setting up the solver and is not updated
# by `Clarabel.update_P!` etc. As g can change by orders of magnitude between
# projections, reusing the solver can produce inaccurate results for problems
# with badly scaled linear invariants such as `prob_ode_stratreac_scaled`.
# `Clarabel.Solver` copies the problem data, so they can be reused.
mutable struct SanduProjection{T, C, S} <: PositiveIntegrators.SanduProjection
    P::SparseMatrixCSC{T, Int} # diagonal matrix G with explicitly stored diagonal
    q::Vector{T}
    A::SparseMatrixCSC{T, Int}
    bc::Vector{T}
    cones::C
    settings::S
    cnt::Int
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

The quadratic program is solved with [Clarabel.jl](https://clarabel.org/stable/),
so Clarabel.jl must be loaded (`using Clarabel`) to use this callback.
The data of the quadratic program are allocated once when the callback is
created.

To use this callback one must also specify `save_everystep = false`.

!!! compat "Deprecated"
    The previous form `SanduProjection(model, AT, b, eps = nothing; ...)` with a
    JuMP.jl model `model` is deprecated. The `model` is ignored and Clarabel.jl is
    used.

## Arguments

  - `AT`: The matrix ``\\mathbf{A}^T`` defining the linear invariants.
  - `b`: The vector ``\\mathbf{b}`` defining the linear invariants.
  - `eps`: It may be helpful for the optimization solver that feasible solutions are bounded away from 0. To achieve this one can specify the optional parameter `eps`. The positivity constraint is then replaced by ``\\mathbf{z}≥```eps`, where `eps` can either be a scalar or a vector.

## Keyword Arguments

  - `save`: If the keyword argument `save` is set to `false` only the initial value and the last approximation will be saved.
            The default value is `true`.
  - `verbose`: Enables additional output of the optimization solver. The default value is `false`.

## References

- Adrian Sandu.
  "Positive numerical integration methods for chemical kinetic systems."
  Journal of Computational Physics 170 (2001): 589-602.
  [DOI: 10.1006/jcph.2001.6750](https://doi.org/10.1006/jcph.2001.6750)
"""
function PositiveIntegrators.SanduProjection(AT::AbstractMatrix, b::AbstractVector,
                                             eps = nothing; save = true, verbose = false)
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

    P = spdiagm(0 => ones(T, s))
    q = zeros(T, s)
    A = [sparse(T.(AT)); -sparse(one(T) * I, s, s)]
    bc = [T.(b); -epsv]
    cones = [Clarabel.ZeroConeT(m), Clarabel.NonnegativeConeT(s)]
    settings = Clarabel.Settings{T}(; verbose)

    affect! = SanduProjection(P, q, A, bc, cones, settings, 0)

    return DiscreteCallback(Returns(true), affect!; save_positions = (false, save),
                            initialize = initialize_sandu_projection!)
end

# Deprecated: the first argument used to be a JuMP.jl model
function PositiveIntegrators.SanduProjection(model, AT::AbstractMatrix, b::AbstractVector,
                                             args...; kwargs...)
    Base.depwarn("`SanduProjection(model, AT, b, ...)` is deprecated, use " *
                 "`SanduProjection(AT, b, ...)` instead. The `model` is ignored and " *
                 "Clarabel.jl is used to solve the quadratic program.",
                 :SanduProjection)
    return PositiveIntegrators.SanduProjection(AT, b, args...; kwargs...)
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
        z = project!(proj, integrator.u, integrator.opts.abstol, integrator.opts.reltol)
        if integrator.u isa StaticArray
            integrator.u = similar_type(integrator.u)(z)
        else
            copyto!(integrator.u, z)
        end
    end
    return nothing
end

# Function barrier, since the types of `integrator.opts.abstol` and `reltol` are
# not always inferred
function project!(proj::SanduProjection{T}, u, atol, rtol) where {T}
    (; P, q, A, bc, cones, settings) = proj

    # G = diag(g) with g = 1 / (s (atol + rtol |u|)²)
    g = nonzeros(P)
    s = length(u)
    @. g = 1 / (s * (atol + rtol * abs(u))^2)
    @. q = -g * u

    solver = Clarabel.Solver(P, q, A, bc, cones, settings)
    Clarabel.solve!(solver)

    if solver.solution.status != Clarabel.SOLVED
        error("Solver did not find an optimal solution (status $(solver.solution.status))")
    end

    # the type of the field `solution` is not inferred concretely
    return solver.solution.x::Vector{T}
end

"""
    get_numsteps_SanduProjection(proj)

For a `SanduProjection` `proj`, this function returns the number of the performed projection steps.
"""
function PositiveIntegrators.get_numsteps_SanduProjection(proj)
    return proj.affect!.cnt
end

end
