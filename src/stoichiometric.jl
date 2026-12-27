# New problem type StoichiometricProblem
"""
    StoichiometricProblem(S, r, u0, tspan, p = NullParameters();
                          r_prototype = nothing,
                          analytic = nothing,
                          std_rhs = nothing,
                          linear_invariants = nothing)

A structure describing a system of ordinary differential equations of the form

```math
u'(t) = S\\, r(u(t), t)
```

with a constant stoichiometric matrix ``S \\in \\mathbb{R}^{N \\times M}`` and a vector
``r(u, t) \\in \\mathbb{R}^M`` of reaction rates, as it arises, e.g., from a chemical
reaction network with ``N`` species and ``M`` reactions. The entry ``S_{ij}`` is the
net change of ``u_i`` in reaction ``j``: it is negative if species ``i`` is consumed
by reaction ``j`` and positive if it is produced. Patankar-type schemes for this form
need ``S`` and ``r`` separately and assume that the rates are nonnegative for
nonnegative ``u``.

`S` is the stoichiometric matrix, which may be dense, sparse, or a static matrix (for
out-of-place problems with static arrays); its entries may be integers. It is
stored as given, so it must not be modified afterward.
`r` denotes the function defining the vector of reaction rates.
`u0` is the vector of initial conditions and `tspan` the time span
`(t_initial, t_final)` of the problem. The optional argument `p` can be used
to pass additional parameters to the function `r`.

The function `r` can be given either in the out-of-place form with signature
`rates = r(u, p, t)` or the in-place form `r(rates, u, p, t)`.

The problem is an `ODEProblem` with right-hand side ``S\\, r(u, t)``, so it can be
solved with the solvers of OrdinaryDiffEq.jl. The schemes of this package for
production-destruction systems (e.g., [`MPE`](@ref) or [`MPRK22`](@ref)) cannot be
applied to it.

### Keyword arguments: ###

- `r_prototype`: If `r` is given in in-place form, `r_prototype` or copies thereof
  are used to store evaluations of `r`. If `r_prototype` is not specified
  explicitly and `r` is in-place, then `r_prototype` will be internally set to
  `zeros(eltype(u0), size(S, 2)) / oneunit(first(tspan))`.
- `analytic`: The analytic solution of the problem must be given in the form
  `f(u0,p,t)`. Specifying the analytic solution can be useful for plotting and
  convergence tests.
- `std_rhs`: The standard ODE right-hand side evaluation function callable
  as `du = std_rhs(u, p, t)` for the out-of-place form and
  as `std_rhs(du, u, p, t)` for the in-place form. Solvers that do not rely on
  the stoichiometric representation of the ODE will use this function
  instead to compute the solution.

  `std_rhs` can also be passed as a [`SciMLBase.ODEFunction`](https://docs.sciml.ai/DiffEqDocs/stable/types/ode_types/#SciMLBase.ODEFunction).
  This allows attaching additional information—such as a Jacobian prototype (`jac_prototype`) or sparsity pattern (`sparsity`)—for improving or accelerating the usage of `std_rhs`.
  See the [`SciMLBase.ODEFunction` documentation](https://docs.sciml.ai/DiffEqDocs/stable/types/ode_types/#SciMLBase.ODEFunction) for details.

  If not specified, a default implementation computing ``S\\, r(u, t)`` is used.
- `linear_invariants`: The rows of this matrix contain the linear invariants of
  the ODE. Every vector ``v`` with ``v^T S = 0`` defines a linear invariant.
  Certain solvers or callbacks might require this matrix.
  Note that this feature is experimental and its API may change in future releases.
"""
struct StoichiometricProblem{iip} end

# New ODE function StoichiometricFunction
struct StoichiometricFunction{iip, specialize, TS, R, PrototypeR, StdRHS, Ta, LI} <:
       AbstractODEFunction{iip}
    S::TS # stoichiometric matrix
    r::R # reaction rates
    r_prototype::PrototypeR # prototype for reaction rates
    std_rhs::StdRHS # standard right-hand side evaluation function
    analytic::Ta # analytic solution (or nothing)
    linear_invariants::LI
end

# define behavior of StoichiometricFunction for non-existing fields (as for the PDS
# function types; the body is not moved into a shared function, so that field
# accesses with constant symbols stay type-stable without inlining, e.g., with
# coverage enabled)
function Base.getproperty(obj::StoichiometricFunction, sym::Symbol)
    if sym === :mass_matrix
        return I
    elseif sym in fieldnames(typeof(obj))
        return getfield(obj, sym)
    elseif obj.std_rhs isa SciMLBase.AbstractODEFunction
        val = getproperty(obj.std_rhs, sym)
        if sym === :sparsity && val === nothing
            return getproperty(obj.std_rhs, :jac_prototype)
        end
        return val
    elseif sym === :jac_prototype || sym === :sparsity || sym === :sys
        return nothing
    else
        return getfield(obj, sym)
    end
end

# Most general constructor for StoichiometricProblems
function StoichiometricProblem(S, r, u0, tspan, p = NullParameters(); kwargs...)
    iip = isinplace(r, 4)
    return StoichiometricProblem{iip}(S, r, u0, tspan, p; kwargs...)
end

# Specialized constructor for StoichiometricProblems setting `iip` manually
# (arbitrary function)
function StoichiometricProblem{iip}(S,
                                    r,
                                    u0,
                                    tspan,
                                    p = NullParameters();
                                    r_prototype = nothing,
                                    analytic = nothing,
                                    std_rhs = nothing,
                                    linear_invariants = nothing,
                                    kwargs...,) where {iip}
    # r_prototype is used to store evaluations of r, if r is in-place.
    if isnothing(r_prototype) && iip
        r_prototype = zeros(eltype(u0), size(S, 2)) / oneunit(first(tspan))
    end

    SF = StoichiometricFunction{iip}(S, r; r_prototype, analytic, std_rhs,
                                     linear_invariants)
    StoichiometricProblem{iip}(SF, u0, tspan, p; kwargs...)
end

# Specialized constructor for StoichiometricProblems setting `iip` manually
# (StoichiometricFunction)
function StoichiometricProblem{iip}(SF::StoichiometricFunction, u0, tspan,
                                    p = NullParameters(); kwargs...) where {iip}
    if size(SF.S, 1) != length(u0)
        throw(DimensionMismatch("The stoichiometric matrix has $(size(SF.S, 1)) rows, but `u0` has $(length(u0)) entries."))
    end
    ODEProblem(SF, u0, tspan, p, StoichiometricProblem{iip}(); kwargs...)
end

# Specialized constructor for StoichiometricFunction setting `iip` manually
function StoichiometricFunction{iip}(S, r; kwargs...) where {iip}
    StoichiometricFunction{iip, FullSpecialize}(S, r; kwargs...)
end

# Most specific constructor for StoichiometricFunction
function StoichiometricFunction{iip, FullSpecialize}(S, r; r_prototype = nothing,
                                                     analytic = nothing,
                                                     std_rhs = nothing,
                                                     linear_invariants = nothing) where {iip}
    if r_prototype !== nothing && length(r_prototype) != size(S, 2)
        throw(DimensionMismatch("The stoichiometric matrix has $(size(S, 2)) columns, but `r_prototype` has $(length(r_prototype)) entries."))
    end
    if std_rhs === nothing
        r_cache = isnothing(r_prototype) ? nothing : DiffCache(r_prototype)
        std_rhs = StoichiometricStdRHS(S, r, r_cache)
    end
    StoichiometricFunction{iip,
                           FullSpecialize,
                           typeof(S),
                           typeof(r),
                           typeof(r_prototype),
                           typeof(std_rhs),
                           typeof(analytic),
                           typeof(linear_invariants)}(S, r, r_prototype, std_rhs,
                                                      analytic, linear_invariants)
end

# Evaluation of a StoichiometricFunction
function (SF::StoichiometricFunction)(u, p, t)
    return SF.std_rhs(u, p, t)
end

function (SF::StoichiometricFunction)(du, u, p, t)
    return SF.std_rhs(du, u, p, t)
end

# Default implementation of the standard right-hand side evaluation function
struct StoichiometricStdRHS{TS, R, CacheR} <: Function
    S::TS
    r::R
    r_cache::CacheR
end

# Evaluation of a StoichiometricStdRHS (out-of-place)
function (SR::StoichiometricStdRHS)(u, p, t)
    return SR.S * SR.r(u, p, t)
end

# Evaluation of a StoichiometricStdRHS (in-place)
function (SR::StoichiometricStdRHS)(du, u, p, t)
    rates = get_tmp(SR.r_cache, du)
    SR.r(rates, u, p, t)
    mul!(vec(du), SR.S, rates)
    return nothing
end

# remake (see proddest.jl)
function SciMLBase.remake(SF::StoichiometricFunction; f = missing,
                          initialization_data = nothing)
    return replace_problem_function(SF, f, initialization_data)
end

function SciMLBase.remake(prob::ODEProblem{<:Any, <:Any, iip, <:Any, <:Any, <:Any,
                                           <:StoichiometricProblem};
                          f = missing, kwargs...) where {iip}
    return remake_problem(prob; f, kwargs...)
end

# The stoichiometric matrix determines the size of `u0`.
has_size_dependent_data(SF::StoichiometricFunction) = true

function remake_prototypes(SF::StoichiometricFunction{iip}, T) where {iip}
    r_prototype = similar_prototype(SF.r_prototype, T)
    std_rhs = SF.std_rhs isa StoichiometricStdRHS ? nothing : remake_std_rhs(SF.std_rhs, T)
    return StoichiometricFunction{iip, FullSpecialize}(SF.S, SF.r; r_prototype,
                                                       SF.analytic, std_rhs,
                                                       SF.linear_invariants)
end
