########################################################################################
### Structs and caches #################################################################
########################################################################################
abstract type MPLMMutableCache <: OrdinaryDiffEqMutableCache end
get_fsalfirstlast(cache::MPLMMutableCache, rate_prototype) = (nothing, nothing)

# The starting procedures compute up to `max_starting_steps(alg) * 2^(substep_level + 1)`
# substeps. This number must be representable as `Int`.
function check_substep_level(alg)
    (; substep_level) = alg
    name = nameof(typeof(alg))
    if substep_level < 1
        throw(ArgumentError("$name requires a positive integer for the substep level."))
    end
    max_substeps = typemax(Int) ÷ max_starting_steps(alg)
    max_level = ndigits(max_substeps; base = 2) - 2
    if substep_level > max_level
        throw(ArgumentError("$name requires a substep level of at most $max_level, got $substep_level."))
    end
    return nothing
end

#### MPLM22 ############################################################################
"""
    MPLM22([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A second-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This two-step method is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument
`d_discontinuities` and after a `ContinuousCallback` has moved the current time to an event.

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method. 
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM22{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM22) = 2
isfsal(::MPLM22) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM22) = true
ismultistep(::MPLM22) = true

# `dt_history` and `t_next` of all MPLM caches have the type of the time `t`. The argument
# `dt` of `alg_cache` can have another type, since some versions of OrdinaryDiffEqCore.jl
# pass the value set by the user.
@cache mutable struct MPLM22oopCache{uType, T, tType} <: OrdinaryDiffEqConstantCache
    uprev2::uType
    step::Int
    small_constant::T
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

@cache mutable struct MPLM22Cache{uType, dType, T, PType, F, tType} <: MPLMMutableCache
    uprev2::uType
    step::Int
    small_constant::T
    tmp::uType
    P::PType
    A::PType # system matrix of the linear system
    D::dType
    σ::uType
    linsolve::F
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM22, cache::MPLMMutableCache) = (cache.σ,)

function MPLM22(n::Integer; kwargs...)
    MPLM22(; substep_level = n, kwargs...)
end

function MPLM22(; substep_level = 1, linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM22(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function alg_cache(alg::MPLM22, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM22 can only be applied to production-destruction systems"))
    end
    MPLM22oopCache(u, 1, alg.small_constant_function(T), oftype(t, dt), t, 0, 1)
end

# In-place
function alg_cache(alg::MPLM22, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)

    step = 1
    small_constant = alg.small_constant_function(T)
    tmp = zero(u)
    P = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM22Cache(uprev2, step, small_constant, tmp, P, A, nothing, σ,
                    linsolve, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM22Cache(uprev2, step, small_constant, tmp, P, A,
                    similar(u), # D
                    σ,
                    linsolve, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM22 can only be applied to production-destruction systems"))
    end
end

#### MPLM33 ############################################################################
"""
    MPLM33([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A third-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This three-step scheme is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument
`d_discontinuities` and after a `ContinuousCallback` has moved the current time to an event.
The initialization phase computes several steps at once. It evaluates the production and
destruction terms neither after the final time nor after the next discontinuity declared by
`d_discontinuities`, but possibly after other `tstops`.

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method.
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM33{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM33) = 3
isfsal(::MPLM33) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM33) = true
ismultistep(::MPLM33) = true

@cache mutable struct MPLM33oopCache{uType, PType, dType, T, T2, tType} <:
                      OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    P2::PType
    P3::PType
    d2::dType
    d3::dType
    αβ::NTuple{3, T}
    step::Int
    small_constant::T2
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM33, cache::MPLMMutableCache) = (cache.σ,)

function MPLM33(n::Integer; kwargs...)
    MPLM33(; substep_level = n, kwargs...)
end

function MPLM33(; substep_level = 1, linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM33(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function get_constant_parameters(alg::MPLM33, ::Type{uEltypeNoUnits}) where {uEltypeNoUnits}
    α3 = one(uEltypeNoUnits)
    β1 = (9 * one(uEltypeNoUnits)) / 4
    β3 = (3 * one(uEltypeNoUnits)) / 4
    return (α3, β1, β3)
end

function alg_cache(alg::MPLM33, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM33 can only be applied to production-destruction systems"))
    end
    αβ = get_constant_parameters(alg, T)

    # This evaluation only determines the types of P and d. Therefore, it is not counted
    # in `stats.nf`.
    P, d = evaluate_pds(f, u, p, t)

    MPLM33oopCache(u, u, P, P, d, d, αβ, 1, alg.small_constant_function(T), oftype(t, dt),
                   t, 0, 1)
end

@cache mutable struct MPLM33Cache{uType, dType, T, PType, F, TabType, tType} <:
                      MPLMMutableCache
    uprev2::uType
    uprev3::uType
    v::uType
    step::Int
    small_constant::T
    b::uType # rhs of the linear system
    P::PType
    P2::PType
    P3::PType
    A::PType # system matrix of the linear system
    d::dType
    d2::dType
    d3::dType
    σ::uType
    linsolve::F
    αβ::TabType
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

function alg_cache(alg::MPLM33, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)
    uprev3 = zero(u)
    v = zero(u)
    step = 1
    small_constant = alg.small_constant_function(T)
    b = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    # MPLM33 coefficients 
    αβ = get_constant_parameters(alg, T)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM33Cache(uprev2, uprev3, v, step, small_constant, b, P, P2, P3,
                    A, nothing, nothing, nothing, σ,
                    linsolve, αβ, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM33Cache(uprev2, uprev3, v, step, small_constant, b, P, P2, P3,
                    A,
                    similar(u), similar(u), similar(u),
                    σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM33 can only be applied to production-destruction systems"))
    end
end

#### MPLM43 ############################################################################
"""
    MPLM43([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A third-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This four-step method is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument
`d_discontinuities` and after a `ContinuousCallback` has moved the current time to an event.
The initialization phase computes several steps at once. It evaluates the production and
destruction terms neither after the final time nor after the next discontinuity declared by
`d_discontinuities`, but possibly after other `tstops`.

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method. 
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM43{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM43) = 3
isfsal(::MPLM43) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM43) = true
ismultistep(::MPLM43) = true

@cache mutable struct MPLM43oopCache{uType, PType, dType, T, T2, tType} <:
                      OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    P2::PType
    P3::PType
    P4::PType
    d2::dType
    d3::dType
    d4::dType
    αβ::NTuple{5, T}
    step::Int
    small_constant::T2
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

@cache mutable struct MPLM43Cache{uType, dType, T, PType, F, TabType, tType} <:
                      MPLMMutableCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    u_step2::uType
    u_step3::uType
    step::Int
    small_constant::T
    b::uType # rhs of the linear system
    P::PType
    P2::PType
    P3::PType
    P4::PType
    A::PType # system matrix of the linear system
    d::dType
    d2::dType
    d3::dType
    d4::dType
    σ::uType
    linsolve::F
    αβ::TabType
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM43, cache::MPLMMutableCache) = (cache.σ,)

function MPLM43(n::Integer; kwargs...)
    MPLM43(; substep_level = n, kwargs...)
end

function MPLM43(; substep_level = 1, linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM43(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function get_constant_parameters(alg::MPLM43, ::Type{uEltypeNoUnits}) where {uEltypeNoUnits}
    α1 = one(uEltypeNoUnits) / 4
    α3 = (3 * one(uEltypeNoUnits)) / 4
    β1 = (35 * one(uEltypeNoUnits)) / 18
    β2 = one(uEltypeNoUnits) / 3
    β4 = (2 * one(uEltypeNoUnits)) / 9

    return (α1, α3, β1, β2, β4)
end

function alg_cache(alg::MPLM43, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM43 can only be applied to production-destruction systems"))
    end

    # This evaluation only determines the types of P and d. Therefore, it is not counted
    # in `stats.nf`.
    P, d = evaluate_pds(f, u, p, t)

    αβ = get_constant_parameters(alg, T)
    MPLM43oopCache(u, u, u, P, P, P, d, d, d, αβ, 1,
                   alg.small_constant_function(T), oftype(t, dt), t, 0, 1)
end

function alg_cache(alg::MPLM43, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)
    uprev3 = zero(u)
    uprev4 = zero(u)
    u_step2 = zero(u)
    u_step3 = zero(u)
    step = 1
    small_constant = alg.small_constant_function(T)
    b = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    P4 = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    # MPLM43 coefficients 
    αβ = get_constant_parameters(alg, T)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM43Cache(uprev2, uprev3, uprev4, u_step2, u_step3, step,
                    small_constant, b, P, P2, P3, P4,
                    A, nothing, nothing, nothing, nothing, σ,
                    linsolve, αβ, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM43Cache(uprev2, uprev3, uprev4, u_step2, u_step3, step,
                    small_constant, b, P, P2, P3, P4,
                    A,
                    similar(u), similar(u), similar(u), similar(u),
                    σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM43 can only be applied to production-destruction systems"))
    end
end

#### MPLM54 ############################################################################
"""
    MPLM54([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A fourth-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This five-step method is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument
`d_discontinuities` and after a `ContinuousCallback` has moved the current time to an event.
The initialization phase computes several steps at once. It evaluates the production and
destruction terms neither after the final time nor after the next discontinuity declared by
`d_discontinuities`, but possibly after other `tstops`.

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method. 
The number of substeps does not depend on `dt`. Therefore, the error of the values computed in the
initialization phase is only of third order as `dt` tends to zero. It dominates the error for
sufficiently small `dt`, where the observed order of convergence decreases from four to three.
A larger `substep_level` shifts this effect to smaller time step sizes.
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM54{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM54) = 4
isfsal(::MPLM54) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM54) = true
ismultistep(::MPLM54) = true

@cache mutable struct MPLM54oopCache{uType, PType, dType, T, T2, tType} <:
                      OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    αβ::NTuple{5, T}
    step::Int
    small_constant::T2
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

@cache mutable struct MPLM54Cache{uType, dType, T, PType, F, TabType, tType} <:
                      MPLMMutableCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    u_step2::uType
    u_step3::uType
    u_step4::uType
    step::Int
    small_constant::T
    b::uType # rhs of the linear system
    P::PType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    A::PType # system matrix of the linear system
    d::dType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    d_tmp::dType
    σ::uType
    linsolve::F
    αβ::TabType
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM54, cache::MPLMMutableCache) = (cache.σ,)

function MPLM54(n::Integer; kwargs...)
    MPLM54(; substep_level = n, kwargs...)
end

function MPLM54(; substep_level = 1, linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM54(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function get_constant_parameters(alg::MPLM54, ::Type{uEltypeNoUnits}) where {uEltypeNoUnits}
    α5 = one(uEltypeNoUnits)
    β1 = (225 * one(uEltypeNoUnits)) / 96
    β3 = (50 * one(uEltypeNoUnits)) / 96
    β4 = (200 * one(uEltypeNoUnits)) / 96
    β5 = (5 * one(uEltypeNoUnits)) / 96

    return (α5, β1, β3, β4, β5)
end

function alg_cache(alg::MPLM54, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM54 can only be applied to production-destruction systems"))
    end

    # This evaluation only determines the types of P and d. Therefore, it is not counted
    # in `stats.nf`.
    P, d = evaluate_pds(f, u, p, t)

    αβ = get_constant_parameters(alg, T)

    MPLM54oopCache(u, u, u, u, P, P, P, P, d, d, d, d, αβ, 1,
                   alg.small_constant_function(T), oftype(t, dt), t, 0, 1)
end

function alg_cache(alg::MPLM54, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)
    uprev3 = zero(u)
    uprev4 = zero(u)
    uprev5 = zero(u)
    u_step2 = zero(u)
    u_step3 = zero(u)
    u_step4 = zero(u)
    step = 1
    small_constant = alg.small_constant_function(T)
    b = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    P4 = p_prototype(u, f)
    P5 = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    # MPLM54 coefficients
    αβ = get_constant_parameters(alg, T)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM54Cache(uprev2, uprev3, uprev4, uprev5, u_step2, u_step3, u_step4,
                    step,
                    small_constant, b, P, P2, P3, P4, P5,
                    A, nothing, nothing, nothing, nothing, nothing, nothing, σ,
                    linsolve, αβ, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM54Cache(uprev2, uprev3, uprev4, uprev5, u_step2, u_step3, u_step4,
                    step,
                    small_constant, b, P, P2, P3, P4, P5,
                    A,
                    similar(u), similar(u), similar(u), similar(u), similar(u), similar(u),
                    σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM54 can only be applied to production-destruction systems"))
    end
end

#### MPLM75 ############################################################################
"""
    MPLM75([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A fifth-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This seven-step method is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument
`d_discontinuities` and after a `ContinuousCallback` has moved the current time to an event.
The initialization phase computes several steps at once. It evaluates the production and
destruction terms neither after the final time nor after the next discontinuity declared by
`d_discontinuities`, but possibly after other `tstops`.

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method. 
The number of substeps does not depend on `dt`. Therefore, the error of the values computed in the
initialization phase is only of third order as `dt` tends to zero. It dominates the error for
sufficiently small `dt`, where the observed order of convergence decreases from five to three.
A larger `substep_level` shifts this effect to smaller time step sizes.
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM75{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM75) = 5
isfsal(::MPLM75) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM75) = true
ismultistep(::MPLM75) = true

@cache mutable struct MPLM75oopCache{uType, PType, dType, T, T2, tType} <:
                      OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    uprev6::uType
    uprev7::uType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    P6::PType
    P7::PType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    d6::dType
    d7::dType
    αβ::NTuple{7, T}
    step::Int
    small_constant::T2
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

@cache mutable struct MPLM75Cache{uType, dType, T, PType, F, TabType, tType} <:
                      MPLMMutableCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    uprev6::uType
    uprev7::uType
    u_step3::uType
    u_step4::uType
    u_step5::uType
    u_step6::uType
    step::Int
    small_constant::T
    b::uType # rhs of the linear system
    P::PType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    P6::PType
    P7::PType
    A::PType # system matrix of the linear system
    d::dType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    d6::dType
    d7::dType
    d_tmp::dType
    σ::uType
    linsolve::F
    αβ::TabType
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM75, cache::MPLMMutableCache) = (cache.σ,)

function MPLM75(n::Integer; kwargs...)
    MPLM75(; substep_level = n, kwargs...)
end

function MPLM75(; substep_level = 1, linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM75(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function get_constant_parameters(alg::MPLM75, ::Type{uEltypeNoUnits}) where {uEltypeNoUnits}
    α7 = one(uEltypeNoUnits)
    β1 = (12 * one(uEltypeNoUnits)) / 5
    β3 = (197 * one(uEltypeNoUnits)) / 720
    β4 = (701 * one(uEltypeNoUnits)) / 360
    β5 = (43 * one(uEltypeNoUnits)) / 30
    β6 = (107 * one(uEltypeNoUnits)) / 360
    β7 = (467 * one(uEltypeNoUnits)) / 720

    return (α7, β1, β3, β4, β5, β6, β7)
end

function alg_cache(alg::MPLM75, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM75 can only be applied to production-destruction systems"))
    end

    # This evaluation only determines the types of P and d. Therefore, it is not counted
    # in `stats.nf`.
    P, d = evaluate_pds(f, u, p, t)

    αβ = get_constant_parameters(alg, T)
    MPLM75oopCache(u, u, u, u, u, u, P, P, P, P, P, P,
                   d, d, d, d, d, d, αβ, 1, alg.small_constant_function(T), oftype(t, dt),
                   t, 0, 1)
end

function alg_cache(alg::MPLM75, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)
    uprev3 = zero(u)
    uprev4 = zero(u)
    uprev5 = zero(u)
    uprev6 = zero(u)
    uprev7 = zero(u)
    u_step3 = zero(u)
    u_step4 = zero(u)
    u_step5 = zero(u)
    u_step6 = zero(u)
    step = 1
    small_constant = alg.small_constant_function(T)
    b = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    P4 = p_prototype(u, f)
    P5 = p_prototype(u, f)
    P6 = p_prototype(u, f)
    P7 = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    # MPLM75 coefficients
    αβ = get_constant_parameters(alg, T)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM75Cache(uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, u_step3, u_step4,
                    u_step5, u_step6, step,
                    small_constant, b, P, P2, P3, P4, P5, P6, P7,
                    A, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
                    nothing, σ,
                    linsolve, αβ, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM75Cache(uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, u_step3, u_step4,
                    u_step5, u_step6,
                    step,
                    small_constant, b, P, P2, P3, P4, P5, P6, P7,
                    A,
                    similar(u), similar(u), similar(u), similar(u), similar(u), similar(u),
                    similar(u), similar(u),
                    σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM75 can only be applied to production-destruction systems"))
    end
end
#### MPLM106 ###########################################################################
"""
    MPLM106([substep_level::Integer]; [linsolve = ..., small_constant = ...])

A sixth-order modified Patankar linear multistep (MPLM) algorithm for production-destruction systems. 
This ten-step method is unconditionally positivity-preserving and linearly implicit.
For the initialization of the multistep process, nested lower-order multistep methods with a reduced 
time step size are used.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually, e.g. by a callback, `tstops`, or
`set_proposed_dt!`. The multistep method stores the time step size used to compute its
history. If the current time step size differs from it, the method is restarted: the
initialization phase described above is run again, using the new time step size.
A restart is also triggered by `derivative_discontinuity!(integrator, true)`, 
and therefore by callbacks that modify the solution `u` and 
signal this to the integrator, as standard callbacks do.
Moreover, the method is restarted at discontinuities declared by the keyword argument

You can optionally choose `substep_level`, which controls the time step size reduction within the 
initialization of the multistep method. If `substep_level = N` then the time step size `dt / 2^(N+1)` is used
in the initialization phase, where `dt` denotes the time step size of the outer method. 
The number of substeps does not depend on `dt`. Therefore, the error of the values computed in the
initialization phase is only of third order as `dt` tends to zero. It dominates the error for
sufficiently small `dt`, where the observed order of convergence decreases from six to three.
A larger `substep_level` shifts this effect to smaller time step sizes.
Additionally, you can choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, Antonia Vecchio. 
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing (2025) 102:87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct MPLM106{F, T} <: OrdinaryDiffEqAlgorithm
    substep_level::Int
    linsolve::F
    small_constant_function::T
end

alg_order(alg::MPLM106) = 6
isfsal(::MPLM106) = false
# the time step size history is stored in the cache. If dt changes, the multistep process
# is restarted automatically, so the time step size can be changed safely.
isdtchangeable(::MPLM106) = true
ismultistep(::MPLM106) = true

@cache mutable struct MPLM106oopCache{uType, PType, dType, T, T2, tType} <:
                      OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    uprev6::uType
    uprev7::uType
    uprev8::uType
    uprev9::uType
    uprev10::uType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    P6::PType
    P7::PType
    P8::PType
    P9::PType
    P10::PType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    d6::dType
    d7::dType
    d8::dType
    d9::dType
    d10::dType
    αβ::NTuple{7, T}
    step::Int
    small_constant::T2
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

@cache mutable struct MPLM106Cache{uType, dType, T, PType, F, TabType, tType} <:
                      MPLMMutableCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    uprev5::uType
    uprev6::uType
    uprev7::uType
    uprev8::uType
    uprev9::uType
    uprev10::uType
    u_step4::uType
    u_step5::uType
    u_step6::uType
    u_step7::uType
    u_step8::uType
    u_step9::uType
    step::Int
    small_constant::T
    b::uType # rhs of the linear system
    P::PType
    P2::PType
    P3::PType
    P4::PType
    P5::PType
    P6::PType
    P7::PType
    P8::PType
    P9::PType
    P10::PType
    A::PType # system matrix of the linear system
    d::dType
    d2::dType
    d3::dType
    d4::dType
    d5::dType
    d6::dType
    d7::dType
    d8::dType
    d9::dType
    d10::dType
    d_tmp::dType
    σ::uType
    linsolve::F
    αβ::TabType
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int # number of steps computed by the starting procedure
end

get_tmp_cache(integrator, ::MPLM106, cache::MPLMMutableCache) = (cache.σ,)

function MPLM106(n::Integer; kwargs...)
    MPLM106(; substep_level = n, kwargs...)
end

function MPLM106(; substep_level = 1, linsolve = LUFactorization(),
                 small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPLM106(substep_level, linsolve, small_constant_function)
    check_substep_level(alg)
    return alg
end

function get_constant_parameters(alg::MPLM106,
                                 ::Type{uEltypeNoUnits}) where {uEltypeNoUnits}
    α10 = one(uEltypeNoUnits)

    β1 = (11125 * one(uEltypeNoUnits)) / 4536
    β4 = (50 * one(uEltypeNoUnits)) / 27
    β5 = (85 * one(uEltypeNoUnits)) / 36
    β8 = (125 * one(uEltypeNoUnits)) / 63
    β9 = (25 * one(uEltypeNoUnits)) / 24
    β10 = (25 * one(uEltypeNoUnits)) / 81

    return (α10, β1, β4, β5, β8, β9, β10)
end

function alg_cache(alg::MPLM106, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
                   dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPLM106 can only be applied to production-destruction systems"))
    end

    # This evaluation only determines the types of P and d. Therefore, it is not counted
    # in `stats.nf`.
    P, d = evaluate_pds(f, u, p, t)

    αβ = get_constant_parameters(alg, T)
    MPLM106oopCache(u, u, u, u, u, u, u, u, u,
                    P, P, P, P, P, P, P, P, P,
                    d, d, d, d, d, d, d, d, d,
                    αβ, 1, alg.small_constant_function(T), oftype(t, dt), t, 0, 1)
end

function alg_cache(alg::MPLM106, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    uprev2 = zero(u)
    uprev3 = zero(u)
    uprev4 = zero(u)
    uprev5 = zero(u)
    uprev6 = zero(u)
    uprev7 = zero(u)
    uprev8 = zero(u)
    uprev9 = zero(u)
    uprev10 = zero(u)
    u_step4 = zero(u)
    u_step5 = zero(u)
    u_step6 = zero(u)
    u_step7 = zero(u)
    u_step8 = zero(u)
    u_step9 = zero(u)
    step = 1
    small_constant = alg.small_constant_function(T)
    b = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    P4 = p_prototype(u, f)
    P5 = p_prototype(u, f)
    P6 = p_prototype(u, f)
    P7 = p_prototype(u, f)
    P8 = p_prototype(u, f)
    P9 = p_prototype(u, f)
    P10 = p_prototype(u, f)
    A = p_prototype(u, f)
    σ = zero(u)

    # MPLM106 coefficients
    αβ = get_constant_parameters(alg, T)

    if f isa ConservativePDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM106Cache(uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9,
                     uprev10, u_step4, u_step5, u_step6, u_step7, u_step8, u_step9,
                     step,
                     small_constant, b, P, P2, P3, P4, P5, P6, P7, P8, P9, P10,
                     A, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
                     nothing, nothing, nothing, nothing,
                     σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    elseif f isa PDSFunction
        linprob = LinearProblem(A, _vec(b))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPLM106Cache(uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9,
                     uprev10, u_step4, u_step5, u_step6, u_step7, u_step8, u_step9,
                     step,
                     small_constant, b, P, P2, P3, P4, P5, P6, P7, P8, P9, P10,
                     A,
                     similar(u), similar(u), similar(u), similar(u), similar(u), similar(u),
                     similar(u), similar(u), similar(u), similar(u), similar(u),
                     σ, linsolve, αβ, oftype(t, dt), t, 0, 1)
    else
        throw(ArgumentError("MPLM106 can only be applied to production-destruction systems"))
    end
end

function initialize!(integrator,
                     cache::Union{MPLM22oopCache, MPLM33oopCache, MPLM43oopCache,
                                  MPLM54oopCache, MPLM75oopCache, MPLM106oopCache,
                                  MPLMMutableCache})
    initialize_history!(integrator, cache)
end

function initialize_history!(integrator, cache)
    cache.step = 1
    cache.dt_history = integrator.dt
    cache.t_next = integrator.t
    cache.n_discontinuities = length(integrator.opts.d_discontinuities)
    return nothing
end

########################################################################################
### shift! #############################################################################
########################################################################################
# shift values between vectors. E.g. update data in multistep methods.
# Method for when the chain is not initialized (starts with nothing)
# or when optional cache variables are not used.
@inline shift!(v1::Nothing, rest...) = nothing

# Method for arrays (Vectors, Matrices, etc.)
@inline function shift!(vectors...)
    # @inbounds for safety and performance
    # We iterate backwards to ensure values are moved correctly:
    # vectors[n] gets vectors[n-1], then vectors[n-1] gets vectors[n-2], etc.
    @inbounds for i in length(vectors):-1:2
        # Only perform the broadcast if both source and destination exist
        if vectors[i] !== nothing && vectors[i - 1] !== nothing
            vectors[i] .= vectors[i - 1]
        end
    end
    return nothing
end

########################################################################################
### basic_patankar_step_keep_P! ########################################################
########################################################################################
# In-place Patankar step like `basic_patankar_step!`, but the system matrix is assembled in
# `linsolve.A` instead of P, so that P is not modified and can be reused, e.g., in the
# history of a multistep method. `basic_patankar_step!` must not be called with such a P,
# since it overwrites P and sets `linsolve.A = P`, i.e., later steps that use `linsolve.A`
# as storage would overwrite P, too.
# If P is `linsolve.A`, as in `MPECache`, P is overwritten by the system matrix.
# u may alias v or σ but not `linsolve.b`.
# As in `basic_patankar_step!`, the linear solves are counted in `stats.nsolve`.
@inline function basic_patankar_step_keep_P!(u, v, P, d, σ, dt, linsolve, stats)
    A = linsolve.A
    b = linsolve.b
    b .= v
    isnothing(d) || add_diagonal!(b, P, dt)

    build_mprk_matrix!(A, P, σ, dt, d)
    return patankar_solve!(u, A, b, σ, linsolve, stats, dt > zero(dt))
end

########################################################################################
### sigma approximations ###############################################################
########################################################################################
@inline function sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    σ = add_small_constant(uprev, small_constant)
    σ, solved = basic_patankar_step(uprev, P, σ, dt, linsolve, stats, d)
    return σ, solved
end

@inline function sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    σ = add_small_constant(σ, small_constant)
    σ, solved = basic_patankar_step(uprev2, P, σ, 2 * dt, linsolve, stats, d)
    return σ, solved
end

@inline function sigma_approx_3(σ, uprev, uprev3, P_tup, d_tup, dt, linsolve, stats,
                                small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4, c5 = T(35) / 18, T(1) / 3, T(2) / 9, T(1) / 4, T(3) / 4

    P, P2, _, P4 = P_tup
    d, d2, _, d4 = d_tup
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(c1, P, d, c2, P2, d2, c3, P4, d4)
    v = c4 * uprev + c5 * uprev3
    σ, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)
    return σ, solved
end

@inline function sigma_approx_4(σ, uprev5, P_tup, d_tup, dt, linsolve, stats,
                                small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4 = T(225) / 96, T(50) / 96, T(200) / 96, T(5) / 96

    P, _, P3, P4, P5 = P_tup
    d, _, d3, d4, d5 = d_tup
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(c1, P, d, c2, P3, d3, c3, P4, d4, c4, P5, d5)
    σ, solved = basic_patankar_step(uprev5, Ptmp, σ, dt, linsolve, stats, dtmp)
    return σ, solved
end

@inline function sigma_approx_5(σ, uprev7, P_tup, d_tup, dt, linsolve, stats,
                                small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4, c5, c6 = T(12) / 5, T(197) / 720, T(701) / 360, T(43) / 30,
                             T(107) / 360,
                             T(467) / 720

    P, _, P3, P4, P5, P6, P7 = P_tup
    d, _, d3, d4, d5, d6, d7 = d_tup
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(c1, P, d, c2, P3, d3, c3, P4, d4, c4, P5,
                         d5, c5, P6, d6, c6, P7, d7)
    σ, solved = basic_patankar_step(uprev7, Ptmp, σ, dt, linsolve, stats, dtmp)
    return σ, solved
end

@inline function sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    @.. broadcast=false σ=uprev + small_constant
    solved = basic_patankar_step_keep_P!(σ, uprev, P, d, σ, dt, linsolve, stats)
    return solved
end

@inline function sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    @.. broadcast=false σ=σ + small_constant
    solved = basic_patankar_step_keep_P!(σ, uprev2, P, d, σ, 2 * dt, linsolve, stats)
    return solved
end

@inline function sigma_approx_3!(σ, uprev, uprev3, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                                 small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4, c5 = T(35) / 18, T(1) / 3, T(2) / 9, T(1) / 4, T(3) / 4

    P, P2, _, P4 = P_tup
    d, d2, _, d4 = d_tup
    @.. broadcast=false σ=σ + small_constant
    lincomb!(linsolve.A, c1, P, c2, P2, c3, P4)
    lincomb!(d_tmp, c1, d, c2, d2, c3, d4)
    @.. broadcast=false linsolve.b=c4 * uprev + c5 * uprev3
    solved = basic_patankar_step!(σ, linsolve.b, linsolve.A, d_tmp, σ, dt, linsolve,
                                  stats)
    return solved
end

@inline function sigma_approx_4!(σ, uprev5, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                                 small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4 = T(225) / 96, T(50) / 96, T(200) / 96, T(5) / 96

    P, _, P3, P4, P5 = P_tup
    d, _, d3, d4, d5 = d_tup
    @.. broadcast=false σ=σ + small_constant
    lincomb!(linsolve.A, c1, P, c2, P3, c3, P4, c4, P5)
    lincomb!(d_tmp, c1, d, c2, d3, c3, d4, c4, d5)
    solved = basic_patankar_step!(σ, uprev5, linsolve.A, d_tmp, σ, dt, linsolve, stats)
    return solved
end

@inline function sigma_approx_5!(σ, uprev7, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                                 small_constant)
    T = primal_type(eltype(σ))
    c1, c2, c3, c4, c5, c6 = T(12) / 5, T(197) / 720, T(701) / 360, T(43) / 30,
                             T(107) / 360,
                             T(467) / 720

    P, _, P3, P4, P5, P6, P7 = P_tup
    d, _, d3, d4, d5, d6, d7 = d_tup
    @.. broadcast=false σ=σ + small_constant
    lincomb!(linsolve.A, c1, P, c2, P3, c3, P4, c4, P5, c5,
             P6, c6, P7)
    lincomb!(d_tmp, c1, d, c2, d3, c3, d4, c4, d5, c5, d6,
             c6, d7)
    solved = basic_patankar_step!(σ, uprev7, linsolve.A, d_tmp, σ, dt, linsolve, stats)
    return solved
end

##########################################################################################
### perform_step! ########################################################################
##########################################################################################
# The previous values `uprev2`, `uprev3`, ... of the multistep methods are stored in the
# caches. In particular, `cache.uprev2` must not be replaced by `integrator.uprev2`, which
# OrdinaryDiffEqCore.jl only updates for algorithms with `alg_extrapolates(alg) == true`.
##########################################################################################

# Number of steps computed by the starting procedure if it is not limited
max_starting_steps(::MPLM22) = 1
max_starting_steps(::MPLM33) = 2
max_starting_steps(::MPLM43) = 3
max_starting_steps(::MPLM54) = 4
max_starting_steps(::MPLM75) = 6
max_starting_steps(::MPLM106) = 9

# Number of steps of size `integrator.dt` computed by the starting procedure. It is limited
# such that the production and destruction terms are evaluated neither after the final time,
# where they may be undefined, nor after the next discontinuity declared by
# `d_discontinuities`, where the method is restarted anyway. The values computed by the
# starting procedure do not depend on this number. Other `tstops` do not limit it since the
# method would have to be restarted at each of them.
function number_of_starting_steps(integrator, alg)
    (; t, dt, tdir, opts) = integrator
    n_max = max_starting_steps(alg)

    # The heaps store times multiplied by `tdir`. There are no `tstops` if the integrator is
    # stepped beyond the final time.
    tdir_t = tdir * t
    isempty(opts.tstops) && return n_max
    tdir_end = OrdinaryDiffEqCore.DiffEqBase.get_tstops_max(integrator)
    if !isempty(opts.d_discontinuities)
        tdir_discontinuity = first(opts.d_discontinuities)
        if tdir_discontinuity > tdir_t
            tdir_end = min(tdir_end, tdir_discontinuity)
        end
    end

    # Rounding errors must not reduce the number of steps. In particular, the result is at
    # least one since `dt` does not exceed the distance to the next `tstop`. The tolerance is
    # at most the size of the last substep relative to `dt`. Otherwise, the production and
    # destruction terms could be evaluated after `tdir_end`.
    n = (tdir_end - tdir_t) / abs(dt)
    n += min(sqrt(eps(float(one(n)))), exp2(-(alg.substep_level + 1)))
    return n < n_max ? max(1, floor(Int, n)) : n_max
end

# The history of the multistep methods consists of values at equidistant times. Restart the
# method if this history cannot be used for a step of size `dt` starting at `integrator.t`:
# - A derivative discontinuity has been signaled by `derivative_discontinuity!`.
# - The time of a discontinuity declared by `d_discontinuities` has been reached.
#   OrdinaryDiffEqCore.jl removes it from `opts.d_discontinuities` without setting
#   `integrator.derivative_discontinuity`.
# - The current time is not the end of the last step, e.g., since a `ContinuousCallback`
#   has moved it to the time of an event.
# - The time step size has changed.
# - The starting procedure has been limited to fewer steps than required for the multistep
#   method, see `number_of_starting_steps`, and all of them have been used.
# Rounding errors that are small compared to `dt` must not trigger a restart. If `dt` is close
# to the spacing of the floating-point numbers at `t`, rounding errors are a substantial
# deviation from equidistant times and trigger a restart.
function restart_if_needed!(cache, integrator, dt)
    (; t, tdir, iter, opts) = integrator
    t_next = t + dt

    # OrdinaryDiffEqCore.jl sets the time to the next `tstop` if the distance is at most
    # 100 units in the last place. This can be a large part of `dt` if `abs(t)` is large.
    # Then, the history is not equidistant, so the tolerance is limited to a small fraction
    # of `dt`.
    ulp = eps(float(abs(t) + abs(dt)))
    tol = min(128 * ulp, abs(dt) / 128)

    # In general, `dt` is the time step size `dtcache` set by the user. It is the distance to
    # the next `tstop` if this distance is smaller. Both agree up to the rounding errors
    # accumulated in `t` if the `tstop` is a multiple of `dtcache` away. The bound of these
    # errors, which increases with the number of steps, is limited to a small fraction of
    # `dt` to detect time step size changes also after many steps.
    dt_user = tdir * abs(integrator.dtcache)
    tol_accumulated = min(iter * ulp, sqrt(eps(float(one(dt)))) * abs(dt))
    if abs(dt - dt_user) <= max(tol, tol_accumulated)
        dt = dt_user
        tol_dt = 128 * eps(float(abs(dt)))
    else
        tol_dt = tol
    end

    n_discontinuities = length(opts.d_discontinuities)
    if integrator.derivative_discontinuity ||
       n_discontinuities != cache.n_discontinuities ||
       abs(t - cache.t_next) > tol ||
       abs(dt - cache.dt_history) > tol_dt ||
       cache.n_steps < cache.step <= max_starting_steps(integrator.alg)
        cache.step = 1
        cache.dt_history = dt
    end

    if cache.step == 1
        cache.n_steps = number_of_starting_steps(integrator, integrator.alg)
    end

    cache.t_next = t_next
    cache.n_discontinuities = n_discontinuities
    return nothing
end

# The starting procedures evaluate the production and destruction terms at `t + i * dts`,
# where `t` is the time at the beginning of the step and `dts` the size of the substeps.
# Adding `dts` to the current time repeatedly would accumulate rounding errors, which can
# exceed the final time if `dts` is close to the spacing of the floating-point numbers.

#### MPLM22 ##############################################################################
@muladd function start_MPLM22(P, d, t, dt, uprev, f, p, small_constant, linsolve, stats;
                              substep_exp = 2)
    substeps = 2^substep_exp
    dt = dt / substeps

    u = uprev
    for i in 1:(substeps - 1)
        u, solved = perform_step_MPE(P, d, dt, u, small_constant, linsolve, stats)
        solved || return u, solved

        P, d = evaluate_pds(f, u, p, t + i * dt)
        stats.nf += 1
    end

    return perform_step_MPE(P, d, dt, u, small_constant, linsolve, stats)
end

@muladd function start_MPLM22!(u, uprev, P, d, t, dt, σ, f, p, small_constant, linsolve,
                               stats; substep_exp = 2)
    substeps = 2^substep_exp
    dt = dt / substeps

    u .= uprev
    for i in 1:(substeps - 1)
        solved = perform_step_MPE!(u, P, d, dt, u, σ, small_constant, linsolve, stats)
        solved || return solved

        evaluate_pds!(P, d, f, u, p, t + i * dt)
        stats.nf += 1
    end

    return perform_step_MPE!(u, P, d, dt, u, σ, small_constant, linsolve, stats)
end

@muladd function perform_step_MPLM22(P, d, dt, uprev, uprev2, linsolve, stats,
                                     small_constant)
    # First σ approximation
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    u, solved = basic_patankar_step(uprev2, P, σ, 2 * dt, linsolve, stats, d)

    return u, solved
end

@muladd function perform_step_MPLM22!(u, P, d, dt, uprev, uprev2, σ, linsolve,
                                      stats, small_constant)
    # First σ approximation
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    solved = basic_patankar_step_keep_P!(u, uprev2, P, d, σ, 2 * dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM22oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1

        # increase step counter
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values
        u, solved = start_MPLM22(P, d, t, dt, uprev, f, p, small_constant,
                                 alg.linsolve, integrator.stats;
                                 substep_exp = alg.substep_level + 1)
        solved || return reject_step!(integrator)
    else
        # increase step counter
        cache.step += 1

        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u, solved = perform_step_MPLM22(P, d, dt, uprev, uprev2, alg.linsolve,
                                        integrator.stats, small_constant)
        solved || return reject_step!(integrator)
    end

    cache.uprev2 = uprev

    integrator.u = u
end

@muladd function perform_step!(integrator, cache::MPLM22Cache, repeat_step = false)
    (; alg, t, dt, u, uprev, f, p) = integrator
    (; uprev2, small_constant, P, D, σ, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step <= 1

        # increase step counter
        cache.step += 1

        evaluate_pds!(P, D, f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values
        solved = start_MPLM22!(u, uprev, P, D, t, dt, σ, f, p, small_constant,
                               linsolve, integrator.stats;
                               substep_exp = alg.substep_level + 1)
        solved || return reject_step!(integrator)
    else
        # increase step counter
        cache.step += 1

        # evaluate production matrix    
        evaluate_pds!(P, D, f, uprev, p, t)
        integrator.stats.nf += 1

        solved = perform_step_MPLM22!(u, P, D, dt, uprev, uprev2, σ,
                                      linsolve, integrator.stats, small_constant)

        solved || return reject_step!(integrator)
    end

    uprev2 .= uprev
end

#### MPLM33 ############################################################################
@muladd function start_MPLM33(P, d, t, dt, uprev, f, p, small_constant, linsolve,
                              stats; substep_exp = 2, n_steps = 2)
    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps
    start_values = ntuple(Returns(uprev), Val(2))

    # substep 1
    u, solved = start_MPLM22(P, d, t, dts, uprev, f, p, small_constant, linsolve,
                             stats; substep_exp)
    solved || return start_values, solved

    # substeps 2 - n_substeps
    for i in 2:n_substeps
        uprev2, uprev = uprev, u

        P, d = evaluate_pds(f, uprev, p, t + (i - 1) * dts)
        stats.nf += 1

        u, solved = perform_step_MPLM22(P, d, dts, uprev, uprev2, linsolve, stats,
                                        small_constant)
        solved || return start_values, solved

        if i % substeps == 0
            start_values = Base.setindex(start_values, u, i ÷ substeps)
        end
    end

    return start_values, solved
end

@muladd function start_MPLM33!(tmp, v, vprev, vprev2, P, d, t, dt, σ, f, p,
                               small_constant, linsolve, stats; substep_exp = 2,
                               n_steps = 2)
    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps

    # substep 1
    solved = start_MPLM22!(v, vprev, P, d, t, dts, σ, f, p, small_constant,
                           linsolve, stats; substep_exp)
    solved || return solved

    # substeps 2 - n_substeps
    for i in 2:n_substeps
        shift!(v, vprev, vprev2)

        evaluate_pds!(P, d, f, vprev, p, t + (i - 1) * dts)
        stats.nf += 1

        solved = perform_step_MPLM22!(v, P, d, dts, vprev, vprev2, σ,
                                      linsolve, stats, small_constant)
        solved || return solved

        # the last starting value is stored in v
        if i == substeps
            tmp .= v
        end
    end

    return solved
end

@muladd function perform_step_MPLM33(P_tup, d_tup, dt, u_tup, linsolve, stats, αβ,
                                     small_constant)
    P, P2, P3 = P_tup
    d, d2, d3 = d_tup
    uprev, uprev2, uprev3 = u_tup
    α3, β1, β3 = αβ

    # σ approximations 
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(β1, P, d, β3, P3, d3)
    v = α3 * uprev3
    u, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)

    return u, solved
end

@muladd function perform_step_MPLM33!(u, P_tup, d_tup, dt, u_tup, σ, linsolve, stats, αβ,
                                      small_constant)
    P, P2, P3 = P_tup
    d, d2, d3 = d_tup
    uprev, uprev2, uprev3 = u_tup
    α3, β1, β3 = αβ

    # σ approximations
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    lincomb!(P3, β1, P, β3, P3)
    lincomb!(d3, β1, d, β3, d3)
    @.. broadcast=false linsolve.b=α3 * uprev3
    solved = basic_patankar_step_keep_P!(u, linsolve.b, P3, d3, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM33oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, P2, P3, d2, d3, αβ, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values 
        v, solved = start_MPLM33(P, d, t, dt, uprev, f, p, small_constant,
                                 alg.linsolve, integrator.stats;
                                 substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        u = v[1]

        cache.uprev2 = uprev

        # we use uprev3 as temporary storage for the value of u needed in step 2.
        cache.uprev3 = v[2]

    elseif cache.step == 2
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev3

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3)
        d_tup = (d, d2, d3)
        u_tup = (uprev, uprev2, uprev3)

        u, solved = perform_step_MPLM33(P_tup, d_tup, dt, u_tup, alg.linsolve,
                                        integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    end

    integrator.u = u

    cache.P3, cache.P2 = (P2, P)
    cache.d3, cache.d2 = (d2, d)
end

@muladd function perform_step!(integrator, cache::MPLM33Cache, repeat_step = false)
    (; alg, t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, v, P, P2, P3, d, d2, d3, σ, αβ, small_constant, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        # save current P and d 
        P3 .= P
        !isnothing(d) && (d3 .= d)

        # create local aliases (references) to reuse history vectors as sub-step buffers
        vprev = uprev2
        vprev2 = uprev3

        # initialize vprev
        uprev2 .= uprev

        # compute initial values 
        # we use u for the value of u needed in step 1 and v for the value needed in step 2.
        solved = start_MPLM33!(u, v, vprev, vprev2, P, d, t, dt, σ, f, p,
                               small_constant,
                               linsolve, integrator.stats;
                               substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        # reset P and d
        P .= P3
        !isnothing(d) && (d .= d3)

        uprev2 .= uprev
    elseif cache.step == 2
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= v

        shift!(uprev, uprev2, uprev3)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3)
        d_tup = (d, d2, d3)
        u_tup = (uprev, uprev2, uprev3)

        solved = perform_step_MPLM33!(u, P_tup, d_tup, dt, u_tup, σ, linsolve,
                                      integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        shift!(uprev, uprev2, uprev3)
    end

    shift!(P, P2, P3)
    shift!(d, d2, d3)
end

#### MPLM43 ############################################################################
@muladd function start_MPLM43(P, d, t, dt, uprev, f, p, small_constant, linsolve,
                              stats; substep_exp = 2, n_steps = 3)
    αβ33 = get_constant_parameters(MPLM33(), primal_type(eltype(uprev)))

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps
    start_values = ntuple(Returns(uprev), Val(3))

    # substeps 1 - 2
    v, solved = start_MPLM33(P, d, t, dts, uprev, f, p, small_constant, linsolve,
                             stats; substep_exp, n_steps = 2)
    solved || return start_values, solved

    uprev2 = uprev
    P2 = P
    d2 = d

    uprev = v[1]
    P, d = evaluate_pds(f, uprev, p, t + dts)
    stats.nf += 1

    u = v[2]

    # substeps 3 - n_substeps
    for i in 3:n_substeps
        uprev3, uprev2, uprev = (uprev2, uprev, u)
        P3, P2 = (P2, P)
        d3, d2 = (d2, d)

        P, d = evaluate_pds(f, uprev, p, t + (i - 1) * dts)
        stats.nf += 1

        P_tup = (P, P2, P3)
        d_tup = (d, d2, d3)
        u_tup = (uprev, uprev2, uprev3)

        u, solved = perform_step_MPLM33(P_tup, d_tup, dts, u_tup, linsolve, stats, αβ33,
                                        small_constant)
        solved || return start_values, solved

        if i % substeps == 0
            start_values = Base.setindex(start_values, u, i ÷ substeps)
        end
    end

    return start_values, solved
end

@muladd function start_MPLM43!(tmp, tmp2, v, vprev, vprev2,
                               vprev3, P, P2, P3, d, d2, d3, t, dt, σ, f, p,
                               small_constant, linsolve, stats; substep_exp = 2,
                               n_steps = 3)
    αβ33 = get_constant_parameters(MPLM33(), primal_type(eltype(vprev)))

    tmps = (tmp, tmp2)
    P_tup = (P, P2, P3)
    d_tup = (d, d2, d3)
    v_tup = (vprev, vprev2, vprev3)

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps

    # save current P and d
    P3 .= P
    !isnothing(d) && (d3 .= d)

    # substeps 1 - 2
    solved = start_MPLM33!(tmp, v, vprev, vprev2, P, d, t, dts, σ, f, p,
                           small_constant, linsolve, stats; substep_exp)
    solved || return solved

    # vprev3 must be initialized as uprev.
    vprev2 .= vprev3 # == uprev
    P2 .= P3
    !isnothing(d3) && (d2 .= d3)

    vprev .= tmp
    evaluate_pds!(P, d, f, vprev, p, t + dts)
    stats.nf += 1

    # substeps 3 - n_substeps
    for i in 3:n_substeps
        shift!(v, v_tup...)
        shift!(P_tup...)
        shift!(d_tup...)

        evaluate_pds!(P, d, f, vprev, p, t + (i - 1) * dts)
        stats.nf += 1

        solved = perform_step_MPLM33!(v, P_tup, d_tup, dts, v_tup, σ, linsolve, stats,
                                      αβ33, small_constant)
        solved || return solved

        # the last starting value is stored in v
        step = i ÷ substeps
        if i % substeps == 0 && step <= length(tmps)
            tmps[step] .= v
        end
    end

    return solved
end

@muladd function perform_step_MPLM43(P_tup, d_tup, dt, u_tup, linsolve, stats, αβ,
                                     small_constant)
    P, P2, P3, P4 = P_tup
    d, d2, d3, d4 = d_tup
    uprev, uprev2, uprev3, uprev4 = u_tup
    α1, α3, β1, β2, β4 = αβ

    # σ approximations
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(β1, P, d, β2, P2, d2, β4, P4, d4)
    v = α1 * uprev + α3 * uprev3
    u, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)

    return u, solved
end

@muladd function perform_step_MPLM43!(u, P_tup, d_tup, dt, u_tup, σ, linsolve, stats, αβ,
                                      small_constant)
    P, P2, P3, P4 = P_tup
    d, d2, d3, d4 = d_tup
    uprev, uprev2, uprev3, uprev4 = u_tup
    α1, α3, β1, β2, β4 = αβ

    # σ approximations
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    lincomb!(P4, β1, P, β2, P2, β4, P4)
    lincomb!(d4, β1, d, β2, d2, β4, d4)
    @.. broadcast=false linsolve.b=α1 * uprev + α3 * uprev3
    solved = basic_patankar_step_keep_P!(u, linsolve.b, P4, d4, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM43oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, uprev4, P2, P3, P4, d2, d3, d4, αβ, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values 
        v, solved = start_MPLM43(P, d, t, dt, uprev, f, p, small_constant,
                                 alg.linsolve, integrator.stats;
                                 substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        u = v[1]

        cache.uprev2 = uprev

        # we use uprev3 as temporary storage for the value of u needed in step 2.
        cache.uprev3 = v[2]
        # we use uprev4 as temporary storage for the value of u needed in step 3.
        cache.uprev4 = v[3]

    elseif cache.step == 2
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev3

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev4

        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev3, uprev2, uprev)
    else
        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4)
        d_tup = (d, d2, d3, d4)
        u_tup = (uprev, uprev2, uprev3, uprev4)

        u, solved = perform_step_MPLM43(P_tup, d_tup, dt, u_tup, alg.linsolve,
                                        integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev3, uprev2, uprev)
    end

    integrator.u = u

    cache.P4, cache.P3, cache.P2 = (P3, P2, P)
    cache.d4, cache.d3, cache.d2 = (d3, d2, d)
end

@muladd function perform_step!(integrator, cache::MPLM43Cache, repeat_step = false)
    (; alg, t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, uprev4, u_step2, u_step3, P, P2, P3, P4, d, d2, d3, d4, σ, αβ, small_constant, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        # save current P and d
        P4 .= P
        !isnothing(d) && (d4 .= d)

        # create local aliases (references) to reuse history vectors as sub-step buffers
        vprev = uprev2
        vprev2 = uprev3
        vprev3 = uprev4

        # initialize v vectors 
        vprev .= uprev
        vprev2 .= uprev
        vprev3 .= uprev

        # compute initial values 
        # we use u, u_step2, u_step3 to store the values of u needed in steps 1, 2 ,3.
        solved = start_MPLM43!(u, u_step2, u_step3, vprev, vprev2, vprev3,
                               P, P2, P3, d, d2, d3, t, dt, σ, f, p,
                               small_constant,
                               linsolve, integrator.stats;
                               substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        # reset P
        P .= P4
        !isnothing(d4) && (d .= d4)

        uprev2 .= uprev
    elseif cache.step == 2
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step2

        shift!(uprev, uprev2, uprev3)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step3

        shift!(uprev, uprev2, uprev3, uprev4)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4)
        d_tup = (d, d2, d3, d4)
        u_tup = (uprev, uprev2, uprev3, uprev4)

        solved = perform_step_MPLM43!(u, P_tup, d_tup, dt, u_tup, σ, linsolve,
                                      integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        shift!(uprev, uprev2, uprev3, uprev4)
    end

    shift!(P, P2, P3, P4)
    shift!(d, d2, d3, d4)
end

#### MPLM54 ############################################################################
@muladd function start_MPLM54(P, d, t, dt, uprev, f, p, small_constant, linsolve,
                              stats; substep_exp = 2, n_steps = 4)
    αβ43 = get_constant_parameters(MPLM43(), primal_type(eltype(uprev)))

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps
    start_values = ntuple(Returns(uprev), Val(4))

    # substeps 1 - 3
    v, solved = start_MPLM43(P, d, t, dts, uprev, f, p, small_constant, linsolve,
                             stats; substep_exp, n_steps = 3)
    solved || return start_values, solved

    uprev3 = uprev
    P3 = P
    d3 = d

    uprev2 = v[1]
    P2, d2 = evaluate_pds(f, uprev2, p, t + dts)
    stats.nf += 1

    uprev = v[2]
    P, d = evaluate_pds(f, uprev, p, t + 2 * dts)
    stats.nf += 1

    u = v[3]

    # substeps 4 - n_substeps
    for i in 4:n_substeps
        uprev4, uprev3, uprev2, uprev = (uprev3, uprev2, uprev, u)
        P4, P3, P2 = (P3, P2, P)
        d4, d3, d2 = (d3, d2, d)

        P, d = evaluate_pds(f, uprev, p, t + (i - 1) * dts)
        stats.nf += 1

        P_tup = (P, P2, P3, P4)
        d_tup = (d, d2, d3, d4)
        u_tup = (uprev, uprev2, uprev3, uprev4)

        u, solved = perform_step_MPLM43(P_tup, d_tup, dts, u_tup, linsolve, stats, αβ43,
                                        small_constant)
        solved || return start_values, solved

        if i % substeps == 0
            start_values = Base.setindex(start_values, u, i ÷ substeps)
        end
    end

    return start_values, solved
end

@muladd function start_MPLM54!(tmp, tmp2, tmp3, v, vprev, vprev2, vprev3, vprev4,
                               P, P2, P3, P4, d, d2, d3, d4, t, dt, σ, f, p,
                               small_constant, linsolve, stats; substep_exp = 2,
                               n_steps = 4)
    αβ43 = get_constant_parameters(MPLM43(), primal_type(eltype(vprev)))

    tmps = (tmp, tmp2, tmp3)
    P_tup = (P, P2, P3, P4)
    d_tup = (d, d2, d3, d4)
    v_tup = (vprev, vprev2, vprev3, vprev4)

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps

    # save current P and d
    P4 .= P
    !isnothing(d) && (d4 .= d)

    # substeps 1 - 3
    solved = start_MPLM43!(tmp, tmp2, v, vprev, vprev2,
                           vprev3, P, P2, P3, d, d2, d3, t, dts, σ, f, p,
                           small_constant, linsolve, stats; substep_exp)
    solved || return solved

    # vprev4 must be initialized as uprev.
    vprev3 .= vprev4 # == uprev
    P3 .= P4 # == P(uprev)
    !isnothing(d4) && (d3 .= d4)

    vprev2 .= tmp
    evaluate_pds!(P2, d2, f, vprev2, p, t + dts)
    stats.nf += 1

    vprev .= tmp2
    evaluate_pds!(P, d, f, vprev, p, t + 2 * dts)
    stats.nf += 1

    # substeps 4 - n_substeps
    for i in 4:n_substeps
        shift!(v, v_tup...)
        shift!(P_tup...)
        shift!(d_tup...)

        evaluate_pds!(P, d, f, vprev, p, t + (i - 1) * dts)
        stats.nf += 1

        solved = perform_step_MPLM43!(v, P_tup, d_tup, dts, v_tup, σ, linsolve, stats,
                                      αβ43, small_constant)
        solved || return solved

        # the last starting value is stored in v
        step = i ÷ substeps
        if i % substeps == 0 && step <= length(tmps)
            tmps[step] .= v
        end
    end

    return solved
end

@muladd function perform_step_MPLM54(P_tup, d_tup, dt, u_tup, linsolve, stats, αβ,
                                     small_constant)
    P, P2, P3, P4, P5 = P_tup
    d, d2, d3, d4, d5 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5 = u_tup
    α5, β1, β3, β4, β5 = αβ

    # σ approximations
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_3(σ, uprev, uprev3, P_tup, d_tup, dt, linsolve, stats,
                               small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(β1, P, d, β3, P3, d3, β4, P4, d4, β5, P5, d5)
    v = α5 * uprev5
    u, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)

    return u, solved
end

@muladd function perform_step_MPLM54!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve, stats,
                                      αβ, small_constant)
    P, P2, P3, P4, P5 = P_tup
    d, d2, d3, d4, d5 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5 = u_tup
    α5, β1, β3, β4, β5 = αβ

    # σ approximations
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_3!(σ, uprev, uprev3, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    lincomb!(P5, β1, P, β3, P3, β4, P4, β5, P5)
    lincomb!(d5, β1, d, β3, d3, β4, d4, β5, d5)
    @.. broadcast=false linsolve.b=α5 * uprev5
    solved = basic_patankar_step_keep_P!(u, linsolve.b, P5, d5, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM54oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, P2, P3, P4, P5, d2, d3, d4, d5, αβ, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values 
        v, solved = start_MPLM54(P, d, t, dt, uprev, f, p, small_constant,
                                 alg.linsolve, integrator.stats;
                                 substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        u = v[1]

        cache.uprev2 = uprev

        # we use uprev3 as temporary storage for the value of u needed in step 2.
        cache.uprev3 = v[2]
        # we use uprev4 as temporary storage for the value of u needed in step 3.
        cache.uprev4 = v[3]
        # we use uprev5 as temporary storage for the value of u needed in step 4.
        cache.uprev5 = v[4]

    elseif cache.step == 2
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev3

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev4

        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev3, uprev2, uprev)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev5

        cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev4, uprev3,
                                                                  uprev2, uprev)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5)
        d_tup = (d, d2, d3, d4, d5)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5)

        u, solved = perform_step_MPLM54(P_tup, d_tup, dt, u_tup, alg.linsolve,
                                        integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev4, uprev3,
                                                                  uprev2, uprev)
    end

    integrator.u = u

    cache.P5, cache.P4, cache.P3, cache.P2 = (P4, P3, P2, P)
    cache.d5, cache.d4, cache.d3, cache.d2 = (d4, d3, d2, d)
end

@muladd function perform_step!(integrator, cache::MPLM54Cache, repeat_step = false)
    (; alg, t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, u_step2, u_step3, u_step4, P, P2, P3, P4, P5, d, d2, d3, d4, d5, d_tmp, σ, αβ, small_constant, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        # save current P and d
        P5 .= P
        !isnothing(d) && (d5 .= d)

        # create local aliases (references) to reuse history vectors as sub-step buffers
        vprev = uprev2
        vprev2 = uprev3
        vprev3 = uprev4
        vprev4 = uprev5

        # initialize v vectors 
        vprev .= uprev
        vprev2 .= uprev
        vprev3 .= uprev
        vprev4 .= uprev

        # compute initial values 
        solved = start_MPLM54!(u, u_step2, u_step3, u_step4, vprev, vprev2,
                               vprev3,
                               vprev4,
                               P, P2, P3, P4, d, d2, d3, d4, t,
                               dt, σ, f, p,
                               small_constant,
                               linsolve, integrator.stats;
                               substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        # reset P
        P .= P5
        !isnothing(d5) && (d .= d5)

        uprev2 .= uprev
    elseif cache.step == 2
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step2

        shift!(uprev, uprev2, uprev3)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step3

        shift!(uprev, uprev2, uprev3, uprev4)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step4

        shift!(uprev, uprev2, uprev3, uprev4, uprev5)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5)
        d_tup = (d, d2, d3, d4, d5)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5)

        solved = perform_step_MPLM54!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve,
                                      integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        shift!(uprev, uprev2, uprev3, uprev4, uprev5)
    end

    shift!(P, P2, P3, P4, P5)
    shift!(d, d2, d3, d4, d5)
end

#### MPLM75 ############################################################################
@muladd function start_MPLM75(P, d, t, dt, uprev, f, p, small_constant, linsolve,
                              stats; substep_exp = 2, n_steps = 6)
    αβ54 = get_constant_parameters(MPLM54(), primal_type(eltype(uprev)))

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps
    start_values = ntuple(Returns(uprev), Val(6))

    # substeps 1 - 4
    v, solved = start_MPLM54(P, d, t, dts, uprev, f, p, small_constant, linsolve,
                             stats; substep_exp, n_steps = 4)
    solved || return start_values, solved

    if substeps == 4
        start_values = Base.setindex(start_values, v[4], 1)
        n_steps == 1 && return start_values, solved
    end

    uprev4 = uprev
    P4 = P
    d4 = d

    uprev3 = v[1]
    P3, d3 = evaluate_pds(f, uprev3, p, t + dts)
    stats.nf += 1

    uprev2 = v[2]
    P2, d2 = evaluate_pds(f, uprev2, p, t + 2 * dts)
    stats.nf += 1

    uprev = v[3]
    P, d = evaluate_pds(f, uprev, p, t + 3 * dts)
    stats.nf += 1

    u = v[4]

    # substeps 5 - n_substeps
    for i in 5:n_substeps
        uprev5, uprev4, uprev3, uprev2, uprev = (uprev4, uprev3, uprev2, uprev, u)
        P5, P4, P3, P2 = (P4, P3, P2, P)
        d5, d4, d3, d2 = (d4, d3, d2, d)

        P, d = evaluate_pds(f, uprev, p, t + (i - 1) * dts)
        stats.nf += 1

        P_tup = (P, P2, P3, P4, P5)
        d_tup = (d, d2, d3, d4, d5)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5)

        u, solved = perform_step_MPLM54(P_tup, d_tup, dts, u_tup, linsolve, stats, αβ54,
                                        small_constant)
        solved || return start_values, solved

        if i % substeps == 0
            start_values = Base.setindex(start_values, u, i ÷ substeps)
        end
    end

    return start_values, solved
end

@muladd function start_MPLM75!(tmp, tmp2, tmp3, tmp4, tmp5, v, vprev, vprev2, vprev3,
                               vprev4, vprev5,
                               P, P2, P3, P4, P5, d, d2, d3, d4, d5, d_tmp,
                               t, dt, σ, f, p, small_constant, linsolve, stats;
                               substep_exp = 2, n_steps = 6)
    αβ54 = get_constant_parameters(MPLM54(), primal_type(eltype(vprev)))

    tmps = (tmp, tmp2, tmp3, tmp4, tmp5)
    P_tup = (P, P2, P3, P4, P5)
    d_tup = (d, d2, d3, d4, d5)
    v_tup = (vprev, vprev2, vprev3, vprev4, vprev5)

    substeps = 2^substep_exp
    dts = dt / substeps
    n_substeps = n_steps * substeps

    # save current P and d
    P5 .= P
    !isnothing(d) && (d5 .= d)

    # substeps 1 - 4
    solved = start_MPLM54!(tmp, tmp2, tmp3, v, vprev, vprev2, vprev3, vprev4,
                           P, P2, P3, P4, d, d2, d3, d4, t, dts, σ, f, p,
                           small_constant, linsolve, stats; substep_exp)
    solved || return solved

    if n_substeps == 4
        tmp .= v
        return solved
    end

    # vprev5 must be initialized as uprev.
    vprev4 .= vprev5 # == uprev
    P4 .= P5 # == P(uprev)
    !isnothing(d5) && (d4 .= d5)

    vprev3 .= tmp
    evaluate_pds!(P3, d3, f, vprev3, p, t + dts)
    stats.nf += 1

    vprev2 .= tmp2
    evaluate_pds!(P2, d2, f, vprev2, p, t + 2 * dts)
    stats.nf += 1

    vprev .= tmp3
    evaluate_pds!(P, d, f, vprev, p, t + 3 * dts)
    stats.nf += 1

    if substeps == 4
        tmp .= v
    end

    # substeps 5 - n_substeps
    for i in 5:n_substeps
        shift!(v, v_tup...)
        shift!(P_tup...)
        shift!(d_tup...)

        evaluate_pds!(P, d, f, vprev, p, t + (i - 1) * dts)
        stats.nf += 1

        solved = perform_step_MPLM54!(v, P_tup, d_tup, d_tmp, dts, v_tup, σ,
                                      linsolve, stats, αβ54, small_constant)
        solved || return solved

        # the last starting value is stored in v
        step = i ÷ substeps
        if i % substeps == 0 && step <= length(tmps)
            tmps[step] .= v
        end
    end

    return solved
end

@muladd function perform_step_MPLM75(P_tup, d_tup, dt, u_tup, linsolve, stats, αβ,
                                     small_constant)
    P, P2, P3, P4, P5, P6, P7 = P_tup
    d, d2, d3, d4, d5, d6, d7 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7 = u_tup
    α7, β1, β3, β4, β5, β6, β7 = αβ

    # σ approximations
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_3(σ, uprev, uprev3, P_tup, d_tup, dt, linsolve, stats,
                               small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_4(σ, uprev5, P_tup, d_tup, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(β1, P, d, β3, P3, d3, β4, P4, d4, β5, P5, d5, β6, P6,
                         d6, β7, P7, d7)
    v = α7 * uprev7
    u, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)

    return u, solved
end

@muladd function perform_step_MPLM75!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve, stats,
                                      αβ, small_constant)
    P, P2, P3, P4, P5, P6, P7 = P_tup
    d, d2, d3, d4, d5, d6, d7 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7 = u_tup
    α7, β1, β3, β4, β5, β6, β7 = αβ

    # σ approximations
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_3!(σ, uprev, uprev3, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    solved = sigma_approx_4!(σ, uprev5, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    lincomb!(P7, β1, P, β3, P3, β4, P4, β5, P5, β6, P6, β7, P7)
    lincomb!(d7, β1, d, β3, d3, β4, d4, β5, d5, β6, d6, β7, d7)
    @.. broadcast=false linsolve.b=α7 * uprev7
    solved = basic_patankar_step_keep_P!(u, linsolve.b, P7, d7, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM75oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, P2, P3, P4, P5, P6, P7, d2, d3, d4, d5, d6, d7, αβ, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values 
        v, solved = start_MPLM75(P, d, t, dt, uprev, f, p, small_constant,
                                 alg.linsolve, integrator.stats;
                                 substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        u = v[1]

        cache.uprev2 = uprev

        # we use uprev3 as temporary storage for the value of u needed in step 2.
        cache.uprev3 = v[2]
        # we use uprev4 as temporary storage for the value of u needed in step 3.
        cache.uprev4 = v[3]
        # we use uprev5 as temporary storage for the value of u needed in step 4.
        cache.uprev5 = v[4]
        # we use uprev6 as temporary storage for the value of u needed in step 5.
        cache.uprev6 = v[5]
        # we use uprev7 as temporary storage for the value of u needed in step 6.
        cache.uprev7 = v[6]

    elseif cache.step == 2
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev3

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    elseif cache.step == 3
        # increase step count
        cache.step += 1
        t
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev4

        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev3, uprev2, uprev)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev5

        cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev4, uprev3,
                                                                  uprev2, uprev)
    elseif cache.step == 5
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev6

        cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev5,
                                                                                uprev4,
                                                                                uprev3,
                                                                                uprev2,
                                                                                uprev)
    elseif cache.step == 6
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev7

        cache.uprev7, cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev6,
                                                                                              uprev5,
                                                                                              uprev4,
                                                                                              uprev3,
                                                                                              uprev2,
                                                                                              uprev)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5, P6, P7)
        d_tup = (d, d2, d3, d4, d5, d6, d7)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)

        u, solved = perform_step_MPLM75(P_tup, d_tup, dt, u_tup, alg.linsolve,
                                        integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        cache.uprev7, cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3,
        cache.uprev2 = (uprev6,
                        uprev5,
                        uprev4,
                        uprev3,
                        uprev2,
                        uprev)
    end

    integrator.u = u

    cache.P7, cache.P6, cache.P5, cache.P4, cache.P3, cache.P2 = (P6, P5, P4, P3, P2, P)
    cache.d7, cache.d6, cache.d5, cache.d4, cache.d3, cache.d2 = (d6, d5, d4, d3, d2, d)
end

@muladd function perform_step!(integrator, cache::MPLM75Cache, repeat_step = false)
    (; alg, t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, uprev6, uprev7,
    u_step3, u_step4, u_step5, u_step6, P, P2, P3, P4, P5, P6, P7,
    d, d2, d3, d4, d5, d6, d7, d_tmp, σ, αβ, small_constant, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        # save current P and d
        P7 .= P
        !isnothing(d) && (d7 .= d)

        # create local aliases (references) to reuse history vectors as sub-step buffers
        vprev = uprev2
        vprev2 = uprev3
        vprev3 = uprev4
        vprev4 = uprev5
        vprev5 = uprev6

        # initialize v vectors 
        vprev .= uprev
        vprev2 .= uprev
        vprev3 .= uprev
        vprev4 .= uprev
        vprev5 .= uprev

        # compute initial values 
        # we use uprev7 as u_step2
        solved = start_MPLM75!(u, uprev7, u_step3, u_step4, u_step5, u_step6,
                               vprev,
                               vprev2, vprev3, vprev4, vprev5,
                               P, P2, P3, P4, P5, d, d2, d3, d4, d5, d_tmp,
                               t, dt, σ, f, p, small_constant, linsolve,
                               integrator.stats; substep_exp = alg.substep_level + 1,
                               cache.n_steps)
        solved || return reject_step!(integrator)

        # reset P
        P .= P7
        !isnothing(d7) && (d .= d7)

        shift!(uprev, uprev2)
    elseif cache.step == 2
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= uprev7

        shift!(uprev, uprev2, uprev3)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step3

        shift!(uprev, uprev2, uprev3, uprev4)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step4

        shift!(uprev, uprev2, uprev3, uprev4, uprev5)
    elseif cache.step == 5
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step5

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6)
    elseif cache.step == 6
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step6

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5, P6, P7)
        d_tup = (d, d2, d3, d4, d5, d6, d7)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)

        solved = perform_step_MPLM75!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve,
                                      integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)
    end

    shift!(P, P2, P3, P4, P5, P6, P7)
    shift!(d, d2, d3, d4, d5, d6, d7)
end

#### MPLM106 ############################################################################
@muladd function start_MPLM106(P, d, t, dt, uprev, f, p, small_constant, linsolve,
                               stats; substep_exp = 2, n_steps = 9)
    αβ75 = get_constant_parameters(MPLM75(), primal_type(eltype(uprev)))

    substeps = 2^substep_exp
    @assert substeps >= 4
    dts = dt / substeps
    n_substeps = n_steps * substeps
    start_values = ntuple(Returns(uprev), Val(9))

    # If n_steps == 1 and substeps == 4, only four substeps are required.
    n_nested = min(6, n_substeps)

    # substeps 1 - 6
    v, solved = start_MPLM75(P, d, t, dts, uprev, f, p, small_constant, linsolve,
                             stats; substep_exp, n_steps = n_nested)
    solved || return start_values, solved

    if substeps == 4
        start_values = Base.setindex(start_values, v[4], 1)
        n_steps == 1 && return start_values, solved
    end

    uprev6 = uprev
    P6 = P
    d6 = d

    uprev5 = v[1]
    P5, d5 = evaluate_pds(f, uprev5, p, t + dts)
    stats.nf += 1

    uprev4 = v[2]
    P4, d4 = evaluate_pds(f, uprev4, p, t + 2 * dts)
    stats.nf += 1

    uprev3 = v[3]
    P3, d3 = evaluate_pds(f, uprev3, p, t + 3 * dts)
    stats.nf += 1

    uprev2 = v[4]
    P2, d2 = evaluate_pds(f, uprev2, p, t + 4 * dts)
    stats.nf += 1

    uprev = v[5]
    P, d = evaluate_pds(f, uprev, p, t + 5 * dts)
    stats.nf += 1

    u = v[6]

    # substeps 7 - n_substeps
    for i in 7:n_substeps
        uprev7, uprev6, uprev5, uprev4, uprev3, uprev2, uprev = (uprev6, uprev5, uprev4,
                                                                 uprev3, uprev2, uprev, u)
        P7, P6, P5, P4, P3, P2 = (P6, P5, P4, P3, P2, P)
        d7, d6, d5, d4, d3, d2 = (d6, d5, d4, d3, d2, d)

        P, d = evaluate_pds(f, uprev, p, t + (i - 1) * dts)
        stats.nf += 1

        P_tup = (P, P2, P3, P4, P5, P6, P7)
        d_tup = (d, d2, d3, d4, d5, d6, d7)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)

        u, solved = perform_step_MPLM75(P_tup, d_tup, dts, u_tup, linsolve, stats, αβ75,
                                        small_constant)
        solved || return start_values, solved

        if i % substeps == 0
            start_values = Base.setindex(start_values, u, i ÷ substeps)
        end
    end

    return start_values, solved
end

@muladd function start_MPLM106!(tmp, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, tmp8, v, vprev,
                                vprev2, vprev3, vprev4, vprev5, vprev6, vprev7,
                                P, P2, P3, P4, P5, P6, P7, d, d2, d3, d4, d5, d6, d7, d_tmp,
                                t, dt, σ, f, p, small_constant, linsolve, stats;
                                substep_exp = 2, n_steps = 9)
    αβ75 = get_constant_parameters(MPLM75(), primal_type(eltype(vprev)))

    tmps = (tmp, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, tmp8)
    P_tup = (P, P2, P3, P4, P5, P6, P7)
    d_tup = (d, d2, d3, d4, d5, d6, d7)
    v_tup = (vprev, vprev2, vprev3, vprev4, vprev5, vprev6, vprev7)

    substeps = 2^substep_exp
    @assert substeps >= 4
    dts = dt / substeps
    n_substeps = n_steps * substeps

    # save current P and d
    P6 .= P
    !isnothing(d) && (d6 .= d)

    solved = start_MPLM75!(tmp, tmp2, tmp3, tmp4, tmp5, v, vprev, vprev2, vprev3,
                           vprev4, vprev5,
                           P, P2, P3, P4, P5, d, d2, d3, d4, d5, d_tmp,
                           t, dts, σ, f, p, small_constant, linsolve, stats;
                           substep_exp, n_steps = min(6, n_substeps))
    solved || return solved

    # If n_steps == 1 and substeps == 4, only four substeps are required.
    if n_substeps == 4
        tmp .= tmp4
        return solved
    end

    # initialize MPLM75                           
    # vprev6 must be initialized as uprev
    vprev5 .= tmp
    evaluate_pds!(P5, d5, f, vprev5, p, t + dts)
    stats.nf += 1

    vprev4 .= tmp2
    evaluate_pds!(P4, d4, f, vprev4, p, t + 2 * dts)
    stats.nf += 1

    vprev3 .= tmp3
    evaluate_pds!(P3, d3, f, vprev3, p, t + 3 * dts)
    stats.nf += 1

    vprev2 .= tmp4
    evaluate_pds!(P2, d2, f, vprev2, p, t + 4 * dts)
    stats.nf += 1

    vprev .= tmp5
    evaluate_pds!(P, d, f, vprev, p, t + 5 * dts)
    stats.nf += 1

    if substeps == 4
        tmp .= tmp4
    end

    # substeps 7 - n_substeps
    for i in 7:n_substeps
        shift!(v, v_tup...)
        shift!(P_tup...)
        shift!(d_tup...)

        evaluate_pds!(P, d, f, vprev, p, t + (i - 1) * dts)
        stats.nf += 1

        solved = perform_step_MPLM75!(v, P_tup, d_tup, d_tmp, dts, v_tup, σ,
                                      linsolve, stats, αβ75, small_constant)
        solved || return solved

        # the last starting value is stored in v
        step = i ÷ substeps
        if i % substeps == 0 && step <= length(tmps)
            tmps[step] .= v
        end
    end

    return solved
end

@muladd function perform_step_MPLM106(P_tup, d_tup, dt, u_tup, linsolve, stats, αβ,
                                      small_constant)
    P, P2, P3, P4, P5, P6, P7, P8, P9, P10 = P_tup
    d, d2, d3, d4, d5, d6, d7, d8, d9, d10 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9, uprev10 = u_tup
    α10, β1, β4, β5, β8, β9, β10 = αβ

    # σ approximations 
    σ, solved = sigma_approx_1(uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_2(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_3(σ, uprev, uprev3, P_tup, d_tup, dt, linsolve, stats,
                               small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_4(σ, uprev5, P_tup, d_tup, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    σ, solved = sigma_approx_5(σ, uprev7, P_tup, d_tup, dt, linsolve, stats, small_constant)
    solved || return uprev, solved

    # Main step 
    σ = add_small_constant(σ, small_constant)
    Ptmp, dtmp = lincomb(β1, P, d, β4, P4, d4, β5, P5, d5, β8, P8, d8, β9, P9, d9, β10, P10,
                         d10)
    v = α10 * uprev10
    u, solved = basic_patankar_step(v, Ptmp, σ, dt, linsolve, stats, dtmp)

    return u, solved
end

@muladd function perform_step_MPLM106!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve,
                                       stats, αβ, small_constant)
    P, P2, P3, P4, P5, P6, P7, P8, P9, P10 = P_tup
    d, d2, d3, d4, d5, d6, d7, d8, d9, d10 = d_tup
    uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9, uprev10 = u_tup
    α10, β1, β4, β5, β8, β9, β10 = αβ

    # σ approximations
    solved = sigma_approx_1!(σ, uprev, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_2!(σ, uprev2, P, d, dt, linsolve, stats, small_constant)
    solved || return solved

    solved = sigma_approx_3!(σ, uprev, uprev3, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    solved = sigma_approx_4!(σ, uprev5, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    solved = sigma_approx_5!(σ, uprev7, P_tup, d_tup, d_tmp, dt, linsolve, stats,
                             small_constant)
    solved || return solved

    # Main step 
    @.. broadcast=false σ=σ + small_constant
    lincomb!(P10, β1, P, β4, P4, β5, P5, β8, P8, β9, P9,
             β10, P10)
    lincomb!(d10, β1, d, β4, d4, β5, d5, β8, d8, β9, d9,
             β10, d10)
    @.. broadcast=false linsolve.b=α10 * uprev10
    solved = basic_patankar_step_keep_P!(u, linsolve.b, P10, d10, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPLM106oopCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9, uprev10,
    P2, P3, P4, P5, P6, P7, P8, P9, P10, d2, d3, d4, d5, d6, d7, d8, d9, d10,
    αβ, small_constant) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        # compute initial values
        v, solved = start_MPLM106(P, d, t, dt, uprev, f, p, small_constant,
                                  alg.linsolve, integrator.stats;
                                  substep_exp = alg.substep_level + 1, cache.n_steps)
        solved || return reject_step!(integrator)

        u = v[1]

        cache.uprev2 = uprev

        # we use uprev3 as temporary storage for the value of u needed in step 2.
        cache.uprev3 = v[2]
        # we use uprev4 as temporary storage for the value of u needed in step 3.
        cache.uprev4 = v[3]
        # we use uprev5 as temporary storage for the value of u needed in step 4.
        cache.uprev5 = v[4]
        # we use uprev6 as temporary storage for the value of u needed in step 5.
        cache.uprev6 = v[5]
        # we use uprev7 as temporary storage for the value of u needed in step 6.
        cache.uprev7 = v[6]
        # we use uprev8 as temporary storage for the value of u needed in step 7.
        cache.uprev8 = v[7]
        # we use uprev9 as temporary storage for the value of u needed in step 8.
        cache.uprev9 = v[8]
        # we use uprev10 as temporary storage for the value of u needed in step 9.
        cache.uprev10 = v[9]

    elseif cache.step == 2
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev3

        cache.uprev3, cache.uprev2 = (uprev2, uprev)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev4

        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev3, uprev2, uprev)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev5

        cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev4, uprev3,
                                                                  uprev2, uprev)
    elseif cache.step == 5
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev6

        cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3, cache.uprev2 = (uprev5,
                                                                                uprev4,
                                                                                uprev3,
                                                                                uprev2,
                                                                                uprev)
    elseif cache.step == 6
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev7

        cache.uprev7, cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3,
        cache.uprev2 = (uprev6,
                        uprev5,
                        uprev4,
                        uprev3,
                        uprev2,
                        uprev)
    elseif cache.step == 7
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev8

        cache.uprev8, cache.uprev7, cache.uprev6, cache.uprev5, cache.uprev4, cache.uprev3,
        cache.uprev2 = (uprev7,
                        uprev6,
                        uprev5,
                        uprev4,
                        uprev3,
                        uprev2,
                        uprev)
    elseif cache.step == 8
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev9

        cache.uprev9, cache.uprev8, cache.uprev7, cache.uprev6, cache.uprev5, cache.uprev4,
        cache.uprev3, cache.uprev2 = (uprev8,
                                      uprev7,
                                      uprev6,
                                      uprev5,
                                      uprev4,
                                      uprev3,
                                      uprev2,
                                      uprev)
    elseif cache.step == 9
        # increase step count
        cache.step += 1

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        u = cache.uprev10

        cache.uprev10, cache.uprev9, cache.uprev8, cache.uprev7, cache.uprev6, cache.uprev5,
        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev9,
                                                    uprev8,
                                                    uprev7,
                                                    uprev6,
                                                    uprev5,
                                                    uprev4,
                                                    uprev3,
                                                    uprev2,
                                                    uprev)
    else

        # evaluate production matrix
        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5, P6, P7, P8, P9, P10)
        d_tup = (d, d2, d3, d4, d5, d6, d7, d8, d9, d10)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9,
                 uprev10)

        u, solved = perform_step_MPLM106(P_tup, d_tup, dt, u_tup, alg.linsolve,
                                         integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        cache.uprev10, cache.uprev9, cache.uprev8, cache.uprev7, cache.uprev6, cache.uprev5,
        cache.uprev4, cache.uprev3, cache.uprev2 = (uprev9, uprev8, uprev7, uprev6,
                                                    uprev5, uprev4, uprev3, uprev2,
                                                    uprev)
    end

    integrator.u = u

    cache.P10, cache.P9, cache.P8, cache.P7, cache.P6, cache.P5, cache.P4, cache.P3,
    cache.P2 = (P9,
                P8,
                P7,
                P6,
                P5,
                P4,
                P3,
                P2,
                P)
    cache.d10, cache.d9, cache.d8, cache.d7, cache.d6, cache.d5, cache.d4, cache.d3,
    cache.d2 = (d9,
                d8,
                d7,
                d6,
                d5,
                d4,
                d3,
                d2,
                d)
end

@muladd function perform_step!(integrator, cache::MPLM106Cache, repeat_step = false)
    (; alg, t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9, uprev10,
    u_step4, u_step5, u_step6, u_step7, u_step8, u_step9, P, P2, P3, P4, P5, P6, P7, P8, P9, P10,
    d, d2, d3, d4, d5, d6, d7, d8, d9, d10, d_tmp, σ, αβ, small_constant, linsolve) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step == 1
        # increase step count
        cache.step += 1

        # evaluate production matrix at tspan[1]
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        # save current P and d
        P10 .= P
        !isnothing(d) && (d10 .= d)

        # create local aliases (references) to reuse history vectors as sub-step buffers
        vprev = uprev2
        vprev2 = uprev3
        vprev3 = uprev4
        vprev4 = uprev5
        vprev5 = uprev6
        vprev6 = uprev7
        vprev7 = uprev8

        # initialize v vectors 
        vprev .= uprev
        vprev2 .= uprev
        vprev3 .= uprev
        vprev4 .= uprev
        vprev5 .= uprev
        vprev6 .= uprev
        vprev7 .= uprev

        # compute initial values 
        # we use uprev10 as u_step2 and uprev9 as u_step3
        solved = start_MPLM106!(u, uprev10, uprev9, u_step4, u_step5, u_step6,
                                u_step7,
                                u_step8, u_step9, vprev, vprev2, vprev3, vprev4,
                                vprev5,
                                vprev6, vprev7,
                                P, P2, P3, P4, P5, P6, P7, d, d2, d3, d4, d5, d6,
                                d7, d_tmp,
                                t, dt, σ, f, p, small_constant, linsolve,
                                integrator.stats; substep_exp = alg.substep_level + 1,
                                cache.n_steps)
        solved || return reject_step!(integrator)

        # reset P
        P .= P10
        !isnothing(d10) && (d .= d10)

        shift!(uprev, uprev2)
    elseif cache.step == 2
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= uprev10

        shift!(uprev, uprev2, uprev3)
    elseif cache.step == 3
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= uprev9

        shift!(uprev, uprev2, uprev3, uprev4)
    elseif cache.step == 4
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step4

        shift!(uprev, uprev2, uprev3, uprev4, uprev5)
    elseif cache.step == 5
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step5

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6)
    elseif cache.step == 6
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step6

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7)
    elseif cache.step == 7
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step7

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8)
    elseif cache.step == 8
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step8

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9)
    elseif cache.step == 9
        # increase step count
        cache.step += 1

        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        u .= u_step9

        shift!(uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9,
               uprev10)
    else
        # increase step count
        cache.step += 1

        # evaluate production matrix
        evaluate_pds!(P, d, f, uprev, p, t)
        integrator.stats.nf += 1

        P_tup = (P, P2, P3, P4, P5, P6, P7, P8, P9, P10)
        d_tup = (d, d2, d3, d4, d5, d6, d7, d8, d9, d10)
        u_tup = (uprev, uprev2, uprev3, uprev4, uprev5, uprev6, uprev7, uprev8, uprev9,
                 uprev10)

        solved = perform_step_MPLM106!(u, P_tup, d_tup, d_tmp, dt, u_tup, σ, linsolve,
                                       integrator.stats, αβ, small_constant)
        solved || return reject_step!(integrator)

        shift!(u_tup...)
    end

    shift!(P, P2, P3, P4, P5, P6, P7, P8, P9, P10)
    shift!(d, d2, d3, d4, d5, d6, d7, d8, d9, d10)
end
