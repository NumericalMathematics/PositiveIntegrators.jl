### SSPMPLM32 ##################################################################################
"""
    SSPMPLM32([s = 2]; [linsolve = ..., small_constant = ...])

A second-order modified Patankar linear multistep algorithm for production-destruction systems.
This three-step method is based on an explicit strong stability preserving (SSP) linear
multistep method. It is unconditionally positivity-preserving and linearly implicit, and
requires the solution of only one linear system per time step.

The method was introduced as MPMS2 by Zhu, Huang, and Yang (2024). It fits into the framework
of modified Patankar linear multistep methods of Izzo et al. (2025), but, in contrast to
[`MPLM22`](@ref), the Patankar-weight denominators are given explicitly by
``σ_i = (u_i^n)^s (u_i^{n-1})^{3-2s} (u_i^{n-2})^{s-2}``.
The real parameter `s` affects the accuracy and the stability of the method, but not its order.

The two starting values are computed with [`MPRK22(1.0)`](@ref MPRK22) using the time step size
of the multistep method. This is a choice of this implementation, since the starting procedure is
not specified by Zhu, Huang, and Yang (2024).

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually. As described for [`MPLM22`](@ref), the
multistep method is restarted in this case, as well as after events and discontinuities.

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Fangyao Zhu, Juntao Huang, and Yang Yang.
  "Bound-Preserving Discontinuous Galerkin Methods with Modified Patankar Time Integrations
  for Chemical Reacting Flows."
  Communications on Applied Mathematics and Computation 6 (2024): 190-217.
  [DOI: 10.1007/s42967-022-00231-z](https://doi.org/10.1007/s42967-022-00231-z)
- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, and Antonia Vecchio.
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing 102 (2025): 87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct SSPMPLM32{T, F, T2} <: OrdinaryDiffEqAlgorithm
    s::T
    linsolve::F
    small_constant_function::T2
end

function SSPMPLM32(s = 2; linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    return SSPMPLM32(s, linsolve, small_constant_function)
end

alg_order(::SSPMPLM32) = 2
isfsal(::SSPMPLM32) = false
# The multistep method is restarted if dt changes, see `restart_if_needed!`.
isdtchangeable(::SSPMPLM32) = true
ismultistep(::SSPMPLM32) = true

# Each starting step is an ordinary time step, so their number need not be limited.
max_starting_steps(::SSPMPLM32) = 2
number_of_starting_steps(integrator, alg::SSPMPLM32) = max_starting_steps(alg)

# Coefficients of
#   u^{n+1} = α1 u^n + α3 u^{n-2} + β1 dt f(u^n)
# and the parameter s of the Patankar weight denominators. The coefficients are those of
# Zhu, Huang, and Yang (2024).
function get_constant_parameters(alg::SSPMPLM32, type)
    α3 = one(type) / 4
    α1 = 1 - α3
    β1 = 3 * one(type) / 2
    return α1, α3, β1, convert(type, alg.s)
end

# The fields `step`, `dt_history`, `t_next`, `n_discontinuities`, and `n_steps` are used by
# `restart_if_needed!`. The starting values are computed with `start_cache` of MPRK22(1.0).
mutable struct SSPMPLM32ConstantCache{uType, T, tType, C} <: OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    const tab::NTuple{4, T}
    const start_cache::C
    step::Int
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int
end

mutable struct SSPMPLM32Cache{uType, T, tType, C} <: MPLMMutableCache
    const uprev2::uType
    const uprev3::uType
    const tab::NTuple{4, T}
    const start_cache::C
    step::Int
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int
end

get_tmp_cache(integrator, ::SSPMPLM32, cache::SSPMPLM32Cache) = (cache.start_cache.σ,)

function alg_cache(alg::SSPMPLM32, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck, iip::Val{isinplace},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits,
                                   isinplace}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("SSPMPLM32 can only be applied to production-destruction systems"))
    end

    tab = get_constant_parameters(alg, primal_type(uEltypeNoUnits))
    start_alg = MPRK22(1; alg.linsolve, small_constant = alg.small_constant_function)
    start_cache = alg_cache(start_alg, u, rate_prototype, uEltypeNoUnits,
                            uBottomEltypeNoUnits, tTypeNoUnits, uprev, uprev2, f, t, dt,
                            reltol, p, calck, iip, verbose)
    if isinplace
        return SSPMPLM32Cache(zero(u), zero(u), tab, start_cache, 1, oftype(t, dt), t, 0, 2)
    else
        return SSPMPLM32ConstantCache(u, u, tab, start_cache, 1, oftype(t, dt), t, 0, 2)
    end
end

function initialize!(integrator, cache::SSPMPLM32ConstantCache)
    initialize_history!(integrator, cache)
end

# Patankar weight denominator u1^s * u2^(3 - 2s) * u3^(s - 2). It is computed from ratios,
# since the powers can overflow or underflow even if the result does not.
@inline function sspmplm32_denominator(u1, u2, u3, s, small_constant)
    # avoid division by zero
    u1 = u1 + small_constant
    u2 = u2 + small_constant
    u3 = u3 + small_constant

    σ = u1 * (u1 / u2)
    if s != 2
        σ = σ * ((u1 / u2) * (u3 / u2))^(s - 2)
    end
    return σ + small_constant
end

@muladd function perform_step!(integrator, cache::SSPMPLM32ConstantCache,
                               repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, tab, start_cache) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step <= cache.n_steps
        perform_step!(integrator, start_cache, repeat_step)
        integrator.force_stepfail && return nothing
    else
        α1, α3, β1, s = tab

        P, d = evaluate_pds(f, uprev, p, t)
        integrator.stats.nf += 1

        σ = sspmplm32_denominator.(uprev, uprev2, uprev3, s, start_cache.small_constant)
        v = α1 * uprev + α3 * uprev3
        u, solved = basic_patankar_step(v, P, σ, β1 * dt, alg.linsolve, integrator.stats, d)
        solved || return reject_step!(integrator)

        integrator.u = u
    end

    cache.step += 1
    cache.uprev3 = uprev2
    cache.uprev2 = uprev
    return nothing
end

@muladd function perform_step!(integrator, cache::SSPMPLM32Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, tab, start_cache) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step <= cache.n_steps
        perform_step!(integrator, start_cache, repeat_step)
        integrator.force_stepfail && return nothing
    else
        α1, α3, β1, s = tab
        # MPRK22 uses P2 to store the system matrix of the linear system.
        (; tmp, P2, D2, σ, linsolve) = start_cache
        (; small_constant) = start_cache.tab

        evaluate_pds!(P2, D2, f, uprev, p, t)
        integrator.stats.nf += 1

        @.. broadcast=false σ=sspmplm32_denominator(uprev, uprev2, uprev3, s,
                                                    small_constant)
        @.. broadcast=false tmp=α1 * uprev + α3 * uprev3
        solved = basic_patankar_step!(u, tmp, P2, D2, σ, β1 * dt, linsolve,
                                      integrator.stats)
        solved || return reject_step!(integrator)
    end

    cache.step += 1
    uprev3 .= uprev2
    uprev2 .= uprev
    return nothing
end

### SSPMPLM43 ##################################################################################
"""
    SSPMPLM43([s = 2]; [linsolve = ..., small_constant = ...])

A third-order modified Patankar linear multistep algorithm for production-destruction systems.
This four-step method is based on an explicit strong stability preserving (SSP) linear
multistep method. It is unconditionally positivity-preserving and linearly implicit, and
requires the solution of only one linear system per time step.

The method was introduced as MPMS3 by Zhu, Huang, and Yang (2024). It fits into the framework
of modified Patankar linear multistep methods of Izzo et al. (2025), but, in contrast to
[`MPLM43`](@ref), the Patankar-weight denominators are given explicitly by
``σ_i = (u_i^n)^s (u_i^{n-1})^{6-3s} (u_i^{n-2})^{3s-8} (u_i^{n-3})^{3-s}``.
The real parameter `s` affects the accuracy and the stability of the method, but not its order.

The three starting values are computed with [`MPRK22(1.0)`](@ref MPRK22) using the time step
size of the multistep method. This is a choice of this implementation, since the starting
procedure is not specified by Zhu, Huang, and Yang (2024). Since only a fixed number of
starting steps is computed, their second-order accuracy does not reduce the order of the
method.

The scheme was originally introduced for conservative production-destruction systems.
For nonconservative production–destruction systems, we use a straightforward extension
analogous to [`MPE`](@ref).

This method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

The current implementation does not support adaptive time stepping.
The time step size can still be changed manually. As described for [`MPLM22`](@ref), the
multistep method is restarted in this case, as well as after events and discontinuities.

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Fangyao Zhu, Juntao Huang, and Yang Yang.
  "Bound-Preserving Discontinuous Galerkin Methods with Modified Patankar Time Integrations
  for Chemical Reacting Flows."
  Communications on Applied Mathematics and Computation 6 (2024): 190-217.
  [DOI: 10.1007/s42967-022-00231-z](https://doi.org/10.1007/s42967-022-00231-z)
- Giuseppe Izzo, Eleonora Messina, Mario Pezzella, and Antonia Vecchio.
  "Modified Patankar Linear Multistep Methods for Production-Destruction Systems."
  Journal of Scientific Computing 102 (2025): 87.
  [DOI: 10.1007/s10915-025-02804-5](https://doi.org/10.1007/s10915-025-02804-5)
"""
struct SSPMPLM43{T, F, T2} <: OrdinaryDiffEqAlgorithm
    s::T
    linsolve::F
    small_constant_function::T2
end

function SSPMPLM43(s = 2; linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    return SSPMPLM43(s, linsolve, small_constant_function)
end

alg_order(::SSPMPLM43) = 3
isfsal(::SSPMPLM43) = false
# The multistep method is restarted if dt changes, see `restart_if_needed!`.
isdtchangeable(::SSPMPLM43) = true
ismultistep(::SSPMPLM43) = true

# Each starting step is an ordinary time step, so their number need not be limited.
max_starting_steps(::SSPMPLM43) = 3
number_of_starting_steps(integrator, alg::SSPMPLM43) = max_starting_steps(alg)

# Coefficients of
#   u^{n+1} = α1 u^n + α4 u^{n-3} + β1 dt f(u^n) + β4 dt f(u^{n-3})
# and the parameter s of the Patankar weight denominators. The coefficients are those of
# Zhu, Huang, and Yang (2024).
function get_constant_parameters(alg::SSPMPLM43, type)
    α4 = 11 * one(type) / 27
    α1 = 1 - α4
    β1 = 16 * one(type) / 9
    β4 = 4 * one(type) / 9
    return α1, α4, β1, β4, convert(type, alg.s)
end

# The fields `step`, `dt_history`, `t_next`, `n_discontinuities`, and `n_steps` are used by
# `restart_if_needed!`. The starting values are computed with `start_cache` of MPRK22(1.0).
mutable struct SSPMPLM43ConstantCache{uType, T, tType, C} <: OrdinaryDiffEqConstantCache
    uprev2::uType
    uprev3::uType
    uprev4::uType
    const tab::NTuple{5, T}
    const start_cache::C
    step::Int
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int
end

mutable struct SSPMPLM43Cache{uType, T, tType, C} <: MPLMMutableCache
    const uprev2::uType
    const uprev3::uType
    const uprev4::uType
    const tab::NTuple{5, T}
    const start_cache::C
    step::Int
    dt_history::tType
    t_next::tType
    n_discontinuities::Int
    n_steps::Int
end

get_tmp_cache(integrator, ::SSPMPLM43, cache::SSPMPLM43Cache) = (cache.start_cache.σ,)

function alg_cache(alg::SSPMPLM43, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck, iip::Val{isinplace},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits,
                                   isinplace}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("SSPMPLM43 can only be applied to production-destruction systems"))
    end

    tab = get_constant_parameters(alg, primal_type(uEltypeNoUnits))
    start_alg = MPRK22(1; alg.linsolve, small_constant = alg.small_constant_function)
    start_cache = alg_cache(start_alg, u, rate_prototype, uEltypeNoUnits,
                            uBottomEltypeNoUnits, tTypeNoUnits, uprev, uprev2, f, t, dt,
                            reltol, p, calck, iip, verbose)
    if isinplace
        return SSPMPLM43Cache(zero(u), zero(u), zero(u), tab, start_cache, 1,
                              oftype(t, dt), t, 0, 3)
    else
        return SSPMPLM43ConstantCache(u, u, u, tab, start_cache, 1, oftype(t, dt), t, 0, 3)
    end
end

function initialize!(integrator, cache::SSPMPLM43ConstantCache)
    initialize_history!(integrator, cache)
end

# Patankar weight denominator u1^s * u2^(6 - 3s) * u3^(3s - 8) * u4^(3 - s). It is computed
# from ratios, since the powers can overflow or underflow even if the result does not.
@inline function sspmplm43_denominator(u1, u2, u3, u4, s, small_constant)
    # avoid division by zero
    u1 = u1 + small_constant
    u2 = u2 + small_constant
    u3 = u3 + small_constant
    u4 = u4 + small_constant

    # s = 2: u1^2 * u4 / u3^2
    σ = u1 * (u1 / u3) * (u4 / u3)
    if s != 2
        # each unit of s - 2 contributes the factor u1 * u3^3 / (u2^3 * u4)
        σ = σ * ((u1 / u2) * (u3 / u2) * (u3 / u2) * (u3 / u4))^(s - 2)
    end
    return σ + small_constant
end

@muladd function perform_step!(integrator, cache::SSPMPLM43ConstantCache,
                               repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; uprev2, uprev3, uprev4, tab, start_cache) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step <= cache.n_steps
        perform_step!(integrator, start_cache, repeat_step)
        integrator.force_stepfail && return nothing
    else
        α1, α4, β1, β4, s = tab

        P1, d1 = evaluate_pds(f, uprev, p, t)
        P4, d4 = evaluate_pds(f, uprev4, p, t - 3 * dt)
        integrator.stats.nf += 2
        P, d = lincomb(β1, P1, d1, β4, P4, d4)

        σ = sspmplm43_denominator.(uprev, uprev2, uprev3, uprev4, s,
                                   start_cache.small_constant)
        v = α1 * uprev + α4 * uprev4
        u, solved = basic_patankar_step(v, P, σ, dt, alg.linsolve, integrator.stats, d)
        solved || return reject_step!(integrator)

        integrator.u = u
    end

    cache.step += 1
    cache.uprev4 = uprev3
    cache.uprev3 = uprev2
    cache.uprev2 = uprev
    return nothing
end

@muladd function perform_step!(integrator, cache::SSPMPLM43Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; uprev2, uprev3, uprev4, tab, start_cache) = cache

    restart_if_needed!(cache, integrator, dt)

    if cache.step <= cache.n_steps
        perform_step!(integrator, start_cache, repeat_step)
        integrator.force_stepfail && return nothing
    else
        α1, α4, β1, β4, s = tab
        # MPRK22 uses P2 to store the system matrix of the linear system. P and D store the
        # production and destruction terms at u^{n-3}.
        (; tmp, P, P2, D, D2, σ, linsolve) = start_cache
        (; small_constant) = start_cache.tab

        evaluate_pds!(P2, D2, f, uprev, p, t)
        evaluate_pds!(P, D, f, uprev4, p, t - 3 * dt)
        integrator.stats.nf += 2
        lincomb!(P2, β1, P2, β4, P)
        lincomb!(D2, β1, D2, β4, D)

        @.. broadcast=false σ=sspmplm43_denominator(uprev, uprev2, uprev3, uprev4, s,
                                                    small_constant)
        @.. broadcast=false tmp=α1 * uprev + α4 * uprev4
        solved = basic_patankar_step!(u, tmp, P2, D2, σ, dt, linsolve, integrator.stats)
        solved || return reject_step!(integrator)
    end

    cache.step += 1
    uprev4 .= uprev3
    uprev3 .= uprev2
    uprev2 .= uprev
    return nothing
end
