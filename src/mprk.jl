### MPE #####################################################################################
"""
    MPE([linsolve = ..., small_constant = ...])

The first-order modified Patankar-Euler algorithm for production-destruction systems. This one-step, one-stage method is
first-order accurate, unconditionally positivity-preserving, and
linearly implicit.

The scheme was introduced by Burchard et al. for conservative production-destruction systems.
For nonconservative production–destruction systems we use the straight forward extension

``u_i^{n+1} = u_i^n + Δt \\sum_{j, j≠i} \\biggl(p_{ij}^n \\frac{u_j^{n+1}}{u_j^n}-d_{ij}^n \\frac{u_i^{n+1}}{u_i^n}\\biggr) + {\\Delta}t p_{ii}^n - Δt d_{ii}^n\\frac{u_i^{n+1}}{u_i^n}``,

where ``p_{ij}^n = p_{ij}(t^n,\\mathbf u^n)`` and ``d_{ij}^n = d_{ij}(t^n,\\mathbf u^n)``.

The modified Patankar-Euler method requires the special structure of a [`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

The current implementation only supports fixed time steps.

## References

- Hans Burchard, Eric Deleersnijder, and Andreas Meister.
  "A high-order conservative Patankar-type discretisation for stiff systems of
  production-destruction equations."
  Applied Numerical Mathematics 47.1 (2003): 1-30.
  [DOI: 10.1016/S0168-9274(03)00101-6](https://doi.org/10.1016/S0168-9274(03)00101-6)
"""
struct MPE{F, T} <: OrdinaryDiffEqAlgorithm
    linsolve::F
    small_constant_function::T
end

function MPE(; linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    MPE(linsolve, small_constant_function)
end

alg_order(::MPE) = 1
isfsal(::MPE) = false

struct MPEConstantCache{T} <: OrdinaryDiffEqConstantCache
    small_constant::T
end

# Out-of-place
function alg_cache(alg::MPE, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPE can only be applied to production-destruction systems"))
    end
    T = primal_type(uEltypeNoUnits)
    MPEConstantCache(alg.small_constant_function(T))
end

function initialize!(integrator, cache::MPEConstantCache)
end

# One step of MPE for given production terms P and destruction terms d. These functions are
# also used in the starting procedures of the MPLM schemes. The in-place version does not
# modify P unless P is `linsolve.A`, as in `MPECache`.
@muladd function perform_step_MPE(P, d, dt, uprev, small_constant, linsolve, stats)
    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(uprev, small_constant)

    u, solved = basic_patankar_step(uprev, P, σ, dt, linsolve, stats, d)

    return u, solved
end

@muladd function perform_step_MPE!(u, P, d, dt, uprev, σ, small_constant, linsolve,
                                   stats)
    # avoid division by zero due to zero Patankar weights
    @.. broadcast=false σ=uprev + small_constant

    solved = basic_patankar_step_keep_P!(u, uprev, P, d, σ, dt, linsolve, stats)

    return solved
end

@muladd function perform_step!(integrator, cache::MPEConstantCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; small_constant) = cache

    # evaluate production matrix and destruction vector
    P, d = evaluate_pds(f, uprev, p, t)
    integrator.stats.nf += 1

    u, solved = perform_step_MPE(P, d, dt, uprev, small_constant, alg.linsolve,
                                 integrator.stats)
    solved || return reject_step!(integrator)

    integrator.u = u
end

struct MPECache{PType, dType, uType, tabType, F} <: MPRKMutableCache
    P::PType
    D::dType
    σ::uType
    tab::tabType
    linsolve::F
end

get_tmp_cache(integrator, ::MPE, cache::OrdinaryDiffEqMutableCache) = (cache.σ,)

# In-place
function alg_cache(alg::MPE, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    P = p_prototype(u, f)
    σ = zero(u)
    T = primal_type(uEltypeNoUnits)
    tab = MPEConstantCache(alg.small_constant_function(T))

    if f isa ConservativePDSFunction
        # We use P to store the evaluation of the PDS
        # as well as to store the system matrix of the linear system
        # Right hand side of linear system is always uprev
        linprob = LinearProblem(P, _vec(uprev))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPECache(P, nothing, σ, tab, linsolve)
    elseif f isa PDSFunction
        linsolve_rhs = zero(u)
        # We use P to store the evaluation of the PDS
        # as well as to store the system matrix of the linear system
        linprob = LinearProblem(P, _vec(linsolve_rhs))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPECache(P, similar(u), σ, tab, linsolve)
    else
        throw(ArgumentError("MPE can only be applied to production-destruction systems"))
    end
end

function initialize!(integrator, cache::MPECache)
end

@muladd function perform_step!(integrator, cache::MPECache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; P, D, σ, linsolve) = cache
    (; small_constant) = cache.tab

    # We use P to store the evaluation of the PDS
    # as well as to store the system matrix of the linear system

    # We require the users to set unused entries to zero!

    # evaluate production/destruction terms
    evaluate_pds!(P, D, f, uprev, p, t)
    integrator.stats.nf += 1

    solved = perform_step_MPE!(u, P, D, dt, uprev, σ, small_constant, linsolve,
                               integrator.stats)
    solved || return reject_step!(integrator)
end

### MPRK22 #####################################################################################
"""
    MPRK22(α; [linsolve = ..., small_constant = ...])

A family of second-order modified Patankar-Runge-Kutta algorithms for
production-destruction systems. Each member of this family is an adaptive, one-step, two-stage method which is
second-order accurate, unconditionally positivity-preserving, and linearly
implicit. In this implementation the stage-values are conservative as well.
The parameter `α` is described by Kopecz and Meister (2018) and
studied by Izgin, Kopecz and Meister (2022) as well as
Torlo, Öffner and Ranocha (2022).

This method supports adaptive time stepping, using the Patankar-weight denominators
``σ_i``, see Kopecz and Meister (2018), as first order approximations to estimate the error.

The scheme was introduced by Kopecz and Meister for conservative production-destruction systems.
For nonconservative production–destruction systems we use a straight forward extension
analogous to [`MPE`](@ref).

This modified Patankar-Runge-Kutta method requires the special structure of a
[`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Hans Burchard, Eric Deleersnijder, and Andreas Meister.
  "A high-order conservative Patankar-type discretisation for stiff systems of
  production-destruction equations."
  Applied Numerical Mathematics 47.1 (2003): 1-30.
  [DOI: 10.1016/S0168-9274(03)00101-6](https://doi.org/10.1016/S0168-9274(03)00101-6)
- Stefan Kopecz and Andreas Meister.
  "On order conditions for modified Patankar-Runge-Kutta schemes."
  Applied Numerical Mathematics 123 (2018): 159-179.
  [DOI: 10.1016/j.apnum.2017.09.004](https://doi.org/10.1016/j.apnum.2017.09.004)
- Thomas Izgin, Stefan Kopecz, and Andreas Meister.
  "On Lyapunov stability of positive and conservative time integrators and application
  to second order modified Patankar-Runge-Kutta schemes."
  ESAIM: Mathematical Modelling and Numerical Analysis 56.3 (2022): 1053-1080.
  [DOI: 10.1051/m2an/2022031](https://doi.org/10.1051/m2an/2022031)
- Davide Torlo, Philipp Öffner, and Hendrik Ranocha.
  "Issues with positivity-preserving Patankar-type schemes."
  Applied Numerical Mathematics 182 (2022): 117-147.
  [DOI: 10.1016/j.apnum.2022.07.014](https://doi.org/10.1016/j.apnum.2022.07.014)
"""
struct MPRK22{T, F, T2} <: OrdinaryDiffEqAdaptiveAlgorithm
    alpha::T
    linsolve::F
    small_constant_function::T2
end

function MPRK22(alpha; linsolve = LUFactorization(),
                small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPRK22{typeof(alpha), typeof(linsolve), typeof(small_constant_function)}(alpha,
                                                                                   linsolve,
                                                                                   small_constant_function)
    check_parameters(alg)
    return alg
end

alg_order(::MPRK22) = 2
isfsal(::MPRK22) = false

# The parameters of the methods are checked in their own type, independent of the
# type of the problem. Limits such as 1/3 are computed in this type as well, so that
# the values a user writes for them, e.g., `1 / 3`, are on the boundary.
function check_parameters(alg::MPRK22)
    (; alpha) = alg
    if !(alpha ≥ one(alpha) / 2)
        throw(ArgumentError("MPRK22 requires α ≥ 1/2."))
    end
    return nothing
end

function get_constant_parameters(alg::MPRK22, type)
    check_parameters(alg)

    a21 = convert(type, alg.alpha)
    b2 = 1 / (2 * a21)
    b1 = 1 - b2

    # This should never happen
    if !all((a21, b1, b2) .≥ 0)
        throw(ArgumentError("MPRK22 requires nonnegative RK coefficients."))
    end
    return a21, b1, b2
end

struct MPRK22ConstantCache{T} <: OrdinaryDiffEqConstantCache
    a21::T
    b1::T
    b2::T
    small_constant::T
end

# Out-of-place
function alg_cache(alg::MPRK22, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPRK22 can only be applied to production-destruction systems"))
    end

    T = primal_type(uEltypeNoUnits)
    a21, b1, b2 = get_constant_parameters(alg, T)
    MPRK22ConstantCache(a21, b1, b2,
                        alg.small_constant_function(T))
end

function initialize!(integrator, cache::MPRK22ConstantCache)
end

@muladd function perform_step!(integrator, cache::MPRK22ConstantCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; a21, b1, b2, small_constant) = cache

    # evaluate production matrix
    P, d = evaluate_pds(f, uprev, p, t)
    integrator.stats.nf += 1

    Ptmp, dtmp = lincomb(a21, P, d)

    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(uprev, small_constant)

    u, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                    dtmp)
    solved || return reject_step!(integrator)

    # compute Patankar weight denominator
    if isone(a21)
        σ = u
    else
        # σ = σ .* (u ./ σ) .^ (1 / a21) # generated Infs when solving brusselator
        σ = σ .^ (1 - 1 / a21) .* u .^ (1 / a21)
    end
    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(σ, small_constant)

    P2, d2 = evaluate_pds(f, u, p, t + a21 * dt)
    integrator.stats.nf += 1

    Ptmp, dtmp = lincomb(b1, P, d, b2, P2, d2)

    u, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                    dtmp)
    solved || return reject_step!(integrator)

    # If a21 = 1, then σ is the MPE approximation, i.e. suited for stiff problems.
    # Otherwise, this is not clear.
    tmp = u - σ
    atmp = calculate_residuals(tmp, uprev, u, integrator.opts.abstol,
                               integrator.opts.reltol, integrator.opts.internalnorm, t)
    set_error_estimate!(integrator, atmp, t)

    integrator.u = u
end

struct MPRK22Cache{uType, PType, dType, tabType, F} <: MPRKMutableCache
    tmp::uType
    P::PType
    P2::PType
    D::dType
    D2::dType
    σ::uType
    tab::tabType
    linsolve::F
end

get_tmp_cache(integrator, ::MPRK22, cache::OrdinaryDiffEqMutableCache) = (cache.σ,)

# In-place
function alg_cache(alg::MPRK22, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    a21, b1, b2 = get_constant_parameters(alg, T)
    tab = MPRK22ConstantCache(a21, b1, b2,
                              alg.small_constant_function(T))
    tmp = zero(u)
    P = p_prototype(u, f)
    # We use P2 to store the last evaluation of the PDS
    # as well as to store the system matrix of the linear system
    P2 = p_prototype(u, f)
    σ = zero(u)

    if f isa ConservativePDSFunction
        # The right hand side of the linear system is always uprev. But using
        # tmp instead of uprev for the rhs we allow `alias_b=true`. uprev must
        # not be altered, since it is needed to compute the adaptive time step
        # size.
        linprob = LinearProblem(P2, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPRK22Cache(tmp, P, P2, nothing, nothing, σ,
                    tab, #MPRK22ConstantCache
                    linsolve)
    elseif f isa PDSFunction
        linprob = LinearProblem(P2, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPRK22Cache(tmp, P, P2,
                    similar(u), # D
                    similar(u), # D2
                    σ,
                    tab, #MPRK22ConstantCache
                    linsolve)
    else
        throw(ArgumentError("MPRK22 can only be applied to production-destruction systems"))
    end
end

function initialize!(integrator, cache::MPRK22Cache)
end

@muladd function perform_step!(integrator, cache::MPRK22Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; tmp, P, P2, D, D2, σ, linsolve) = cache
    (; a21, b1, b2, small_constant) = cache.tab

    # We use P2 to store the last evaluation of the PDS
    # as well as to store the system matrix of the linear system

    # evaluate production/destruction terms
    evaluate_pds!(P, D, f, uprev, p, t)
    integrator.stats.nf += 1

    lincomb!(P2, a21, P)
    lincomb!(D2, a21, D)

    # avoid division by zero due to zero Patankar weights
    @.. broadcast=false σ=uprev + small_constant

    tmp .= uprev
    solved = basic_patankar_step!(u, tmp, P2, D2, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    if isone(a21)
        @.. broadcast=false σ=u + small_constant
    else
        @.. broadcast=false σ=σ^(1 - 1 / a21) * u^(1 / a21) + small_constant
    end

    # evaluate production/destruction terms
    evaluate_pds!(P2, D2, f, u, p, t + a21 * dt)
    integrator.stats.nf += 1

    lincomb!(P2, b1, P, b2, P2)
    lincomb!(D2, b1, D, b2, D2)

    tmp .= uprev
    solved = basic_patankar_step!(u, tmp, P2, D2, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    # Now σ stores the error estimate
    # If a21 = 1, then σ is the MPE approximation, i.e. suited for stiff problems.
    # Otherwise, this is not clear.
    @.. broadcast=false σ=u - σ

    # Now tmp stores error residuals
    calculate_residuals!(tmp, σ, uprev, u, integrator.opts.abstol,
                         integrator.opts.reltol, integrator.opts.internalnorm, t,
                         Serial())
    set_error_estimate!(integrator, tmp, t)
    return nothing
end

### MPRK43 #####################################################################################
"""
    MPRK43I(α, β; [linsolve = ..., small_constant = ...])

A family of third-order modified Patankar-Runge-Kutta schemes for
production-destruction systems. This family of methods is based on the
two-parameter family of third order explicit Runge--Kutta schemes.
Each member of this family is an adaptive, one-step method with four-stages which is
third-order accurate, unconditionally positivity-preserving, conservative and linearly
implicit. In this implementation the stage-values are conservative as well.
The parameters `α` and `β` must be chosen such that the Runge--Kutta coefficients are nonnegative,
see Kopecz and Meister (2018) for details.

These methods support adaptive time stepping, using the Patankar-weight denominators
``σ_i``, see Kopecz and Meister (2018), as second order approximations to estimate the error.

The scheme was introduced by Kopecz and Meister for conservative production-destruction systems.
For nonconservative production–destruction systems we use the straight forward extension
analogous to [`MPE`](@ref).

These modified Patankar-Runge-Kutta methods require the special structure of a
[`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

## References

- Stefan Kopecz and Andreas Meister.
  "Unconditionally positive and conservative third order modified Patankar–Runge–Kutta
   discretizations of production–destruction systems."
   BIT Numerical Mathematics 58 (2018): 691–728.
  [DOI: 10.1007/s10543-018-0705-1](https://doi.org/10.1007/s10543-018-0705-1)
"""
struct MPRK43I{T, F, T2} <: OrdinaryDiffEqAdaptiveAlgorithm
    alpha::T
    beta::T
    linsolve::F
    small_constant_function::T2
end

function MPRK43I(alpha, beta; linsolve = LUFactorization(),
                 small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alpha, beta = promote(alpha, beta)
    alg = MPRK43I{typeof(alpha), typeof(linsolve), typeof(small_constant_function)}(alpha,
                                                                                    beta,
                                                                                    linsolve,
                                                                                    small_constant_function)
    check_parameters(alg)
    return alg
end

alg_order(::MPRK43I) = 3
isfsal(::MPRK43I) = false

function check_parameters(alg::MPRK43I)
    (; alpha, beta) = alg
    # `3 * alpha == 2` holds for 2/3 rounded to the type of `alpha`.
    if !(alpha ≥ one(alpha) / 3 && 3 * alpha ≠ 2)
        throw(ArgumentError("MPRK43I requires α ≥ 1/3 and α ≠ 2/3."))
    end
    two_thirds = 2 * one(alpha) / 3
    if alpha < two_thirds
        if !(two_thirds ≤ beta ≤ 3 * alpha * (1 - alpha))
            throw(ArgumentError("For this choice of α MPRK43I requires 2/3 ≤ β ≤ 3α(1-α)."))
        end
    else
        # For α > 2/3, the lower bound of β is the larger one of 3α(1-α) and
        # (3α-2)/(6α-3). They coincide at the only real root α0 ≈ 0.8926 of
        # 18α³ - 27α² + 12α - 2, and 3α(1-α) is the larger one for α < α0.
        lb_1 = 3 * alpha * (1 - alpha)
        lb_2 = (3 * alpha - 2) / (6 * alpha - 3)
        if lb_1 ≥ lb_2
            if !(lb_1 ≤ beta ≤ two_thirds)
                throw(ArgumentError("For this choice of α MPRK43I requires 3α(1-α) ≤ β ≤ 2/3."))
            end
        else
            if !(lb_2 ≤ beta ≤ two_thirds)
                throw(ArgumentError("For this choice of α MPRK43I requires (3α-2)/(6α-3) ≤ β ≤ 2/3."))
            end
        end
    end
    return nothing
end

function get_constant_parameters(alg::MPRK43I, type)
    check_parameters(alg)
    alpha = convert(type, alg.alpha)
    beta = convert(type, alg.beta)

    a21 = alpha
    a31 = (3 * alpha * beta * (1 - alpha) - beta^2) /
          (alpha * (2 - 3 * alpha))
    a32 = (beta * (beta - alpha)) / (alpha * (2 - 3 * alpha))
    b1 = 1 + (2 - 3 * (alpha + beta)) / (6 * alpha * beta)
    b2 = (3 * beta - 2) / (6 * alpha * (beta - alpha))
    b3 = (2 - 3 * alpha) / (6 * beta * (beta - alpha))
    c2 = alpha
    c3 = beta

    beta2 = 1 / (2 * a21)
    beta1 = 1 - beta2

    q1 = 1 / (3 * a21 * (a31 + a32) * b3)
    q2 = 1 / a21

    #This should never happen
    if !all((a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2) .≥ 0)
        throw(ArgumentError("MPRK43I requires nonnegative RK coefficients."))
    end
    return a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2
end

"""
    MPRK43II(γ; [linsolve = ..., small_constant = ...])

A family of third-order modified Patankar-Runge-Kutta schemes for
production-destruction systems. This family of methods is based on the
one-parameter family of third order explicit Runge--Kutta schemes with
non-negative Runge--Kutta coefficients.
Each member of this family is an adaptive, one-step method with four stages which is
third-order accurate, unconditionally positivity-preserving, conservative and linearly
implicit. In this implementation the stage-values are conservative as well. The parameter `γ` must satisfy
`3/8 ≤ γ ≤ 3/4`.
Further details are given in Kopecz and Meister (2018).

This method supports adaptive time stepping, using the Patankar-weight denominators
``σ_i``, see Kopecz and Meister (2018), as second order approximations to estimate the error.

The scheme was introduced by Kopecz and Meister for conservative production-destruction systems.
For nonconservative production–destruction systems we use the straight forward extension
analogous to [`MPE`](@ref).

These modified Patankar-Runge-Kutta methods require the special structure of a
[`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. To display the default value for data type `type` evaluate
`MPRK43II(gamma).small_constant_function(type)`, where `type` can be, e.g.,
`Float64`.

## References

- Stefan Kopecz and Andreas Meister.
  "Unconditionally positive and conservative third order modified Patankar–Runge–Kutta
   discretizations of production–destruction systems."
   BIT Numerical Mathematics 58 (2018): 691–728.
  [DOI: 10.1007/s10543-018-0705-1](https://doi.org/10.1007/s10543-018-0705-1)
"""
struct MPRK43II{T, F, T2} <: OrdinaryDiffEqAdaptiveAlgorithm
    gamma::T
    linsolve::F
    small_constant_function::T2
end

function small_constant_function_MPRK43II(type)
    if type == Float64
        small_constant = 1e-50
    else
        small_constant = floatmin(type)
    end
    return small_constant
end

function MPRK43II(gamma; linsolve = LUFactorization(),
                  small_constant = small_constant_function_MPRK43II)
    if small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    alg = MPRK43II{typeof(gamma), typeof(linsolve), typeof(small_constant_function)}(gamma,
                                                                                     linsolve,
                                                                                     small_constant_function)
    check_parameters(alg)
    return alg
end

alg_order(::MPRK43II) = 3
isfsal(::MPRK43II) = false

function check_parameters(alg::MPRK43II)
    (; gamma) = alg
    if !(3 * one(gamma) / 8 ≤ gamma ≤ 3 * one(gamma) / 4)
        throw(ArgumentError("MPRK43II requires 3/8 ≤ γ ≤ 3/4."))
    end
    return nothing
end

function get_constant_parameters(alg::MPRK43II, type)
    check_parameters(alg)
    gamma = convert(type, alg.gamma)

    a21 = 2 * one(gamma) / 3
    a31 = a21 - 1 / (4 * gamma)
    a32 = 1 / (4 * gamma)
    b1 = one(gamma) / 4
    b2 = 3 * one(gamma) / 4 - gamma
    b3 = gamma
    c2 = a21
    c3 = a21

    beta2 = 1 / (2 * a21)
    beta1 = 1 - beta2

    q1 = 1 / (3 * a21 * (a31 + a32) * b3)
    q2 = 1 / a21

    #This should never happen
    if !all((a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2) .≥ 0)
        throw(ArgumentError("MPRK43II requires nonnegative RK coefficients."))
    end
    return a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2
end

struct MPRK43ConstantCache{T} <: OrdinaryDiffEqConstantCache
    a21::T
    a31::T
    a32::T
    b1::T
    b2::T
    b3::T
    c2::T
    c3::T
    beta1::T
    beta2::T
    q1::T
    q2::T
    small_constant::T
end

# Out-of-place
function alg_cache(alg::Union{MPRK43I, MPRK43II}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPRK43 can only be applied to production-destruction systems"))
    end
    T = primal_type(uEltypeNoUnits)
    a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2 = get_constant_parameters(alg,
                                                                                      T)
    MPRK43ConstantCache(a21, a31, a32, b1, b2, b3, c2, c3,
                        beta1, beta2, q1, q2,
                        alg.small_constant_function(T))
end

function initialize!(integrator, cache::MPRK43ConstantCache)
end

@muladd function perform_step!(integrator, cache::MPRK43ConstantCache, repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2, small_constant) = cache

    # evaluate production and destruction terms
    P, d = evaluate_pds(f, uprev, p, t)
    integrator.stats.nf += 1

    Ptmp, dtmp = lincomb(a21, P, d)

    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(uprev, small_constant)
    if !(q1 ≈ q2)
        σ0 = σ
    end

    u2, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                     dtmp)
    u = u2
    solved || return reject_step!(integrator)

    # compute Patankar weight denominator
    σ = σ .^ (1 - q1) .* u .^ q1
    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(σ, small_constant)

    P2, d2 = evaluate_pds(f, u, p, t + c2 * dt)
    integrator.stats.nf += 1

    Ptmp, dtmp = lincomb(a31, P, d, a32, P2, d2)

    u, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                    dtmp)
    solved || return reject_step!(integrator)

    # compute Patankar weight denominator
    if !(q1 ≈ q2)
        σ = σ0 .^ (1 - q2) .* u2 .^ q2
        # avoid division by zero due to zero Patankar weights
        σ = add_small_constant(σ, small_constant)
    end

    Ptmp, dtmp = lincomb(beta1, P, d, beta2, P2, d2)

    σ, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                    dtmp)
    solved || return reject_step!(integrator)
    # avoid division by zero due to zero Patankar weights
    σ = add_small_constant(σ, small_constant)

    P3, d3 = evaluate_pds(f, u, p, t + c3 * dt)
    integrator.stats.nf += 1

    Ptmp, dtmp = lincomb(b1, P, d, b2, P2, d2, b3, P3, d3)

    u, solved = basic_patankar_step(uprev, Ptmp, σ, dt, alg.linsolve, integrator.stats,
                                    dtmp)
    solved || return reject_step!(integrator)

    tmp = u - σ
    atmp = calculate_residuals(tmp, uprev, u, integrator.opts.abstol,
                               integrator.opts.reltol, integrator.opts.internalnorm, t)
    set_error_estimate!(integrator, atmp, t)

    integrator.u = u
end

struct MPRK43Cache{uType, PType, dType, tabType, F} <: MPRKMutableCache
    tmp::uType
    tmp2::uType
    P::PType
    P2::PType
    P3::PType
    D::dType
    D2::dType
    D3::dType
    σ::uType
    tab::tabType
    linsolve::F
end

function get_tmp_cache(integrator, ::Union{MPRK43I, MPRK43II},
                       cache::OrdinaryDiffEqMutableCache)
    (cache.σ,)
end

# In-place
function alg_cache(alg::Union{MPRK43I, MPRK43II}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    T = primal_type(uEltypeNoUnits)
    a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2 = get_constant_parameters(alg,
                                                                                      T)
    tab = MPRK43ConstantCache(a21, a31, a32, b1, b2, b3, c2, c3,
                              beta1, beta2, q1, q2,
                              alg.small_constant_function(T))
    tmp = zero(u)
    tmp2 = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    # We use P3 to store the last evaluation of the PDS
    # as well as to store the system matrix of the linear system
    P3 = p_prototype(u, f)
    σ = zero(u)

    if f isa ConservativePDSFunction
        # The right hand side of the linear system is always uprev. But using
        # tmp instead of uprev for the rhs we allow `alias_b=true`. uprev must
        # not be altered, since it is needed to compute the adaptive time step
        # size.
        linprob = LinearProblem(P3, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))
        MPRK43Cache(tmp, tmp2, P, P2, P3, nothing, nothing, nothing, σ, tab, linsolve)
    elseif f isa PDSFunction
        D = similar(u)
        D2 = similar(u)
        D3 = similar(u)

        linprob = LinearProblem(P3, _vec(tmp))
        linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                        alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                                 alias_b = true),
                        assumptions = LinearSolve.OperatorAssumptions(true))

        MPRK43Cache(tmp, tmp2, P, P2, P3, D, D2, D3, σ, tab, linsolve)
    else
        throw(ArgumentError("MPRK43 can only be applied to production-destruction systems"))
    end
end

function initialize!(integrator, cache::MPRK43Cache)
end

@muladd function perform_step!(integrator, cache::MPRK43Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; tmp, tmp2, P, P2, P3, D, D2, D3, σ, linsolve) = cache
    (; a21, a31, a32, b1, b2, b3, c2, c3, beta1, beta2, q1, q2, small_constant) = cache.tab

    # We use P3 to store the last evaluation of the PDS
    # as well as to store the system matrix of the linear system

    # evaluate production/destruction terms
    evaluate_pds!(P, D, f, uprev, p, t)
    integrator.stats.nf += 1

    lincomb!(P3, a21, P)
    lincomb!(D3, a21, D)

    # avoid division by zero due to zero Patankar weights
    @.. broadcast=false σ=uprev + small_constant

    tmp .= uprev
    solved = basic_patankar_step!(u, tmp, P3, D3, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    if !(q1 ≈ q2)
        tmp2 .= u #u2 in out-of-place version
    end

    @.. broadcast=false σ=σ^(1 - q1) * u^q1 + small_constant

    # evaluate production/destruction terms
    evaluate_pds!(P2, D2, f, u, p, t + c2 * dt)
    integrator.stats.nf += 1

    lincomb!(P3, a31, P, a32, P2)
    lincomb!(D3, a31, D, a32, D2)

    tmp .= uprev
    solved = basic_patankar_step!(u, tmp, P3, D3, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    if !(q1 ≈ q2)
        @.. broadcast=false σ=(uprev + small_constant)^(1 - q2) * tmp2^q2 + small_constant
    end

    lincomb!(P3, beta1, P, beta2, P2)
    lincomb!(D3, beta1, D, beta2, D2)

    tmp .= uprev
    solved = basic_patankar_step!(σ, tmp, P3, D3, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    # avoid division by zero due to zero Patankar weights
    @.. broadcast=false σ=σ + small_constant

    # evaluate production/destruction terms
    evaluate_pds!(P3, D3, f, u, p, t + c3 * dt)
    integrator.stats.nf += 1

    lincomb!(P3, b1, P, b2, P2, b3, P3)
    lincomb!(D3, b1, D, b2, D2, b3, D3)

    tmp .= uprev
    solved = basic_patankar_step!(u, tmp, P3, D3, σ, dt, linsolve, integrator.stats)
    solved || return reject_step!(integrator)

    # Now tmp stores the error estimate
    @.. broadcast=false tmp=u - σ

    # Now tmp2 stores error residuals
    calculate_residuals!(tmp2, tmp, uprev, u, integrator.opts.abstol,
                         integrator.opts.reltol, integrator.opts.internalnorm, t,
                         Serial())
    set_error_estimate!(integrator, tmp2, t)
    return nothing
end

########################################################################################

### MPRK104 ####################################################################################
"""
    MPRK104([linsolve = ..., small_constant = ...])

A fourth-order modified Patankar-Runge-Kutta scheme for production-destruction
systems, called MPRKord4 by Izgin, Ketcheson, and Meister (2025). This adaptive,
one-step method is fourth-order accurate, unconditionally positivity-preserving,
conservative, and linearly implicit. Each time step requires the solution of
ten linear systems and seven evaluations of the production-destruction system.
In this implementation the stage-values are conservative as well.

The scheme applies the modified Patankar trick to the classical fourth-order
Runge-Kutta method. The Patankar-weight denominators are computed with the
third-order scheme [`MPRK43I`](@ref)`(0.5, 0.75)` of Kopecz and Meister (2018):

- the denominators of the second and third stage are the embedded second-order
  approximation of `MPRK43I(0.5, 0.75)` with step size ``Δt/2``,
- the denominators of the fourth stage are the embedded second-order
  approximation of `MPRK43I(0.5, 0.75)` with step size ``Δt``,
- the denominators ``σ_i`` of the final stage are the third-order solution of
  `MPRK43I(0.5, 0.75)` with step size ``Δt``.

This method supports adaptive time stepping, using the Patankar-weight denominators
``σ_i`` as third-order approximations to estimate the error.

The scheme was introduced by Izgin, Ketcheson, and Meister for conservative
production-destruction systems. For nonconservative production–destruction systems
we use the straightforward extension analogous to [`MPE`](@ref).

This modified Patankar-Runge-Kutta method requires the special structure of a
[`PDSProblem`](@ref) or a [`ConservativePDSProblem`](@ref).

You can optionally choose the linear solver to be used by passing an
algorithm from [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl)
as keyword argument `linsolve`.
You can also choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin(T)`, where `T` is the floating-point type of the method's coefficients.

## References

- Thomas Izgin, David I. Ketcheson, and Andreas Meister.
  "Order conditions for Runge–Kutta-like methods with solution-dependent coefficients."
  Communications in Applied Mathematics and Computational Science 20.1 (2025): 29–66.
  [DOI: 10.2140/camcos.2025.20.29](https://doi.org/10.2140/camcos.2025.20.29)
  (see the [errata](https://www.davidketcheson.info/papers/izgin2025order/#errata)
  for a correction of condition (35b) required for fourth-order accuracy)
- Stefan Kopecz and Andreas Meister.
  "Unconditionally positive and conservative third order modified Patankar–Runge–Kutta
   discretizations of production–destruction systems."
   BIT Numerical Mathematics 58 (2018): 691–728.
  [DOI: 10.1007/s10543-018-0705-1](https://doi.org/10.1007/s10543-018-0705-1)
"""
struct MPRK104{F, T} <: OrdinaryDiffEqAdaptiveAlgorithm
    linsolve::F
    small_constant_function::T
end

function MPRK104(; linsolve = LUFactorization(), small_constant = nothing)
    if isnothing(small_constant)
        small_constant_function = floatmin
    elseif small_constant isa Number
        small_constant_function = Returns(small_constant)
    else # assume small_constant isa Function
        small_constant_function = small_constant
    end
    MPRK104(linsolve, small_constant_function)
end

alg_order(::MPRK104) = 4
isfsal(::MPRK104) = false

# Coefficients (suffix `_rk3`) of MPRK43I(1/2, 3/4) used for the Patankar-weight
# denominators: a21 = 1/2, a31 = 0, a32 = 3/4, b = (2/9, 1/3, 4/9), c2 = 1/2, c3 = 3/4.
# The embedded second-order scheme uses only the production and destruction
# terms of the second stage (β1 = 0, β2 = 1). The Patankar-weight denominators
# of the third stage and of the embedded scheme are (u^{(2)})^2 / u^n
# (q1 = q2 = 2 in the notation of `get_constant_parameters(::MPRK43I, type)`).
# The classical fourth-order Runge-Kutta method (suffix `_rk4`) is the base method:
# a21 = a32 = 1/2, a43 = 1, b = (1/6, 1/3, 1/3, 1/6), c2 = c3 = 1/2, c4 = 1.
struct MPRK104ConstantCache{T} <: OrdinaryDiffEqConstantCache
    a21_rk3::T
    a32_rk3::T
    b1_rk3::T
    b2_rk3::T
    b3_rk3::T
    c2_rk3::T
    c3_rk3::T
    a21_rk4::T
    a32_rk4::T
    a43_rk4::T
    b1_rk4::T
    b2_rk4::T
    b3_rk4::T
    b4_rk4::T
    c2_rk4::T
    c3_rk4::T
    c4_rk4::T
    small_constant::T
end

function MPRK104ConstantCache(::Type{T}, small_constant) where {T}
    # The auxiliary denominators (v / σ0) * v require σ0 ≥ floatmin, see
    # `mprk104_auxiliary_column`. The check follows the conversion, which can
    # round a small value to zero.
    c = convert(T, small_constant)
    c >= floatmin(T) ||
        throw(ArgumentError("MPRK104 requires small_constant ≥ floatmin($T) = $(floatmin(T)), but small_constant = $small_constant is $c after conversion to $T"))
    a21_rk3 = one(T) / 2
    a32_rk3 = 3 * one(T) / 4
    b1_rk3 = 2 * one(T) / 9
    b2_rk3 = one(T) / 3
    b3_rk3 = 4 * one(T) / 9
    c2_rk3 = a21_rk3
    c3_rk3 = a32_rk3
    a21_rk4 = one(T) / 2
    a32_rk4 = one(T) / 2
    a43_rk4 = one(T)
    b1_rk4 = one(T) / 6
    b2_rk4 = one(T) / 3
    b3_rk4 = one(T) / 3
    b4_rk4 = one(T) / 6
    c2_rk4 = a21_rk4
    c3_rk4 = a32_rk4
    c4_rk4 = a43_rk4
    return MPRK104ConstantCache{T}(a21_rk3, a32_rk3, b1_rk3, b2_rk3, b3_rk3, c2_rk3, c3_rk3,
                                   a21_rk4, a32_rk4, a43_rk4,
                                   b1_rk4, b2_rk4, b3_rk4, b4_rk4,
                                   c2_rk4, c3_rk4, c4_rk4, c)
end

# For σ0 >= floatmin, (v / σ0) * v avoids an unnecessary overflow or underflow
# from squaring v first. For numbers with partials the derivative of the
# denominator itself may overflow, even if its value is finite. For large
# denominators, scale the entire matrix column by oneunit(v) / (v^2 / σ0 + c).
# With r = σ0 / v, its reciprocal denominator is r / (v + c * r).
@muladd @inline function mprk104_auxiliary_column(v, σ0, c)
    value_v = SciMLBase.value(v)
    if (value_v / SciMLBase.value(σ0)) * value_v > oneunit(value_v)
        r = σ0 / v
        return oneunit(v), r / ((v + c * r) / oneunit(v))
    else
        # Dividing by sqrt(σ0) also limits the derivative of the quotient at v = 0.
        q = v / sqrt(σ0)
        return q * q + c, one(v)
    end
end

@muladd @inline function mprk104_auxiliary_denominators(v, σ0, c)
    if has_partials(eltype(v))
        columns = map((vj, σ0j) -> mprk104_auxiliary_column(vj, σ0j, c), v, σ0)
        return first.(columns), last.(columns)
    else
        return (@. (v / σ0) * v + c), nothing
    end
end

@muladd @inline function mprk104_auxiliary_denominators!(σ, ::Nothing, v, σ0, c)
    @.. broadcast=false σ=(v / σ0) * v + c
    return nothing
end

function mprk104_auxiliary_denominators!(σ, scales, v, σ0, c)
    for j in eachindex(σ, scales, v, σ0)
        σ[j], scales[j] = mprk104_auxiliary_column(v[j], σ0[j], c)
    end
    return nothing
end

# Out-of-place
function alg_cache(alg::MPRK104, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPRK104 can only be applied to production-destruction systems"))
    end
    T = primal_type(uEltypeNoUnits)
    MPRK104ConstantCache(T, alg.small_constant_function(T))
end

function initialize!(integrator, cache::MPRK104ConstantCache)
end

@muladd function perform_step!(integrator, cache::MPRK104ConstantCache,
                               repeat_step = false)
    (; alg, t, dt, uprev, f, p) = integrator
    (; a21_rk3, a32_rk3, b1_rk3, b2_rk3, b3_rk3, c2_rk3, c3_rk3, small_constant) = cache
    (; a21_rk4, a32_rk4, a43_rk4, b1_rk4, b2_rk4, b3_rk4, b4_rk4, c2_rk4, c3_rk4, c4_rk4) = cache
    (; linsolve) = alg
    (; stats) = integrator

    # evaluate production and destruction terms
    P, d = evaluate_pds(f, uprev, p, t)
    stats.nf += 1

    # avoid division by zero due to zero Patankar weights
    σ0 = add_small_constant(uprev, small_constant)

    # Patankar-weight denominators of the second and third stage: embedded
    # second-order approximation of MPRK43I(1/2, 3/4) with step size dt / 2
    dt_half = dt / 2
    P21, d21 = lincomb(a21_rk3, P, d)
    v, solved = basic_patankar_step(uprev, P21, σ0, dt_half, linsolve, stats, d21)
    solved || return reject_step!(integrator)

    σ, scales = mprk104_auxiliary_denominators(v, σ0, small_constant)

    Pv, dv = evaluate_pds(f, v, p, t + c2_rk3 * dt_half)
    stats.nf += 1

    ρ23, solved = basic_patankar_step(uprev, Pv, σ, dt_half, linsolve, stats, dv, Pv,
                                      scales)
    solved || return reject_step!(integrator)
    ρ23 = add_small_constant(ρ23, small_constant)

    # MPRK43I(1/2, 3/4) with step size dt
    v, solved = basic_patankar_step(uprev, P21, σ0, dt, linsolve, stats, d21)
    solved || return reject_step!(integrator)

    σ, scales = mprk104_auxiliary_denominators(v, σ0, small_constant)

    Pv, dv = evaluate_pds(f, v, p, t + c2_rk3 * dt)
    stats.nf += 1

    # Patankar-weight denominators of the fourth stage: embedded second-order
    # approximation of MPRK43I(1/2, 3/4) with step size dt
    ρ4, solved = basic_patankar_step(uprev, Pv, σ, dt, linsolve, stats, dv, Pv, scales)
    solved || return reject_step!(integrator)
    ρ4 = add_small_constant(ρ4, small_constant)

    Ptmp, dtmp = lincomb(a32_rk3, Pv, dv)
    v, solved = basic_patankar_step(uprev, Ptmp, σ, dt, linsolve, stats, dtmp, Ptmp,
                                    scales)
    solved || return reject_step!(integrator)

    P3, d3 = evaluate_pds(f, v, p, t + c3_rk3 * dt)
    stats.nf += 1

    # Patankar-weight denominators of the final stage: third-order approximation
    # of MPRK43I(1/2, 3/4) with step size dt
    Ptmp, dtmp = lincomb(b1_rk3, P, d, b2_rk3, Pv, dv, b3_rk3, P3, d3)
    σ, solved = basic_patankar_step(uprev, Ptmp, ρ4, dt, linsolve, stats, dtmp)
    solved || return reject_step!(integrator)
    σ = add_small_constant(σ, small_constant)

    # modified Patankar version of the classical fourth-order Runge-Kutta method
    Ptmp, dtmp = lincomb(a21_rk4, P, d)
    u, solved = basic_patankar_step(uprev, Ptmp, ρ23, dt, linsolve, stats, dtmp)
    solved || return reject_step!(integrator)

    P2, d2 = evaluate_pds(f, u, p, t + c2_rk4 * dt)
    stats.nf += 1

    Ptmp, dtmp = lincomb(a32_rk4, P2, d2)
    u, solved = basic_patankar_step(uprev, Ptmp, ρ23, dt, linsolve, stats, dtmp)
    solved || return reject_step!(integrator)

    P3, d3 = evaluate_pds(f, u, p, t + c3_rk4 * dt)
    stats.nf += 1

    Ptmp, dtmp = lincomb(a43_rk4, P3, d3)
    u, solved = basic_patankar_step(uprev, Ptmp, ρ4, dt, linsolve, stats, dtmp)
    solved || return reject_step!(integrator)

    P4, d4 = evaluate_pds(f, u, p, t + c4_rk4 * dt)
    stats.nf += 1

    Ptmp, dtmp = lincomb(b1_rk4, P, d, b2_rk4, P2, d2, b3_rk4, P3, d3, b4_rk4, P4, d4)
    u, solved = basic_patankar_step(uprev, Ptmp, σ, dt, linsolve, stats, dtmp)
    solved || return reject_step!(integrator)

    tmp = u - σ
    atmp = calculate_residuals(tmp, uprev, u, integrator.opts.abstol,
                               integrator.opts.reltol, integrator.opts.internalnorm, t)
    set_error_estimate!(integrator, atmp, t)

    integrator.u = u
end

struct MPRK104Cache{uType, PType, dType, scaleType, tabType, F} <: MPRKMutableCache
    tmp::uType
    P::PType
    P2::PType
    P3::PType
    Pm::PType
    D::dType
    D2::dType
    D3::dType
    Dm::dType
    ρ23::uType
    ρ4::uType
    σ::uType
    scales::scaleType
    tab::tabType
    linsolve::F
end

get_tmp_cache(integrator, ::MPRK104, cache::OrdinaryDiffEqMutableCache) = (cache.σ,)

# In-place
function alg_cache(alg::MPRK104, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if !(f isa PDSFunction || f isa ConservativePDSFunction)
        throw(ArgumentError("MPRK104 can only be applied to production-destruction systems"))
    end
    T = primal_type(uEltypeNoUnits)
    tab = MPRK104ConstantCache(T, alg.small_constant_function(T))
    tmp = zero(u)
    P = p_prototype(u, f)
    P2 = p_prototype(u, f)
    P3 = p_prototype(u, f)
    # We use Pm to store evaluations of the PDS that are needed only once
    # as well as to store the system matrix of the linear system
    Pm = p_prototype(u, f)
    ρ23 = zero(u)
    ρ4 = zero(u)
    σ = zero(u)
    scales = has_partials(eltype(u)) ? map(one, u) : nothing

    # Use tmp as the aliased RHS buffer. Each Patankar solve copies uprev
    # into this buffer before assembling the system.
    linprob = LinearProblem(Pm, _vec(tmp))
    linsolve = init(linprob, linsolve_algorithm(alg.linsolve, linprob.A),
                    alias = LinearSolve.LinearAliasSpecifier(; alias_A = true,
                                                             alias_b = true),
                    assumptions = LinearSolve.OperatorAssumptions(true))

    if f isa ConservativePDSFunction
        MPRK104Cache(tmp, P, P2, P3, Pm, nothing, nothing, nothing, nothing,
                     ρ23, ρ4, σ, scales, tab, linsolve)
    else
        MPRK104Cache(tmp, P, P2, P3, Pm, similar(u), similar(u), similar(u), similar(u),
                     ρ23, ρ4, σ, scales, tab, linsolve)
    end
end

function initialize!(integrator, cache::MPRK104Cache)
end

@muladd function perform_step!(integrator, cache::MPRK104Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; tmp, P, P2, P3, Pm, D, D2, D3, Dm, ρ23, ρ4, σ, scales, linsolve) = cache
    (; a21_rk3, a32_rk3, b1_rk3, b2_rk3, b3_rk3, c2_rk3, c3_rk3, small_constant) = cache.tab
    (; a21_rk4, a32_rk4, a43_rk4, b1_rk4, b2_rk4, b3_rk4, b4_rk4, c2_rk4, c3_rk4, c4_rk4) = cache.tab
    (; stats) = integrator
    T = typeof(small_constant)

    # We use Pm to store evaluations of the PDS that are needed only once
    # as well as to store the system matrix of the linear system.
    # We use u to store the stages.

    # evaluate production/destruction terms
    evaluate_pds!(P, D, f, uprev, p, t)
    stats.nf += 1

    # Patankar-weight denominators of the second and third stage: embedded
    # second-order approximation of MPRK43I(1/2, 3/4) with step size dt / 2
    dt_half = dt / 2
    lincomb!(Pm, a21_rk3, P)
    lincomb!(Dm, a21_rk3, D)

    # avoid division by zero due to zero Patankar weights
    @.. broadcast=false σ=uprev + small_constant

    solved = basic_patankar_step!(u, uprev, Pm, Dm, σ, dt_half, linsolve, stats)
    solved || return reject_step!(integrator)

    mprk104_auxiliary_denominators!(ρ23, scales, u, σ, small_constant)

    evaluate_pds!(Pm, Dm, f, u, p, t + c2_rk3 * dt_half)
    stats.nf += 1

    solved = basic_patankar_step!(ρ23, uprev, Pm, Dm, ρ23, dt_half, linsolve, stats,
                                  scales)
    solved || return reject_step!(integrator)
    @.. broadcast=false ρ23=ρ23 + small_constant

    # MPRK43I(1/2, 3/4) with step size dt
    lincomb!(Pm, a21_rk3, P)
    lincomb!(Dm, a21_rk3, D)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, σ, dt, linsolve, stats)
    solved || return reject_step!(integrator)

    mprk104_auxiliary_denominators!(ρ4, scales, u, σ, small_constant)

    evaluate_pds!(P2, D2, f, u, p, t + c2_rk3 * dt)
    stats.nf += 1

    lincomb!(Pm, a32_rk3, P2)
    lincomb!(Dm, a32_rk3, D2)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, ρ4, dt, linsolve, stats, scales)
    solved || return reject_step!(integrator)

    # Patankar-weight denominators of the fourth stage: embedded second-order
    # approximation of MPRK43I(1/2, 3/4) with step size dt
    lincomb!(Pm, one(T), P2)
    lincomb!(Dm, one(T), D2)

    solved = basic_patankar_step!(ρ4, uprev, Pm, Dm, ρ4, dt, linsolve, stats, scales)
    solved || return reject_step!(integrator)
    @.. broadcast=false ρ4=ρ4 + small_constant

    evaluate_pds!(Pm, Dm, f, u, p, t + c3_rk3 * dt)
    stats.nf += 1

    # Patankar-weight denominators of the final stage: third-order approximation
    # of MPRK43I(1/2, 3/4) with step size dt
    lincomb!(Pm, b1_rk3, P, b2_rk3, P2, b3_rk3, Pm)
    lincomb!(Dm, b1_rk3, D, b2_rk3, D2, b3_rk3, Dm)

    solved = basic_patankar_step!(σ, uprev, Pm, Dm, ρ4, dt, linsolve, stats)
    solved || return reject_step!(integrator)
    @.. broadcast=false σ=σ + small_constant

    # modified Patankar version of the classical fourth-order Runge-Kutta method
    lincomb!(Pm, a21_rk4, P)
    lincomb!(Dm, a21_rk4, D)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, ρ23, dt, linsolve, stats)
    solved || return reject_step!(integrator)

    evaluate_pds!(P2, D2, f, u, p, t + c2_rk4 * dt)
    stats.nf += 1

    lincomb!(Pm, a32_rk4, P2)
    lincomb!(Dm, a32_rk4, D2)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, ρ23, dt, linsolve, stats)
    solved || return reject_step!(integrator)

    evaluate_pds!(P3, D3, f, u, p, t + c3_rk4 * dt)
    stats.nf += 1

    lincomb!(Pm, a43_rk4, P3)
    lincomb!(Dm, a43_rk4, D3)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, ρ4, dt, linsolve, stats)
    solved || return reject_step!(integrator)

    evaluate_pds!(Pm, Dm, f, u, p, t + c4_rk4 * dt)
    stats.nf += 1

    lincomb!(Pm, b1_rk4, P, b2_rk4, P2, b3_rk4, P3, b4_rk4, Pm)
    lincomb!(Dm, b1_rk4, D, b2_rk4, D2, b3_rk4, D3, b4_rk4, Dm)

    solved = basic_patankar_step!(u, uprev, Pm, Dm, σ, dt, linsolve, stats)
    solved || return reject_step!(integrator)

    # Now tmp stores the error estimate and then the error residuals
    @.. broadcast=false tmp=u - σ
    calculate_residuals!(tmp, tmp, uprev, u, integrator.opts.abstol,
                         integrator.opts.reltol, integrator.opts.internalnorm, t,
                         Serial())
    set_error_estimate!(integrator, tmp, t)
    return nothing
end
