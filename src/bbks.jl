# BBKS schemes: explicit Runge-Kutta schemes in which the increment of each stage is
# multiplied by a scalar weight. They only use evaluations of the right-hand side `f`
# and can thus be applied to any positive `ODEProblem`.

### Scalar nonlinear equation #################################################################
# Each stage of a BBKS scheme has the form
#
#   v = uprev + dt * k * c,   c = (prod_{i in M} v[i] / σ[i])^r,   M = {i : k[i] < 0},
#
# with r = 1 for the BBKS and r = 1 / |M| for the mBBKS schemes. Set
# b[i] = -dt * k[i] / uprev[i] > 0 for i in M and bmax = maximum(b). Then, v > 0 is
# equivalent to 0 < c < 1 / bmax, and we use the unknown s defined by
#
#   c = 1 / w,   w = bmax + exp(s),
#
# so that every real s yields a positive v. Since v[i] = uprev[i] * (w - b[i]) / w for
# i in M, taking logarithms of the equation for c yields H(s) = 0 with
#
#   H(s) = L + sum_{i in M} log(w - b[i])            (mBBKS)
#   H(s) = L + sum_{i in M} log((w - b[i]) / w) + log(w)   (BBKS)
#
# and L = sum_{i in M} log(uprev[i] / σ[i]). In both cases, 1 <= H'(s) <= |M|. Hence, the
# root is unique and lies between s and s - H(s) for each s, which we use to safeguard
# Newton's method by bisection. Moreover, |H''(s)| <= H'(s). Newton's method for p = prod(v[i] / uprev[i]) starting at
# p = 0, see Ávila, Kopecz, and Meister (2020), does not work for r < 1, since the
# derivative is infinite at p = 0.
# As the linear invariants are preserved for every c and v is positive for every s, both
# properties do not depend on the accuracy of the computed root.

# log(exp(s) + Δ) for Δ >= 0 and its derivative with respect to s without overflow
@inline function log_exp_plus(s, Δ)
    if s > 0 || iszero(SciMLBase.value(Δ))
        e = exp(-s)
        isfinite(e) || return s + zero(Δ), one(s) + zero(Δ)
        return s + log1p(Δ * e), inv(1 + Δ * e)
    else
        d = exp(s)
        return log(d + Δ), d / (d + Δ)
    end
end

# b[i] for i in M. `T` is the unitless element type of `uprev`.
@inline function bbks_rate(::Type{T}, ki, ui, dt, small_constant) where {T}
    return convert(T, -dt * ki / (ui + small_constant * oneunit(ui)))
end

# H(s) and H'(s).
# `val` is either `identity` or `SciMLBase.value`.
@inline function bbks_residual(s, val::F, T, k, uprev, dt, small_constant, bmax, L,
                               modified) where {F}
    logw, dlogw = log_exp_plus(s, val(bmax))
    H = modified ? val(L) + zero(logw) : val(L) + logw
    dH = modified ? zero(dlogw) : dlogw
    for i in eachindex(uprev)
        k[i] < zero(k[i]) || continue
        b = val(bbks_rate(T, k[i], uprev[i], dt, small_constant))
        l, dl = log_exp_plus(s, val(bmax) - b)
        if !modified
            l -= logw
            dl -= dlogw
        end
        H += l
        dH += dl
    end
    return H, dH
end

# Compute the weight of the increment `dt * k`. The Patankar weight denominators are
# σ[i] = uprev[i]^(1 - θ) * y[i]^θ; `y = nothing` means σ = uprev. Returns `bmax`,
# `d = exp(s)`, and whether all entries of `k` are finite.
function bbks_weight(k, uprev, y, θ, dt, small_constant, modified)
    T = typeof(one(eltype(uprev)))
    bmax = zero(T)
    L = zero(T)
    M_is_empty = true
    for i in eachindex(uprev)
        isfinite(k[i]) || return bmax, one(T), false
        k[i] < zero(k[i]) || continue
        M_is_empty = false
        bmax = max(bmax, bbks_rate(T, k[i], uprev[i], dt, small_constant))
        if !isnothing(y)
            ε = small_constant * oneunit(uprev[i])
            L += θ * log((uprev[i] + ε) / (y[i] + ε))
        end
    end
    # without decreasing components, bmax = 0 and d = 1 yield the weight 1
    M_is_empty && return bmax, one(T), true
    # The weight is below the smallest positive number, see `bbks_update`.
    isfinite(bmax) || return bmax, one(T), true
    isfinite(L) || return bmax, one(T), false

    s = bbks_root(k, uprev, dt, small_constant, bmax, L, modified)
    if s isa T
        return bmax, exp(s), true
    end
    # For dual numbers, the iteration above uses only the values. Each of the following
    # Newton steps doubles the order up to which derivatives are correct.
    sT = convert(T, s)
    for _ in 1:2
        H, dH = bbks_residual(sT, identity, T, k, uprev, dt, small_constant, bmax, L,
                              modified)
        sT -= H / dH
    end
    return bmax, exp(sT), true
end

# Newton's method for H(s) = 0 safeguarded by bisection
function bbks_root(k, uprev, dt, small_constant, bmax, L, modified)
    T = typeof(bmax)
    val = SciMLBase.value
    # -L is a lower bound of the root for the BBKS schemes and -L / |M| is an upper bound
    # for the mBBKS schemes. They are exact if M has only one element. For the mBBKS
    # schemes, H is convex, so that Newton's method converges monotonically.
    s = -val(L)
    if modified
        s /= count(ki -> ki < zero(ki), k)
    end
    lower = oftype(s, -Inf)
    upper = oftype(s, Inf)
    step_old = zero(s)
    for iter in 1:100
        H, dH = bbks_residual(s, val, T, k, uprev, dt, small_constant, bmax, L, modified)
        # H' >= 1 implies that the root is between s and s - H
        if H > 0
            upper = s
            lower = max(lower, s - H)
        else
            lower = s
            upper = min(upper, s - H)
        end
        step = -H / dH
        s_new = s + step
        # Since |H''| <= H', the error of s_new is about step^2 / 2 or less.
        step^2 <= eps(typeof(s)) && return s_new
        # Use bisection if Newton's method oscillates without converging fast. The limit of
        # the number of iterations is only a safeguard.
        oscillates = step * step_old < 0 && 2 * abs(step) > abs(step_old)
        if !(lower <= s_new <= upper) || oscillates || iter > 30
            s_new = lower + (upper - lower) / 2
        end
        step_old = s_new - s
        s = s_new
    end
    return s
end

# One component of v = uprev + dt * k * c with c = 1 / (bmax + d). For decreasing
# components, the form used here cannot become negative by rounding errors.
@inline function bbks_update(ui, ki, dt, small_constant, bmax::T, d::T) where {T}
    w = bmax + d
    isfinite(w) || return ui + zero(dt * ki) # c = 0
    if ki < zero(ki)
        b = bbks_rate(T, ki, ui, dt, small_constant)
        return ui * (((bmax - b) + d) / w)
    else
        return ui + dt * ki / w
    end
end

# One stage of a BBKS scheme. The second return value is `false` if non-finite values
# occurred, in which case the step has to be rejected.
@inline function bbks_stage(uprev, k, y, θ, dt, small_constant, modified)
    bmax, d, success = bbks_weight(k, uprev, y, θ, dt, small_constant, modified)
    success || return uprev, false
    v = map((ui, ki) -> bbks_update(ui, ki, dt, small_constant, bmax, d), uprev, k)
    return v, all(isfinite, v)
end

# `y` may be the same array as `v`
@inline function bbks_stage!(v, uprev, k, y, θ, dt, small_constant, modified)
    bmax, d, success = bbks_weight(k, uprev, y, θ, dt, small_constant, modified)
    success || return false
    for i in eachindex(v, uprev, k)
        v[i] = bbks_update(uprev[i], k[i], dt, small_constant, bmax, d)
    end
    return all(isfinite, v)
end

function bbks_small_constant_function(small_constant)
    isnothing(small_constant) && return floatmin
    small_constant isa Number && return Returns(small_constant)
    return small_constant # assume small_constant isa Function
end

### BBKS1, mBBKS1 #############################################################################
"""
    BBKS1([small_constant = ...])

The first-order BBKS scheme of Bruggeman et al. (2007) for positive systems of ordinary
differential equations ``\\mathbf u'=\\mathbf f(t,\\mathbf u)``, given by

``\\mathbf u^{n+1} = \\mathbf u^n + Δt \\mathbf f(t^n,\\mathbf u^n)\\prod_{j∈J^n}\\frac{u_j^{n+1}}{u_j^n}, \\quad J^n=\\{j : f_j(t^n,\\mathbf u^n)<0\\}.``

The scheme is unconditionally positivity-preserving and preserves all linear invariants,
since the increment of the explicit Euler method is multiplied by a scalar. This scalar is
the solution of a scalar nonlinear equation, which is solved by a safeguarded Newton method.

In contrast to modified Patankar-Runge-Kutta schemes such as [`MPE`](@ref), the scheme does not
require a production-destruction system, but can be applied to every `ODEProblem` with
positive solution. [`PDSProblem`](@ref)s and [`ConservativePDSProblem`](@ref)s are supported as well.

Since the fastest decreasing component reduces the increments of all components, the scheme is
not suited for stiff problems. The product gets smaller with an increasing number of
decreasing components; see [`mBBKS1`](@ref) for a variant without this drawback.

You can choose the parameter `small_constant` which is added to all Patankar-weight denominators
to avoid divisions by zero. You can pass a value explicitly, otherwise `small_constant` is set to
`floatmin` of the floating point type used.

The current implementation only supports fixed time steps.

## References

- Jorn Bruggeman, Hans Burchard, Bob W. Kooi, and Ben Sommeijer.
  "A second-order, unconditionally positive, mass-conserving integration scheme for
  biochemical systems."
  Applied Numerical Mathematics 57.1 (2007): 36-58.
  [DOI: 10.1016/j.apnum.2005.12.001](https://doi.org/10.1016/j.apnum.2005.12.001)
- Andrés I. Ávila, Stefan Kopecz, and Andreas Meister.
  "A comprehensive theory on generalized BBKS schemes."
  Applied Numerical Mathematics 157 (2020): 19-37.
  [DOI: 10.1016/j.apnum.2020.05.027](https://doi.org/10.1016/j.apnum.2020.05.027)
"""
struct BBKS1{T} <: OrdinaryDiffEqAlgorithm
    small_constant_function::T
end

function BBKS1(; small_constant = nothing)
    BBKS1(bbks_small_constant_function(small_constant))
end

"""
    mBBKS1([small_constant = ...])

The first-order modified BBKS scheme of Broekhuizen et al. (2008) for positive systems of
ordinary differential equations ``\\mathbf u'=\\mathbf f(t,\\mathbf u)``, given by

``\\mathbf u^{n+1} = \\mathbf u^n + Δt \\mathbf f(t^n,\\mathbf u^n)\\biggl(\\prod_{j∈J^n}\\frac{u_j^{n+1}}{u_j^n}\\biggr)^{1/|J^n|}, \\quad J^n=\\{j : f_j(t^n,\\mathbf u^n)<0\\}.``

It differs from [`BBKS1`](@ref) in the exponent ``1/|J^n|``, which makes the scalar weight
independent of the number of identical subsystems. See [`BBKS1`](@ref) for the
properties of the scheme and the parameter `small_constant`.

The current implementation only supports fixed time steps.

## References

- Niall Broekhuizen, Graham J. Rickard, Jorn Bruggeman, and Andreas Meister.
  "An improved and generalized second order, unconditionally positive, mass conserving
  integration scheme for biochemical systems."
  Applied Numerical Mathematics 58.3 (2008): 319-340.
  [DOI: 10.1016/j.apnum.2006.12.002](https://doi.org/10.1016/j.apnum.2006.12.002)
- Andrés I. Ávila, Stefan Kopecz, and Andreas Meister.
  "A comprehensive theory on generalized BBKS schemes."
  Applied Numerical Mathematics 157 (2020): 19-37.
  [DOI: 10.1016/j.apnum.2020.05.027](https://doi.org/10.1016/j.apnum.2020.05.027)
"""
struct mBBKS1{T} <: OrdinaryDiffEqAlgorithm
    small_constant_function::T
end

function mBBKS1(; small_constant = nothing)
    mBBKS1(bbks_small_constant_function(small_constant))
end

alg_order(::Union{BBKS1, mBBKS1}) = 1
isfsal(::Union{BBKS1, mBBKS1}) = false

struct BBKS1ConstantCache{T} <: OrdinaryDiffEqConstantCache
    small_constant::T
    modified::Bool
end

function BBKS1ConstantCache(alg::Union{BBKS1, mBBKS1}, T)
    BBKS1ConstantCache(convert(T, alg.small_constant_function(T)), alg isa mBBKS1)
end

struct BBKS1Cache{uType, rateType, tabType} <: MPRKMutableCache
    k::rateType
    tmp::uType
    tab::tabType
end

get_tmp_cache(integrator, ::Union{BBKS1, mBBKS1}, cache::BBKS1Cache) = (cache.tmp,)

# Out-of-place
function alg_cache(alg::Union{BBKS1, mBBKS1}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return BBKS1ConstantCache(alg, primal_type(uEltypeNoUnits))
end

# In-place
function alg_cache(alg::Union{BBKS1, mBBKS1}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tab = BBKS1ConstantCache(alg, primal_type(uEltypeNoUnits))
    return BBKS1Cache(zero(rate_prototype), zero(u), tab)
end

function initialize!(integrator, cache::Union{BBKS1ConstantCache, BBKS1Cache})
end

function perform_step!(integrator, cache::BBKS1ConstantCache, repeat_step = false)
    (; t, dt, uprev, f, p) = integrator
    (; small_constant, modified) = cache

    k = f(uprev, p, t)
    integrator.stats.nf += 1

    u, success = bbks_stage(uprev, k, nothing, 1, dt, small_constant, modified)
    success || return reject_step!(integrator)

    integrator.u = u
    return nothing
end

function perform_step!(integrator, cache::BBKS1Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; k) = cache
    (; small_constant, modified) = cache.tab

    f(k, uprev, p, t)
    integrator.stats.nf += 1

    success = bbks_stage!(u, uprev, k, nothing, 1, dt, small_constant, modified)
    success || return reject_step!(integrator)
    return nothing
end

### BBKS2, mBBKS2 #############################################################################
"""
    BBKS2(α; [small_constant = ...])

A family of second-order BBKS schemes for positive systems of ordinary differential equations
``\\mathbf u'=\\mathbf f(t,\\mathbf u)``, based on the explicit two-stage Runge-Kutta schemes of
second order with parameter `α ≥ 1/2`. `BBKS2(1.0)` is the scheme of Bruggeman et al. (2007), which
is based on Heun's method; the generalization to other values of `α` was introduced by Ávila,
Kopecz, and Meister (2020). The schemes are given by

```math
\\begin{aligned}
\\mathbf u^{(2)} &= \\mathbf u^n + αΔt \\mathbf f(t^n,\\mathbf u^n)\\prod_{j∈J^n}\\frac{u_j^{(2)}}{u_j^n},\\\\
\\mathbf u^{n+1} &= \\mathbf u^n + Δt \\biggl(\\Bigl(1-\\frac{1}{2α}\\Bigr)\\mathbf f(t^n,\\mathbf u^n)+\\frac{1}{2α}\\mathbf f(t^n+αΔt,\\mathbf u^{(2)})\\biggr)\\prod_{m∈M^n}\\frac{u_m^{n+1}}{σ_m},\\quad
σ_m = (u_m^n)^{1-1/α}(u_m^{(2)})^{1/α},
\\end{aligned}
```

where ``J^n`` and ``M^n`` contain the indices of the negative components of the increments of the
respective stage.

Each scheme is unconditionally positivity-preserving and preserves all linear invariants.
See [`BBKS1`](@ref) for further properties, the supported problem types, and the parameter
`small_constant`. As [`BBKS1`](@ref), the schemes are not suited for stiff problems. See
[`mBBKS2`](@ref) for a variant that is often more accurate if several components decrease.

This method supports adaptive time stepping, using the Patankar-weight denominators ``σ_i``
as first order approximations to estimate the error, as in [`MPRK22`](@ref).

If a component of the initial value is zero, its increment in the second stage can be negative for
large time steps. The positivity then enforces an increment of nearly zero for all components.
With adaptive time stepping, such steps are rejected by the error control in general.

## References

- Jorn Bruggeman, Hans Burchard, Bob W. Kooi, and Ben Sommeijer.
  "A second-order, unconditionally positive, mass-conserving integration scheme for
  biochemical systems."
  Applied Numerical Mathematics 57.1 (2007): 36-58.
  [DOI: 10.1016/j.apnum.2005.12.001](https://doi.org/10.1016/j.apnum.2005.12.001)
- Andrés I. Ávila, Stefan Kopecz, and Andreas Meister.
  "A comprehensive theory on generalized BBKS schemes."
  Applied Numerical Mathematics 157 (2020): 19-37.
  [DOI: 10.1016/j.apnum.2020.05.027](https://doi.org/10.1016/j.apnum.2020.05.027)
"""
struct BBKS2{T, T2} <: OrdinaryDiffEqAdaptiveAlgorithm
    alpha::T
    small_constant_function::T2

    function BBKS2(alpha; small_constant = nothing)
        small_constant_function = bbks_small_constant_function(small_constant)
        alg = new{typeof(alpha), typeof(small_constant_function)}(alpha,
                                                                  small_constant_function)
        check_parameters(alg)
        return alg
    end
end

"""
    mBBKS2(α; [small_constant = ...])

A family of second-order modified BBKS schemes for positive systems of ordinary differential
equations ``\\mathbf u'=\\mathbf f(t,\\mathbf u)`` with parameter `α ≥ 1/2`. `mBBKS2(1.0)` is the scheme of
Broekhuizen et al. (2008), which is based on Heun's method; the generalization to other values of
`α` was introduced by Ávila, Kopecz, and Meister (2020).

The schemes differ from [`BBKS2`](@ref) in the exponents ``1/|J^n|`` and ``1/|M^n|`` of the
products of the first and second stage, respectively, where ``|⋅|`` denotes the number of elements.
See [`BBKS2`](@ref) for the properties of the schemes, adaptive time stepping, and
the parameter `small_constant`.

## References

- Niall Broekhuizen, Graham J. Rickard, Jorn Bruggeman, and Andreas Meister.
  "An improved and generalized second order, unconditionally positive, mass conserving
  integration scheme for biochemical systems."
  Applied Numerical Mathematics 58.3 (2008): 319-340.
  [DOI: 10.1016/j.apnum.2006.12.002](https://doi.org/10.1016/j.apnum.2006.12.002)
- Andrés I. Ávila, Stefan Kopecz, and Andreas Meister.
  "A comprehensive theory on generalized BBKS schemes."
  Applied Numerical Mathematics 157 (2020): 19-37.
  [DOI: 10.1016/j.apnum.2020.05.027](https://doi.org/10.1016/j.apnum.2020.05.027)
"""
struct mBBKS2{T, T2} <: OrdinaryDiffEqAdaptiveAlgorithm
    alpha::T
    small_constant_function::T2

    function mBBKS2(alpha; small_constant = nothing)
        small_constant_function = bbks_small_constant_function(small_constant)
        alg = new{typeof(alpha), typeof(small_constant_function)}(alpha,
                                                                  small_constant_function)
        check_parameters(alg)
        return alg
    end
end

alg_order(::Union{BBKS2, mBBKS2}) = 2
isfsal(::Union{BBKS2, mBBKS2}) = false

function check_parameters(alg::Union{BBKS2, mBBKS2})
    (; alpha) = alg
    if !(one(alpha) / 2 ≤ alpha < Inf)
        throw(ArgumentError("$(nameof(typeof(alg))) requires a finite α ≥ 1/2."))
    end
    return nothing
end

struct BBKS2ConstantCache{T} <: OrdinaryDiffEqConstantCache
    a21::T
    b1::T
    b2::T
    small_constant::T
    modified::Bool
end

function BBKS2ConstantCache(alg::Union{BBKS2, mBBKS2}, T)
    a21 = convert(T, alg.alpha)
    b2 = 1 / (2 * a21)
    b1 = 1 - b2
    return BBKS2ConstantCache(a21, b1, b2, convert(T, alg.small_constant_function(T)),
                              alg isa mBBKS2)
end

struct BBKS2Cache{uType, uNoUnitsType, rateType, tabType} <: MPRKMutableCache
    k1::rateType
    k2::rateType
    σ::uType
    atmp::uNoUnitsType
    tab::tabType
end

get_tmp_cache(integrator, ::Union{BBKS2, mBBKS2}, cache::BBKS2Cache) = (cache.σ,)

# Out-of-place
function alg_cache(alg::Union{BBKS2, mBBKS2}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{false},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return BBKS2ConstantCache(alg, primal_type(uEltypeNoUnits))
end

# In-place
function alg_cache(alg::Union{BBKS2, mBBKS2}, u, rate_prototype, ::Type{uEltypeNoUnits},
                   ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                   uprev, uprev2, f, t, dt, reltol, p, calck,
                   ::Val{true},
                   verbose) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tab = BBKS2ConstantCache(alg, primal_type(uEltypeNoUnits))
    return BBKS2Cache(zero(rate_prototype), zero(rate_prototype), zero(u),
                      similar(u, uEltypeNoUnits), tab)
end

function initialize!(integrator, cache::Union{BBKS2ConstantCache, BBKS2Cache})
end

# Patankar weight denominator, which is also the embedded first order approximation
@inline function bbks_denominator(ui, yi, a21, small_constant)
    unit = oneunit(ui)
    y = yi / unit + small_constant
    isone(a21) && return y * unit
    return (ui / unit + small_constant)^(1 - 1 / a21) * y^(1 / a21) * unit
end

@muladd function perform_step!(integrator, cache::BBKS2ConstantCache, repeat_step = false)
    (; t, dt, uprev, f, p) = integrator
    (; a21, b1, b2, small_constant, modified) = cache

    k1 = f(uprev, p, t)
    integrator.stats.nf += 1

    y, success = bbks_stage(uprev, k1, nothing, 1, a21 * dt, small_constant, modified)
    success || return reject_step!(integrator)

    k2 = f(y, p, t + a21 * dt)
    integrator.stats.nf += 1

    k = b1 .* k1 .+ b2 .* k2
    u, success = bbks_stage(uprev, k, y, 1 / a21, dt, small_constant, modified)
    success || return reject_step!(integrator)

    σ = map((ui, yi) -> bbks_denominator(ui, yi, a21, small_constant), uprev, y)
    atmp = calculate_residuals(u - σ, uprev, u, integrator.opts.abstol,
                               integrator.opts.reltol, integrator.opts.internalnorm, t)
    set_error_estimate!(integrator, atmp, t)

    integrator.u = u
    return nothing
end

@muladd function perform_step!(integrator, cache::BBKS2Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; k1, k2, σ, atmp) = cache
    (; a21, b1, b2, small_constant, modified) = cache.tab

    f(k1, uprev, p, t)
    integrator.stats.nf += 1

    success = bbks_stage!(u, uprev, k1, nothing, 1, a21 * dt, small_constant, modified)
    success || return reject_step!(integrator)

    f(k2, u, p, t + a21 * dt)
    integrator.stats.nf += 1

    for i in eachindex(σ, uprev, u)
        σ[i] = bbks_denominator(uprev[i], u[i], a21, small_constant)
    end

    @.. broadcast=false k2=b1 * k1 + b2 * k2
    success = bbks_stage!(u, uprev, k2, u, 1 / a21, dt, small_constant, modified)
    success || return reject_step!(integrator)

    # Now σ stores the error estimate
    @.. broadcast=false σ=u - σ
    calculate_residuals!(atmp, σ, uprev, u, integrator.opts.abstol,
                         integrator.opts.reltol, integrator.opts.internalnorm, t,
                         Serial())
    set_error_estimate!(integrator, atmp, t)
    return nothing
end
