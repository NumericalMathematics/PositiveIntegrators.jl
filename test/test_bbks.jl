# Tests of the BBKS schemes `BBKS1`, `mBBKS1`, `BBKS2`, and `mBBKS2`

@testitem "BBKS: scalar nonlinear equation" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # Compute log(1 - bmax * c), which determines the fastest decreasing component, for
    # the weight c by bisection in BigFloat arithmetic.
    function reference(b, L, modified)
        b = big.(b)
        bmax = maximum(b)
        m = length(b)
        function H(s)
            w = bmax + exp(s)
            logs = [log(exp(s) + (bmax - bi)) for bi in b]
            return modified ? L + sum(logs) : L + sum(logs) - (m - 1) * log(w)
        end
        lower, upper = big(-1.0e5), big(1.0e5)
        for _ in 1:120
            s = (lower + upper) / 2
            H(s) > 0 ? (upper = s) : (lower = s)
        end
        d = exp((lower + upper) / 2)
        return d / (bmax + d)
    end

    setprecision(BigFloat, 256) do
        @testset "$T, $(length(b)) components, modified = $modified" for T in (Float32,
                                                                               Float64,
                                                                               Double64),
                                                                         modified in (false,
                                                                                      true),
                                                                         b in ([0.5],
                                                                               [1.0e10],
                                                                               [1.0e-10,
                                                                                   1.0e-12],
                                                                               [1.0, 1.0,
                                                                                   1.0],
                                                                               [1.0e-8, 1.0,
                                                                                   1.0e8],
                                                                               [1.0e15,
                                                                                   1.0e15,
                                                                                   2.0],
                                                                               collect(range(0.01,
                                                                                             20,
                                                                                             length = 200)))

            # Add an increasing component, which must not have any influence.
            uprev = ones(T, length(b) + 1)
            k = T[-b; 3]
            for y in (nothing, fill(T(0.25), length(uprev)), fill(T(4), length(uprev)))
                L = isnothing(y) ? big(0.0) : -length(b) * log(big(y[1]))
                ref = reference(-k[1:(end - 1)], L, modified)
                bmax, d, success = PositiveIntegrators.bbks_weight(k, uprev, y, one(T),
                                                                   one(T), zero(T),
                                                                   modified)
                @test success
                @test bmax isa T
                @test d isa T
                if ref > floatmin(T)
                    # d = Inf corresponds to a weight of zero
                    ratio = isinf(d) ? one(d) : d / (bmax + d)
                    @test ratio≈ref rtol=100 * length(b) * eps(T)
                end
            end
        end
    end

    # Newton's method needs only a few iterations, i.e., bisection is an exception.
    struct CountingVector <: AbstractVector{Float64}
        data::Vector{Float64}
        count::Base.RefValue{Int}
    end
    Base.size(v::CountingVector) = size(v.data)
    function Base.getindex(v::CountingVector, i::Int)
        v.count[] += i == 1
        return v.data[i]
    end
    for modified in (false, true),
        b in ([0.5], [1.0e10], [1.0, 1.0, 1.0], [1.0e-8, 1.0, 1.0e8],
              collect(range(0.01, 20, length = 200))),
        y in (nothing, fill(0.25, length(b)), fill(4.0, length(b)))

        uprev = CountingVector(ones(length(b)), Ref(0))
        PositiveIntegrators.bbks_weight(-b, uprev, y, 1.0, 1.0, 0.0, modified)
        # uprev[1] is also read up to three times to compute bmax and L
        @test uprev.count[] <= 13
    end

    # The weight is one if no component decreases.
    @test PositiveIntegrators.bbks_weight([1.0, 0.0], [1.0, 1.0], nothing, 1.0, 1.0, 0.0,
                                          true) == (0.0, 1.0, true)
    # Non-finite increments are reported.
    for value in (NaN, Inf, -Inf)
        @test !last(PositiveIntegrators.bbks_weight([1.0, value], [1.0, 1.0], nothing, 1.0,
                                                    1.0, 0.0, true))
    end
    # Overflow yields a weight of zero.
    v, success = PositiveIntegrators.bbks_stage([1.0, 0.0], [1.0, -100.0], nothing, 1.0,
                                                1.0, floatmin(), true)
    @test success
    @test v == [1.0, 0.0]
end

@testitem "BBKS: published errors" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # Compare with Tables 1, 3, and 4 of Ávila, Kopecz, and Meister (2020)
    function l2_error(prob, alg, dt, ref)
        sol = solve(prob, alg; dt, adaptive = false)
        e2 = [sum(abs2, u - ref(t)) for (u, t) in zip(sol.u, sol.t)]
        r2 = [sum(abs2, ref(t)) for t in sol.t]
        trapezoidal(v) = sum(diff(sol.t) .* (v[1:(end - 1)] + v[2:end]))
        return sqrt(trapezoidal(e2) / trapezoidal(r2))
    end

    f_linear(u, p, t) = SA[u[2] - 5 * u[1], 5 * u[1] - u[2]]
    prob_linear = ODEProblem(f_linear, SA[0.9, 0.1], (0.0, 1.75))
    function f_nonlinear(u, p, t)
        r = u[1] * u[2] * u[3] / ((1 + u[1]) * (1 + u[2]))
        return SA[-r, -r, r - 0.3 * u[3], 0.3 * u[3]]
    end
    prob_nonlinear = ODEProblem(f_nonlinear, SA[29.98, 9.98, 0.01, 0.01], (0.0, 30.0))

    table1 = (0.25,
              ((1.0, 1.11e-2, 3.28e-3, 9.22e-4), (2 / 3, 6.73e-3, 1.58e-3, 3.93e-4),
               (0.5, 7.03e-3, 1.89e-3, 5.13e-4)))
    table3 = (1.0,
              ((1.0, 8.96e-2, 4.04e-2, 1.57e-2), (2 / 3, 7.04e-2, 3.08e-2, 1.17e-2),
               (0.5, 5.56e-2, 2.42e-2, 9.28e-3)))
    table4 = (1.0,
              ((1.0, 5.97e-2, 1.66e-2, 3.43e-3), (2 / 3, 3.65e-2, 1.01e-2, 2.91e-3),
               (0.5, 3.83e-2, 1.01e-2, 2.77e-3)))
    for (prob, alg, (dt, rows)) in ((prob_linear, BBKS2, table1),
                                    (prob_linear, mBBKS2, table1),
                                    (prob_nonlinear, BBKS2, table3),
                                    (prob_nonlinear, mBBKS2, table4))
        ref = solve(prob, Vern9(); abstol = 1.0e-12, reltol = 1.0e-12)
        for (α, errors...) in rows, (i, err) in enumerate(errors)
            @test l2_error(prob, alg(α), dt / 2^(i - 1), ref)≈err rtol=1.0e-2
        end
    end
end

@testitem "BBKS: convergence" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # nonautonomous problem with the linear invariants u₁ + u₃ + u₄ and u₂ + u₃ + u₄
    function f(u, p, t)
        r = (1 + sin(t)) * u[1] * u[2] * u[3] / ((1 + u[1]) * (1 + u[2]))
        s = 0.3 * (1 + cos(t)) * u[3]
        return SA[-r, -r, r - s, s]
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    E = [1 0 1 1; 0 1 1 1]
    u0 = SA[3.0, 2.0, 1.0, 0.5]
    prob_static = ODEProblem(f, u0, (0.0, 3.0))
    prob_oop = ODEProblem((u, p, t) -> Vector(f(u, p, t)), Vector(u0), (0.0, 3.0))
    prob_ip = ODEProblem(f!, Vector(u0), (0.0, 3.0))

    algs = (BBKS1(), mBBKS1(), BBKS2(0.5), BBKS2(2 / 3), BBKS2(1.0), BBKS2(2.0),
            mBBKS2(0.5), mBBKS2(2 / 3), mBBKS2(1.0), mBBKS2(2.0))
    @testset "$alg" for alg in algs
        order = PositiveIntegrators.alg_order(alg)
        orders = experimental_orders_of_convergence(prob_static, alg, 0.5 .^ (6:10))
        @test check_order(orders, order; N = 3, atol = 0.15)
        # linear interpolation
        orders = experimental_orders_of_convergence(prob_static, alg, 0.5 .^ (6:10);
                                                    test_time = 1.2345)
        @test check_order(orders, 1; N = 2, atol = 1.1)

        # large time steps and adaptive time stepping
        adaptive = order == 1 ? (false,) : (false, true)
        for adaptive in adaptive
            sol_static, sol_oop, sol_ip = map((prob_static, prob_oop, prob_ip)) do prob
                solve(prob, alg; dt = 1.0, adaptive, tspan = (0.0, 20.0))
            end
            for sol in (sol_static, sol_oop, sol_ip)
                @test SciMLBase.successful_retcode(sol)
                @test all(u -> all(>(0), u), sol.u)
                @test all(u -> isapprox(E * u, E * u0; rtol = 1.0e-13), sol.u)
            end
            @test sol_static.t ≈ sol_oop.t ≈ sol_ip.t
            @test sol_static.u ≈ sol_oop.u ≈ sol_ip.u
        end
        if order == 2
            ref = solve(prob_static, Vern9(); abstol = 1.0e-12, reltol = 1.0e-12)
            sol = solve(prob_ip, alg; abstol = 1.0e-5, reltol = 1.0e-5)
            @test sol.u[end]≈ref.u[end] rtol=1.0e-4
        end
    end
end

@testitem "BBKS: comparison of schemes and problem types" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # Both families agree if at most one component decreases. Moreover, the
    # result depends only on the right-hand side and not on the problem type.
    f_linmod(u, p, t) = SA[u[2] - 5 * u[1], 5 * u[1] - u[2]]
    u0 = SA[0.9, 0.1]
    prob = ODEProblem(f_linmod, u0, (0.0, 2.0))
    for (alg1, alg2) in ((BBKS1(), mBBKS1()), (BBKS2(0.5), mBBKS2(0.5)),
                         (BBKS2(1.0), mBBKS2(1.0)))
        sol = solve(prob, alg1; dt = 0.1, adaptive = false)
        for prob2 in (prob, prob_pds_linmod, prob_pds_linmod_inplace,
                      prob_pds_linmod_array, prob_pds_linmod_nonconservative,
                      prob_pds_linmod_nonconservative_inplace)
            @test sol.u ≈ solve(prob2, alg2; dt = 0.1, adaptive = false).u
        end
    end

    # mBBKS schemes are independent of the number of identical subsystems
    decay!(du, u, p, t) = (du .= .-u; nothing)
    for alg in (mBBKS1(), mBBKS2(0.5), mBBKS2(1.0))
        sol1 = solve(ODEProblem(decay!, ones(1), (0.0, 2.0)), alg; dt = 0.5,
                     adaptive = false)
        sol1000 = solve(ODEProblem(decay!, ones(1000), (0.0, 2.0)), alg; dt = 0.5,
                        adaptive = false)
        @test all(sol1000.u[end] .≈ sol1.u[end][1])
    end
end

@testitem "BBKS: number types" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    rhs(u, p, t) = [u[2] - 5 * u[1], 5 * u[1] - u[2]]
    rhs!(du, u, p, t) = (du[1] = u[2] - 5 * u[1]; du[2] = -du[1]; nothing)
    algs = (BBKS1(), mBBKS1(), BBKS2(2 / 3), BBKS2(1.0), mBBKS2(0.5), mBBKS2(1.0))
    @testset "$alg" for alg in algs
        adaptive_values = PositiveIntegrators.alg_order(alg) == 1 ? (false,) : (false, true)
        for adaptive in adaptive_values
            ref = solve(ODEProblem(rhs, [0.9, 0.1], (0.0, 2.0)), alg; dt = 0.125, adaptive)
            for T in (Float32, Double64), f in (rhs, rhs!)
                prob = ODEProblem(f, T[0.9, 0.1], (zero(T), T(2)))
                sol = solve(prob, alg; dt = T(0.125), adaptive)
                @test eltype(sol.u[end]) == T
                @test sol.u[end]≈ref.u[end] rtol=1.0e-4
            end
        end
    end
end

@testitem "BBKS: units, scalars, and matrices" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    rhs(u, p, t) = [u[2] - 5 * u[1], 5 * u[1] - u[2]]
    rhs!(du, u, p, t) = (du[1] = u[2] - 5 * u[1]; du[2] = -du[1]; nothing)
    rhs_units(u, p, t) = rhs(u, p, t) / u"s"
    rhs_units!(du, u, p, t) = (du .= rhs(u, p, t) ./ u"s"; nothing)
    decay(u, p, t) = -u
    rhs_matrix!(du, u, p, t) = rhs!(vec(du), vec(u), p, t)
    algs = (BBKS1(), mBBKS1(), BBKS2(2 / 3), BBKS2(1.0), mBBKS2(0.5), mBBKS2(1.0))
    @testset "$alg" for alg in algs
        ref = solve(ODEProblem(rhs, [0.9, 0.1], (0.0, 2.0)), alg; dt = 0.125,
                    adaptive = false)
        for f in (rhs_units, rhs_units!)
            prob = ODEProblem(f, [0.9, 0.1]u"N", (0.0u"s", 2.0u"s"))
            sol = solve(prob, alg; dt = 0.125u"s", adaptive = false)
            @test ustrip.(sol.u[end]) ≈ ref.u[end]
        end

        adaptive_values = PositiveIntegrators.alg_order(alg) == 1 ? (false,) : (false, true)
        for adaptive in adaptive_values
            sol_scalar = solve(ODEProblem(decay, 1.0, (0.0, 1.0)), alg; dt = 0.125,
                               adaptive)
            sol_vector = solve(ODEProblem(decay, [1.0], (0.0, 1.0)), alg; dt = 0.125,
                               adaptive)
            @test sol_scalar.u[end] ≈ sol_vector.u[end][1]
            sol_vector = solve(ODEProblem(rhs, [0.9, 0.1], (0.0, 2.0)), alg; dt = 0.125,
                               adaptive)
            sol_matrix = solve(ODEProblem(rhs_matrix!, [0.9 0.1], (0.0, 2.0)), alg;
                               dt = 0.125, adaptive)
            @test vec(sol_matrix.u[end]) ≈ sol_vector.u[end]
        end
    end
end

@testitem "BBKS: derivatives and allocations" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # derivatives with respect to the initial values, also if two components decrease at
    # the same rate
    function f(u, p, t)
        r = u[1] * u[2] * u[3]
        return [-r, -r, r - 0.3 * u[3], 0.3 * u[3]]
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    algs = (BBKS1(), mBBKS1(), BBKS2(2 / 3), BBKS2(1.0), mBBKS2(0.5), mBBKS2(1.0))
    for alg in algs, rhs in (f, f!)
        function final_value(u)
            solve(ODEProblem(rhs, u, (0.0, 2.0)), alg; dt = 0.25,
            adaptive = false).u[end]
        end
        for u0 in ([2.0, 1.5, 0.5, 0.1], [1.0, 1.0, 0.5, 0.1])
            J = ForwardDiff.jacobian(final_value, u0)
            h = 1.0e-6
            J_fd = reduce(hcat,
                          [(final_value(u0 + h * (1:4 .== j)) -
                            final_value(u0 - h * (1:4 .== j))) / (2 * h) for j in 1:4])
            @test J≈J_fd rtol=1.0e-6
        end
    end

    # in-place schemes do not allocate in each step
    rhs!(du, u, p, t) = (du[1] = u[2] - 5 * u[1]; du[2] = -du[1]; nothing)
    function allocated_bytes(alg)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(rhs!, [0.9, 0.1], (0.0, 1.0))
        a, b = map((100, 200)) do n
            integrator = init(prob, alg; dt = 1 / 256, adaptive = false,
                              save_everystep = false)
            run_steps!(integrator, n)
            @allocated run_steps!(integrator, n - 50)
        end
        return a, b
    end
    function run_steps!(integrator, n)
        for _ in 1:n
            SciMLBase.step!(integrator)
        end
        return nothing
    end
    allocated_bytes(BBKS2(0.5))
    for alg in (BBKS1(), BBKS2(0.5), mBBKS2(1.0))
        a, b = allocated_bytes(alg)
        @test b <= a + 1000
    end
end

@testitem "BBKS: special cases" setup=[Imports, TestHelpers] tags=[:solvers_part1] begin
    # parameter checks and conversion
    for alg in (BBKS2, mBBKS2)
        @test_throws "requires a finite α ≥ 1/2" alg(0.25)
        @test_throws "requires a finite α ≥ 1/2" alg(NaN)
        @test_throws "requires a finite α ≥ 1/2" alg(Inf)
        prob = ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
        ref = solve(prob, alg(1.0); dt = 0.1, adaptive = false)
        for α in (1, 1.0f0, 1 // 1)
            @test solve(prob, alg(α); dt = 0.1, adaptive = false).u ≈ ref.u
        end
    end

    # small_constant
    f(u, p, t) = [-1000 * u[1], 1000 * u[1]]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = ODEProblem(f, [1.0, 0.0], (0.0, 1.0))
    prob_ip = ODEProblem(f!, [1.0, 0.0], (0.0, 1.0))
    for alg in (BBKS1, mBBKS1, (; kw...) -> BBKS2(0.5; kw...),
                (; kw...) -> mBBKS2(2.0; kw...)), prob in (prob, prob_ip)
        sols = [solve(prob, alg(; small_constant); dt = 0.1, adaptive = false)
                for small_constant in (nothing, floatmin(Float64), floatmin, 1.0e-300)]
        for sol in sols
            @test SciMLBase.successful_retcode(sol)
            @test all(u -> all(x -> isfinite(x) && x >= 0, u), sol.u)
            @test all(u -> sum(u) ≈ 1, sol.u)
            @test sol.u[end] ≈ sols[1].u[end]
        end
    end

    # A component is initially zero and its increment in the second stage is negative for
    # large time steps.
    g(u, p, t) = [-u[1] + 100 * u[2], u[1] - 100 * u[2]]
    g!(du, u, p, t) = (du .= g(u, p, t); nothing)
    for alg in (BBKS2(0.5), BBKS2(1.0), mBBKS2(1.0)), rhs in (g, g!)
        prob_zero = ODEProblem(rhs, [1.0, 0.0], (0.0, 5.0))
        sol = solve(prob_zero, alg; dt = 1.0, adaptive = false)
        @test all(u -> all(>=(0), u) && sum(u) ≈ 1, sol.u)
        sol = solve(prob_zero, alg; dt = 1.0)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end]≈[100, 1] / 101 rtol=1.0e-2
    end

    # rejection of non-finite values; f is evaluated at t > 0 in the second stage
    nan_rhs(u, p, t) = (t > 0 ? NaN : 1.0) * [u[2] - 5 * u[1], 5 * u[1] - u[2]]
    nan_rhs!(du, u, p, t) = (du .= nan_rhs(u, p, t); nothing)
    for rhs in (nan_rhs, nan_rhs!)
        prob_nan = ODEProblem(rhs, [0.9, 0.1], (0.0, 2.0))
        for (alg, t_end) in ((BBKS1(), 0.1), (mBBKS1(), 0.1), (BBKS2(0.5), 0.0),
                             (mBBKS2(1.0), 0.0))
            sol = solve(prob_nan, alg; dt = 0.1, adaptive = false)
            @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure
            @test sol.t[end] == t_end
            @test all(isfinite, sol.u[end])
            @test sol.stats.nreject == 1
        end
        sol = @test_logs (:warn, r"dtmin") solve(prob_nan, BBKS2(1.0); dt = 0.1,
                                                 dtmin = 1.0e-3)
        @test sol.retcode == SciMLBase.ReturnCode.DtLessThanMin
        @test sol.u == [prob_nan.u0]
    end
end
