@testitem "Sandu projection is positive" setup=[Imports, TestHelpers] tags=[:misc] begin
    # standard arrays
    sol = solve(prob_pds_linmod_array, Euler(); dt = 0.25)
    @test isnegative(sol)

    cb = SanduProjection([1.0 1.0], [1.0])
    sol_cb = solve(prob_pds_linmod_array, Euler(); dt = 0.25,
                   save_everystep = false,
                   callback = cb)
    @test isnonnegative(sol_cb)

    # static arrays
    sol = solve(prob_ode_stratreac_scaled, ROS2())
    @test isnegative(sol)

    AT = linear_invariants_stratreac_scaled()
    b = AT * prob_ode_stratreac_scaled.u0

    cb = SanduProjection(AT, b)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)
    @test isnonnegative(sol_cb)

    cb = SanduProjection(AT, b; verbose = true)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)
    @test isnonnegative(sol_cb)

    cb2 = SanduProjection(AT, b, 0.1)
    sol_cb2 = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                    callback = cb2)
    @test isnonnegative(sol_cb2)

    cb3 = SanduProjection(AT, b, 0.1 * ones(6))
    sol_cb3 = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                    callback = cb3)
    @test isnonnegative(sol_cb3)
end

@testitem "Sandu projection save" setup=[Imports, TestHelpers] tags=[:misc] begin
    AT = linear_invariants_stratreac_scaled()
    b = AT * prob_ode_stratreac_scaled.u0
    cb = SanduProjection(AT, b; save = false)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)

    @test length(sol_cb.t) == 2
end

@testitem "Sandu projection get_numsteps_SanduProjection" setup=[Imports, TestHelpers] tags=[:misc] begin
    AT = linear_invariants_stratreac_scaled()
    b = AT * prob_ode_stratreac_scaled.u0
    cb = SanduProjection(AT, b; save = false)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)

    @test get_numsteps_SanduProjection(cb) > 0
end

@testitem "Sandu projection reference solution" setup=[Imports, TestHelpers] tags=[:misc] begin
    # For a single linear invariant sum(z) = b and the diagonal weights g, the
    # KKT conditions of the quadratic program give z = max.(u .+ λ ./ g, eps),
    # where λ is the root of the monotone function sum(z(λ)) - b.
    function sandu_reference(u, abstol, reltol, b, eps)
        g = @. 1 / (length(u) * (abstol + reltol * abs(u))^2)
        z(λ) = max.(u .+ λ ./ g, eps)
        lo, hi = -one(eltype(u)), one(eltype(u))
        while sum(z(lo)) > b
            lo *= 2
        end
        while sum(z(hi)) < b
            hi *= 2
        end
        for _ in 1:200
            mid = (lo + hi) / 2
            sum(z(mid)) < b ? (lo = mid) : (hi = mid)
        end
        return z((lo + hi) / 2)
    end

    # periodic upwind advection with explicit Euler and CFL number 1.5 produces
    # negative values; the only linear invariant is the sum of all components
    function advection!(du, u, p, t)
        N = length(u)
        for i in 1:N
            du[i] = u[i == 1 ? N : i - 1] - u[i]
        end
        return nothing
    end
    advection(u, p, t) = circshift(u, 1) - u
    advection_static(u::SVector{N}, p, t) where {N} = SVector{N}(advection(Vector(u), p, t))

    N = 8
    u0 = [exp(-10 * (i / N - 0.5)^2) for i in 1:N]
    tspan = (0.0, 15.0)
    dt = 1.5
    abstol, reltol = 1e-4, 1e-2
    AT = ones(1, N)
    b = [sum(u0)]

    probs = (ODEProblem(advection!, u0, tspan),
             ODEProblem(advection, u0, tspan),
             ODEProblem(advection_static, SVector{N}(u0), tspan))
    @testset "$(typeof(prob.u0)), inplace = $(SciMLBase.isinplace(prob)), eps = $eps" for prob in probs,
                                                                                          eps in (0.0,
                                                                                                  0.01)

        sol = solve(prob, Euler(); dt, abstol, reltol, save_everystep = false,
                    callback = SanduProjection(AT, b, eps))
        @test sol.retcode == SciMLBase.ReturnCode.Success
        # the initial value is saved twice, since the callback saves after
        # its initialization
        @test sol.t == [0.0; 0.0:dt:15.0]

        # reference: explicit Euler steps followed by projections
        u = copy(u0)
        nproj = 0
        for n in 3:length(sol.t)
            u = u + dt * advection(u, nothing, 0.0)
            if isnegative(u)
                nproj += 1
                u = sandu_reference(u, abstol, reltol, b[1], eps)
            end
            @test sol.u[n]≈u rtol=1e-6
        end
        @test nproj > 2
        @test all(≥(eps - 1e-8), sol.u[end])
        @test sum(sol.u[end])≈b[1] rtol=1e-10
    end

    @testset "deprecated signature" begin
        cb = @test_deprecated SanduProjection(nothing, AT, b)
        sol = solve(probs[1], Euler(); dt, abstol, reltol, save_everystep = false,
                    callback = cb)
        @test isnonnegative(sol)
        @test get_numsteps_SanduProjection(cb) > 0
    end

    @testset "dimension mismatch" begin
        @test_throws DimensionMismatch SanduProjection(AT, [1.0, 2.0])
        @test_throws DimensionMismatch SanduProjection(AT, b, zeros(N + 1))
    end
end

@testitem "Sandu projection KKT conditions" setup=[Imports, TestHelpers] tags=[:misc] begin
    using Random: Xoshiro

    # Check the KKT conditions of
    #     min 1/2 Σ g_i (z_i - u_i)^2   s.t.   AT z = b,  z ≥ eps:
    # feasibility, multipliers λ of the linear invariants from the free components,
    # and nonnegative multipliers of the active bounds.
    function check_kkt(AT, b, eps, u, g, z; rtol)
        @test all(z .>= eps)
        @test all(abs.(AT * z - b) .<= rtol * (abs.(b) .+ abs.(AT) * abs.(z)))
        grad = g .* (z .- u)
        free = z .> eps
        λ = AT[:, free]' \ grad[free]
        scale = maximum(abs, grad)
        @test maximum(abs, AT[:, free]' * λ - grad[free]) <= rtol * scale
        μ = grad - AT' * λ
        @test all(μ[.!free] .>= -rtol * scale)
    end

    function project(AT, b, eps, u; abstol = 1e-6, reltol = 1e-3)
        proj = SanduProjection(AT, b, eps).affect!
        PositiveIntegrators.sandu_project!(proj, u, abstol, reltol)
        g = @. 1 / (length(u) * (abstol + reltol * abs(u))^2)
        return copy(proj.z), g
    end

    @testset "states of prob_ode_stratreac_scaled" begin
        AT = Matrix(linear_invariants_stratreac_scaled())
        b = AT * prob_ode_stratreac_scaled.u0
        states = Vector{Float64}[]
        collect_states = SciMLBase.DiscreteCallback((u, t, integrator) -> isnegative(u),
                                                    integrator -> push!(states,
                                                                        Vector(integrator.u));
                                                    save_positions = (false, false))
        solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
              callback = SciMLBase.CallbackSet(collect_states,
                                               SanduProjection(AT, b; save = false)))
        @test length(states) > 10
        for eps in (0.0, 1.0e-3), u in states
            z, g = project(AT, b, eps, u)
            check_kkt(AT, b, fill(eps, 6), u, g, z; rtol = 1e-10)
        end
    end

    @testset "random problems, m = $m, n = $n" for (m, n) in ((1, 10), (2, 10),
                                                              (2, 50), (3, 50))
        rng = Xoshiro(m + n)
        for _ in 1:20
            # positive entries spanning several orders of magnitude
            AT = rand(rng, m, n) .* 10.0 .^ rand(rng, -3:3, m, n)
            z0 = rand(rng, n) .+ 0.1
            b = AT * z0
            u = z0 .+ randn(rng, n)
            eps = rand(rng, (0.0, 0.01))
            z, g = project(AT, b, eps, u)
            check_kkt(AT, b, fill(eps, n), u, g, z; rtol = 1e-10)
        end
    end

    @testset "no free component in the first iteration" begin
        u = -ones(5)
        z, g = project(ones(1, 5), [1.0], 0.0, u)
        @test z ≈ fill(0.2, 5)
        check_kkt(ones(1, 5), [1.0], zeros(5), u, g, z; rtol = 1e-12)
    end

    @testset "singular generalized Hessian in the first iteration" begin
        # z = max.(u, 0) has no free component in the second invariant, so the
        # generalized Hessian is singular and the Cholesky factorization needs a shift
        AT = [1.0 1.0 0.0; 0.0 0.0 1.0]
        b = [2.0, 0.5]
        u = [1.0, 1.0, -1.0]
        z, g = project(AT, b, 0.0, u)
        @test z ≈ [1.0, 1.0, 0.5]
        check_kkt(AT, b, zeros(3), u, g, z; rtol = 1e-12)
    end

    @testset "prob_pds_stratreac, large negative components" begin
        # state of Rosenbrock23() with dt = 2880 for prob_pds_stratreac; the free
        # component z_6 ≈ 1.1e9 is computed from u_6 ≈ 1.2e11 with cancellation
        AT = [1.0 1.0 3.0 2.0 1.0 2.0; 0.0 0.0 0.0 0.0 1.0 1.0]
        b = AT * prob_pds_stratreac.u0
        u = [-16.687234511000927, -2.0796225657055598e8, -9.129870442016754e10,
            1.6970874454120724e16, -1.2365423418724411e11, 1.2475123418724399e11]
        z, g = project(AT, b, 0.0, u)
        check_kkt(AT, b, zeros(6), u, g, z; rtol = 1e-10)
    end

    @testset "number types" begin
        u = [-0.1, 0.5, 0.3, 0.4]
        AT = [1 1 1 1; 0 1 2 0]
        b = [1.1, 1.0]
        z, g = project(Float32.(AT), Float32.(b), 0, Float32.(u))
        @test eltype(z) == Float32
        check_kkt(AT, b, zeros(4), u, Float64.(g), Float64.(z); rtol = 1e-5)
        z, g = project(Double64.(AT), Double64.(b), 0, Double64.(u))
        @test eltype(z) == Double64
        check_kkt(Double64.(AT), Double64.(b), zeros(Double64, 4), Double64.(u), g, z;
                  rtol = 1e-28)
    end

    @testset "errors" begin
        # infeasible: z ≥ 0 with z_1 + z_2 = -1
        proj = SanduProjection([1.0 1.0], [-1.0]).affect!
        @test_throws ErrorException PositiveIntegrators.sandu_project!(proj, [-1.0, 0.5],
                                                                       1e-6, 1e-3)
        @test_throws ArgumentError SanduProjection([1.0 1.0; 0.0 0.0], [1.0, 0.0])
        proj = SanduProjection([1.0 1.0], [1.0]).affect!
        @test_throws DimensionMismatch PositiveIntegrators.sandu_project!(proj,
                                                                          [-1.0, 0.5,
                                                                              1.0],
                                                                          1e-6, 1e-3)
    end
end
