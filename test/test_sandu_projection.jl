@testitem "Sandu projection is positive" setup=[Imports, TestHelpers] begin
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

@testitem "Sandu projection save" setup=[Imports, TestHelpers] begin
    AT = linear_invariants_stratreac_scaled()
    b = AT * prob_ode_stratreac_scaled.u0
    cb = SanduProjection(AT, b; save = false)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)

    @test length(sol_cb.t) == 2
end

@testitem "Sandu projection get_numsteps_SanduProjection" setup=[Imports, TestHelpers] begin
    AT = linear_invariants_stratreac_scaled()
    b = AT * prob_ode_stratreac_scaled.u0
    cb = SanduProjection(AT, b; save = false)
    sol_cb = solve(prob_ode_stratreac_scaled, ROS2(); save_everystep = false,
                   callback = cb)

    @test get_numsteps_SanduProjection(cb) > 0
end

@testitem "Sandu projection reference solution" setup=[Imports, TestHelpers] begin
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
