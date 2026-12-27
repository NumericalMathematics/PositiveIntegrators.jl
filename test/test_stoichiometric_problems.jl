# Tests of the problem type `StoichiometricProblem` for u' = S r(u)

@testitem "StoichiometricProblem: right-hand side" setup=[Imports, TestHelpers] tags=[:misc] begin
    # Robertson problem with the reactions A → B, 2B → B + C, and B + C → A + C
    S = [-1 0 1; 1 -1 -1; 0 1 0]
    r(u, p, t) = [4e-2 * u[1], 3e7 * u[2]^2, 1e4 * u[2] * u[3]]
    function r!(rates, u, p, t)
        rates[1] = 4e-2 * u[1]
        rates[2] = 3e7 * u[2]^2
        rates[3] = 1e4 * u[2] * u[3]
        return nothing
    end
    r_static(u, p, t) = SA[4e-2 * u[1], 3e7 * u[2]^2, 1e4 * u[2] * u[3]]
    f(u, p, t) = [1e4 * u[2] * u[3] - 4e-2 * u[1],
        4e-2 * u[1] - 1e4 * u[2] * u[3] - 3e7 * u[2]^2,
        3e7 * u[2]^2]
    jac(u) = [-4e-2 1e4*u[3] 1e4*u[2]
              4e-2 -1e4 * u[3]-6e7 * u[2] -1e4*u[2]
              0.0 6e7*u[2] 0.0]

    u = [0.5, 3e-5, 0.3]
    tspan = (0.0, 1.0)
    S_static = SMatrix{3, 3}(S)
    probs = (StoichiometricProblem(S, r, u, tspan),
             StoichiometricProblem(Float64.(S), r, u, tspan),
             StoichiometricProblem(sparse(S), r, u, tspan),
             StoichiometricProblem(S_static, r_static, SVector{3}(u), tspan),
             StoichiometricProblem(S, r!, u, tspan),
             StoichiometricProblem(sparse(S), r!, u, tspan),
             StoichiometricProblem(S, r!, u, tspan; r_prototype = zeros(3)))
    @testset "$i" for (i, prob) in enumerate(probs)
        @test prob isa ODEProblem
        @test prob.problem_type isa StoichiometricProblem
        @test prob.f isa StoichiometricFunction
        @test prob.f.S === (i == 4 ? S_static : probs[i].f.S)
        if SciMLBase.isinplace(prob)
            @test prob.f.r === r!
            @test prob.f.r_prototype == zeros(3)
            du = zeros(3)
            prob.f(du, prob.u0, prob.p, 0.0)
            @test du ≈ f(u, nothing, 0.0)
            # dual numbers are stored in the cache of the default `std_rhs`
            J = ForwardDiff.jacobian((du, u) -> prob.f(du, u, prob.p, 0.0), zeros(3), u)
            @test J ≈ jac(u)
            # wrapped in a function to measure without dynamic dispatch
            allocs(f, du, u) = @allocated f(du, u, nothing, 0.0)
            allocs(prob.f, du, prob.u0)
            @test allocs(prob.f, du, prob.u0) == 0
        else
            @test prob.f.r_prototype === nothing
            du = prob.f(prob.u0, prob.p, 0.0)
            @test du ≈ f(u, nothing, 0.0)
            @test du isa (i == 4 ? SVector{3, Float64} : Vector{Float64})
            J = ForwardDiff.jacobian(u -> prob.f(u, prob.p, 0.0), prob.u0)
            @test J ≈ jac(u)
        end
    end

    # The default `r_prototype` has the number of reactions as its length
    S_rect = [-1 1 0 0; 1 -1 -1 0; 0 0 1 -1]
    r_rect!(rates, u, p, t) = (rates .= (u[1], u[2], u[2], u[3]); nothing)
    prob = StoichiometricProblem(S_rect, r_rect!, [1.0, 2.0, 3.0], tspan)
    @test prob.f.r_prototype == zeros(4)
    du = zeros(3)
    prob.f(du, prob.u0, prob.p, 0.0)
    @test du == [1.0, -3.0, -1.0]
    prob = StoichiometricProblem(S_rect, (u, p, t) -> [u[1], u[2], u[2], u[3]],
                                 [1.0, 2.0, 3.0], tspan)
    @test prob.f(prob.u0, prob.p, 0.0) == [1.0, -3.0, -1.0]

    # A user-supplied `std_rhs` replaces the default one
    prob = StoichiometricProblem(S, r, u, tspan; std_rhs = f)
    @test prob.f.std_rhs === f
    @test prob.f(u, nothing, 0.0) == f(u, nothing, 0.0)
    @test StoichiometricProblem{false}(S, r, u, tspan).f.std_rhs isa
          PositiveIntegrators.StoichiometricStdRHS

    @testset "units" begin
        S = [-1 1; 1 -1]
        r_units(u, p, t) = [5 * u[1], u[2]] / u"s"
        r_units_static(u, p, t) = SA[5 * u[1] / u"s", u[2] / u"s"]
        function r_units!(rates, u, p, t)
            rates[1] = 5 * u[1] / u"s"
            rates[2] = u[2] / u"s"
            return nothing
        end
        u0 = [0.9, 0.1]u"N"
        tspan = (0.0u"s", 1.0u"s")
        du_ref = [-4.4, 4.4]u"N/s"
        prob = StoichiometricProblem(S, r_units, u0, tspan)
        @test prob.f(u0, nothing, 0.0u"s") ≈ du_ref
        prob = StoichiometricProblem(SMatrix{2, 2}(S), r_units_static, SVector{2}(u0),
                                     tspan)
        @test prob.f(prob.u0, nothing, 0.0u"s") ≈ du_ref
        for S in (S, sparse(S))
            prob = StoichiometricProblem(S, r_units!, u0, tspan)
            @test eltype(prob.f.r_prototype) == typeof(1.0u"N/s")
            du = zeros(2)u"N/s"
            prob.f(du, u0, nothing, 0.0u"s")
            @test du ≈ du_ref
        end
    end
end

@testitem "StoichiometricProblem: OrdinaryDiffEq solvers" setup=[Imports, TestHelpers] tags=[:misc] begin
    # Robertson problem in the form u' = S r(u), compared with `prob_pds_robertson`
    # `ODEProblem` with the same right-hand side S r(u) as `prob`
    function equivalent_ode_problem(prob)
        (; S, r) = prob.f
        if SciMLBase.isinplace(prob)
            function f!(du, u, p, t)
                rates = similar(du, size(S, 2))
                r(rates, u, p, t)
                mul!(du, S, rates)
                return nothing
            end
            return ODEProblem(f!, prob.u0, prob.tspan, prob.p)
        else
            return ODEProblem((u, p, t) -> S * r(u, p, t), prob.u0, prob.tspan, prob.p)
        end
    end

    # Static matrices are multiplied with `muladd`, which may be evaluated with or
    # without fused multiply-add depending on the compiled context. Then, the results
    # agree only up to rounding errors and the step size controller may choose
    # different steps.
    function test_same_solution(sol, sol_ode, prob, tol)
        if prob.f.S isa SMatrix
            @test sol.u[end]≈sol_ode.u[end] rtol=10 * tol
        else
            @test sol.t == sol_ode.t
            @test sol.u == sol_ode.u
        end
    end

    S = [-1 0 1; 1 -1 -1; 0 1 0]
    r(u, p, t) = [4e-2 * u[1], 3e7 * u[2]^2, 1e4 * u[2] * u[3]]
    function r!(rates, u, p, t)
        rates[1] = 4e-2 * u[1]
        rates[2] = 3e7 * u[2]^2
        rates[3] = 1e4 * u[2] * u[3]
        return nothing
    end
    r_static(u, p, t) = SA[4e-2 * u[1], 3e7 * u[2]^2, 1e4 * u[2] * u[3]]
    u0 = [1.0, 0.0, 0.0]
    tspan = prob_pds_robertson.tspan
    linear_invariants = [1 1 1]
    @test linear_invariants * S == zeros(1, 3)
    probs = (StoichiometricProblem(S, r, u0, tspan; linear_invariants),
             StoichiometricProblem(sparse(S), r, u0, tspan; linear_invariants),
             StoichiometricProblem(SMatrix{3, 3}(S), r_static, SVector{3}(u0), tspan;
                                   linear_invariants),
             StoichiometricProblem(S, r!, u0, tspan; linear_invariants),
             StoichiometricProblem(sparse(S), r!, u0, tspan; linear_invariants))
    kwargs = (; abstol = 1e-12, reltol = 1e-10)
    sol_ref = solve(prob_pds_robertson, Rodas4P(); kwargs...)
    @testset "$i" for (i, prob) in enumerate(probs)
        @test prob.f.linear_invariants === linear_invariants
        # Rodas4P computes Jacobians of the default `std_rhs` with ForwardDiff.jl
        sol = solve(prob, Rodas4P(); kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end]≈sol_ref.u[end] rtol=1e-9
        @test sol(1e3)≈sol_ref(1e3) rtol=1e-9
        @test all(u -> sum(u) ≈ 1, sol.u)
        # The same results as for an `ODEProblem` with the right-hand side S r(u)
        sol_ode = solve(equivalent_ode_problem(prob), Rodas4P(); kwargs...)
        test_same_solution(sol, sol_ode, prob, 1e-10)
    end

    # Linear model u₁ ⇄ u₂ with analytic solution, different number types and units
    S = [-1 1; 1 -1]
    r_lin(u, p, t) = [5 * u[1], u[2]]
    r_lin_static(u, p, t) = SA[5 * u[1], u[2]]
    function r_lin!(rates, u, p, t)
        rates[1] = 5 * u[1]
        rates[2] = u[2]
        return nothing
    end
    function analytic(u0, p, t)
        u∞ = sum(u0) / 6 * [1, 5]
        return u∞ + (u0 - u∞) * exp(-6 * t)
    end
    @testset "$T" for T in (Float32, Float64, Double64)
        u0 = T[0.9, 0.1]
        tspan = (zero(T), one(T))
        probs = (StoichiometricProblem(S, r_lin, u0, tspan; analytic),
                 StoichiometricProblem(SMatrix{2, 2}(S), r_lin_static, SVector{2}(u0),
                                       tspan;
                                       analytic = (u0, p, t) -> SVector{2}(analytic(u0,
                                                                                    p,
                                                                                    t))),
                 StoichiometricProblem(S, r_lin!, u0, tspan; analytic),
                 StoichiometricProblem(sparse(S), r_lin!, u0, tspan; analytic))
        tol = eps(T)^(3 // 4)
        for prob in probs
            sol = solve(prob, Tsit5(); abstol = tol, reltol = tol)
            @test eltype(sol.u[end]) == T
            @test sol.u[end]≈analytic(u0, nothing, one(T)) rtol=100 * tol
            @test sol.errors[:final] < 100 * tol
            sol_ode = solve(equivalent_ode_problem(prob), Tsit5(); abstol = tol,
                            reltol = tol)
            test_same_solution(sol, sol_ode, prob, tol)
            # Rosenbrock23 computes Jacobians of the default `std_rhs` with ForwardDiff.jl
            # (only for one number type to keep the compile time short)
            T == Float64 || continue
            sol = solve(prob, Rosenbrock23(); abstol = tol, reltol = tol)
            sol_ode = solve(equivalent_ode_problem(prob), Rosenbrock23(); abstol = tol,
                            reltol = tol)
            test_same_solution(sol, sol_ode, prob, tol)
        end
    end

    @testset "units" begin
        r_units(u, p, t) = [5 * u[1], u[2]] / u"s"
        r_units_static(u, p, t) = SA[5 * u[1] / u"s", u[2] / u"s"]
        function r_units!(rates, u, p, t)
            rates[1] = 5 * u[1] / u"s"
            rates[2] = u[2] / u"s"
            return nothing
        end
        u0 = [0.9, 0.1]u"N"
        tspan = (0.0u"s", 1.0u"s")
        u_ref = analytic([0.9, 0.1], nothing, 1.0)u"N"
        probs = (StoichiometricProblem(S, r_units, u0, tspan),
                 StoichiometricProblem(SMatrix{2, 2}(S), r_units_static, SVector{2}(u0),
                                       tspan),
                 StoichiometricProblem(S, r_units!, u0, tspan),
                 StoichiometricProblem(sparse(S), r_units!, u0, tspan))
        for prob in probs
            sol = solve(prob, Tsit5(); dt = 0.01u"s", adaptive = false)
            @test sol.u[end]≈u_ref rtol=1e-8
            sol_ode = solve(equivalent_ode_problem(prob), Tsit5(); dt = 0.01u"s",
                            adaptive = false)
            test_same_solution(sol, sol_ode, prob, 1e-8)
        end
    end
end

@testitem "StoichiometricProblem: error handling" setup=[Imports, TestHelpers] tags=[:misc] begin
    S = [-1 1; 1 -1]
    r(u, p, t) = [5 * u[1], u[2]]
    r!(rates, u, p, t) = (rates[1] = 5 * u[1]; rates[2] = u[2]; nothing)
    u0 = [0.9, 0.1]
    tspan = (0.0, 1.0)

    @test_throws "The stoichiometric matrix has 2 rows, but `u0` has 3 entries." StoichiometricProblem(S,
                                                                                                       r,
                                                                                                       [
                                                                                                           1.0,
                                                                                                           2.0,
                                                                                                           3.0
                                                                                                       ],
                                                                                                       tspan)
    @test_throws "The stoichiometric matrix has 2 columns, but `r_prototype` has 3 entries." StoichiometricProblem(S,
                                                                                                                   r!,
                                                                                                                   u0,
                                                                                                                   tspan;
                                                                                                                   r_prototype = zeros(3))

    # The schemes for production-destruction systems do not accept the problem type
    algs = (MPE(), MPRK22(1.0), MPRKO22(1.0, 0.75), MPRK43I(1.0, 0.5), MPRK43II(0.5),
            MPRK104(), SSPMPRK22(0.5, 1.0), SSPMPRK43(), MPDeC(2), MPLM22(), MPLM33(),
            MPLM43(), MPLM54(), MPLM75(), MPLM106(), SSPMPLM32())
    @testset "$(nameof(typeof(alg)))" for alg in algs
        for prob in (StoichiometricProblem(S, r, u0, tspan),
                     StoichiometricProblem(S, r!, u0, tspan))
            @test_throws "can only be applied to production-destruction systems" solve(prob,
                                                                                       alg;
                                                                                       dt = 0.1,
                                                                                       adaptive = false)
        end
    end
end

@testitem "StoichiometricProblem: remake" setup=[Imports, TestHelpers] tags=[:misc] begin
    S = [-1 1; 1 -1]
    r(u, p, t) = [p * u[1], u[2]]
    r!(rates, u, p, t) = (rates[1] = p * u[1]; rates[2] = u[2]; nothing)
    u0 = [0.9, 0.1]
    tspan = (0.0, 1.0)
    u0_new = [0.5, 0.5]
    tspan_new = (0.0, 2.0)
    probs = (StoichiometricProblem(S, r, u0, tspan, 5.0),
             StoichiometricProblem(S, r!, u0, tspan, 5.0),
             StoichiometricProblem(sparse(S), r!, u0, tspan, 5.0))
    probs_new = (StoichiometricProblem(S, r, u0_new, tspan_new, 2.0),
                 StoichiometricProblem(S, r!, u0_new, tspan_new, 2.0),
                 StoichiometricProblem(sparse(S), r!, u0_new, tspan_new, 2.0))
    @testset "$i" for (i, (prob, prob_new)) in enumerate(zip(probs, probs_new))
        prob_remade = SciMLBase.remake(prob; u0 = u0_new, p = 2.0, tspan = tspan_new)
        @test prob_remade isa typeof(prob)
        @test prob_remade.f === prob.f
        @test prob_remade.u0 == u0_new
        @test prob_remade.p == 2.0
        @test prob_remade.tspan == tspan_new
        sol_remade = solve(prob_remade, Tsit5())
        sol_new = solve(prob_new, Tsit5())
        @test sol_remade.u == sol_new.u

        @test SciMLBase.remake(prob; f = prob_new.f).f === prob_new.f
    end

    @test_throws "can only be replaced by a StoichiometricFunction" SciMLBase.remake(probs[1];
                                                                                     f = probs[2].f)
    @test_throws "can only be replaced by a StoichiometricFunction" SciMLBase.remake(probs[1];
                                                                                     f = prob_pds_linmod.f)
    @test_throws "can only be replaced by a PDSFunction" SciMLBase.remake(PDSProblem((u, p, t) -> [0.0 u[2];
                                                                                                   5*u[1] 0.0],
                                                                                     (u, p, t) -> zero(u),
                                                                                     u0,
                                                                                     tspan);
                                                                          f = probs[1].f)
    @test_throws "StoichiometricFunction does not support initialization data" SciMLBase.remake(probs[1].f;
                                                                                                initialization_data = 1)

    # Changing the element type of `u0` rebuilds the prototypes
    u0_d64 = Double64.(u0_new)
    tspan_d64 = Double64.(tspan_new)
    probs_d64 = (StoichiometricProblem(S, r, u0_d64, tspan_d64, 2.0),
                 StoichiometricProblem(S, r!, u0_d64, tspan_d64, 2.0),
                 StoichiometricProblem(sparse(S), r!, u0_d64, tspan_d64, 2.0))
    @testset "Double64 $i" for (i, (prob, prob_new)) in enumerate(zip(probs, probs_d64))
        prob_remade = SciMLBase.remake(prob; u0 = u0_d64, p = 2.0, tspan = tspan_d64)
        @test typeof(prob_remade) == typeof(prob_new)
        @test prob_remade.f.S === prob.f.S
        if SciMLBase.isinplace(prob)
            @test eltype(prob_remade.f.r_prototype) == Double64
        end
        sol_remade = solve(prob_remade, Tsit5())
        sol_new = solve(prob_new, Tsit5())
        @test sol_remade.u == sol_new.u
        @test eltype(sol_remade.u[end]) == Double64

        # `solve` calls `remake` with the unchanged `f` to apply these keywords
        sol = solve(prob, Tsit5(); u0 = u0_d64, p = 2.0, tspan = tspan_d64)
        @test sol.u == sol_new.u
    end

    # Rebuilding the prototypes keeps `analytic`, `linear_invariants`, and
    # a user-supplied `std_rhs`, and converts the `jac_prototype` of an `ODEFunction`
    f!(du, u, p, t) = (du[1] = u[2] - p * u[1]; du[2] = -du[1]; nothing)
    analytic(u0, p, t) = u0
    linear_invariants = [1 1]
    @testset "keep fields, std_rhs = $std_rhs" for std_rhs in (nothing, f!,
                                                               SciMLBase.ODEFunction(f!;
                                                                                     jac_prototype = sparse([1.0 1.0;
                                                                                                             1.0 1.0])))
        prob = StoichiometricProblem(S, r!, u0, tspan, 5.0; analytic, linear_invariants,
                                     std_rhs)
        prob_remade = SciMLBase.remake(prob; u0 = u0_d64, tspan = tspan_d64)
        @test eltype(prob_remade.f.r_prototype) == Double64
        @test prob_remade.f.analytic === analytic
        @test prob_remade.f.linear_invariants === linear_invariants
        if std_rhs === nothing
            @test prob_remade.f.std_rhs !== prob.f.std_rhs
        elseif std_rhs === f!
            @test prob_remade.f.std_rhs === f!
        else
            @test prob_remade.f.jac_prototype isa SparseMatrixCSC{Double64}
            @test prob_remade.f.std_rhs.f === f!
        end
        # With the lowest compatible version of LinearSolve.jl, sparse matrices with
        # `Double64` entries can only be factorized with Sparspak.jl, which is not
        # loaded in the tests. Hence, an explicit solver is used for the sparse
        # `jac_prototype`.
        alg = std_rhs isa SciMLBase.ODEFunction ? Tsit5() : Rosenbrock23()
        sol = solve(prob_remade, alg)
        @test eltype(sol.u[end]) == Double64
    end

    # Changing the units of `tspan` changes the units of the prototype
    prob = StoichiometricProblem(S, r!, u0 * u"mol", tspan .* u"s", 5.0 / u"s")
    prob_remade = SciMLBase.remake(prob; tspan = (0.0, 1.0) .* u"minute")
    @test eltype(prob_remade.f.r_prototype) == typeof(1.0u"mol" / 1.0u"minute")

    # The size of `u0` is fixed by the stoichiometric matrix
    for prob in probs
        @test_throws "cannot change the size of `u0`" SciMLBase.remake(prob;
                                                                       u0 = [0.5, 0.3,
                                                                           0.2])
    end
end

@testitem "StoichiometricProblem: getproperty and SciML metadata delegation" setup=[
    Imports, TestHelpers] tags=[:misc] begin
    S = [-1 1; 1 -1]
    r!(rates, u, p, t) = (rates .= u; nothing)
    rhs!(du, u, p, t) = (du[1] = u[2] - u[1]; du[2] = -du[1]; nothing)
    u0 = [1.0, 2.0]
    tspan = (0.0, 1.0)
    jac_prototype = [1.0 1.0; 1.0 1.0]
    sparsity = [true true; true true]
    colorvec = [1, 2]

    f = StoichiometricProblem(S, r!, u0, tspan).f
    @test f.mass_matrix === I
    @test f.jac_prototype === nothing
    @test f.sparsity === nothing
    @test f.sys === nothing
    @test f.analytic === nothing
    @test f.linear_invariants === nothing
    @test_throws Exception f.non_existent_field_xyz

    # An `ODEFunction` without `jac_prototype` has neither a sparsity pattern
    f = StoichiometricProblem(S, r!, u0, tspan; std_rhs = SciMLBase.ODEFunction(rhs!)).f
    @test f.jac_prototype === nothing
    @test f.sparsity === nothing

    f = StoichiometricProblem(S, r!, u0, tspan;
                              std_rhs = SciMLBase.ODEFunction(rhs!; jac_prototype)).f
    @test f.mass_matrix === I
    @test f.jac_prototype === jac_prototype
    @test f.sparsity === jac_prototype
    f = StoichiometricProblem(S, r!, u0, tspan;
                              std_rhs = SciMLBase.ODEFunction(rhs!; jac_prototype,
                                                              sparsity, colorvec)).f
    @test f.sparsity === sparsity
    @test f.colorvec === colorvec
end
