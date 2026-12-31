#=
Checks that the prototype still agrees with the steady-state model:
    julia --project=. examples/methane_reformer/simulator_prototype/check_prototype.jl
=#
include("proto3.jl")

using Test
using OrdinaryDiffEq

@testset "Simulator prototype" begin
    @testset "The steady solution is an equilibrium (100 stations)" begin
        q, _ = make_par(n = 100, legacy = true)
        steady, _ = steady_state(q)
        rates = similar(steady)
        rhs!(rates, steady, q, 0.0)

        println("largest |dT/dt| at the steady solution: ", maximum(abs, rates), " K/s")
        @test maximum(abs, rates) < 1e-5
    end

    @testset "It settles there from 600 K in 8 h (50 stations)" begin
        q, _ = make_par(n = 50, legacy = true)
        steady, _ = steady_state(q)

        solution = solve(ODEProblem((du, u, p, t) -> rhs!(du, u, q, t), fill(600.0, nstates(q)), (0.0, 8 * 3600.0)), FBDF(); abstol = 1e-4, reltol = 1e-7, save_everystep = false)

        println("largest error after 8 h: ", maximum(abs, solution.u[end] .- steady), " K")
        @test maximum(abs, solution.u[end] .- steady) < 0.01
    end
end
