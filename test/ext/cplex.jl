using Test

if get(ENV, "TEST_CPLEX", "0") == "1"
    @info "Running CPLEX extension tests"
    using CPLEX
    using TensorBranching
    using Graphs

    @testset "CPLEX extension" begin
        g = path_graph(3)
        J = Float64[1.0, -1.0]
        h = Float64[0.0, 0.5, -0.5]
        bound = QIP_bound(g, J, h; qip_solver=:cplex)
        @test isfinite(bound)
        val = QIP_value(g, J, h; qip_solver=:cplex)
        @test isfinite(val)
    end
else
    @info "Skipping CPLEX extension tests; set TEST_CPLEX=1 to enable"
end
