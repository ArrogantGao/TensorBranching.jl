using Test

if get(ENV, "TEST_GUROBI", "0") == "1"
    @info "Running Gurobi extension tests"
    using Gurobi
    using TensorBranching
    using Graphs

    @testset "Gurobi extension" begin
        g = path_graph(3)
        J = Float64[1.0, -1.0]
        h = Float64[0.0, 0.5, -0.5]
        bound = QIP_bound(g, J, h; qip_solver=:gurobi)
        @test isfinite(bound)
        val = QIP_value(g, J, h; qip_solver=:gurobi)
        @test isfinite(val)
    end
else
    @info "Skipping Gurobi extension tests; set TEST_GUROBI=1 to enable"
end
