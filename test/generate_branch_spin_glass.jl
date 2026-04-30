using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS, OptimalBranching.OptimalBranchingSpinGlass
using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, OMEinsumContractionOrders, Random
using TensorBranching
using TensorBranching: ContractionTreeSlicer, SlicedBranch, initialize_code, GreedyBrancher, ScoreRS
using OptimalBranching.OptimalBranchingMIS: TensorNetworkSolver
using OMEinsumContractionOrders: TreeSA
using OMEinsum: DynamicNestedEinsum
using OMEinsumContractionOrders: uniformsize
using Test

const BitBasis = OptimalBranching.OptimalBranchingCore.BitBasis
const generate_branch_no_reduction_spin_glass = getfield(TensorBranching, :generate_branch_no_reduction_spin_glass)

function _test_fix_vertex_branching(g, J, h, fixed_vertex::Int)
    p = SpinGlassProblem(g, J, h)
    g_problem = GenericTensorNetwork(SpinGlass(g, J, h); optimizer=TreeSA())
    count_max = solve(g_problem, CountingMax())[]
    total_size = count_max.n[1]
    total_count = count_max.c[1]

    code = initialize_code(g, TreeSA())
    size_dict = uniformsize(code, 2)

    slicer = ContractionTreeSlicer(
        sc_target = 100,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    region = [fixed_vertex]
    INT = BitBasis.longinttype(length(region), 2)
    removed_vertices_list = [fixed_vertex]

    branch_sizes = Float64[]
    branch_counts = Float64[]
    for config in (INT(1), INT(0))
        branch = generate_branch_no_reduction_spin_glass(
            p, code, removed_vertices_list, config, slicer, size_dict, region
        )
        if nv(branch.p.g) > 0
            sub_problem = GenericTensorNetwork(
                SpinGlass(branch.p.g, branch.p.J, branch.p.h); optimizer=TreeSA()
            )
            sub_result = solve(sub_problem, CountingMax())[]
            push!(branch_sizes, sub_result.n[1] + branch.r)
            push!(branch_counts, sub_result.c[1])
        else
            push!(branch_sizes, branch.r)
            push!(branch_counts, 1.0)
        end
    end

    max_branch_size = maximum(branch_sizes)
    valid = [i for i in 1:length(branch_sizes) if abs(branch_sizes[i] - max_branch_size) < 1e-9]
    sum_count = sum(branch_counts[i] for i in valid)
    @test abs(total_size - max_branch_size) < 1e-9
    @test abs(sum_count - total_count) < 1e-6
end

function _test_fix_three_adjacent_vertices(g, J, h, region::Vector{Int})
    p = SpinGlassProblem(g, J, h)
    g_problem = GenericTensorNetwork(SpinGlass(g, J, h); optimizer=TreeSA())
    count_max = solve(g_problem, CountingMax())[]
    total_size = count_max.n[1]
    total_count = count_max.c[1]

    code = initialize_code(g, TreeSA())
    size_dict = uniformsize(code, 2)

    slicer = ContractionTreeSlicer(
        sc_target = 100,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    INT = BitBasis.longinttype(length(region), 2)
    branch_counts = Float64[]
    branch_sizes = Float64[]
    for config in 0:7
        val = INT(config)
        branch = generate_branch_no_reduction_spin_glass(p, code, region, val, slicer, size_dict, region)
        if nv(branch.p.g) > 0
            branch_problem = GenericTensorNetwork(SpinGlass(branch.p.g, branch.p.J, branch.p.h); optimizer=TreeSA())
            branch_result = solve(branch_problem, CountingMax())[]
            push!(branch_sizes, branch_result.n[1] + branch.r)
            push!(branch_counts, branch_result.c[1])
        else
            push!(branch_sizes, branch.r)
            push!(branch_counts, abs(branch.r - total_size) < 1e-12 ? 1.0 : 0.0)
        end
    end

    max_branch_size = maximum(branch_sizes)
    valid = [i for i in 1:8 if abs(branch_sizes[i] - max_branch_size) < 1e-12]
    sum_count = sum(branch_counts[i] for i in valid)
    @test abs(total_size - max_branch_size) < 1e-12
    @test abs(sum_count - total_count) < 1e-6
end

@testset "generate_branch_no_reduction_spin_glass" begin
    Random.seed!(12345)

    g1 = random_regular_graph(10, 3)
    J1 = ones(Float32, ne(g1))
    h1 = zeros(Float32, nv(g1))
    _test_fix_vertex_branching(g1, J1, h1, 1)

    g2 = random_regular_graph(10, 3)
    J2 = rand(Float64, ne(g2)) .- 0.5
    h2 = rand(Float64, nv(g2)) .- 0.5
    _test_fix_vertex_branching(g2, J2, h2, 5)

    g3 = random_regular_graph(20, 3)
    J3 = ones(Float32, ne(g3))
    h3 = zeros(Float32, nv(g3))
    _test_fix_vertex_branching(g3, J3, h3, 1)

    g4 = random_regular_graph(16, 3)
    J4 = ones(Float32, ne(g4))
    h4 = zeros(Float32, nv(g4))
    nbrs = collect(neighbors(g4, 1))
    if length(nbrs) >= 2
        _test_fix_three_adjacent_vertices(g4, J4, h4, [1, nbrs[1], nbrs[2]])
    end

    g5 = random_regular_graph(16, 3)
    J5 = rand(Float64, ne(g5)) .- 0.5
    h5 = rand(Float64, nv(g5)) .- 0.5
    nbrs5 = collect(neighbors(g5, 1))
    if length(nbrs5) >= 2
        _test_fix_three_adjacent_vertices(g5, J5, h5, [1, nbrs5[1], nbrs5[2]])
    end
end
