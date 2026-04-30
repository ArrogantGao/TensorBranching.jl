using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS, OptimalBranching.OptimalBranchingSpinGlass
using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, OMEinsumContractionOrders, Random
using Base.Threads
using TensorBranching: ContractionTreeSlicer, SlicedBranch, complexity
using TensorBranching: slice_dfs_ground, initialize_code, GreedyBrancher, ScoreRS
using OptimalBranching.OptimalBranchingMIS: TensorNetworkSolver
using OMEinsumContractionOrders: TreeSA
using OMEinsum: DynamicNestedEinsum
using OMEinsumContractionOrders: uniformsize
using Test

function _test_slice_dfs_ground(g, J, h, sc_target)
    p = SpinGlassProblem(g, J, h)
    g_problem = GenericTensorNetwork(SpinGlass(g, J, h); optimizer=TreeSA())
    maximum_spin_glass_result = solve(g_problem, SizeMax())[].n

    code = initialize_code(g, TreeSA())
    slicer = ContractionTreeSlicer(
        sc_target = sc_target,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    finished_slices = slice_dfs_ground(p, slicer, code, 0)
    @test !isempty(finished_slices)

    max_sum = -Inf
    for slice in finished_slices
        sub_g_problem = GenericTensorNetwork(SpinGlass(slice.p.g, slice.p.J, slice.p.h); optimizer=TreeSA())
        sub_max = solve(sub_g_problem, SizeMax())[].n + slice.r
        max_sum = max(max_sum, sub_max)
    end
    @test abs(max_sum - maximum_spin_glass_result) < 1e-9
    return finished_slices
end

@testset "slice_dfs_ground (SpinGlass)" begin
    Random.seed!(12345)
    g = random_regular_graph(20, 3)
    J = Float32.(2.0 .* rand(Bool, ne(g)) .- 1.0)
    h = Float32.(2.0 .* rand(Bool, nv(g)) .- 1.0)
    _test_slice_dfs_ground(g, J, h, 10)
end
