using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS, OptimalBranching.OptimalBranchingSpinGlass
using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, OMEinsumContractionOrders, Random
using Base.Threads
using TensorBranching: ContractionTreeSlicer, SlicedBranch, complexity
using TensorBranching: slice_bfs_ground_counting, slice_dfs_lp_ground_counting,
                       initialize_code, GreedyBrancher, ScoreRS
using OptimalBranching.OptimalBranchingMIS: TensorNetworkSolver
using OMEinsumContractionOrders: TreeSA
using OMEinsum: DynamicNestedEinsum
using OMEinsumContractionOrders: uniformsize
using Test

function _test_slice_bfs_ground_counting(g, weights, sc_target)
    p = MISProblem(g, weights)
    g_problem = GenericTensorNetwork(IndependentSet(g, weights); optimizer=TreeSA())
    count_maximum_independent_sets = solve(g_problem, CountingMax())[]
    mis_size = count_maximum_independent_sets.n[1]
    mis_count = count_maximum_independent_sets.c[1]

    code = initialize_code(g, TreeSA())
    slicer = ContractionTreeSlicer(
        sc_target = sc_target,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    finished_slices = slice_bfs_ground_counting(p, slicer, code, 0)
    @test !isempty(finished_slices)

    mis_count_sum = 0.0
    for slice in finished_slices
        sub_g_problem = GenericTensorNetwork(IndependentSet(slice.p.g, slice.p.weights); optimizer=TreeSA())
        sub_res = solve(sub_g_problem, CountingMax())[]
        sub_mis_size = sub_res.n[1] + slice.r
        if abs(sub_mis_size - mis_size) < 1e-12
            mis_count_sum += sub_res.c[1]
        end
    end
    @test mis_count_sum == mis_count
    return finished_slices
end

function _test_slice_dfs_lp_ground_counting(g, weights, sc_target)
    p = MISProblem(g, weights)
    g_problem = GenericTensorNetwork(IndependentSet(g, weights); optimizer=TreeSA())
    count_maximum_independent_sets = solve(g_problem, CountingMax())[]
    mis_size = count_maximum_independent_sets.n[1]
    mis_count = count_maximum_independent_sets.c[1]

    code = initialize_code(g, TreeSA())
    slicer = ContractionTreeSlicer(
        sc_target = sc_target,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    finished_slices = slice_dfs_lp_ground_counting(p, slicer, code, false, 0)
    @test !isempty(finished_slices)

    mis_count_sum = 0.0
    for slice in finished_slices
        sub_g_problem = GenericTensorNetwork(IndependentSet(slice.p.g, slice.p.weights); optimizer=TreeSA())
        sub_res = solve(sub_g_problem, CountingMax())[]
        sub_mis_size = sub_res.n[1] + slice.r
        if abs(sub_mis_size - mis_size) < 1e-12
            mis_count_sum += sub_res.c[1]
        end
    end
    @test mis_count_sum == mis_count
    return finished_slices
end

@testset "slice_bfs_ground_counting (MIS)" begin
    Random.seed!(12345)
    g = SimpleGraph(GenericTensorNetworks.random_diagonal_coupled_graph(20, 20, 0.8))
    weights = UnitWeight(nv(g))
    _test_slice_bfs_ground_counting(g, weights, 10)
end

@testset "slice_dfs_lp_ground_counting (MIS)" begin
    Random.seed!(1234567)
    g = SimpleGraph(GenericTensorNetworks.random_diagonal_coupled_graph(20, 20, 0.8))
    weights = ones(nv(g))
    _test_slice_dfs_lp_ground_counting(g, weights, 10)
end
