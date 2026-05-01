using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS, OptimalBranching.OptimalBranchingSpinGlass
using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, OMEinsumContractionOrders, Random
using Base.Threads
using TensorBranching: ContractionTreeSlicer, SlicedBranch, complexity
using TensorBranching: slice_bfs_counting, initialize_code, GreedyBrancher, ScoreRS
using OptimalBranching.OptimalBranchingMIS: TensorNetworkSolver
using OMEinsumContractionOrders: TreeSA
using OMEinsum: DynamicNestedEinsum
using OMEinsumContractionOrders: uniformsize
using Test

function _test_slice_bfs_counting(g, weights, sc_target)
    p = MISProblem(g, weights)
    g_problem = GenericTensorNetwork(IndependentSet(g, weights); optimizer=TreeSA())
    count_all_independent_sets = solve(g_problem, CountingAll())[]

    code = initialize_code(g, TreeSA())
    slicer = ContractionTreeSlicer(
        sc_target = sc_target,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    finished_slices = slice_bfs_counting(p, slicer, code, 0)

    @test !isempty(finished_slices)
    all_count_sum = 0.0
    for slice in finished_slices
        sub_g_problem = GenericTensorNetwork(IndependentSet(slice.p.g, slice.p.weights); optimizer=TreeSA())
        all_count_sum += solve(sub_g_problem, CountingAll())[]
    end
    @test all_count_sum == count_all_independent_sets
    return finished_slices
end

@testset "slice_bfs_counting (MIS)" begin
    seed = 12345
    Random.seed!(seed)
    g = SimpleGraph(GenericTensorNetworks.random_diagonal_coupled_graph(20, 20, 0.8))
    weights = UnitWeight(nv(g))
    _test_slice_bfs_counting(g, weights, 10)
end
