using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS, OptimalBranching.OptimalBranchingSpinGlass
using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, OMEinsumContractionOrders, Random
using Base.Threads
using TensorBranching: ContractionTreeSlicer, SlicedBranch, complexity
using TensorBranching: slice_dfs_ground_counting, initialize_code, GreedyBrancher, ScoreRS
using OptimalBranching.OptimalBranchingMIS: TensorNetworkSolver
using OMEinsumContractionOrders: TreeSA
using OMEinsum: DynamicNestedEinsum
using OMEinsumContractionOrders: uniformsize
using Test

function _test_slice_dfs_ground_counting(g, J, h, sc_target)
    p = SpinGlassProblem(g, J, h)
    g_problem = GenericTensorNetwork(SpinGlass(g, J, h); optimizer=TreeSA())
    count_max = solve(g_problem, CountingMax())[]
    spin_glass_size = count_max.n[1]
    spin_glass_count = count_max.c[1]

    code = initialize_code(g, TreeSA())
    slicer = ContractionTreeSlicer(
        sc_target = sc_target,
        table_solver = TensorNetworkSolver(),
        region_selector = ScoreRS(n_max=10),
        brancher = GreedyBrancher()
    )

    finished_slices = slice_dfs_ground_counting(p, slicer, code, 0)
    @test !isempty(finished_slices)

    count_sum = 0.0
    for slice in finished_slices
        sub_g_problem = GenericTensorNetwork(SpinGlass(slice.p.g, slice.p.J, slice.p.h); optimizer=TreeSA())
        sub_res = solve(sub_g_problem, CountingMax())[]
        sub_size = sub_res.n[1] + slice.r
        if abs(sub_size - spin_glass_size) < 1e-4
            count_sum += sub_res.c[1]
        end
    end
    @test count_sum == spin_glass_count
    return finished_slices
end

@testset "slice_dfs_ground_counting (SpinGlass)" begin
    Random.seed!(123456)
    g = Graphs.grid([10, 10])
    J = Float32.(2.0 * rand(Bool, ne(g)) .- 1.0)
    h = Float32.(ones(Float32, nv(g)) * 0.5)
    _test_slice_dfs_ground_counting(g, J, h, 10)
end
