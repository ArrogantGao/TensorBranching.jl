module TensorBranching

using OptimalBranching
using OptimalBranching.OptimalBranchingCore, OptimalBranching.OptimalBranchingMIS

using GenericTensorNetworks, ProblemReductions
using Graphs, TropicalNumbers, OMEinsum, AbstractTrees, TreeWidthSolver, OMEinsumContractionOrders
using JuMP, SCIP
using JLD2, Random, UnicodePlots, CSV, DataFrames
using Base.Threads

# types
export AbstractRegionSelector, ScoreRS
export AbstractSlicer, ContractionTreeSlicer
export AbstractRefiner, TreeSARefiner, ReoptimizeRefiner
export AbstractBrancher, GreedyBrancher, FixedPointBrancher
export AbstractReducer, MISReducer, XiaoReducer, TensorNetworkReducer

export SlicedBranch, CompressedEinsum

# tree decomposition
export decompose, max_bag
export order2eincode, eincode2order
export compress, uncompress

# omeinsum interface
export mis_complexity, auto_slicing, random_ksg, contraction_peak_memory, contraction_all_memory

# bound helpers (SCIP-based)
export LP_MWIS, LP_MWIS_with_reduction, IP_MWIS, IP_MWIS_with_reduction
export quick_feasible_solution
export spinglass_linear_IP, spinglass_linear_LP_bound, QP_bound
export induced_spin_glass_subproblem
export QIP_bound, QIP_value, QIP_solver_bound, QIP_solver_value
export QIP_gurobi_bound, QIP_value_gurobi, QIP_cplex_bound, QIP_value_cplex

# dynamic ob
export kernelize, initialize_code, contract_slices
export slice, slice_bfs, slice_bfs_rw, slice_dfs_lp
export slice_bfs_counting, slice_bfs_ground_counting
export slice_dfs_ground, slice_dfs_ground_counting
export slice_dfs_lp_ground, slice_dfs_lp_ground_counting
export dynamic_ob_mis
export optimal_branches_ground_counting, optimal_branches_ground_counting_induced_sparsity, optimal_branches_counting

#io
export saveslices, loadslices

include("types.jl")
include("eo2ct.jl")
include("utils.jl")
include("bounds_commercial_stubs.jl")
include("decompose.jl")

# dynamic ob
include("dynamic_ob.jl")
include("kernelize.jl")
include("slice.jl")
include("branch.jl")
include("slice_drivers.jl")
include("refine.jl")

# io functions
include("io.jl")

end
