# TensorBranching.jl

[![Coverage](https://codecov.io/gh/ArrogantGao/TensorBranching.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/ArrogantGao/TensorBranching.jl)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ArrogantGao.github.io/TensorBranching.jl/dev/)

This package combines branch-and-reduce with tensor-network contraction to
solve combinatorial optimization problems on sparse graphs. It supports the
maximum independent set (MIS) problem and (since this branch) spin-glass
ground-state problems, and provides top-level slicing drivers for both.

### Top-level slicing drivers

| Driver | Problem type | Variant |
| --- | --- | --- |
| `slice_bfs_counting`            | `MISProblem`        | total IS count |
| `slice_bfs_ground_counting`     | `MISProblem`        | ground IS size + degeneracy |
| `slice_dfs_lp_ground_counting`  | `MISProblem`        | ground IS size + degeneracy, LP-bound pruned |
| `slice_dfs_ground`              | `SpinGlassProblem`  | ground energy |
| `slice_dfs_lp_ground`           | `SpinGlassProblem`  | ground energy, LP-bound pruned |
| `slice_dfs_ground_counting`     | `SpinGlassProblem`  | ground energy + degeneracy |
| `slice_dfs_lp_ground_counting`  | `SpinGlassProblem`  | ground energy + degeneracy, LP-bound pruned |

LP-pruned drivers route their bound and primal-value computation through a
symbol-dispatched `qip_solver` keyword (`:scip` by default; `:gurobi` /
`:cplex` available via package extensions when those packages are loaded —
no commercial license required for the default path).

### Optional commercial-solver extensions

Gurobi and CPLEX are wired up as Julia package extensions. They stay out of
the default install — `Pkg.add("TensorBranching")` works on machines without
licenses. To enable them, simply load the corresponding solver package in
your session:

```julia
using TensorBranching
using Gurobi   # loads ext/TensorBranchingGurobiExt.jl
QIP_bound(g, J, h; qip_solver=:gurobi)

using CPLEX    # loads ext/TensorBranchingCPLEXExt.jl
QIP_bound(g, J, h; qip_solver=:cplex)
```

## Usage

```julia
using TensorBranching
```

For fast contraction on CPU, use
```julia
using TropicalGEMM
```

For fast contraction on GPU, use
```julia
using CUDA, CuTropicalGEMM
```

## Example

```julia
julia> using TensorBranching, Graphs, TropicalGEMM

julia> g = random_regular_graph(100, 3)
{100, 150} undirected simple Int64 graph

julia> slicer = ContractionTreeSlicer(sc_target = 10)
ContractionTreeSlicer(10, :sc_score, 100.0:1.0:100.0, 1, 100, MaxIntersectRS(20, :mincut, :num_uniques), OptimalBranchingMIS.TensorNetworkSolver(true), OptimalBranchingCore.IPSolver(HiGHS.Optimizer, 20, 2.0, false))

julia> dynamic_ob_mis(g, slicer = slicer)
[ Info: kernelized graph: {84, 133} simple graph
[ Info: branches: 2
44

julia> using EliminateGraphs

julia> mis2(EliminateGraph(g))
44

```
