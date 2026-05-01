using TensorBranching
using Test

# Two env-var knobs control which testsets run, useful when iterating fast
# during a refactor without paying the full ~45 min wall-time of the suite:
#
#   TB_TESTS=utils,kernelize           # whitelist of testset names to run
#   TB_SLOW=1                          # opt in to slow testsets (currently
#                                      #   `dynamic ob`, ~36 min)
#
# Default behavior (both unset): run every testset *except* the slow ones.
# CI / pre-push verification should set TB_SLOW=1.
const _TB_TESTS_RAW = get(ENV, "TB_TESTS", "")
const _TB_SUBSETS = isempty(_TB_TESTS_RAW) ? String[] : split(_TB_TESTS_RAW, ',', keepempty=false) .|> strip .|> String
const _TB_SLOW = get(ENV, "TB_SLOW", "0") == "1"
const _TB_SLOW_TESTSETS = ("dynamic ob", "slice drivers")

_should_run(name) = (isempty(_TB_SUBSETS) || name in _TB_SUBSETS) &&
                    (name ∉ _TB_SLOW_TESTSETS || _TB_SLOW)

@testset "utils" begin
    _should_run("utils") && include("utils.jl")
end

@testset "tree decomposition" begin
    _should_run("tree decomposition") && include("decompose.jl")
end

@testset "kernelize" begin
    _should_run("kernelize") && include("kernelize.jl")
end

@testset "slice" begin
    _should_run("slice") && include("slice.jl")
end

@testset "dynamic ob" begin
    _should_run("dynamic ob") && include("dynamic_ob.jl")
end

@testset "io" begin
    _should_run("io") && include("io.jl")
end

@testset "extensions" begin
    if _should_run("extensions")
        include("ext/gurobi.jl")
        include("ext/cplex.jl")
    end
end

@testset "slice drivers" begin
    if _should_run("slice drivers")
        include("slice_mis_counting.jl")
        include("slice_mis_ground_counting.jl")
        include("slice_spin_glass_ground.jl")
        include("slice_spin_glass_ground_counting.jl")
        include("generate_branch_spin_glass.jl")
    end
end
