# Flavour-specific slicing drivers promoted from hacked_funcs/.
#
# Public surface:
#   slice_bfs_counting(::MISProblem, ...)             # total IS count
#   slice_bfs_ground_counting(::MISProblem, ...)      # ground IS size + degeneracy
#   slice_dfs_lp_ground_counting(::MISProblem, ...)   # ditto, LP-bound pruned
#   slice_dfs_ground(::SpinGlassProblem, ...)         # ground energy
#   slice_dfs_lp_ground(::SpinGlassProblem, ...)      # ground energy, LP-bound pruned
#   slice_dfs_ground_counting(::SpinGlassProblem, ...) # ground energy + degeneracy
#
# Note: `slice_dfs_lp_ground_counting(::SpinGlassProblem, ...)` would require
# `QIP_solver_bound` / `QIP_solver_value` (Task 2.7 commercial-solver dispatch
# layer). Deferred until those land.

# ---------------------------------------------------------------------------
# MIS — total counting (mis_counting.jl)
# ---------------------------------------------------------------------------

function slice_bfs_counting(p::MISProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, verbose::Int = 0;
                            on_finished_slice = nothing) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.weights)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    size_dict = uniformsize(code, 2)

    while !isempty(unfinished_slices)
        new_slices, new_scs = _slice_bfs_counting(unfinished_slices, slicer, size_dict, verbose)
        verbose ≥ 1 && show_status(new_scs, slicer.sc_target, length(unfinished_slices), length(finished_slices))
        empty!(unfinished_slices)
        for (slice, sc) in zip(new_slices, new_scs)
            if sc ≤ slicer.sc_target
                push!(finished_slices, slice)
                if on_finished_slice !== nothing
                    try
                        on_finished_slice(slice)
                    catch err
                        @warn "on_finished_slice callback failed" exception=(err, catch_backtrace())
                    end
                end
            else
                push!(unfinished_slices, slice)
            end
        end
    end

    return finished_slices
end

function _slice_bfs_counting(unfinished_slices::Vector{SlicedBranch}, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int)
    n = length(unfinished_slices)
    temp_slices = Vector{Vector{SlicedBranch}}(undef, n)
    nt = Threads.nthreads()
    chunks = collect(Iterators.partition(1:n, ceil(Int, n/nt)))

    Threads.@threads for chunk in chunks
        for i in chunk
            branch = unfinished_slices[i]
            cc = complexity(branch)
            if cc.sc ≤ slicer.sc_target
                temp_slices[i] = [branch]
            else
                uncompressed_code = uncompress(branch.code)
                region, loss = ob_region(branch.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
                branches = optimal_branches_counting(branch.p, uncompressed_code, branch.r, slicer, region, size_dict, verbose)
                temp_slices[i] = branches
            end
        end
    end

    new_slices = vcat(temp_slices...)
    new_scs = [complexity(slice).sc for slice in new_slices]

    return new_slices, new_scs
end

# ---------------------------------------------------------------------------
# MIS — ground counting (mis_ground_counting.jl)
# ---------------------------------------------------------------------------

function slice_bfs_ground_counting(p::MISProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, verbose::Int = 0;
                                   on_finished_slice = nothing) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.weights)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    size_dict = uniformsize(code, 2)

    while !isempty(unfinished_slices)
        new_slices, new_scs = _slice_bfs_ground_counting(unfinished_slices, slicer, size_dict, verbose)
        verbose ≥ 1 && show_status(new_scs, slicer.sc_target, length(unfinished_slices), length(finished_slices))
        empty!(unfinished_slices)
        for (slice, sc) in zip(new_slices, new_scs)
            if sc ≤ slicer.sc_target
                push!(finished_slices, slice)
                if on_finished_slice !== nothing
                    try
                        on_finished_slice(slice)
                    catch err
                        @warn "on_finished_slice callback failed" exception=(err, catch_backtrace())
                    end
                end
            else
                push!(unfinished_slices, slice)
            end
        end
    end

    return finished_slices
end

function _slice_bfs_ground_counting(unfinished_slices::Vector{SlicedBranch}, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int)
    n = length(unfinished_slices)
    temp_slices = Vector{Vector{SlicedBranch}}(undef, n)
    nt = Threads.nthreads()
    chunks = collect(Iterators.partition(1:n, ceil(Int, n/nt)))

    Threads.@threads for chunk in chunks
        for i in chunk
            branch = unfinished_slices[i]
            cc = complexity(branch)
            if cc.sc ≤ slicer.sc_target
                temp_slices[i] = [branch]
            else
                uncompressed_code = uncompress(branch.code)
                region, loss = ob_region(branch.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
                branches = optimal_branches_ground_counting(branch.p, uncompressed_code, branch.r, slicer, region, size_dict, verbose)
                temp_slices[i] = branches
            end
        end
    end

    new_slices = vcat(temp_slices...)
    new_scs = [complexity(slice).sc for slice in new_slices]

    return new_slices, new_scs
end

function slice_dfs_lp_ground_counting(p::MISProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, usecuda::Bool, verbose::Int;
                                      on_finished_slice = nothing) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.weights)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    scs = [complexity(initial_branch).sc]
    size_dict = uniformsize(uncompress(initial_branch.code), 2)

    lp_bound = LP_MWIS_with_reduction(initial_branch.p.g, initial_branch.p.weights)
    primal_bound = 0.0
    finished_count = 0

    verbose ≥ 1 && @info "initial lp_bound: $lp_bound"

    while !isempty(unfinished_slices)
        branch_to_slice = popfirst!(unfinished_slices)
        sc_to_slice = popfirst!(scs)

        verbose ≥ 1 && @info "slicing branch with sc: $sc_to_slice"

        cc = complexity(branch_to_slice)
        if cc.sc ≤ slicer.sc_target
            if iszero(cc.sc)
                feasible_solution = branch_to_slice.r
            else
                feasible_solution = solve_slice(branch_to_slice, Float32, usecuda) + branch_to_slice.r
            end
            primal_bound = max(primal_bound, feasible_solution)
            verbose ≥ 1 && @info "feasible solution: $feasible_solution, primal bound: $primal_bound"

            push!(finished_slices, branch_to_slice)
            finished_count += 1
            if on_finished_slice !== nothing
                try
                    on_finished_slice(branch_to_slice)
                catch err
                    @warn "on_finished_slice callback failed" exception=(err, catch_backtrace())
                end
            end
        else
            new_slices, new_scs, lp_scores = _slice_single_lp_mis_ground_counting(branch_to_slice, primal_bound, slicer, size_dict, verbose)
            if !isempty(new_slices)
                for i in length(new_slices):-1:1
                    pushfirst!(unfinished_slices, new_slices[i])
                    pushfirst!(scs, new_scs[i])
                end
            end
        end

        if !isempty(unfinished_slices)
            verbose ≥ 1 && show_status(scs, slicer.sc_target, length(unfinished_slices), finished_count)
        end
    end

    return finished_slices
end

function _slice_single_lp_mis_ground_counting(slice::ST, primal_bound::Float64, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int) where ST

    uncompressed_code = uncompress(slice.code)
    region, loss = ob_region(slice.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
    branches = optimal_branches_ground_counting_induced_sparsity(slice.p, uncompressed_code, slice.r, primal_bound, slicer, region, size_dict, verbose)
    temp_slices = branches

    new_slices = SlicedBranch[]
    new_scs = Int[]
    lp_scores = Float64[]
    for (i, slice) in enumerate(temp_slices)
        lp_score = LP_MWIS_with_reduction(slice.p.g, slice.p.weights) + slice.r
        verbose ≥ 1 && @info "slice $i, lp_score: $lp_score, primal_bound: $primal_bound"
        if lp_score > primal_bound - 0.0001
            push!(lp_scores, lp_score)
            push!(new_scs, complexity(slice).sc)
            push!(new_slices, slice)
        end
    end

    if isempty(lp_scores)
        return new_slices, new_scs, lp_scores
    end

    graph_sizes = [nv(slice.p.g) for slice in new_slices]
    sorted_indices = sortperm(1:length(lp_scores), by = i -> (- lp_scores[i], graph_sizes[i]))

    return new_slices[sorted_indices], new_scs[sorted_indices], lp_scores[sorted_indices]
end

# ---------------------------------------------------------------------------
# SpinGlass — ground (spin_glass_ground.jl)
# ---------------------------------------------------------------------------

function slice_dfs_ground(p::SpinGlassProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, verbose::Int) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.J)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    scs = [complexity(initial_branch).sc]
    size_dict = uniformsize(uncompress(initial_branch.code), 2)

    primal_bound = 0.0
    finished_count = 0

    while !isempty(unfinished_slices)
        branch_to_slice = popfirst!(unfinished_slices)
        sc_to_slice = popfirst!(scs)

        verbose ≥ 1 && @info "slicing branch with sc: $sc_to_slice"

        cc = complexity(branch_to_slice)
        if cc.sc ≤ slicer.sc_target
            push!(finished_slices, branch_to_slice)
            finished_count += 1
        else
            new_slices, new_scs = _slice_single_spin_glass_ground(branch_to_slice, primal_bound, slicer, size_dict, verbose)
            if !isempty(new_slices)
                for i in length(new_slices):-1:1
                    pushfirst!(unfinished_slices, new_slices[i])
                    pushfirst!(scs, new_scs[i])
                end
            end
        end

        if !isempty(unfinished_slices)
            verbose ≥ 1 && show_status(scs, slicer.sc_target, length(unfinished_slices), finished_count)
        end
    end

    return finished_slices
end

function slice_dfs_lp_ground(p::SpinGlassProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, usecuda::Bool, verbose::Int) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.J)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    scs = [complexity(initial_branch).sc]
    unfinished_lp_scores = Float32[]
    size_dict = uniformsize(uncompress(initial_branch.code), 2)

    lp_bound = min(spinglass_linear_LP_bound(initial_branch.p.g, initial_branch.p.J, initial_branch.p.h),
                   QP_bound(initial_branch.p.g, initial_branch.p.J, initial_branch.p.h, time_limit=20.0))
    push!(unfinished_lp_scores, lp_bound)
    primal_bound = 0.0
    finished_count = 0

    verbose ≥ 1 && @info "initial lp_bound: $lp_bound"

    while !isempty(unfinished_slices)
        branch_to_slice = popfirst!(unfinished_slices)
        sc_to_slice = popfirst!(scs)
        lp_to_slice = popfirst!(unfinished_lp_scores)

        verbose ≥ 1 && @info "slicing branch with sc: $sc_to_slice"

        cc = complexity(branch_to_slice)
        if cc.sc ≤ slicer.sc_target
            push!(finished_slices, branch_to_slice)
            finished_count += 1
        else
            new_slices, new_scs, lp_scores = _slice_single_lp_spin_glass_ground(branch_to_slice, primal_bound, slicer, size_dict, verbose)
            if !isempty(new_slices)
                for i in length(new_slices):-1:1
                    pushfirst!(unfinished_slices, new_slices[i])
                    pushfirst!(scs, new_scs[i])
                    pushfirst!(unfinished_lp_scores, lp_scores[i])
                end
            end
            if !isempty(lp_scores) && new_scs[1] <= slicer.sc_target
                if iszero(new_scs[1])
                    feasible_solution = new_slices[1].r
                else
                    feasible_solution = solve_slice(new_slices[1], Float32, usecuda) + new_slices[1].r
                end
                primal_bound = max(primal_bound, feasible_solution)
                verbose ≥ 1 && @info "feasible solution: $feasible_solution, primal bound: $primal_bound"
            end

            if !isempty(unfinished_lp_scores) && abs(maximum(unfinished_lp_scores) - primal_bound) ≤ 1e-4
                verbose ≥ 1 && @info "converged"
                pushfirst!(finished_slices, new_slices[1])
                return finished_slices
            end
        end

        if !isempty(unfinished_slices)
            verbose ≥ 1 && show_status(scs, slicer.sc_target, length(unfinished_slices), finished_count)
        end
    end

    return finished_slices
end

function _slice_single_spin_glass_ground(slice::ST, primal_bound::Float64, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int) where ST

    uncompressed_code = uncompress(slice.code)
    region, loss = ob_region(slice.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
    branches = optimal_branches_ground_induced_sparsity(slice.p, uncompressed_code, slice.r, primal_bound, slicer, region, size_dict, verbose)
    temp_slices = branches

    new_slices = temp_slices
    new_scs = [complexity(slice).sc for slice in temp_slices]

    return new_slices, new_scs
end

function _slice_single_lp_spin_glass_ground(slice::ST, primal_bound::Float64, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int) where ST

    uncompressed_code = uncompress(slice.code)
    region, loss = ob_region(slice.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
    branches = optimal_branches_ground_induced_sparsity(slice.p, uncompressed_code, slice.r, primal_bound, slicer, region, size_dict, verbose)
    temp_slices = branches

    new_slices = SlicedBranch[]
    new_scs = Int[]
    lp_scores = Float32[]
    for (i, slice) in enumerate(temp_slices)
        lp_score = min(spinglass_linear_LP_bound(slice.p.g, slice.p.J, slice.p.h),
                       QP_bound(slice.p.g, slice.p.J, slice.p.h, time_limit=20.0)) + slice.r
        verbose ≥ 1 && @info "slice $i, lp_score: $lp_score, primal_bound: $primal_bound"
        if lp_score > primal_bound - 0.0001
            push!(lp_scores, lp_score)
            push!(new_scs, complexity(slice).sc)
            push!(new_slices, slice)
        end
    end

    if isempty(lp_scores)
        return new_slices, new_scs, lp_scores
    end

    graph_sizes = [nv(slice.p.g) for slice in new_slices]
    sorted_indices = sortperm(1:length(lp_scores), by = i -> (- lp_scores[i], graph_sizes[i]))

    return new_slices[sorted_indices], new_scs[sorted_indices], lp_scores[sorted_indices]
end

# ---------------------------------------------------------------------------
# SpinGlass — ground counting (spin_glass_ground_counting.jl)
# ---------------------------------------------------------------------------

function slice_dfs_ground_counting(p::SpinGlassProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, verbose::Int) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.J)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    scs = [complexity(initial_branch).sc]
    size_dict = uniformsize(uncompress(initial_branch.code), 2)

    primal_bound = 0.0
    finished_count = 0

    while !isempty(unfinished_slices)
        branch_to_slice = popfirst!(unfinished_slices)
        sc_to_slice = popfirst!(scs)

        verbose ≥ 1 && @info "slicing branch with sc: $sc_to_slice"

        cc = complexity(branch_to_slice)
        if cc.sc ≤ slicer.sc_target
            push!(finished_slices, branch_to_slice)
            finished_count += 1
        else
            new_slices, new_scs = _slice_single_spin_glass_ground_counting(branch_to_slice, primal_bound, slicer, size_dict, verbose)
            if !isempty(new_slices)
                for i in length(new_slices):-1:1
                    pushfirst!(unfinished_slices, new_slices[i])
                    pushfirst!(scs, new_scs[i])
                end
            end
        end

        if !isempty(unfinished_slices)
            verbose ≥ 1 && show_status(scs, slicer.sc_target, length(unfinished_slices), finished_count)
        end
    end

    return finished_slices
end

function _slice_single_spin_glass_ground_counting(slice::ST, primal_bound::Float64, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int) where ST

    uncompressed_code = uncompress(slice.code)
    region, loss = ob_region(slice.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
    branches = optimal_branches_ground_counting_induced_sparsity(slice.p, uncompressed_code, slice.r, primal_bound, slicer, region, size_dict, verbose)
    temp_slices = branches

    new_slices = temp_slices
    new_scs = [complexity(slice).sc for slice in temp_slices]

    return new_slices, new_scs
end

# SpinGlass ground-counting LP-bound-pruned driver. Mirrors
# slice_dfs_lp_ground_counting(::MISProblem, ...) but routes primal/bound
# computation through the symbol-dispatched QIP_solver_* layer
# (qip_solver = :scip by default; :gurobi / :cplex via package extensions).
function slice_dfs_lp_ground_counting(p::SpinGlassProblem{INT, VT}, slicer::ContractionTreeSlicer, code::DynamicNestedEinsum{Int}, usecuda::Bool, verbose::Int;
                                       on_finished_slice = nothing,
                                       qip_solver::Symbol = :scip) where {INT, VT}
    initial_branch = SlicedBranch(p, code, zero(eltype(p.J)))
    unfinished_slices = SlicedBranch[initial_branch]
    finished_slices = SlicedBranch[]
    scs = [complexity(initial_branch).sc]
    size_dict = uniformsize(uncompress(initial_branch.code), 2)

    lp_bound = QIP_solver_bound(initial_branch.p.g, initial_branch.p.J, initial_branch.p.h; solver=qip_solver, time_limit=300.0)
    primal_bound = 0.0
    finished_count = 0

    verbose ≥ 1 && @info "initial lp_bound: $lp_bound"

    while !isempty(unfinished_slices)
        branch_to_slice = popfirst!(unfinished_slices)
        sc_to_slice = popfirst!(scs)

        verbose ≥ 1 && @info "slicing branch with sc: $sc_to_slice"

        cc = complexity(branch_to_slice)
        if cc.sc ≤ slicer.sc_target
            push!(finished_slices, branch_to_slice)
            finished_count += 1
            if on_finished_slice !== nothing
                try
                    on_finished_slice(branch_to_slice)
                catch err
                    @warn "on_finished_slice callback failed" exception=(err, catch_backtrace())
                end
            end
            if iszero(cc.sc)
                feasible_solution = branch_to_slice.r
            else
                feasible_solution = QIP_solver_value(branch_to_slice.p.g, branch_to_slice.p.J, branch_to_slice.p.h; solver=qip_solver, time_limit=604800.0) + branch_to_slice.r
            end
            primal_bound = max(primal_bound, feasible_solution)
            verbose ≥ 1 && @info "feasible solution: $feasible_solution, primal bound: $primal_bound"
        else
            verbose ≥ 1 && @info "cc.sc: $(cc.sc)"
            new_slices, new_scs, lp_scores = _slice_single_lp_spin_glass_ground_counting(branch_to_slice, primal_bound, slicer, size_dict, verbose; qip_solver=qip_solver)
            verbose ≥ 1 && @info "new_scs: $(new_scs)"
            if !isempty(new_slices)
                for i in length(new_slices):-1:1
                    pushfirst!(unfinished_slices, new_slices[i])
                    pushfirst!(scs, new_scs[i])
                end
            end
        end

        if !isempty(unfinished_slices)
            verbose ≥ 1 && show_status(scs, slicer.sc_target, length(unfinished_slices), finished_count)
        end
    end

    return finished_slices
end

function _slice_single_lp_spin_glass_ground_counting(slice::ST, primal_bound::Float64, slicer::ContractionTreeSlicer, size_dict::Dict{Int, Int}, verbose::Int; qip_solver::Symbol = :scip) where ST
    uncompressed_code = uncompress(slice.code)
    region, loss = ob_region(slice.p.g, uncompressed_code, slicer, slicer.region_selector, size_dict, verbose)
    branches = optimal_branches_ground_counting_induced_sparsity(slice.p, uncompressed_code, slice.r, primal_bound, slicer, region, size_dict, verbose)
    temp_slices = branches

    n_temp = length(temp_slices)
    lp_score_per = Vector{Float64}(undef, n_temp)
    Threads.@threads for i in 1:n_temp
        slice_i = temp_slices[i]
        lp_score_per[i] = QIP_solver_bound(slice_i.p.g, slice_i.p.J, slice_i.p.h; solver=qip_solver, time_limit=100.0) + slice_i.r
    end

    new_slices = SlicedBranch[]
    new_scs = Int[]
    lp_scores = Float64[]
    for i in 1:n_temp
        slice_i = temp_slices[i]
        lp_score = lp_score_per[i]
        verbose ≥ 1 && @info "slice $i, lp_score: $lp_score, primal_bound: $primal_bound"
        if lp_score > primal_bound - 0.0001
            push!(lp_scores, lp_score)
            push!(new_scs, complexity(slice_i).sc)
            push!(new_slices, slice_i)
        end
    end

    if isempty(lp_scores)
        return new_slices, new_scs, lp_scores
    end

    graph_sizes = [nv(slice.p.g) for slice in new_slices]
    sorted_indices = sortperm(1:length(lp_scores), by = i -> (- lp_scores[i], graph_sizes[i]))

    return new_slices[sorted_indices], new_scs[sorted_indices], lp_scores[sorted_indices]
end
