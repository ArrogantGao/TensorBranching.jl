module TensorBranchingGurobiExt

using TensorBranching
using Gurobi
using JuMP
using Graphs

# Lazy Gurobi.Env: created once per Julia session and reused across calls
# to avoid the overhead/license churn of constructing a new environment for
# every QIP_gurobi_bound invocation.
const _GRB_ENV = Ref{Any}()
function _grb_env()
    isassigned(_GRB_ENV) || (_GRB_ENV[] = Gurobi.Env())
    return _GRB_ENV[]
end

"""
    QIP_gurobi_bound(g, J, h; time_limit=10.0, threads=0, verbose=false)

Same QIP formulation as `QIP_bound` but solved with Gurobi instead of SCIP.
Returns the Gurobi objective bound (an upper bound on the true spin-glass
energy maximum) shifted back by `sum(J) + sum(h)`.
"""
function TensorBranching.QIP_gurobi_bound(g::SimpleGraph, J::Vector{T}, h::Vector{T};
                                          time_limit::Float64 = 10.0,
                                          threads::Int = 0,
                                          verbose::Bool = false) where T
    n = nv(g)
    c = [-2*h[i] for i in 1:n]
    for (idx, e) in enumerate(edges(g))
        i = src(e)
        j = dst(e)
        c[i] += -2*J[idx]
        c[j] += -2*J[idx]
    end

    model = Model(() -> Gurobi.Optimizer(_grb_env()))
    verbose ? set_optimizer_attribute(model, "OutputFlag", 1) : set_silent(model)
    set_time_limit_sec(model, time_limit)
    threads > 0 && set_optimizer_attribute(model, "Threads", threads)

    @variable(model, x[1:n], Bin)

    quadratic_terms = [4*J[idx] * x[src(e)] * x[dst(e)] for (idx, e) in enumerate(edges(g))]
    quadratic_obj = isempty(quadratic_terms) ? 0.0 : sum(quadratic_terms)

    linear_obj = isempty(c) ? 0.0 : sum(c[i] * x[i] for i in 1:n)
    @objective(model, Max, quadratic_obj + linear_obj)

    t0 = time()
    optimize!(model)
    elapsed = time() - t0

    status = termination_status(model)
    println("QIP_gurobi_bound: solver finished in $(round(elapsed; digits=3)) s (time_limit=$(time_limit) s, status=$status)")

    J_sum = isempty(J) ? zero(T) : sum(J)
    h_sum = isempty(h) ? zero(T) : sum(h)

    try
        obj_bound = objective_bound(model)
        return obj_bound + J_sum + h_sum
    catch e
        error("QIP_gurobi_bound: failed to get objective bound from Gurobi (status=$status): $e")
    end
end


"""
    QIP_value_gurobi(g, J, h; time_limit=10.0, threads=0, verbose=false)

Same QIP formulation as `QIP_gurobi_bound` but returns the *primal*
`objective_value` of the best feasible solution found by Gurobi. Returns
`-Inf` if no feasible point was found.
"""
function TensorBranching.QIP_value_gurobi(g::SimpleGraph, J::Vector{T}, h::Vector{T};
                                          time_limit::Float64 = 10.0,
                                          threads::Int = 0,
                                          verbose::Bool = false) where T
    n = nv(g)
    c = [-2*h[i] for i in 1:n]
    for (idx, e) in enumerate(edges(g))
        i = src(e)
        j = dst(e)
        c[i] += -2*J[idx]
        c[j] += -2*J[idx]
    end

    model = Model(() -> Gurobi.Optimizer(_grb_env()))
    verbose ? set_optimizer_attribute(model, "OutputFlag", 1) : set_silent(model)
    set_time_limit_sec(model, time_limit)
    threads > 0 && set_optimizer_attribute(model, "Threads", threads)

    @variable(model, x[1:n], Bin)

    quadratic_terms = [4*J[idx] * x[src(e)] * x[dst(e)] for (idx, e) in enumerate(edges(g))]
    quadratic_obj = isempty(quadratic_terms) ? 0.0 : sum(quadratic_terms)

    linear_obj = isempty(c) ? 0.0 : sum(c[i] * x[i] for i in 1:n)
    @objective(model, Max, quadratic_obj + linear_obj)

    t0 = time()
    optimize!(model)
    elapsed = time() - t0

    status = termination_status(model)
    println("QIP_value_gurobi: solver finished in $(round(elapsed; digits=3)) s (time_limit=$(time_limit) s, status=$status)")

    J_sum = isempty(J) ? zero(T) : sum(J)
    h_sum = isempty(h) ? zero(T) : sum(h)

    if primal_status(model) != JuMP.MOI.FEASIBLE_POINT
        @warn "QIP_value_gurobi: no feasible point found (status=$status, primal_status=$(primal_status(model))); returning -Inf"
        return -Inf
    end

    try
        obj_val = objective_value(model)
        return obj_val + J_sum + h_sum
    catch e
        error("QIP_value_gurobi: failed to get objective value from Gurobi (status=$status): $e")
    end
end

end # module
