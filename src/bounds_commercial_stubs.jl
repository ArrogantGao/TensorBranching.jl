# Stubs for commercial-solver bound functions. Methods are loaded by
# ext/TensorBranchingGurobiExt.jl and ext/TensorBranchingCPLEXExt.jl when
# the corresponding solver package is loaded by the user.
#
# Without `using Gurobi` (resp. CPLEX), calling QIP_gurobi_bound (resp.
# QIP_cplex_bound) raises `MethodError` — the dispatcher in utils.jl
# catches this and points the user at how to enable the extension.

function QIP_gurobi_bound end
function QIP_value_gurobi  end
function QIP_cplex_bound   end
function QIP_value_cplex   end
