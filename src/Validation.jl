#=

Here, we define the module for the validation of the forward model - six cases (validation/cases.jl) and the checks
applied to each (validation/checks.jl).

The following is how the module is loaded:
    using Validation

=#

module Validation

using Printf
using ForwardModel
using ForwardModel: CM, T2NT, thousands

include("validation/cases.jl")
include("validation/checks.jl")

export Case,
    build_cases,
    partner,
    run_case,
    run_cases,
    survey,
    CHECKS,
    PASS,
    FAIL,
    NOT_APPLICABLE,
    Check,
    failures,
    reference_anomaly,
    run_checks

end
