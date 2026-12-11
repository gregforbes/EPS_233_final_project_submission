#=

Here, we define the module for the inversion model - from a magnetic map to the sources which produce it (Blakely 1995;
Li and Oldenburg 1996).

The 2-D inversion is in inversion_2d.jl, the 3-D inversion is in inversion_3d.jl, and the settings of both are in
config.jl.

The following is how the module is loaded:
    using InversionModel

=#

module InversionModel

using LinearAlgebra
using Printf
using Random
using Statistics

using FFTW

using ForwardModel

### Psi, from the forward model (helper/kernel_matrix.jl): the same function serves both
using ForwardModel: kernel_matrix

include("inversion_model/config.jl")
include("helper/least_squares.jl")
include("inversion_model/inversion_2d.jl")
include("inversion_model/inversion_3d.jl")
include("inversion_model/validation.jl")

export DIMENSIONS,
    DEFAULT_DIMENSION,
    REFERENCES,
    DEFAULT_REFERENCE,
    WRONG_DEPTH_SHIFT_METERS,
    MINE_BLOCKS,
    BLOCK,
    reference_model,
    reference_from_cells,
    block_least_squares,
    block_shape,
    depth_weights,
    induced_susceptibility,
    invert_block,
    magnetization_summary,
    model_objective_matrix,
    roughness_matrix,
    EULER,
    LAYER,
    SCORE,
    SWEEP,
    NOISE_CASES,
    DEFAULT_NOISE_CASE,
    with_changes,
    EulerEstimate,
    euler_estimate,
    euler_solutions,
    field_and_gradients,
    upward_continue,
    layer_cells,
    least_squares,
    solve_magnetization,
    volumes,
    kernel_matrix,
    source_summary,
    survey_noise

end
