#=

Here, we define the module for the magnetic forward model (Blakely 1995, section 9.3), with a choice between the prism
and the dipole kernel. Each file in forward_model/ is a submodule.

The following is how the module is loaded:
    using ForwardModel

=#

module ForwardModel

### Submodules, one per file, in dependency order

### Config: model settings (field, survey, grid, body, validation)
include("forward_model/config.jl")

### Utils: geometry (directions, grids, cells)
include("forward_model/utils.jl")

### Magnetization: conversion from susceptibility to magnetization
include("forward_model/magnetization.jl")

### Kernels: the anomaly of one cell (Blakely Eqs. 9.18 and 9.19)
include("forward_model/kernels.jl")

### KernelMatrix: Psi, the anomaly of each cell at every point; shared with the inversion, so it is kept in helper/
include("helper/kernel_matrix.jl")

### Model: the anomaly of all cells, dT = Psi M
include("forward_model/model.jl")

### Body: the cells of the synthetic deposit
include("forward_model/body.jl")

### Exported names, for `using ForwardModel`

using .Config, .Utils, .Magnetization, .Kernels, .KernelMatrix, .Model, .Body

export forward,
    kernel_matrix,
    induced_magnetization,
    dircos,
    cube_cells,
    block_cells,
    build_body,
    observation_grid,
    linspace,
    shell_limits_meters,
    SYNTHETIC_FIELD,
    GRID,
    BODY,
    SYNTHETIC_SURVEY,
    VALIDATION,
    KERNELS,
    DEFAULT_KERNEL

end
