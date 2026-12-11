#=

Here, we run the forward model itself - dT = Psi * M.

Psi contains the geometry (the anomaly of each cell at every point, for 1 A/m), while M contains the magnetizations, in
A/m, one per cell. Psi is built in helper/kernel_matrix.jl, where its inputs are described.

=#

module Model

using ..Config: DEFAULT_KERNEL
using ..KernelMatrix: kernel_matrix

export forward

### dT = Psi * M: the total-field anomaly at every observation point

function forward(P, cells, M, fhat; mhat = fhat, kernel = DEFAULT_KERNEL)

    ### 1) Build Psi: the anomaly of each cell at every point, for 1 A/m (helper/kernel_matrix.jl)

    Psi = kernel_matrix(P, cells, fhat; mhat = mhat, kernel = kernel)

    ### 2) Compute dT = Psi * M

    return Psi * M

end

end
