#=

Here, we build Psi, the matrix used by both the forward model and the inversion - dT = Psi * M.

Psi[i, j] is the anomaly at point i from cell j at 1 A/m, in nT per A/m. Both use this single function, which keeps the
two consistent.

The following lists the inputs of kernel_matrix:
    P       (n_obs, 3) observation points; every point must lie above every cell top
    cells   (n_cells, 6) rows of x1, x2, y1, y2, z_top, z_bottom
    fhat    unit vector of Earth's field (see Utils.dircos)
    mhat    unit vector of magnetization; defaults to fhat (induced magnetization only)
    kernel  prism (exact) or dipole (faster approximation; cube-like cells only)

=#

module KernelMatrix

using ..Config: DEFAULT_KERNEL
using ..Utils: as_points, as_cells
using ..Kernels: UNIT_KERNELS

export kernel_matrix

### Psi: one column per cell, its anomaly at every point for 1 A/m. Returns (n_obs, n_cells), in nT per A/m

function kernel_matrix(P, cells, fhat; mhat = fhat, kernel = DEFAULT_KERNEL)

    ### 1) Set up the points as an (n, 3) matrix and the cells as an (n, 6) matrix

    P, cells = as_points(P), as_cells(cells)

    ### 2) Select the kernel for one cell and allocate Psi

    unit = UNIT_KERNELS[kernel]
    Psi = Matrix{Float64}(undef, size(P, 1), size(cells, 1))

    ### 3) Fill one column per cell: its anomaly at every point, for 1 A/m

    for j in axes(cells, 1)

        Psi[:, j] = unit(P, cells[j, :], mhat, fhat)

    end

    return Psi

end

end
