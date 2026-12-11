#=

Here, we define the numerical routines used by both inversions - cell volumes, and least squares with or without
damping.

=#

### Volume of each cell, in cubic meters
function volumes(cells)

    cells = cells isa AbstractVector ? reshape(cells, 1, :) : cells
    return @. (cells[:, 2] - cells[:, 1]) * (cells[:, 4] - cells[:, 3]) * (cells[:, 6] - cells[:, 5])

end

### Solve for the magnetizations M which minimize |Psi * M - dT|. Returns M and a Dict of diagnostics
function least_squares(Psi, dT; damping = 0.0)

    damping >= 0 || throw(ArgumentError("damping must be zero or positive, got $(damping)"))

    ### 1) Compute the singular values of Psi: its size, rank and condition number

    decomposition = svd(Psi)
    singular = decomposition.S
    largest = isempty(singular) ? 0.0 : singular[1]
    smallest = isempty(singular) ? 0.0 : singular[end]
    cutoff = eps(Float64) * max(size(Psi)...) * largest
    rank = count(>(cutoff), singular)

    ### 2) Solve for M, with the regularization term when damping is set

    beta = damping * largest^2
    if beta > 0
        M = (Psi' * Psi + beta * I) \ (Psi' * dT)
    else
        kept = 1:rank
        M = decomposition.V[:, kept] * ((decomposition.U[:, kept]' * dT) ./ singular[kept])
    end

    ### 3) Compute the misfit and the norm of M

    residual = dT .- Psi * M
    diagnostics = Dict{String,Any}(
        "condition" => smallest > 0 ? largest / smallest : Inf,
        "rank" => rank,
        "rms_residual_nanotesla" => sqrt(mean(residual .^ 2)),
        "beta" => beta,
        "largest_M_amperes_per_meter" => isempty(M) ? 0.0 : maximum(abs.(M)),
    )
    return M, diagnostics

end
