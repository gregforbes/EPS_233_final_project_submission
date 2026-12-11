#=

Here, we run the 3-D inversion - the magnetization of a block of cells (Li and Oldenburg 1996, Geophysics 61, 394-408).

The following is the problem solved, where W = Dw R Dw combines the depth weighting with the size and roughness terms of
the model objective:
    minimize   |Psi M - dT|^2  +  beta * (M - M0)' W (M - M0)      subject to    M >= lower

=#

### (north, east, down) cell counts of a block built by ForwardModel.block_cells
function block_shape(cells)

    shape = (length(unique(cells[:, 1])), length(unique(cells[:, 3])), length(unique(cells[:, 5])))
    if prod(shape) != size(cells, 1)
        throw(ArgumentError("the cells are not a full block (see ForwardModel.block_cells)"))
    end
    return shape

end

### Depth weighting w of each cell (their Eq. 18): w = (z + z0)^-exponent
function depth_weights(cells, z_obs_meters, exponent = BLOCK.depth_exponent)

    ### z + z0, with z0 the sensor height
    distance = (cells[:, 5] .+ cells[:, 6]) ./ 2 .- z_obs_meters

    return distance .^ (-Float64(exponent))

end

### Build R, the size and roughness terms of a model m (their Eq. 4, before the depth weighting is applied)
function roughness_matrix(
    shape;
    alpha_size = BLOCK.alpha_size,
    alpha_north = BLOCK.alpha_north,
    alpha_east = BLOCK.alpha_east,
    alpha_down = BLOCK.alpha_down,
)

    n = prod(shape)
    R = Float64(alpha_size) .* Matrix{Float64}(I, n, n)

    ### Index of the cell at north step i, east step j, depth step k
    row(i, j, k) = ((i - 1) * shape[2] + (j - 1)) * shape[3] + k

    ### One step north, east and down, each with its coefficient
    steps = (((1, 0, 0), alpha_north), ((0, 1, 0), alpha_east), ((0, 0, 1), alpha_down))

    for ((di, dj, dk), coefficient) in steps
        alpha = Float64(coefficient)
        if alpha == 0
            continue
        end
        for i in 1:(shape[1] - di), j in 1:(shape[2] - dj), k in 1:(shape[3] - dk)
            a, b = row(i, j, k), row(i + di, j + dj, k + dk)

            ### Each pair of neighboring cells contributes alpha (m_a - m_b)^2

            R[a, a] += alpha
            R[b, b] += alpha
            R[a, b] -= alpha
            R[b, a] -= alpha
        end
    end
    return R

end

### Build W, the matrix of the model objective including the depth weighting (their Wm' Wm, Eqs. 4 and 20)
function model_objective_matrix(weights, R)

    return (weights .* R) .* weights'

end

### Precompute the quantities shared by every solve. Returns a named tuple:
### damping_scale      the square of the largest singular value of Psi / w, the kernel weighted as in
###                    their Eqs. 15 to 17; beta = damping * damping_scale
function prepare_block(Psi, weights, R)

    PtP = Psi' * Psi
    W = model_objective_matrix(weights, R)
    G = Psi ./ weights'
    return (
        Psi = Psi,
        PtP = PtP,
        PtP_largest = eigmax(Symmetric(PtP)),
        W = W,
        W_largest = eigmax(Symmetric(W)),
        damping_scale = eigmax(Symmetric(G' * G)),
    )

end

### Solve for M at a single damping value. Returns (M, diagnostics)
function solve_block(
    problem,
    dT,
    damping,
    lower,
    start,
    reference,
    config,
)

    ### 1) Build the system (Psi'Psi + beta W) M = Psi'dT + beta W M0 (compare their Eq. 10)

    beta = damping * problem.damping_scale
    A = problem.PtP .+ beta .* problem.W
    b = problem.Psi' * dT
    if reference !== nothing
        b = b .+ beta .* (problem.W * reference)
    end

    ### 2) Without a lower bound: one direct solve

    iterations, converged = 0, true
    if lower === nothing
        M = A \ b
    else

        ### 3) With a lower bound: projected gradient steps with momentum, restarted whenever the objective increases

        ### Step size no larger than 1 / (largest eigenvalue of A), which guarantees descent
        step = 1.0 / (problem.PtP_largest + beta * problem.W_largest)

        M = start === nothing ? max.(A \ b, lower) : max.(start, lower)
        ahead, momentum, converged = copy(M), 1.0, false
        for iteration in 1:config.max_iterations
            iterations = iteration
            gradient = A * ahead .- b
            M_new = max.(ahead .- step .* gradient, lower)

            ### The objective increased: reset the momentum and step from M
            if dot(gradient, M_new .- M) > 0
                momentum = 1.0
                M_new = max.(M .- step .* (A * M .- b), lower)
            end
            momentum_new = (1 + sqrt(1 + 4 * momentum^2)) / 2
            ahead = M_new .+ (momentum - 1) / momentum_new .* (M_new .- M)
            change = norm(M_new .- M) / max(norm(M_new), 1e-300)
            M, momentum = M_new, momentum_new
            if change < config.tolerance
                converged = true
                break
            end
        end
    end

    ### 4) Compute the data misfit and the model objective (M - M0)' W (M - M0)

    residual = dT .- problem.Psi * M
    departure = reference === nothing ? M : M .- reference
    info = Dict{String,Any}(
        "rms_residual_nanotesla" => sqrt(mean(residual .^ 2)),
        "damping" => Float64(damping),
        "beta" => beta,
        "largest_M_amperes_per_meter" => maximum(abs.(M)),
        "model_objective" => dot(departure, problem.W * departure),
        "iterations" => iterations,
        "converged" => converged,
    )
    return M, info

end

### Find the M which minimizes |Psi M - dT|^2 + beta (M - M0)' W (M - M0), subject to M >= lower. Returns M and a Dict
### of diagnostics
function block_least_squares(
    Psi,
    dT;
    weights = nothing,
    R = nothing,
    damping = BLOCK.damping,
    lower = BLOCK.lower_amperes_per_meter,
    reference = nothing,
    config = BLOCK,
)

    damping > 0 || throw(ArgumentError("the block needs damping above zero, got $(damping)"))
    n = size(Psi, 2)
    weights = weights === nothing ? ones(n) : collect(Float64, weights)
    R = R === nothing ? Matrix{Float64}(I, n, n) : R
    reference = reference === nothing ? nothing : collect(Float64, reference)
    problem = prepare_block(Psi, weights, R)
    M, info = solve_block(problem, dT, damping, lower, nothing, reference, config)
    return M, info

end

### 3-D inversion of a map: solve for M in a block of cells beneath it. Returns (cells, M, diagnostics).
### noise_nanotesla      the noise level of the map, if known. The damping is then the largest value of
###               config.damping_ladder whose misfit does not exceed the noise level (their target misfit,
###               Eq. 3); if none reaches it, the value with the smallest misfit. Otherwise config.damping
###               is used.
function invert_block(
    dT,
    P,
    fhat,
    half_width_meters;
    noise_nanotesla = nothing,
    reference = nothing,
    config = BLOCK,
    kernel = DEFAULT_KERNEL,
)

    ### 1) Build the block of cells and its kernel matrix

    cells = block_cells(half_width_meters, config.bottom_meters, config.cell_width_meters, config.cell_height_meters)
    Psi = kernel_matrix(P, cells, fhat; kernel = kernel)

    ### 2) Build the model objective: the depth weighting (their Eq. 18) applied to the size and roughness terms (their
    ### Eqs. 4 and 20)

    weights = depth_weights(cells, mean(P[:, 3]), config.depth_exponent)
    R = roughness_matrix(
        block_shape(cells);
        alpha_size = config.alpha_size,
        alpha_north = config.alpha_north,
        alpha_east = config.alpha_east,
        alpha_down = config.alpha_down,
    )
    problem = prepare_block(Psi, weights, R)
    reference = reference === nothing ? nothing : collect(Float64, reference)
    solve(damping, start) = solve_block(problem, dT, damping, config.lower_amperes_per_meter, start, reference, config)

    ### 3) Set the damping: fixed when the noise level is not known ...

    n_data = Float64(length(dT))
    if noise_nanotesla === nothing
        M, info = solve(config.damping, nothing)
        info["target_nanotesla"] = NaN
        info["reached_target"] = false
        info["data_misfit"] = NaN
        info["target_data_misfit"] = n_data
        return cells, M, info
    end

    ### ... otherwise decrease it along the ladder until the misfit does not exceed the noise level

    best_M, best_info, start = nothing, nothing, nothing
    for damping in sort(collect(config.damping_ladder); rev = true)
        M, info = solve(damping, start)
        start = M
        if best_info === nothing || info["rms_residual_nanotesla"] < best_info["rms_residual_nanotesla"]
            best_M, best_info = M, info
        end
        if info["rms_residual_nanotesla"] <= noise_nanotesla
            break
        end
    end
    best_info["target_nanotesla"] = Float64(noise_nanotesla)
    best_info["reached_target"] = best_info["rms_residual_nanotesla"] <= noise_nanotesla

    ### Their Eq. 3: the sum of the squared residuals, each divided by the noise level. The target is a value no larger
    ### than the number of data

    best_info["data_misfit"] = n_data * (best_info["rms_residual_nanotesla"] / noise_nanotesla)^2
    best_info["target_data_misfit"] = n_data
    return cells, best_M, best_info

end

### Compute the centroid of the recovered magnetization and its total magnetic moment
function magnetization_summary(cells, M)

    moments = collect(Float64, M) .* volumes(cells)
    centers = hcat((cells[:, 1] .+ cells[:, 2]) ./ 2, (cells[:, 3] .+ cells[:, 4]) ./ 2, (cells[:, 5] .+ cells[:, 6]) ./ 2)
    weight = abs.(moments)
    if sum(weight) == 0
        return fill(NaN, 3), 0.0
    end
    return vec(sum(centers .* weight; dims = 1)) ./ sum(weight), sum(moments)

end

### Build the reference model M0 of a body known before the inversion. Returns one value per cell, in A/m
function reference_model(cells, body)

    ### 1) Compute the overlap length of each cell with the body: north, east and down

    north = max.(min.(cells[:, 2], body.north_meters) .- max.(cells[:, 1], body.south_meters), 0.0)
    east = max.(min.(cells[:, 4], body.east_meters) .- max.(cells[:, 3], body.west_meters), 0.0)
    down = max.(min.(cells[:, 6], body.bottom_meters) .- max.(cells[:, 5], body.top_meters), 0.0)

    ### 2) Compute the fraction of each cell's volume inside the body

    share = (north .* east .* down) ./ volumes(cells)

    return body.magnetization_amperes_per_meter .* share

end

### Build the reference model M0 of a body made of cubes, such as the geological body of a deposit. The magnetization of
### each cube is distributed among the cells of the block in proportion to the shared volume. Returns one value per cell
### of the block, in A/m
function reference_from_cells(cells, body_cells, body_M)

    reference = zeros(size(cells, 1))
    cell_volumes = volumes(cells)
    for row in axes(body_cells, 1)

        ### 1) Compute the overlap length of each cell with this cube: north, east and down

        north = max.(min.(cells[:, 2], body_cells[row, 2]) .- max.(cells[:, 1], body_cells[row, 1]), 0.0)
        east = max.(min.(cells[:, 4], body_cells[row, 4]) .- max.(cells[:, 3], body_cells[row, 3]), 0.0)
        down = max.(min.(cells[:, 6], body_cells[row, 6]) .- max.(cells[:, 5], body_cells[row, 5]), 0.0)

        ### 2) Magnetization of the cube, multiplied by the fraction of each cell's volume which it fills

        reference .+= body_M[row] .* (north .* east .* down) ./ cell_volumes

    end

    return reference

end

### Compute the susceptibility corresponding to each magnetization in M, assuming it is entirely induced by a field of
### F_nanotesla. The paper solves for susceptibility (their Eq. 1), while here it is computed from M afterwards
function induced_susceptibility(M, F_nanotesla)

    ### F / mu0, in A/m, with F converted from nT to T
    ceiling = F_nanotesla * ForwardModel.Config.NT2T / ForwardModel.Config.MU0

    return [value < ceiling ? value / (ceiling - value) : Inf for value in M]

end
