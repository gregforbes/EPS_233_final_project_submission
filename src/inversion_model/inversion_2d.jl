#=

Here, we run the 2-D inversion - from a magnetic map to a single sheet of cells at the depth given by Euler's equation
(Blakely 1995, sections 10.2.1 and 10.3.2).

The file has three parts, in order of use, which are the gradients and upward continuation of the map, depth from
Euler's equation, and magnetization by least squares.

=#

### Part 1: the gradients of a gridded map, and upward continuation, by Fourier transform

### Return the grid with `pad` extra points on every side, tapered linearly to zero at the outer edge
function pad_linear_ramp(grid, pad)

    n_north, n_east = size(grid)
    padded = zeros(n_north + 2 * pad, n_east + 2 * pad)
    inner_north = (pad + 1):(pad + n_north)
    inner_east = (pad + 1):(pad + n_east)
    padded[inner_north, inner_east] = grid

    ### North and south first, then east and west, so that the corners are tapered as well

    ### k = 0 is the outermost point
    for k in 0:(pad - 1)
        padded[k + 1, inner_east] = k .* (grid[1, :] ./ pad)
        padded[end - k, inner_east] = k .* (grid[end, :] ./ pad)
    end
    west_edge = padded[:, pad + 1]
    east_edge = padded[:, pad + n_east]
    for k in 0:(pad - 1)
        padded[:, k + 1] = k .* (west_edge ./ pad)
        padded[:, end - k] = k .* (east_edge ./ pad)
    end
    return padded

end

### Return the frequency of each term of a Fourier transform of n points with spacing d, in cycles per unit (as
### numpy.fft.fftfreq)
function fft_frequencies(n, d)

    counts = vcat(0:((n - 1) ÷ 2), (-(n ÷ 2)):-1)
    return counts .* (1.0 / (n * d))

end

### Compute the Fourier transform of the grid after padding with a taper to zero. Returns F, k_north, k_east, pad
function _transform(grid, spacing_meters, pad_meters)

    pad = round(Int, pad_meters / spacing_meters)
    padded = pad_linear_ramp(grid, pad)

    ### A column: one value per row
    k_north = 2 * pi .* fft_frequencies(size(padded, 1), spacing_meters)

    ### A row: one value per column
    k_east = permutedims(2 * pi .* fft_frequencies(size(padded, 2), spacing_meters))

    return fft(padded), k_north, k_east, pad

end

### Compute the inverse transform and remove the padding
function _back(F, pad)

    full = real(ifft(F))
    return full[(pad + 1):(end - pad), (pad + 1):(end - pad)]

end

### Compute the map and its three gradients, optionally at a level continue_up_meters higher
function field_and_gradients(grid, spacing_meters, pad_meters, continue_up_meters = 0.0)

    F, k_north, k_east, pad = _transform(grid, spacing_meters, pad_meters)
    k = @. sqrt(k_north^2 + k_east^2)
    F = @. F * exp(-k * continue_up_meters)
    T = _back(F, pad)
    T_north = _back(@.(1im * k_north * F), pad)
    T_east = _back(@.(1im * k_east * F), pad)
    T_down = _back(k .* F, pad)
    return T, T_north, T_east, T_down

end

### Compute the map as it would be measured height_meters higher (upward continuation)
function upward_continue(grid, spacing_meters, pad_meters, height_meters)

    return field_and_gradients(grid, spacing_meters, pad_meters, height_meters)[1]

end

### Part 2: depth to source from Euler's equation

### Source location from Euler's equation
struct EulerEstimate

    north_meters::Float64
    east_meters::Float64

    ### Depth below the ground surface (z positive down)
    depth_meters::Float64

    ### Lower and upper quartiles of the retained depths
    depth_low_meters::Float64

    depth_high_meters::Float64

    ### Number of windows retained; 0 means no estimate
    n_solutions::Int

end

function Base.getproperty(estimate::EulerEstimate, property::Symbol)

    if property === :found
        return getfield(estimate, :n_solutions) > 0
    end
    return getfield(estimate, property)

end

Base.propertynames(::EulerEstimate) = (fieldnames(EulerEstimate)..., :found)

### Sum a over every w x w window. Returns a matrix of shape (n - w + 1, n - w + 1)
function _window_sums(a, w)

    c = zeros(size(a, 1) + 1, size(a, 2) + 1)
    c[2:end, 2:end] = cumsum(cumsum(a; dims = 1); dims = 2)
    return c[(w + 1):end, (w + 1):end] .- c[1:(end - w), (w + 1):end] .- c[(w + 1):end, 1:(end - w)] .+ c[1:(end - w), 1:(end - w)]

end

### Compute the pseudo-inverse of a symmetric matrix from its eigenvalues (as numpy.linalg.pinv with hermitian=True)
function pinv_symmetric(A; rcond = 1e-15)

    decomposition = eigen(Symmetric(A))
    cutoff = rcond * maximum(abs.(decomposition.values))
    inverse_values = [abs(value) > cutoff ? 1 / value : 0.0 for value in decomposition.values]
    return (decomposition.vectors .* inverse_values') * decomposition.vectors'

end

### Compute one least-squares solution of Euler's equation for every window of the map
function euler_solutions(
    grid,
    north_meters,
    east_meters,
    z_obs_meters,
    continue_up_meters = 0.0;
    config = EULER,
)

    spacing = Float64(north_meters[2] - north_meters[1])
    w = max(round(Int, config.window_meters / spacing), 3)
    n_index = config.structural_index
    T, T_north, T_east, T_down = field_and_gradients(grid, spacing, config.pad_meters, continue_up_meters)
    z = z_obs_meters - continue_up_meters

    X = repeat(collect(Float64, north_meters), 1, length(east_meters))

    Y = repeat(permutedims(collect(Float64, east_meters)), length(north_meters), 1)

    ### x0 Tx + y0 Ty + z0 Tz + n B = x Tx + y Ty + z Tz + n T, with the gradients scaled to order one

    scale = sqrt(mean(@. T_north^2 + T_east^2 + T_down^2))
    columns = [T_north ./ scale, T_east ./ scale, T_down ./ scale, ones(size(T))]
    right = @. X * T_north + Y * T_east + z * T_down + n_index * T
    n_windows_north, n_windows_east = size(_window_sums(T, w))
    AtA = Array{Float64}(undef, n_windows_north, n_windows_east, 4, 4)
    Atb = Array{Float64}(undef, n_windows_north, n_windows_east, 4)
    for i in 1:4
        Atb[:, :, i] = _window_sums(columns[i] .* right, w)
        for j in i:4
            sums = _window_sums(columns[i] .* columns[j], w)
            AtA[:, :, i, j] = sums
            AtA[:, :, j, i] = sums
        end
    end
    solution = similar(Atb)
    for b in 1:n_windows_east, a in 1:n_windows_north
        solution[a, b, :] = pinv_symmetric(AtA[a, b, :, :]) * Atb[a, b, :]
    end

    n_in_window = w * w
    return (
        north = solution[:, :, 1] ./ scale,
        east = solution[:, :, 2] ./ scale,
        depth = solution[:, :, 3] ./ scale,
        background = solution[:, :, 4] ./ n_index,
        center_north = _window_sums(X, w) ./ n_in_window,
        center_east = _window_sums(Y, w) ./ n_in_window,
        strength = _window_sums(abs.(T), w) ./ n_in_window,
    )

end

### Estimate one source position from the map: the median of the retained solutions
function euler_estimate(
    grid,
    north_meters,
    east_meters,
    z_obs_meters,
    continue_up_meters = 0.0;
    config = EULER,
    target = nothing,
)

    s = euler_solutions(grid, north_meters, east_meters, z_obs_meters, continue_up_meters; config = config)

    ### 1) Select the windows to use

    if target === nothing
        read = s.strength .>= quantile(vec(s.strength), 1 - config.keep_fraction)
    else
        distance = @. hypot(s.center_north - target[1], s.center_east - target[2])
        read = distance .<= config.target_radius_meters
    end

    ### 2) Select the solutions to retain: those near their window and below the ground surface

    near = @. (abs(s.north - s.center_north) <= config.max_offset_meters) & (abs(s.east - s.center_east) <= config.max_offset_meters)
    keep = read .& near .& (s.depth .> 0)

    ### 3) Compute the estimate: the median of the retained solutions

    if !any(keep)
        return EulerEstimate(NaN, NaN, NaN, NaN, NaN, 0)
    end
    depth = s.depth[keep]
    low, high = quantile(depth, [0.25, 0.75])
    return EulerEstimate(median(s.north[keep]), median(s.east[keep]), median(depth), low, high, count(keep))

end

### Part 3: magnetization by least squares, for one sheet of cells

### Solve for the magnetization of each of the given cells from the map dT. Returns M (A/m) and diagnostics
function solve_magnetization(
    dT,
    P,
    cells,
    fhat;
    kernel = DEFAULT_KERNEL,
    damping = LAYER.damping,
)

    Psi = kernel_matrix(P, cells, fhat; kernel = kernel)
    return least_squares(Psi, dT; damping = damping)

end

### Return one layer of equal square cells covering the map, centered on center_depth_meters
function layer_cells(
    half_width_meters,
    center_depth_meters;
    cell_width_meters = LAYER.cell_width_meters,
    thickness_meters = LAYER.thickness_meters,
)

    per_side = max(round(Int, 2 * half_width_meters / cell_width_meters), 1)
    edges = linspace(-half_width_meters, half_width_meters, per_side + 1)
    top = center_depth_meters - thickness_meters / 2
    bottom = center_depth_meters + thickness_meters / 2
    rows = [[edges[i], edges[i + 1], edges[j], edges[j + 1], top, bottom] for i in 1:per_side for j in 1:per_side]
    return Matrix{Float64}(permutedims(reduce(hcat, rows)))

end
