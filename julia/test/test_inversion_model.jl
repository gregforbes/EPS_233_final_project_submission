#=

Here, we test the InversionModel module - each test produces a map with the forward model, inverts it, and compares the
result with the model which produced the map.

The following is the Julia bash command to run these tests:
    julia --project=. test/test_inversion_model.jl

=#

const ROOT = dirname(@__DIR__)

push!(LOAD_PATH, joinpath(ROOT, "src"))

using LinearAlgebra
using Printf
using Test

using ForwardModel
using InversionModel
using InversionModel: grid_axes
using Validation

### Fourier gradients and continuation compared with the forward model, away from the edge of the map
const GRADIENT_LIMIT_PERCENT = 1.0

### Points excluded at each edge for that comparison
const EDGE_POINTS = 10

### Half the height difference used to compute the vertical gradient from the forward model
const HEIGHT_STEP_METERS = 1.0

### A condition number above this indicates that the cells cannot be distinguished
const ILL_POSED_CONDITION = 1e10

### Check 2b: a strong shallow body this far east of the center (negative is west)
const AIM_SIDE_EAST_METERS = -2500.0

const AIM_SIDE_DEPTH_METERS = 300.0

### Its magnetization, A/m
const AIM_SIDE_M = 30.0

### Check 2b: the weak deep body at the center, which is the target of the Euler solution
const AIM_TARGET_DEPTH_METERS = 900.0

### Its magnetization, A/m
const AIM_TARGET_M = 10.0

cases = build_cases()
P, fhat = survey(VALIDATION.quick_n_per_side)
north, east, z_obs = grid_axes(P)
n = length(north)
spacing = Float64(north[2] - north[1])
maps = run_cases(cases, P, fhat)
by_name = Dict(case.name => case for case in cases)
inner = (EDGE_POINTS + 1):(n - EDGE_POINTS)

### (n*n,) values listed north first -> (n, n) matrix indexed [north, east]
as_grid(values) = permutedims(reshape(values, n, n))

### The same observation points, dz meters lower (z is positive down)
function shifted(points, dz)

    moved = copy(points)
    moved[:, 3] .+= dz
    return moved

end

### Largest difference away from the edges, as a percent of the largest |b| there
function gap_percent(a, b)

    return 100.0 * maximum(abs.(a[inner, inner] .- b[inner, inner])) / maximum(abs.(b[inner, inner]))

end

### Gradients toward north and toward east by finite differences (as numpy.gradient)
function finite_differences(grid, spacing)

    toward_north, toward_east = similar(grid), similar(grid)
    toward_north[2:(end - 1), :] = (grid[3:end, :] .- grid[1:(end - 2), :]) ./ (2 * spacing)
    toward_north[1, :] = (grid[2, :] .- grid[1, :]) ./ spacing
    toward_north[end, :] = (grid[end, :] .- grid[end - 1, :]) ./ spacing
    toward_east[:, 2:(end - 1)] = (grid[:, 3:end] .- grid[:, 1:(end - 2)]) ./ (2 * spacing)
    toward_east[:, 1] = (grid[:, 2] .- grid[:, 1]) ./ spacing
    toward_east[:, end] = (grid[:, end] .- grid[:, end - 1]) ./ spacing
    return toward_north, toward_east

end

### 1) The Fourier gradients and upward continuation match the forward model

case = by_name["all prisms"]
grid = as_grid(maps[case.number])
below = forward(shifted(P, HEIGHT_STEP_METERS), case.cells, case.M, fhat)
above = forward(shifted(P, -HEIGHT_STEP_METERS), case.cells, case.M, fhat)
down_true = as_grid((below .- above) ./ (2 * HEIGHT_STEP_METERS))
T, T_north, T_east, T_down = field_and_gradients(grid, spacing, EULER.pad_meters)
gradient_gap = gap_percent(T_down, down_true)
@test gradient_gap < GRADIENT_LIMIT_PERCENT
north_true, east_true = finite_differences(grid, spacing)

### Finite differences are the less accurate of the two
@test gap_percent(T_north, north_true) < 10 * GRADIENT_LIMIT_PERCENT

@test gap_percent(T_east, east_true) < 10 * GRADIENT_LIMIT_PERCENT
raised_true = as_grid(forward(shifted(P, -EULER.continue_up_meters), case.cells, case.M, fhat))
continue_gap = gap_percent(upward_continue(grid, spacing, EULER.pad_meters, EULER.continue_up_meters), raised_true)
@test continue_gap < GRADIENT_LIMIT_PERCENT

### 2) Euler's equation locates a single dipole, and only with the sign -n

case = by_name["one dipole"]
grid = as_grid(maps[case.number])
found = euler_estimate(grid, north, east, z_obs)
true_depth = (case.cells[1, 5] + case.cells[1, 6]) / 2
@test found.found && abs(found.depth_meters - true_depth) < 0.01 * true_depth
@test abs(found.north_meters) < spacing / 10 && abs(found.east_meters) < spacing / 10

### The sign as printed on p. 244
plus_n = with_changes(EULER; structural_index = -EULER.structural_index)

wrong = euler_estimate(grid, north, east, z_obs; config = plus_n)
@test (!wrong.found) || abs(wrong.depth_meters - true_depth) > 0.5 * true_depth

### 2b. With a target, the Euler solution follows the target and not the strongest feature on the map

side_cube = [-50.0 50.0 (AIM_SIDE_EAST_METERS - 50.0) (AIM_SIDE_EAST_METERS + 50.0) (AIM_SIDE_DEPTH_METERS - 50.0) (AIM_SIDE_DEPTH_METERS + 50.0)]
target_cube = [-50.0 50.0 -50.0 50.0 (AIM_TARGET_DEPTH_METERS - 50.0) (AIM_TARGET_DEPTH_METERS + 50.0)]
grid = as_grid(forward(P, vcat(side_cube, target_cube), [AIM_SIDE_M, AIM_TARGET_M], fhat; kernel = "dipole"))
unaimed = euler_estimate(grid, north, east, z_obs)
aimed = euler_estimate(grid, north, east, z_obs; target = (0.0, 0.0))

@test abs(unaimed.depth_meters - AIM_SIDE_DEPTH_METERS) < 0.05 * AIM_SIDE_DEPTH_METERS

@test abs(unaimed.east_meters - AIM_SIDE_EAST_METERS) < spacing

@test aimed.found && abs(aimed.depth_meters - AIM_TARGET_DEPTH_METERS) < 0.05 * AIM_TARGET_DEPTH_METERS

@test hypot(aimed.north_meters, aimed.east_meters) < EULER.target_radius_meters

### 3) Least squares with known cells: exact for one and a few cells, not unique for 900

for name in ("one dipole", "one prism", "few dipoles", "few prisms")
    local case = by_name[name]
    local M, info = solve_magnetization(maps[case.number], P, case.cells, fhat; kernel = case.kernel)
    @test maximum(abs.(M .- case.M)) < 1e-6 * maximum(abs.(case.M))
end
case = by_name["all prisms"]
M, info = solve_magnetization(maps[case.number], P, case.cells, fhat; kernel = case.kernel)
@test info["condition"] > ILL_POSED_CONDITION

### The map is nevertheless fitted
@test info["rms_residual_nanotesla"] < 1e-6

moment_error = abs(sum((M .- case.M) .* volumes(case.cells))) / sum(case.M .* volumes(case.cells))

@test moment_error < 1e-4

### 3b. Damping (the regularization term): off by default; a larger value gives a smaller M and a larger misfit

@test LAYER.damping == 0.0
Psi = kernel_matrix(P, case.cells, fhat; kernel = case.kernel)
noisy = maps[case.number] .+ survey_noise(size(P, 1), NOISE_CASES[DEFAULT_NOISE_CASE].map_noise_nanotesla)
M_plain, info_plain = least_squares(Psi, noisy)
M_zero, info_zero = least_squares(Psi, noisy; damping = 0.0)

@test M_zero == M_plain && info_zero["beta"] == 0.0

dampings = (1e-8, 1e-6, 1e-4, 1e-2)
damped = [least_squares(Psi, noisy; damping = d) for d in dampings]
for (M_damped, info_damped) in damped
    ### M solves (Psi' Psi + beta I) M = Psi' dT

    leftover = Psi' * (Psi * M_damped .- noisy) .+ info_damped["beta"] .* M_damped
    @test norm(leftover) < 1e-6 * norm(Psi' * noisy)
end
sizes = vcat(norm(M_plain), [norm(M_damped) for (M_damped, _) in damped])
misfits = vcat(info_plain["rms_residual_nanotesla"], [info_damped["rms_residual_nanotesla"] for (_, info_damped) in damped])

@test issorted(sizes; rev = true) && sizes[end] < sizes[1]

@test issorted(misfits) && misfits[end] > misfits[1]

@test_throws ArgumentError least_squares(Psi, noisy; damping = -1.0)

### 4b. The 2-D / 3-D switch: 2-D is the default

@test DIMENSIONS == ("2d", "3d") && DEFAULT_DIMENSION == "2d"

### 4b-2. The two noise cases, and no other: 5 nT with alpha_down 1.0, 12 nT with alpha_down 0.1; 12 is the default.
### A noise-free map keeps the alpha_down of BLOCK

@test sort(collect(keys(NOISE_CASES))) == [5, 12] && DEFAULT_NOISE_CASE == 12
@test NOISE_CASES[5].map_noise_nanotesla == 5.0 && NOISE_CASES[5].alpha_down == 1.0
@test NOISE_CASES[12].map_noise_nanotesla == 12.0 && NOISE_CASES[12].alpha_down == 0.1
@test BLOCK.alpha_down == 1.0 && with_changes(BLOCK; alpha_down = NOISE_CASES[12].alpha_down).alpha_down == 0.1

### 4c. Components of the 3-D inversion

block = block_cells(GRID.half_width_meters, BLOCK.bottom_meters, BLOCK.cell_width_meters, BLOCK.cell_height_meters)
shape = block_shape(block)
per_side = round(Int, 2 * GRID.half_width_meters / BLOCK.cell_width_meters)
layers = round(Int, BLOCK.bottom_meters / BLOCK.cell_height_meters)
@test shape == (per_side, per_side, layers) && size(block, 1) == per_side^2 * layers

### The boxes fill the block exactly once
@test abs(sum(volumes(block)) - (2 * GRID.half_width_meters)^2 * BLOCK.bottom_meters) < 1.0

### Ordered down first, then east, then north
@test block[2, 5] == block[1, 6] && block[shape[3] + 1, 3] == block[1, 4]

weights = depth_weights(block, z_obs)

### Deeper cells receive a smaller weight
@test all(weights .> 0) && all(diff(weights[1:shape[3]]) .< 0)

@test all(depth_weights(block, z_obs, 0.0) .== 1.0)

R = roughness_matrix(shape)

### A uniform block has zero roughness
@test isapprox(R, R') && isapprox(R * ones(size(block, 1)), ones(size(block, 1)))

@test roughness_matrix(shape; alpha_north = 0.0, alpha_east = 0.0, alpha_down = 0.0) == Matrix{Float64}(I, size(block, 1), size(block, 1))

case = by_name["all prisms"]
Psi_block = kernel_matrix(P, block, fhat)
M_plain, _ = least_squares(Psi_block, maps[case.number]; damping = 1e-3)
M_same, _ = block_least_squares(Psi_block, maps[case.number]; damping = 1e-3, lower = nothing)

### With every additional term disabled, the result equals least_squares
@test maximum(abs.(M_same .- M_plain)) < 1e-9 * maximum(abs.(M_plain))

tight = with_changes(BLOCK; tolerance = 1e-11, max_iterations = 100000)
M_floor, info_floor = block_least_squares(Psi_block, maps[case.number]; weights = weights, R = R, damping = 1e-3, lower = 0.0, config = tight)

### Conditions which a bounded minimum must meet: no M below the bound, and no remaining descent direction

G = Psi_block ./ weights'
slope = G' * (G * (weights .* M_floor) .- maps[case.number]) .+ info_floor["beta"] .* (R * (weights .* M_floor))
at_floor = M_floor .<= 0.0
scale = norm(G' * maps[case.number])
@test info_floor["converged"] && minimum(M_floor) >= 0.0 && any(at_floor) && any(.!at_floor)
@test maximum(abs.(slope[.!at_floor])) < 1e-6 * scale && minimum(slope[at_floor]) > -1e-6 * scale
@test_throws ArgumentError block_least_squares(Psi_block, maps[case.number]; damping = 0.0)

### 4d. The 3-D inversion, without a reference model, on the whole body: depth and total magnetic moment are recovered,
### and the role of the depth weighting is shown

true_center, true_moment = source_summary(case.cells, case.M)
found_cells, found_M, found_info = invert_block(maps[case.number], P, fhat, GRID.half_width_meters)
found_center, found_moment = magnetization_summary(found_cells, found_M)
@test found_info["converged"] && minimum(found_M) >= 0.0
@test abs(found_center[3] - true_center[3]) < 0.10 * true_center[3]
@test abs(found_moment - true_moment) < 0.20 * true_moment
unweighted_cells, unweighted_M, _ = invert_block(maps[case.number], P, fhat, GRID.half_width_meters; config = with_changes(BLOCK; depth_exponent = 0.0))
unweighted_center, _ = magnetization_summary(unweighted_cells, unweighted_M)

@test unweighted_center[3] < found_center[3] && unweighted_center[3] < true_center[3]

### Reference model of a body made of cubes (the geological body of a deposit), distributed among the cells of the block

### A small block, and a body of two 200 m cubes which crosses its cell boundaries
small_cells = block_cells(1000.0, 500.0, 250.0, 250.0)
cubes = [-100.0 100.0 -100.0 100.0 100.0 300.0; 100.0 300.0 -100.0 100.0 100.0 300.0]
cubes_M = [2.0, 5.0]
shared = reference_from_cells(small_cells, cubes, cubes_M)

### The total magnetic moment is preserved, and no cell exceeds the magnetization of the strongest cube
@test isapprox(sum(shared .* volumes(small_cells)), sum(cubes_M .* volumes(cubes)); rtol = 1e-12)
@test maximum(shared) <= maximum(cubes_M)

### A body which coincides with the cells of the block is returned unchanged
own_M = collect(range(0.0, 3.0; length = size(small_cells, 1)))
@test isapprox(reference_from_cells(small_cells, small_cells, own_M), own_M; rtol = 1e-12)

### A map produced by a model and inverted with that model as the reference returns the same model
small_Psi = kernel_matrix(P, small_cells, fhat)
back_M, _ = block_least_squares(small_Psi, small_Psi * own_M; reference = own_M)
@test isapprox(back_M, own_M; atol = 1e-6)

@printf(
    "gradients: vertical gradient within %.2g %% of the forward model; upward continuation within %.2g %%\n",
    gradient_gap,
    continue_gap,
)
@printf(
    "Euler, one dipole: depth %.1f m against %.0f m; the sign +n finds %s\n",
    found.depth_meters,
    true_depth,
    wrong.found ? @sprintf("%.0f m", wrong.depth_meters) : "nothing",
)
@printf("least squares, 900 cells known: condition number %.1e, total magnetic moment still right\n", info["condition"])
@printf(
    "\n3-D inversion, all prisms, %d cells: center %.0f m against %.0f m; total magnetic moment %+.1f %%; without depth weighting the center is %.0f m\n",
    size(found_cells, 1),
    found_center[3],
    true_center[3],
    100 * (found_moment - true_moment) / true_moment,
    unweighted_center[3],
)
println("all checks passed")
