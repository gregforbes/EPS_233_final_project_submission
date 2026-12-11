#=

Here, we define the functions shared by the two inversion scripts in executables/ - reading a map, running the 2-D and
3-D inversions, and saving the result.

This file also defines the names of the files read and written, and loads the project modules.

=#

using Printf
using NPZ

const ROOT = dirname(dirname(@__DIR__))
const SRC = joinpath(ROOT, "src")

map_path(label) = joinpath(ROOT, "results", "forward_model_$(label).npz")
result_path(label, dimension) = joinpath(ROOT, "results", "inversion_$(label)_$(dimension).npz")

### Set the path of the project modules (before `using ForwardModel`)

push!(LOAD_PATH, SRC)

### Write figures to files, without opening windows (before `using ForwardModel`)

ENV["MPLBACKEND"] = "Agg"

using ForwardModel: Config, Utils, Magnetization, Body, Model

### Load the inversion model. Its names are referenced as InversionModel.<name>

import InversionModel

### Load the geological bodies, each built at the depth of its deposit. Its names are referenced as Archetypes.<name>

import Archetypes

### Deposit name as used in file names: Ernest Henry becomes ernest_henry

mine_label(mine) = lowercase(replace(mine, " " => "_"))

### Noise case as used in file names, before the dimension: 12 becomes _noise_12nT

noise_label(noise_level) = "_noise_$(noise_level)nT"

### True for a connected deposit, which is one with a survey in SURVEYS (src/forward_model/config.jl). An empty name
### means no deposit

is_mine(name) = name == "" || haskey(Config.SURVEYS, name)

### Set the 3-D block for the geological body of a deposit. Its cells are cell_meters wide and tall (MINE_BLOCKS). The
### block extends deep enough to contain the geological body, also when it is placed WRONG_DEPTH_SHIFT_METERS too deep,
### so that every reference model is evaluated on the same block. M is bounded below by lower_amperes_per_meter

function block_for_archetype(archetype, cell_meters, lower_amperes_per_meter)

    ### 1) Compute the deepest point which the geological body can reach, rounded up to a whole cell

    deepest_meters = maximum(archetype.cells[:, 6]) + InversionModel.WRONG_DEPTH_SHIFT_METERS
    bottom_meters = cell_meters * ceil(deepest_meters / cell_meters)

    ### 2) Return the standard block, with the cell, depth and lower bound of this deposit

    return InversionModel.with_changes(
        InversionModel.BLOCK;
        cell_width_meters = cell_meters,
        cell_height_meters = cell_meters,
        bottom_meters = bottom_meters,
        lower_amperes_per_meter = lower_amperes_per_meter
    )

end

### Build the requested reference model on the cells of the block: zero (none), the geological body (archetype), or the
### geological body placed too deep (archetype-deep)

function archetype_reference(which_reference, block_cells, archetype)

    ### 1) No reference: the model is regularized toward zero

    if which_reference == "none"
        return nothing
    end

    ### 2) Build the cubes of the geological body, shifted down for the incorrect hypothesis

    body_cells = copy(archetype.cells)
    if which_reference == "archetype-deep"
        body_cells[:, 5:6] .+= InversionModel.WRONG_DEPTH_SHIFT_METERS
    end

    ### 3) Distribute each cube among the cells of the block

    return InversionModel.reference_from_cells(block_cells, body_cells, archetype.M)

end

### Read the modeled map from the file of the forward model: the anomaly at every point, the points, and the half width
### of the map

function read_map(label)

    ### 1) Read the file saved by the forward model

    path = map_path(label)
    if !isfile(path)

        error("no map at $(relpath(path, ROOT)); run executables/run_forward_model.jl first")

    end
    saved = npzread(path)

    ### 2) Order the anomaly north first, as the forward model does (the saved grid is rows north, columns east)

    dT = vec(permutedims(saved["dT_nanotesla"]))

    ### 3) Build the observation points on the same grid

    north_meters = saved["north_meters"]
    half_width_meters = Float64(north_meters[end])
    n_per_side = length(north_meters)
    clearance_meters = Config.SYNTHETIC_SURVEY.clearance_meters
    P = Utils.observation_grid(half_width_meters, n_per_side, clearance_meters)

    return dT, P, half_width_meters

end

### Run the 2-D inversion: depth from Euler's equation, then a single sheet of cells at that depth

function run_sheet(
    dT,
    P,
    fhat,
    half_width_meters,
    continue_up_meters,
)

    ### 1) Set up the map as a grid indexed [north, east], its axes, and the sensor level

    n_per_side = round(Int, sqrt(size(P, 1)))
    north_meters = P[1:n_per_side:end, 1]
    east_meters = P[1:n_per_side, 2]
    z_obs_meters = P[1, 3]
    grid = permutedims(reshape(dT, n_per_side, n_per_side))

    ### 2) Estimate the depth from Euler's equation

    found = InversionModel.euler_estimate(grid, north_meters, east_meters, z_obs_meters, continue_up_meters)
    if !found.found

        error("Euler's equation kept no solution, so there is no depth to place the sheet at")

    end

    ### 3) Build the sheet at that depth and solve for its magnetization by least squares

    cells = InversionModel.layer_cells(half_width_meters, found.depth_meters)
    M, info = InversionModel.solve_magnetization(dT, P, cells, fhat)

    ### 4) Compute the source location and its total magnetic moment

    center = [found.north_meters, found.east_meters, found.depth_meters]
    moment = sum(M .* InversionModel.volumes(cells))

    return Dict{String,Any}("cells" => cells, "M" => M, "center" => center, "moment" => moment, "info" => info)

end

### Run the 3-D inversion: a block of cells over the full depth range

function run_block(
    dT,
    P,
    fhat,
    half_width_meters,
    noise_nanotesla,
    reference;
    config = InversionModel.BLOCK,
)

    ### 1) Solve for the magnetization of the block of cells. With a noise level, the damping search is run

    cells, M, info = InversionModel.invert_block(
        dT,
        P,
        fhat,
        half_width_meters;
        noise_nanotesla = noise_nanotesla,
        reference = reference,
        config = config
    )

    ### 2) Compute the centroid of the magnetization and its total magnetic moment

    center, moment = InversionModel.magnetization_summary(cells, M)

    return Dict{String,Any}(
        "cells" => cells,
        "M" => M,
        "reference" => reference === nothing ? zeros(length(M)) : reference,
        "center" => center,
        "moment" => moment,
        "info" => info
    )

end

### Save the recovered cells, their magnetizations, the summary values and the inverted map.
### extra: additional named arrays and numbers for the same file (the depth validation adds the body which
### produced the map)

function save_result(
    result,
    data,
    label,
    dimension,
    strength_nanotesla;
    extra = Dict{String,Any}(),
)

    ### 1) Create the folder

    path = result_path(label, dimension)
    mkpath(dirname(path))

    ### 2) Reshape the inverted map as a grid (rows: north, columns: east)

    n_per_side = round(Int, sqrt(length(data)))
    data_grid = permutedims(reshape(data, n_per_side, n_per_side))

    ### 3) Compute the susceptibility of every cell, assuming its magnetization is entirely induced (the paper's
    ### unknown)

    chi = InversionModel.induced_susceptibility(result["M"], strength_nanotesla)

    ### 4) The paper's misfit, its target and the model objective: reported by the 3-D inversion, not by the 2-D one

    info = result["info"]
    data_misfit = get(info, "data_misfit", NaN)
    target_data_misfit = get(info, "target_data_misfit", NaN)
    model_objective = get(info, "model_objective", NaN)

    ### 5) Write the file

    saved = Dict{String,Any}(
        "cells_meters" => result["cells"],
        "M_amperes_per_meter" => result["M"],
        "reference_amperes_per_meter" => get(result, "reference", zeros(length(result["M"]))),
        "chi" => chi,
        "center_meters" => result["center"],
        "moment_ampere_square_meters" => result["moment"],
        "rms_residual_nanotesla" => info["rms_residual_nanotesla"],
        "data_misfit" => data_misfit,
        "target_data_misfit" => target_data_misfit,
        "model_objective" => model_objective,
        "data_nanotesla" => data_grid
    )
    merge!(saved, extra)
    npzwrite(path, saved)

    return path

end
