#=

Here, we run the magnetic forward model - either on the synthetic deposit or, with --mine, on the geological body of
that deposit in its own field and at its survey height.

This saves results/forward_model_synthetic.npz or results/forward_model_<mine>_archetype.npz, and all model values are
read from the config files.

The following includes examples of the Julia bash commands to run this script:
    julia --project=. executables/run_forward_model.jl                     # this runs the synthetic deposit
    julia --project=. executables/run_forward_model.jl --mine Sunnyside    # this solely runs one geological body

=#

using ArgParse
using Printf
using NPZ
using LinearAlgebra
using Statistics

const ROOT = dirname(@__DIR__)
const SRC = joinpath(ROOT, "src")

result_path(body) = joinpath(ROOT, "results", "forward_model_$(body).npz")

### Set the path of the project modules (before `using ForwardModel`)

push!(LOAD_PATH, SRC)

### Write figures to files, without opening windows (before `using ForwardModel`)

ENV["MPLBACKEND"] = "Agg"

using ForwardModel: Config, Utils, Magnetization, Model, Body

### Load the geological bodies, each built at the depth of its deposit. Its names are referenced as Archetypes.<name>

import Archetypes

### Deposit name as used in file names: Ernest Henry becomes ernest_henry

mine_label(mine) = lowercase(replace(mine, " " => "_"))

### True for a connected deposit, which is one with a survey in SURVEYS (src/forward_model/config.jl). An empty name
### means no deposit

is_mine(name) = name == "" || haskey(Config.SURVEYS, name)

### Load the measured map, which is read from the data folder and interpolated onto the model points
### (src/helper/real_map.jl)

include(joinpath(SRC, "helper", "real_map.jl"))

### Build the synthetic deposit and compute its anomaly, in its own field and at its own survey height

function run_synthetic(kernel)

    inclination_degrees = Config.SYNTHETIC_FIELD.inclination_degrees
    declination_degrees = Config.SYNTHETIC_FIELD.declination_degrees
    fhat = Utils.dircos(inclination_degrees, declination_degrees)

    half_width_meters = Config.GRID.half_width_meters
    n_per_side = Config.GRID.n_per_side
    clearance_meters = Config.SYNTHETIC_SURVEY.clearance_meters
    P = Utils.observation_grid(half_width_meters, n_per_side, clearance_meters)

    ### Build the cells, with a single magnetization for the whole body (BODY in src/forward_model/config.jl)

    cells = Body.build_body()
    strength_nanotesla = Config.SYNTHETIC_FIELD.strength_nanotesla
    M = Magnetization.induced_magnetization(Config.BODY.chi, strength_nanotesla)

    dT = Model.forward(P, cells, fill(M, size(cells, 1)), fhat; kernel = kernel)

    return Dict{String,Any}("dT" => dT, "cells" => cells, "M" => M)

end

### Build the geological body of a deposit and compute its anomaly, in the field and at the survey height of that
### deposit

function run_mine(mine, relative_to_host, kernel)

    ### Set the field: vertical where the map of the deposit is reduced to pole, its true direction otherwise

    field = Config.FIELDS[mine]
    fhat = Utils.dircos(field)

    half_width_meters = Config.GRID.half_width_meters
    n_per_side = Config.GRID.n_per_side
    clearance_meters = Config.SURVEYS[mine].clearance_meters
    P = Utils.observation_grid(half_width_meters, n_per_side, clearance_meters)

    ### Build the cells and magnetizations from the zones of the geological body, each with its own susceptibility, at
    ### the depth of the deposit

    archetype = Archetypes.archetype_body(mine; relative_to_host = relative_to_host)

    dT = Model.forward(P, archetype.cells, archetype.M, fhat; kernel = kernel)

    return Dict{String,Any}("dT" => dT, "cells" => archetype.cells, "M" => archetype.M)

end

### Save the anomaly grid, its axes and any additional values to the file of the body

function save_result(result, body; extra = Dict{String,Any}())

    path = result_path(body)
    mkpath(dirname(path))

    half_width_meters = Config.GRID.half_width_meters
    n_per_side = Config.GRID.n_per_side
    axis = Utils.linspace(-half_width_meters, half_width_meters, n_per_side)

    ### Write the file (rows: north, columns: east)

    dT_grid = permutedims(reshape(result["dT"], n_per_side, n_per_side))
    saved = merge(Dict{String,Any}("dT_nanotesla" => dT_grid, "north_meters" => axis, "east_meters" => axis), extra)
    npzwrite(path, saved)

    return path

end

### Compare the modeled and measured maps, over the window and near the deposit

function compare(model, real_map, axis)

    ### 1) Select the points near the deposit and define the root-mean-square

    near_half_width_meters = Config.GRID.near_half_width_meters
    near = abs.(axis) .<= near_half_width_meters
    rms(v) = sqrt(mean(v .^ 2))

    ### 2) Comparison statistics

    return Dict{String,Float64}(
        "correlation" => cor(vec(model), vec(real_map)),
        "correlation_near_mine" => cor(vec(model[near, near]), vec(real_map[near, near])),
        "rms_difference_nanotesla" => rms(model .- real_map),
        "model_rms_nanotesla" => rms(model),
        "real_rms_nanotesla" => rms(real_map)
    )

end

function main()

    ### 1) Parse the command-line options: --mine, --relative-to-host, --data

    settings = ArgParseSettings(
        description = "Run the magnetic forward model on the synthetic deposit, or on a mine's archetype.",
    )

    @add_arg_table! settings begin
        "--mine"
            help = "a mine's name, such as Sunnyside or Olympic Dam or Ernest Henry: its archetype is the body. Left out: the synthetic deposit"
            default = ""
            range_tester = is_mine
        "--relative-to-host"
            help = "with --mine: each zone's magnetization is taken against the rock around the archetype"
            action = :store_true
        "--data"
            help = "the data folder (for a mine's real map)"
            default = joinpath(dirname(ROOT), "data")
    end

    options = parse_args(ARGS, settings)
    mine = options["mine"]
    kernel = Config.DEFAULT_KERNEL

    ### 2) Run the forward model on the synthetic deposit, or on the geological body of a deposit

    if mine == ""
        result = run_synthetic(kernel)
        label = "synthetic"
    else
        result = run_mine(mine, options["relative-to-host"], kernel)
        label = "$(mine_label(mine))_archetype"
        if options["relative-to-host"]
            label = "$(label)_against_host"
        end
    end

    dT = result["dT"]
    @printf(
        "model: %s, %d cells; dT from %+.0f to %+.0f nT\n",
        label,
        size(result["cells"], 1),
        minimum(dT),
        maximum(dT)
    )

    ### 3) For a deposit, compare the modeled map with the measured map

    extra = Dict{String,Any}()
    if mine != ""

        n_per_side = Config.GRID.n_per_side
        axis, real_map = load_real_map(options["data"], mine, Config.GRID.half_width_meters, n_per_side)
        model = permutedims(reshape(dT, n_per_side, n_per_side))
        numbers = compare(model, real_map, axis)
        @printf(
            "real: correlation %.2f over the window, %.2f near the mine; rms difference %.0f nT\n",
            numbers["correlation"],
            numbers["correlation_near_mine"],
            numbers["rms_difference_nanotesla"]
        )

        extra = Dict{String,Any}(numbers)
        extra["real_nanotesla"] = real_map

    end

    ### 4) Save the result

    saved = save_result(result, label; extra = extra)
    println("saved: $(relpath(saved, ROOT))")

end

main()
