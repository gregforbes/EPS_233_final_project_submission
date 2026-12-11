#=

Here, we run the magnetic inversion on a synthetic map - a map produced by the forward model. Since the body which
produced the map is known, the inversion is scored against it.

With --validate, the synthetic deposit is placed at each depth in SWEEP and each map is inverted. With --noise 5 or 12,
noise of that level (in nT) is added and the map is fitted to that level.

This saves its tables and models in results/, from which executables/run_figures.jl draws the figures.

The following includes examples of the Julia bash commands to run this script (the first inverts one synthetic map, and
the second runs the depth validation):
    julia --project=. executables/run_inversion_synthetic.jl --inversion 3d --noise 12
    julia --project=. executables/run_inversion_synthetic.jl --inversion 3d --validate --noise 12

=#

using ArgParse
using Printf

### Load the functions shared by the two inversion scripts. The file also sets ROOT and loads the project modules

include(joinpath(dirname(@__DIR__), "src", "helper", "inversion_run.jl"))

### Reference models of the 3-D inversion which can be used with the geological body of a deposit

const MINE_REFERENCES = ("archetype", "archetype-deep", "none")

### Table of the depth validation, named after its noise case, and its columns

function validation_path(dimension, noise_level)

    return joinpath(ROOT, "results", "inversion_depth_validation$(noise_label(noise_level))_$(dimension).csv")

end
const VALIDATION_COLUMNS = (
    "top_meters",
    "true_center_meters",
    "largest_anomaly_nanotesla",
    "found_center_meters",
    "depth_error_percent",
    "moment_error_percent",
    "misfit_nanotesla",
    "passes",
)

### Describe the synthetic deposit used by the forward model by its center (north, east, depth) and its total magnetic
### moment (A m^2)

function true_source()

    ### 1) Build the cells, as in run_forward_model.jl

    cells = Body.build_body()

    ### 2) Assign a single magnetization to the whole body

    strength_nanotesla = Config.SYNTHETIC_FIELD.strength_nanotesla
    M = Magnetization.induced_magnetization(Config.BODY.chi, strength_nanotesla)

    ### 3) Compute its center and its total magnetic moment

    return InversionModel.source_summary(cells, fill(M, size(cells, 1)))

end

### Label of one depth of the depth validation, as used in file names: synthetic_top_400m_noise_12nT

function validation_model_label(top_meters, noise_level)

    return "synthetic_top_$(round(Int, top_meters))m$(noise_label(noise_level))"

end

### Run the depth validation, which assesses how well the inversion recovers depth. The synthetic deposit is
### placed at each depth in SWEEP, its noisy map is inverted, and the recovered center and total magnetic moment
### are scored against the true values. The model recovered at each depth is saved with the body which produced
### its map.
### noise_level: 5 or 12, the key of the noise case in NOISE_CASES (the noise added and the alpha_down of the
### 3-D inversion)

function depth_validation(dimension, noise_level)

    ### 1) Set up the synthetic survey (the direction of its field and its points) and the noise case (its noise, the
    ### noise level to which a map is fitted, and the block with its alpha_down)

    noise_case = InversionModel.NOISE_CASES[noise_level]
    fhat = Utils.dircos(Config.SYNTHETIC_FIELD)
    half_width_meters = Config.GRID.half_width_meters
    n_per_side = Config.GRID.n_per_side
    clearance_meters = Config.SYNTHETIC_SURVEY.clearance_meters
    P = Utils.observation_grid(half_width_meters, n_per_side, clearance_meters)
    noise_nanotesla = noise_case.map_noise_nanotesla
    noise = InversionModel.survey_noise(size(P, 1), noise_nanotesla)
    config = InversionModel.with_changes(InversionModel.BLOCK; alpha_down = noise_case.alpha_down)
    continue_up_meters = InversionModel.EULER.continue_up_meters

    ### 2) Set up the synthetic deposit: its footprint, height and magnetization are fixed, and only its depth changes

    body = Config.BODY
    height_meters = body.shell_bottom_meters - body.shell_top_meters
    strength_nanotesla = Config.SYNTHETIC_FIELD.strength_nanotesla
    M_body = Magnetization.induced_magnetization(body.chi, strength_nanotesla)

    ### 3) Set the limits which a depth must meet to pass

    depth_limit_percent = InversionModel.SCORE.depth_limit_percent
    moment_limit_percent = InversionModel.SCORE.moment_limit_percent
    percent(value, truth) = 100.0 * (value - truth) / truth

    ### 4) Run one depth at a time

    tops_meters = InversionModel.SWEEP.top_meters
    rows = Vector{Vector{Float64}}()
    for top_meters in tops_meters

        ### Build the body at this depth, the map it produces, and its true center and total magnetic moment

        cells = Utils.cube_cells(
            body.shell_x1_meters,
            body.shell_x2_meters,
            body.shell_y1_meters,
            body.shell_y2_meters,
            top_meters,
            top_meters + height_meters,
            body.cell_size_meters
        )
        M = fill(M_body, size(cells, 1))
        clean = Model.forward(P, cells, M, fhat)
        centroid_magnetic, moment_magnetic = InversionModel.source_summary(cells, M)
        largest_nanotesla = maximum(abs.(clean))

        ### Invert the noisy map with the settings of the main run. An inversion which stops with its own message
        ### (Euler's equation may retain no solution for a deep body) leaves this depth without a result

        data = clean .+ noise
        result = nothing
        reason = ""
        try

            if dimension == "3d"

                result = run_block(data, P, fhat, half_width_meters, noise_nanotesla, nothing; config = config)

            else

                result = run_sheet(data, P, fhat, half_width_meters, continue_up_meters)

            end

        catch problem

            if !(problem isa ErrorException)

                rethrow()

            end
            reason = problem.msg

        end

        if result === nothing

            @printf(
                "        top %4.0f m: largest anomaly %5.1f nT; no answer (%s); fails\n",
                top_meters,
                largest_nanotesla,
                reason
            )
            flush(stdout)
            row = [top_meters, centroid_magnetic[3], largest_nanotesla, NaN, NaN, NaN, NaN, 0.0]
            push!(rows, row)
            continue

        end

        center = result["center"]
        depth_error_percent = percent(center[3], centroid_magnetic[3])
        moment_error_percent = percent(result["moment"], moment_magnetic)
        passes = abs(depth_error_percent) <= depth_limit_percent && abs(moment_error_percent) <= moment_limit_percent
        misfit_nanotesla = result["info"]["rms_residual_nanotesla"]
        @printf(
            "        top %4.0f m: largest anomaly %5.1f nT; center found %4.0f m, true %4.0f m (%+.1f %%); moment %+.1f %%; %s\n",
            top_meters,
            largest_nanotesla,
            center[3],
            centroid_magnetic[3],
            depth_error_percent,
            moment_error_percent,
            passes ? "passes" : "fails"
        )
        flush(stdout)
        row = [
            top_meters,
            centroid_magnetic[3],
            largest_nanotesla,
            center[3],
            depth_error_percent,
            moment_error_percent,
            misfit_nanotesla,
            passes ? 1.0 : 0.0,
        ]
        push!(rows, row)

        ### Save the model recovered at this depth with the body which produced the map: its cubes, magnetization,
        ### center and total magnetic moment

        true_body = Dict{String,Any}(
            "top_meters" => top_meters,
            "true_cells_meters" => cells,
            "true_M_amperes_per_meter" => M,
            "true_center_meters" => centroid_magnetic,
            "true_moment_ampere_square_meters" => moment_magnetic
        )
        label = validation_model_label(top_meters, noise_level)
        save_result(result, data, label, dimension, strength_nanotesla; extra = true_body)

    end

    ### 5) Count the depths which pass

    n_passing = count(row -> row[end] == 1.0, rows)
    @printf(
        "        %d of %d depths pass: depth within %g %%, moment within %g %%\n",
        n_passing,
        length(rows),
        depth_limit_percent,
        moment_limit_percent
    )
    flush(stdout)

    return rows

end

### Save the table of the depth validation: a header line, then one line per depth

function save_validation(rows, dimension, noise_level)

    ### 1) Create the folder

    path = validation_path(dimension, noise_level)
    mkpath(dirname(path))

    ### 2) Write the table

    open(path, "w") do io

        println(io, join(VALIDATION_COLUMNS, ","))
        for row in rows

            println(io, join(row, ","))

        end

    end

    return path

end

function main()

    ### 1) Parse the command-line options: --mine, --reference, --inversion, --noise, --validate

    settings = ArgParseSettings(
        description = "Invert the forward model's map of the synthetic deposit or of a mine's archetype, and compare with the body that made it.",
    )

    @add_arg_table! settings begin
        "--mine"
            help = "a mine's name, such as Sunnyside or Olympic Dam or Ernest Henry: its archetype makes the map. Left out: the synthetic deposit"
            default = ""
            range_tester = is_mine
        "--reference"
            help = "with --mine and --inversion 3d, the reference model: archetype, archetype-deep or none"
            default = first(MINE_REFERENCES)
            range_tester = in(MINE_REFERENCES)
        "--inversion"
            help = "2d: one sheet of cells at Euler's depth; 3d: a block of cells at every depth"
            default = InversionModel.DEFAULT_DIMENSION
            range_tester = in(InversionModel.DIMENSIONS)
        "--noise"
            help = "5 or 12: add that many nT of noise to the map before inverting it. Left out: a clean map"
            arg_type = Int
            range_tester = in(keys(InversionModel.NOISE_CASES))
        "--validate"
            help = "first run the depth validation: the synthetic deposit at each depth in SWEEP, inverted and scored"
            action = :store_true
    end

    options = parse_args(ARGS, settings)
    mine = options["mine"]
    dimension = options["inversion"]

    ### Requested noise case: 5 or 12, or nothing for a noise-free map
    noise_level = options["noise"]

    ### 2) Set up the map, the field, and the true center and total magnetic moment of the body, for the synthetic
    ### deposit or the geological body of a deposit

    if mine == ""

        ### a) The synthetic deposit: its map from the file of the forward model, in its own field and survey

        dT, P, half_width_meters = read_map("synthetic")
        field = Config.SYNTHETIC_FIELD
        fhat = Utils.dircos(field)
        survey = Config.SYNTHETIC_SURVEY
        centroid_magnetic, moment_magnetic = true_source()
        which_reference = "none"
        label = "synthetic"

    else

        ### b) A deposit: its geological body is built once. It produces the map here and is the reference model in step
        ### 5

        archetype = Archetypes.archetype_body(mine)
        field = Config.FIELDS[mine]
        fhat = Utils.dircos(field)
        survey = Config.SURVEYS[mine]
        mine_block = InversionModel.MINE_BLOCKS[mine]
        half_width_meters = mine_block.half_width_meters
        P = Utils.observation_grid(half_width_meters, mine_block.n_per_side, survey.clearance_meters)
        dT = Model.forward(P, archetype.cells, archetype.M, fhat)
        centroid_magnetic, moment_magnetic = InversionModel.source_summary(archetype.cells, archetype.M)

        ### The 2-D inversion has no reference model

        which_reference = "none"
        if dimension == "3d"
            which_reference = options["reference"]
        end
        label = "$(mine_label(mine))_model_reference_$(which_reference)"

    end

    ### 3) The depth validation, which assesses how well the inversion recovers depth. Only with --validate: it adds
    ### seven inversions and uses no result of this run, and it is not the default because of its computation time.
    ### It always requires a noise case: the one given with --noise, otherwise the default

    if options["validate"]

        validation_level = noise_level
        if validation_level === nothing
            validation_level = InversionModel.DEFAULT_NOISE_CASE
        end
        validation_case = InversionModel.NOISE_CASES[validation_level]
        println("        depth validation: $(validation_level) nT of noise, alpha_down $(validation_case.alpha_down)")
        rows = depth_validation(dimension, validation_level)
        saved_validation = save_validation(rows, dimension, validation_level)
        println("        saved: $(relpath(saved_validation, ROOT))")
        model_files = "inversion_synthetic_top_<depth>m$(noise_label(validation_level))_$(dimension).npz"
        println("        saved: results/$(model_files), one file per depth")

    end

    ### 4) Apply the noise case, if requested: its noise is added, the map is then fitted only to that level, and it is
    ### continued upward for Euler's equation. The result file is named after the case

    if noise_level === nothing
        data = dT
        noise_nanotesla = nothing
        continue_up_meters = 0.0
        kind = "clean"
    else
        noise_case = InversionModel.NOISE_CASES[noise_level]
        noise_nanotesla = noise_case.map_noise_nanotesla
        data = dT .+ InversionModel.survey_noise(length(dT), noise_nanotesla)
        continue_up_meters = InversionModel.EULER.continue_up_meters
        kind = "with $(noise_level) nT of noise (alpha_down $(noise_case.alpha_down))"
        label = label * noise_label(noise_level)
    end
    println("run: $(label), $(dimension) inversion, map $(kind)")
    flush(stdout)

    ### 5) Run the inversion. The synthetic deposit has no reference model, while a deposit uses the one requested, on
    ### its own block. A noise case sets its own alpha_down, while a noise-free map keeps that of BLOCK

    if dimension == "3d"

        reference = nothing
        config = InversionModel.BLOCK
        if mine != ""

            config = block_for_archetype(
                archetype,
                mine_block.cell_meters,
                InversionModel.BLOCK.lower_amperes_per_meter
            )
            block_cells = Utils.block_cells(
                half_width_meters,
                config.bottom_meters,
                config.cell_width_meters,
                config.cell_height_meters,
            )
            reference = archetype_reference(which_reference, block_cells, archetype)

        end
        if noise_level !== nothing
            config = InversionModel.with_changes(config; alpha_down = noise_case.alpha_down)
        end
        result = run_block(data, P, fhat, half_width_meters, noise_nanotesla, reference; config = config)

    else

        result = run_sheet(data, P, fhat, half_width_meters, continue_up_meters)

    end

    ### 6) Compare the recovered model with the body which produced the map

    percent(value, truth) = 100.0 * (value - truth) / truth
    rms(values) = sqrt(sum(values .^ 2) / length(values))
    center = result["center"]
    info = result["info"]
    @printf(
        "found: center %.0f m, true %.0f m (%+.1f %%); moment %+.1f %%; misfit %.2g nT; peak M %.3g A/m\n",
        center[3],
        centroid_magnetic[3],
        percent(center[3], centroid_magnetic[3]),
        percent(result["moment"], moment_magnetic),
        info["rms_residual_nanotesla"],
        maximum(result["M"])
    )
    ### The damping search runs only with --noise: a noise-free map has no noise level to reach
    if dimension == "3d" && noise_level !== nothing
        @printf(
            "3d: damping %g, reached the noise level: %s; phi_d %.4g against %.0f\n",
            info["damping"],
            info["reached_target"],
            info["data_misfit"],
            info["target_data_misfit"]
        )
    end
    if mine != "" && dimension == "3d"
        truth = InversionModel.reference_from_cells(result["cells"], archetype.cells, archetype.M)
        @printf(
            "cells: M found is %.3g A/m rms from the true archetype (itself %.3g A/m rms)\n",
            rms(result["M"] .- truth),
            rms(truth)
        )
    end

    ### 7) Save the result

    saved = save_result(result, data, label, dimension, field.strength_nanotesla)
    println("saved: $(relpath(saved, ROOT))")

end

main()
