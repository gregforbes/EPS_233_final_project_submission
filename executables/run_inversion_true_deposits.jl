#=

Here, we run the magnetic inversion on the measured map over a deposit. Since the source is not known independently, the
result is not scored.

With --reference archetype, the geological body of the deposit serves as the reference model, while --reference none
uses no reference model. No noise is added to a measured map, and --noise sets the level to which the map is fitted.

This saves results/inversion_<mine>_real_reference_<reference>_noise_<case>nT_3d.npz.

The following includes examples of the Julia bash commands to run this script (the first uses no reference model, and
the second uses the geological body):
    julia --project=. executables/run_inversion_true_deposits.jl --mine Sunnyside --inversion 3d --reference none
    julia --project=. executables/run_inversion_true_deposits.jl --mine Sunnyside --inversion 3d --reference archetype

=#

using ArgParse
using Printf

### Load the functions shared by the two inversion scripts. The file also sets ROOT and loads the project modules

include(joinpath(dirname(@__DIR__), "src", "helper", "inversion_run.jl"))

### Load the measured map of a deposit, which is read from the data folder and interpolated onto the model points
### (src/helper/real_map.jl)

include(joinpath(SRC, "helper", "real_map.jl"))

### Load the function which gives the share of the recovered magnetization inside the geological body of the deposit,
### and its centroid depth (src/helper/archetype_depth.jl)

include(joinpath(SRC, "helper", "archetype_depth.jl"))

### Compute the distribution of the recovered magnetization over depth

function layer_shares(cells, M)

    ### 1) Compute the magnitude of the moment of every cell

    moments = abs.(M .* InversionModel.volumes(cells))
    total = sum(moments)

    ### 2) Compute the layers, from the top down, and the share of each

    tops = sort(unique(cells[:, 5]))
    bottoms = [maximum(cells[cells[:, 5] .== top, 6]) for top in tops]
    shares = zeros(length(tops))
    if total > 0
        shares = [100.0 * sum(moments[cells[:, 5] .== top]) / total for top in tops]
    end

    return tops, bottoms, shares

end

function main()

    ### 1) Parse the command-line options: --mine, --inversion, --reference, --noise, --data

    settings = ArgParseSettings(description = "Invert the real magnetic map over a true deposit.")

    @add_arg_table! settings begin
        "--mine"
            help = "the mine whose real map is inverted: Sunnyside, Ernest Henry or Olympic Dam"
            default = "Sunnyside"
            range_tester = name -> haskey(Config.SURVEYS, name)
        "--inversion"
            help = "2d: one sheet of cells at Euler's depth; 3d: a block of cells at every depth"
            default = InversionModel.DEFAULT_DIMENSION
            range_tester = in(InversionModel.DIMENSIONS)
        "--reference"
            help = "3d inversion only: archetype, archetype-deep, none, or western-block (Sunnyside). Left out: archetype in 3d, none in 2d"
            default = ""
            range_tester = name -> name == "" || name in InversionModel.REFERENCES
        "--noise"
            help = "3d inversion only: the noise case, 5 or 12 nT: its misfit target and alpha_down. None is added"
            arg_type = Int
            default = InversionModel.DEFAULT_NOISE_CASE
            range_tester = in(keys(InversionModel.NOISE_CASES))
        "--data"
            help = "the data folder (for the mine's real map)"
            default = joinpath(dirname(ROOT), "data")
    end

    options = parse_args(ARGS, settings)
    mine = options["mine"]
    dimension = options["inversion"]

    ### Select the reference model: as requested, otherwise the geological body in 3-D and none in 2-D. Only the 3-D
    ### inversion uses one, and the western block applies to the geology of Sunnyside

    which_reference = options["reference"]
    if which_reference == "" && dimension == "3d"
        which_reference = "archetype"
    elseif which_reference == ""
        which_reference = InversionModel.DEFAULT_REFERENCE
    end
    if which_reference != "none" && dimension != "3d"
        error("--reference $(which_reference) needs --inversion 3d")
    end
    if which_reference == "western-block" && mine != "Sunnyside"
        error("--reference western-block is Sunnyside's geology; it cannot go with --mine $(mine)")
    end

    ### 2) Set up the field of the deposit (vertical where its map is reduced to pole), its survey, its window
    ### (MINE_BLOCKS), and its measured map on those points, ordered north first as in the forward model

    field = Config.FIELDS[mine]
    fhat = Utils.dircos(field)
    survey = Config.SURVEYS[mine]
    mine_block = InversionModel.MINE_BLOCKS[mine]
    half_width_meters = mine_block.half_width_meters
    P = Utils.observation_grid(half_width_meters, mine_block.n_per_side, survey.clearance_meters)
    _, real_map = load_real_map(options["data"], mine, half_width_meters, mine_block.n_per_side)
    dT = vec(permutedims(real_map))
    label = "$(mine_label(mine))_real_reference_$(which_reference)"

    ### 3) The measured map contains its own noise, so none is added. In 3-D it is fitted only to the level of the noise
    ### case, with the alpha_down of that case, and the result file is named after the case

    noise_level = options["noise"]
    noise_case = InversionModel.NOISE_CASES[noise_level]
    if dimension == "3d"
        label = label * noise_label(noise_level)
        println("noise case: fitted to $(noise_level) nT, alpha_down $(noise_case.alpha_down)")
    end

    println("run: $(mine)'s real map, $(length(dT)) points; $(dimension) inversion, reference model: $(which_reference)")
    flush(stdout)

    ### 4) Run the inversion. In 3-D the reference model is defined on a block with the cell size of the deposit, which
    ### extends beneath the geological body

    if dimension == "3d"

        ### The geological body is taken relative to its host, since a map of anomalies reflects contrasts. M may then
        ### be as low as minus the magnetization of the host, which corresponds to a non-magnetic rock

        archetype = Archetypes.archetype_body(mine; relative_to_host = true)
        host_M = Magnetization.induced_magnetization(archetype.archetype.host_chi, field.strength_nanotesla)
        config = block_for_archetype(archetype, mine_block.cell_meters, -host_M)
        config = InversionModel.with_changes(config; alpha_down = noise_case.alpha_down)
        block_cells = Utils.block_cells(
            half_width_meters,
            config.bottom_meters,
            config.cell_width_meters,
            config.cell_height_meters,
        )
        if which_reference == "western-block"
            reference = InversionModel.reference_model(block_cells, Archetypes.WESTERN_BLOCK)
        else
            reference = archetype_reference(which_reference, block_cells, archetype)
        end
        result = run_block(dT, P, fhat, half_width_meters, noise_case.map_noise_nanotesla, reference; config = config)

    else

        result = run_sheet(dT, P, fhat, half_width_meters, InversionModel.EULER.continue_up_meters)

    end

    ### 5) Report the recovered model. The measured map may contain several sources, so the range of M is printed
    ### instead of a single centroid and total magnetic moment. Susceptibility: the value corresponding to the peak M if
    ### it were entirely induced (the paper's unknown)

    info = result["info"]
    chi = InversionModel.induced_susceptibility(result["M"], field.strength_nanotesla)
    @printf(
        "found: M %.3g to %.3g A/m; susceptibility up to %.3g; misfit %.2g nT\n",
        minimum(result["M"]),
        maximum(result["M"]),
        maximum(chi),
        info["rms_residual_nanotesla"]
    )
    if dimension == "3d"
        @printf(
            "3d: damping %g, reached the noise level: %s; phi_d %.4g against %.0f; model objective %.4g\n",
            info["damping"],
            info["reached_target"],
            info["data_misfit"],
            info["target_data_misfit"],
            info["model_objective"]
        )
    end
    if which_reference != "none"
        rms(values) = sqrt(sum(values .^ 2) / length(values))
        @printf(
            "m_ref: %s is %.3g A/m rms; M found is %.3g A/m rms from it\n",
            which_reference,
            rms(reference),
            rms(result["M"] .- reference)
        )
    end

    ### 6) Report the distribution of the recovered magnetization over depth: its share in each layer (3-D), or the
    ### depth of the sheet (2-D)

    if dimension == "3d"
        tops, bottoms, shares = layer_shares(result["cells"], result["M"])
        println("layers: share of |moment| in each depth layer")
        for (top, bottom, share) in zip(tops, bottoms, shares)
            @printf("        %.0f to %.0f m: %.0f %%\n", top, bottom, share)
        end
    else
        @printf("sheet: %.0f m deep, from Euler's equation\n", result["center"][3])
    end

    ### 7) Compute the centroid of the whole block, and of the part inside the outline of the geological body (3-D),
    ### saved with the result

    extra = Dict{String,Any}()
    if dimension == "3d"
        inside_meters, inside_percent = depth_inside_archetype(result["cells"], result["M"], archetype.cells)
        @printf(
            "center: %.0f m for the whole block; %.0f m inside the archetype, which holds %.1f %% of |moment|\n",
            result["center"][3],
            inside_meters,
            inside_percent
        )
        extra["center_inside_archetype_meters"] = inside_meters
        extra["share_inside_archetype_percent"] = inside_percent
    end

    ### 8) Save the result

    saved = save_result(result, dT, label, dimension, field.strength_nanotesla; extra = extra)
    println("saved: $(relpath(saved, ROOT))")

end

main()
