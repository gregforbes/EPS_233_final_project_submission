#=

Here, we draw the figures of the report - each figure is drawn from the files which the other scripts save in results/,
and no result is computed or modified here.

Each figure is 6.5 inches wide, at 300 dots per inch, with no text under 12 points. A figure with a missing input file
is skipped, and the command which produces that file is printed.

The following includes examples of the Julia bash commands to run this script:
    julia --project=. executables/run_figures.jl                                       # this draws every figure
    julia --project=. executables/run_figures.jl --only figure_5_real_map_residuals    # this solely draws one figure

=#

using ArgParse
using Printf

### Load ROOT, SRC, the project modules and the names of the result files (src/helper/inversion_run.jl)

include(joinpath(dirname(@__DIR__), "src", "helper", "inversion_run.jl"))

### Load the function which locates the recovered magnetization inside a geological body (src/helper/archetype_depth.jl)

include(joinpath(SRC, "helper", "archetype_depth.jl"))

### Load the style, the input readers, and one file per figure or group of figures (src/figures/)

include(joinpath(SRC, "figures", "style.jl"))
include(joinpath(SRC, "figures", "inputs.jl"))
include(joinpath(SRC, "figures", "figure_1_archetypes.jl"))
include(joinpath(SRC, "figures", "figure_2_validation_errors.jl"))
include(joinpath(SRC, "figures", "figure_3_4_synthetic_sections.jl"))
include(joinpath(SRC, "figures", "figure_5_real_map_residuals.jl"))
include(joinpath(SRC, "figures", "figure_6_mine_sections.jl"))
include(joinpath(SRC, "figures", "figure_7_detection_limit.jl"))
include(joinpath(SRC, "figures", "figure_8_recovered_against_true_depth.jl"))

### Every figure, in the order of the report: its name and the function which draws it from the data folder

const FIGURES = [
    "figure_1_archetypes_3d" => data_folder -> figure_1_archetypes_3d(),
    "figure_2_synthetic_depth_and_moment_error" => data_folder -> figure_2_synthetic_depth_and_moment_error(),
    "figure_3_synthetic_sections" => data_folder -> figure_3_synthetic_sections(),
    "figure_4_synthetic_true_recovered_difference" => data_folder -> figure_4_synthetic_true_recovered_difference(),
    "figure_5_real_map_residuals" => data_folder -> figure_5_real_map_residuals(),
    "figure_6_mine_sections" => data_folder -> figure_6_mine_sections(),
    "figure_7_detection_limit" => data_folder -> figure_7_detection_limit(),
    "figure_8_recovered_against_true_depth" => data_folder -> figure_8_recovered_against_true_depth(data_folder),
]

const FIGURE_NAMES = [name for (name, _) in FIGURES]

function main()

    ### 1) Parse the command-line options: --only, --data

    settings = ArgParseSettings(description = "Draw the figures of the report from the files in results/.")

    @add_arg_table! settings begin
        "--only"
            help = "which figures to draw, by name. Left out: every figure"
            nargs = '+'
            arg_type = String
            default = FIGURE_NAMES
            range_tester = in(FIGURE_NAMES)
        "--data"
            help = "the data folder (for the table of published depths)"
            default = joinpath(dirname(ROOT), "data")
    end

    options = parse_args(ARGS, settings)

    ### 2) Set the style

    apply_figure_style()

    ### 3) Draw one figure at a time. A figure with a missing input file is skipped, and the file and its command are
    ### recorded for the final report

    missing_inputs = Tuple{String,MissingInput}[]
    for (name, draw) in FIGURES

        if !(name in options["only"])
            continue
        end
        println(name)
        flush(stdout)
        try

            draw(options["data"])

        catch problem

            if !(problem isa MissingInput)
                rethrow()
            end
            close("all")
            push!(missing_inputs, (name, problem))
            println("    not drawn: no file $(relpath(problem.path, ROOT))")
            println("    make it with: $(problem.command)")

        end

    end

    ### 4) Report every skipped figure as an error, with its first missing file

    if !isempty(missing_inputs)

        names = join((name for (name, _) in missing_inputs), ", ")
        count_missing = length(missing_inputs)
        error("$(count_missing) figure(s) not drawn for want of a result file: $(names). See the commands above")

    end

end

main()
