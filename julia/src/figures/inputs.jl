#=

Here, we define the inputs of the figures - the path of each result file, the command which produces it, and the readers
of the tables.

No value drawn on a figure is entered here, as each is read from results/, the data folder, or the project settings.

=#

using Statistics

### Choices specific to the figures: what is shown, not what is computed

### Noise cases drawn, by noise level in nT (NOISE_CASES in src/inversion_model/config.jl)
const FIGURE_NOISE_LEVELS = (5, 12)

### Noise case of the measured-map inversions
const REAL_MAP_NOISE_LEVEL = InversionModel.DEFAULT_NOISE_CASE

### Depths to the top shown in section, out of the seven of the depth validation: shallow, intermediate and deep
const SECTION_TOPS_METERS = (100.0, 600.0, 1100.0)

### The three deposits, shallowest first
const FIGURE_MINES = Tuple(mine.name for mine in Archetypes.MINES)

### Table of published depths, inside the data folder
const PUBLISHED_DEPTHS_FILE = joinpath(
    "00 Regional and Reference",
    "Deposit Databases",
    "Published Depths of the Three Mines (2026)",
    "published_depths.csv",
)

### A file which a figure requires and does not find, with the command which produces it

struct MissingInput <: Exception

    path::String
    command::String

end

### The path, if the file exists; a MissingInput otherwise

function need_file(path, command)

    if !isfile(path)
        throw(MissingInput(path, command))
    end

    return path

end

### Paths of the result files, and the command which produces each

function validation_table_path(noise_level)

    return joinpath(ROOT, "results", "inversion_depth_validation$(noise_label(noise_level))_3d.csv")

end

function validation_model_path(top_meters, noise_level)

    return result_path("synthetic_top_$(round(Int, top_meters))m$(noise_label(noise_level))", "3d")

end

function validation_command(noise_level)

    return "julia --project=. executables/run_inversion_synthetic.jl --inversion 3d --validate --noise $(noise_level)"

end

function real_result_path(mine, reference)

    label = "$(mine_label(mine))_real_reference_$(reference)$(noise_label(REAL_MAP_NOISE_LEVEL))"

    return result_path(label, "3d")

end

function real_result_command(mine, reference)

    options = "--mine \"$(mine)\" --inversion 3d --reference $(reference) --noise $(REAL_MAP_NOISE_LEVEL)"

    return "julia --project=. executables/run_inversion_true_deposits.jl $(options)"

end

depth_scan_path() = joinpath(ROOT, "results", "depth_scan.csv")
depth_scan_limits_path() = joinpath(ROOT, "results", "depth_scan_limits.csv")
depth_scan_command() = "julia --project=. executables/run_depth_scan.jl"

### Split one line of a table at its commas. A field in double quotes may contain commas

function split_line(line)

    fields = String[]
    field = IOBuffer()
    quoted = false
    for character in line

        if character == '"'
            quoted = !quoted
        elseif character == ',' && !quoted
            push!(fields, String(take!(field)))
        else
            write(field, character)
        end

    end
    push!(fields, String(take!(field)))

    return fields

end

### Read a table saved as text: one Dict per line, from column name to the text of that column

function read_table(path)

    lines = [line for line in readlines(path) if strip(line) != ""]
    names = split_line(lines[1])

    return [Dict(zip(names, split_line(line))) for line in lines[2:end]]

end

### Return one column of a table as numbers

column(rows, name) = [parse(Float64, row[name]) for row in rows]

### Read the table of the depth validation for a noise case

function read_validation_table(noise_level)

    return read_table(need_file(validation_table_path(noise_level), validation_command(noise_level)))

end

### Read the model recovered by the depth validation at one depth, with the body which produced its map

function read_validation_model(top_meters, noise_level)

    return npzread(need_file(validation_model_path(top_meters, noise_level), validation_command(noise_level)))

end

### Read the 3-D inversion of the measured map of a deposit, for the named reference model

function read_real_result(mine, reference)

    return npzread(need_file(real_result_path(mine, reference), real_result_command(mine, reference)))

end

### True when the inversion reached its misfit target: the paper's misfit no larger than the number of points

reached_target(saved) = saved["data_misfit"] <= saved["target_data_misfit"]

### One line on the misfit target of the measured-map inversions, naming the deposits whose inversion did not reach it

function misfit_note(results_by_mine)

    target = "Misfit target: $(REAL_MAP_NOISE_LEVEL) nT."
    missed = [mine for mine in FIGURE_MINES if !reached_target(results_by_mine[mine])]
    if isempty(missed)
        return "$(target) Reached at every mine."
    end

    return "$(target) Not reached at $(join(missed, ", ", " and "))."

end

### Read the published depths of the three deposits: one named tuple per deposit, with the range of its top, of its
### bottom, and of the midpoint between the two. The midpoint is computed here, as no source reports it

function read_published_depths(data_folder)

    ### 1) Read the table

    path = joinpath(data_folder, PUBLISHED_DEPTHS_FILE)
    rows = read_table(need_file(path, "the table is part of the data folder; restore it, or pass --data <data folder>"))

    ### 2) Build one entry per deposit: the shallowest midpoint pairs the shallowest top with the shallowest bottom

    depths = Dict{String,Any}()
    for row in rows

        top_low = parse(Float64, row["top_low_meters"])
        top_high = parse(Float64, row["top_high_meters"])
        bottom_low = parse(Float64, row["bottom_low_meters"])
        bottom_high = parse(Float64, row["bottom_high_meters"])
        depths[row["mine"]] = (
            top_low_meters = top_low,
            top_high_meters = top_high,
            bottom_low_meters = bottom_low,
            bottom_high_meters = bottom_high,
            midpoint_low_meters = (top_low + bottom_low) / 2,
            midpoint_high_meters = (top_high + bottom_high) / 2,
        )

    end

    return depths

end

### Take a vertical section through a block of cells along the east-west line through the deposit (north = 0). Returns
### the east edges and depth edges of the section, and the values on it, indexed [depth, east]. The line coincides with
### a cell face when the block has an even number of cells, in which case the two adjacent rows are averaged

function section(cells, values)

    ### 1) Find the cells adjacent to the line north = 0

    on_line = (cells[:, 1] .<= 0.0) .& (cells[:, 2] .>= 0.0)

    ### 2) Find the east and depth edges of the block

    east_starts = sort(unique(cells[:, 3]))
    depth_starts = sort(unique(cells[:, 5]))
    east_edges = vcat(east_starts, maximum(cells[:, 4]))
    depth_edges = vcat(depth_starts, maximum(cells[:, 6]))

    ### 3) Compute the mean value of the cells on the line, at each depth and east position

    grid = zeros(length(depth_starts), length(east_starts))
    for (row, depth_start) in enumerate(depth_starts), (index, east_start) in enumerate(east_starts)

        here = on_line .& (cells[:, 3] .== east_start) .& (cells[:, 5] .== depth_start)
        grid[row, index] = sum(values[here]) / count(here)

    end

    return east_edges, depth_edges, grid

end

### Return the limits of a body made of cubes: south, north, west, east, top and bottom

function body_limits(body_cells)

    return (
        minimum(body_cells[:, 1]),
        maximum(body_cells[:, 2]),
        minimum(body_cells[:, 3]),
        maximum(body_cells[:, 4]),
        minimum(body_cells[:, 5]),
        maximum(body_cells[:, 6]),
    )

end

### An integer written with thousands separators, and a unit: 1100.0 and "m" give "1,100 m"

with_unit(value, unit) = "$(Utils.thousands(value)) $(unit)"
