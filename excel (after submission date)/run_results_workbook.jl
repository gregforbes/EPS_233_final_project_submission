#=

Here, we build the Excel workbook of the Results section of the report. Every value which the Results section reports
is produced in the workbook by an Excel formula, from data which the code base holds.

The workbook has three groups of tabs, in this order:
    README                        the list of tabs and how to read them
    --- Tables and figures ---    Table 3.1, Table 3.2, Table 3.3, Figure 3.1, Figure 3.4, Figure 3.7 and Text numbers.
                                  These tabs hold Excel formulas only
    --- Data ---                  Settings, one tab per inversion and the full map of Ernest Henry. These tabs hold
                                  data only

This reads the saved inversions in julia/results/, the measured maps and the published depths in data/, and the
configuration files in julia/src/. The map which each recovered model predicts and the noise-free map of each synthetic
deposit are computed here with the kernel matrix and the forward model of the project code. Nothing is inverted, and no
file outside this folder is written.

This folder was added after the submission date of the report, as its name states. The report, the code in julia/ and
the data in data/ are as submitted.

The workbook is written with the package XLSX.jl, which is not among the packages of the project. It belongs to the
environment of this folder (Project.toml beside this file), so that julia/Project.toml remains as submitted. The
following Julia bash command installs it, and is needed once, from the folder which holds julia/, data/ and this folder:
    julia --project="excel (after submission date)" -e "using Pkg; Pkg.instantiate()"

The following is an example of the Julia bash command to run this script, from the same folder:
    julia --project=julia "excel (after submission date)/run_results_workbook.jl"

The workbook is saved beside this file as EPS233_results_in_excel.xlsx.

=#

### Set the folders: This folder, the folder which holds julia/, data/ and this folder, and the two it reads.
const FOLDERS = (excel = @__DIR__, top = dirname(@__DIR__), julia = joinpath(dirname(@__DIR__), "julia"), data = joinpath(dirname(@__DIR__), "data"))
const OUTPUT_FILE = joinpath(FOLDERS.excel, "EPS233_results_in_excel.xlsx")

### Load the spreadsheet package from the environment of this folder.
push!(LOAD_PATH, FOLDERS.excel)
import XLSX
### The workbook is built and saved with newxlsx, addsheet!, writexlsx, CellRef, setFormula, setFont, setFormat, get_dimension, setColumnWidth, freezePanes and encode_column_number.

### Load the functions shared by the inversion scripts (this also loads NPZ and the project modules) and the reader of the measured maps.

include(joinpath(FOLDERS.julia, "src", "helper", "inversion_run.jl"))
### The saved inversions are read and their maps computed with ROOT, SRC, npzread, mine_label and the modules Config, Utils, Model, InversionModel and Archetypes.

include(joinpath(SRC, "helper", "real_map.jl"))
### The full map of Ernest Henry is read with read_magnetic_map.

### Name of this script with its folder, as written in the notes of the workbook.
const SCRIPT_NAME = string(basename(FOLDERS.excel), "/run_results_workbook.jl")

### The deposits and their short names in the tab names, the two reference models, and the noise levels: Those of the
### synthetic inversions, and the one assumed for the measured maps.
const DEPOSITS = [("Ernest Henry", "EH"), ("Olympic Dam", "OD"), ("Sunnyside", "SS")]
const REFERENCES = [("none", "no reference"), ("archetype", "with body")]
const NOISE_LEVELS = (synthetic = [5, 12], measured = 12)

### Names of the tabs.
const TABS = (table_31 = "Table 3.1", table_32 = "Table 3.2", table_33 = "Table 3.3", figure_31 = "Figure 3.1", figure_34 = "Figure 3.4", figure_37 = "Figure 3.7", text_numbers = "Text numbers", settings = "Settings", full_map = "EH full map", divider_tables = "--- Tables and figures ---", divider_data = "--- Data ---")

### Rows of the layout: The group titles, header row and first data row of a data tab, below an empty row; the header row
### and first data row of the full map; the first calculation row, header row of the working rows and first working row
### of a block on a table or figure tab.
const ROWS = (data_title = 4, data_header = 5, data_first = 6, map_header = 4, map_first = 5, calculation_first = 4, work_header = 24, work_first = 25)

### Columns of a data tab: The cells of the block (north start, north end, east start, east end, top, bottom) and their
### magnetization; the second set of cells (true deposit or geological body) and its magnetization; and the maps.
const COLUMNS = (cell = 1, M = 7, second = 9, second_M = 15, map = 17)

### Rows of the Settings tab which the formulas refer to.
const SETTING_ROWS = (field = 5, chi = 6, depth_limit = 7, moment_limit = 8, published = 12, window = 17, strength = 22, zone = 27)

### --------------------------------------------------------------------------------------------------------------------
### Part 1: Placing values in a tab, and the addresses which the formulas use.
### --------------------------------------------------------------------------------------------------------------------

### Place a value in a tab. A text which starts with = is a formula. nothing is skipped.

function place!(sheet, row, column, value; bold = false, format = "")

    if value === nothing
        return nothing
    end

    cell = XLSX.CellRef(row, column)
    if value isa AbstractString && startswith(value, "=")
        XLSX.setFormula(sheet, cell, value)
    else
        sheet[row, column] = value
    end

    if bold
        XLSX.setFont(sheet, cell; bold = true)
    end
    if format != ""
        XLSX.setFormat(sheet, cell; format = format)
    end

    return nothing

end

### Place a row of values, from a first column. formats gives one number format per value.

function place_row!(sheet, row, values; column = 1, bold = false, formats = nothing)

    for (index, value) in enumerate(values)
        format = ""
        if formats !== nothing
            format = formats[index]
        end
        place!(sheet, row, column + index - 1, value; bold = bold, format = format)
    end

    return nothing

end

### Set the width of columns, given as pairs (column number, width). This is called once the cells of a tab are placed,
### since the package sets a width only within the columns which the tab uses.

function set_widths!(sheet, pairs)

    last_column = XLSX.get_dimension(sheet).stop.column_number
    for (column, width) in pairs
        if column <= last_column
            name = letter(column)
            XLSX.setColumnWidth(sheet, "$(name):$(name)"; width = width)
        end
    end

    return nothing

end

### Addresses in a formula: The letters of a column, a cell, a fixed cell, a fixed span of rows in one column, and an address on another tab.
letter(column) = XLSX.encode_column_number(column)
address(column, row) = string(letter(column), row)
fixed(column, row) = string('\$', letter(column), '\$', row)
span(column, first_row, last_row) = string(fixed(column, first_row), ":", fixed(column, last_row))
on(tab, text) = string("'", tab, "'!", text)

### A whole data column of a data tab, a whole working column of a block on the present tab, a value of the Settings
### tab, and the calculation of a block which starts at a column, counted from zero.
data_column(tab, column, count) = on(tab, span(column, ROWS.data_first, ROWS.data_first + count - 1))
work_column(column, count) = span(column, ROWS.work_first, ROWS.work_first + count - 1)
setting(column, row) = on(TABS.settings, fixed(column, row))
calculation(column, offset) = fixed(column + 1, ROWS.calculation_first + offset)

### --------------------------------------------------------------------------------------------------------------------
### Part 2: The data, with each inversion is read from julia/results, and the maps which the workbook needs are computed.
### --------------------------------------------------------------------------------------------------------------------

rms(values) = sqrt(sum(values .^ 2) / length(values))

synthetic_tab(top_meters, noise_level) = "Syn $(round(Int, top_meters) + 450) m $(noise_level) nT"
deposit_tab(short, reference_label) = "$(short) $(reference_label)"

### Split one line of a table at its commas, leaving the commas inside quotation marks.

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
            print(field, character)
        end
    end
    push!(fields, String(take!(field)))

    return fields

end

### Read a table with a header line. Returns one dictionary per line, keyed by the names of the header.

function read_table(path)

    lines = [line for line in readlines(path) if strip(line) != ""]
    names = split_line(lines[1])

    return [Dict(zip(names, split_line(line))) for line in lines[2:end]]

end

### Read one saved inversion: Its cells and magnetization, the map inverted, and the map predicted by the recovered
### model (kernel matrix times the magnetization). The kernel matrix is computed if none is given, and is returned for
### the inversions which share its cells and observation points.

function read_inversion(file, P, fhat, Psi)

    saved = npzread(joinpath(ROOT, "results", file))
    cells = saved["cells_meters"]
    M = saved["M_amperes_per_meter"]
    if Psi === nothing
        Psi = InversionModel.kernel_matrix(P, cells, fhat; kernel = InversionModel.DEFAULT_KERNEL)
    end

    data = vec(permutedims(saved["data_nanotesla"]))
    predicted = Psi * M
    if abs(rms(data .- predicted) - saved["rms_residual_nanotesla"]) > 1e-6
        error("the predicted map of $(file) does not give the saved residual")
    end

    println("    read ", file)
    flush(stdout)

    return saved, (file = file, cells = cells, M = M, points = P, data = data, predicted = predicted), Psi

end

### Read the 14 synthetic inversions. The second set of cells is the true deposit, and the noise-free map is the forward
### model of the true deposit.

function read_synthetic_runs()

    fhat = Utils.dircos(Config.SYNTHETIC_FIELD)
    P = Utils.observation_grid(Config.GRID.half_width_meters, Config.GRID.n_per_side, Config.SYNTHETIC_SURVEY.clearance_meters)
    runs = Dict{Tuple{Int,Int},Any}()
    Psi = nothing

    for noise_level in NOISE_LEVELS.synthetic, top_meters in InversionModel.SWEEP.top_meters
        top = round(Int, top_meters)
        file = "inversion_synthetic_top_$(top)m_noise_$(noise_level)nT_3d.npz"
        saved, run, Psi = read_inversion(file, P, fhat, Psi)

        true_cells = saved["true_cells_meters"]
        true_M = saved["true_M_amperes_per_meter"]
        runs[(top, noise_level)] = merge(run, (tab = synthetic_tab(top, noise_level), second_cells = true_cells, second_M = true_M, clean = Model.forward(P, true_cells, true_M, fhat)))
    end

    return runs

end

### Read the six inversions of the measured maps, in the same form. The second set of cells is the geological body.

function read_deposit_runs()

    runs = Dict{Tuple{String,String},Any}()
    for (deposit, short) in DEPOSITS
        fhat = Utils.dircos(Config.FIELDS[deposit])
        block = InversionModel.MINE_BLOCKS[deposit]
        P = Utils.observation_grid(block.half_width_meters, block.n_per_side, Config.SURVEYS[deposit].clearance_meters)
        body = Archetypes.archetype_body(deposit; relative_to_host = true)
        Psi = nothing

        for (reference, reference_label) in REFERENCES
            file = "inversion_$(mine_label(deposit))_real_reference_$(reference)_noise_$(NOISE_LEVELS.measured)nT_3d.npz"
            _, run, Psi = read_inversion(file, P, fhat, Psi)
            runs[(deposit, reference)] = merge(run, (tab = deposit_tab(short, reference_label), second_cells = body.cells, second_M = collect(Float64, body.M)))
        end

        Psi = nothing
        GC.gc()
    end

    return runs

end

### Return the zones of the geological body of a deposit as (name, susceptibility), the host rock first.

function zones_of(deposit)

    configuration = Archetypes.archetype_body(deposit; relative_to_host = true).archetype
    zones = Tuple{String,Float64}[("Host rock", configuration.host_chi)]
    for zone in configuration.zones
        push!(zones, (uppercasefirst(zone.name), zone.chi))
    end

    return zones

end

### --------------------------------------------------------------------------------------------------------------------
### Part 3: The data tabs.
### --------------------------------------------------------------------------------------------------------------------

### Place a block of data: A header row, then one column of values per header. Returns the width of each column, from the length of its header.

function place_data!(sheet, first_column, headers, columns)

    place_row!(sheet, ROWS.data_header, headers; column = first_column, bold = true)

    for (offset, values) in enumerate(columns)
        for (index, value) in enumerate(values)
            place!(sheet, ROWS.data_first + index - 1, first_column + offset - 1, Float64(value))
        end
    end

    return [(first_column + offset - 1, max(14, length(header) + 4)) for (offset, header) in enumerate(headers)]

end

### Headers of the six columns of the edges of a cell, on a data tab.
const EDGE_HEADERS = ["North, start (m)", "North, end (m)", "East, start (m)", "East, end (m)", "Top (m)", "Bottom (m)"]

### Fill the data tab of an inversion: Its cells and magnetization, the second set of cells, and its maps.

function run_sheet(sheet, run, title, source, second_title, second_header, map_headers, map_columns)

    place!(sheet, 1, 1, title; bold = true)
    place!(sheet, 2, 1, source)
    place!(sheet, ROWS.data_title, COLUMNS.cell, "Cells of the block and recovered magnetization"; bold = true)
    place!(sheet, ROWS.data_title, COLUMNS.second, second_title; bold = true)
    place!(sheet, ROWS.data_title, COLUMNS.map, "Maps at the observation points"; bold = true)

    cell_columns = [run.cells[:, index] for index in 1:6]
    cell_widths = place_data!(sheet, COLUMNS.cell, vcat(EDGE_HEADERS, ["Recovered magnetization (A/m)"]), vcat(cell_columns, [run.M]))
    second_columns = [run.second_cells[:, index] for index in 1:6]
    second_widths = place_data!(sheet, COLUMNS.second, vcat(EDGE_HEADERS, [second_header]), vcat(second_columns, [run.second_M]))
    map_widths = place_data!(sheet, COLUMNS.map, vcat(["North (m)", "East (m)"], map_headers), vcat([run.points[:, 1], run.points[:, 2]], map_columns))

    ### Keep the header rows in view, widen each column to its header, and leave an empty column of width 6 between the three groups.
    XLSX.freezePanes(sheet, "A$(ROWS.data_first)")
    set_widths!(sheet, vcat(cell_widths, second_widths, map_widths, [(COLUMNS.M + 1, 6), (COLUMNS.second_M + 1, 6)]))

    return nothing

end

function synthetic_sheet(sheet, run, top, noise_level)

    title = "Data: Synthetic deposit with its center at $(top + 450) m, inverted with $(noise_level) nT of noise."
    source = string("Source: julia/results/", run.file, ". Noise-free and predicted maps: Forward model and kernel matrix of the project code, computed by ", SCRIPT_NAME, ".")
    headers = ["Noise-free anomaly (nT)", "Map inverted, with noise (nT)", "Map predicted by the model (nT)"]

    run_sheet(sheet, run, title, source, "Cells of the true synthetic deposit", "True magnetization (A/m)", headers, [run.clean, run.data, run.predicted])

    return nothing

end

function deposit_sheet(sheet, run, deposit, reference)

    with_text = "the geological body as the reference model"
    if reference == "none"
        with_text = "no reference model"
    end

    title = "Data: $(deposit), inversion of the measured map with $(with_text)."
    source = string("Source: julia/results/", run.file, ". Geological body: Archetypes.archetype_body. Predicted map: Kernel matrix of the project code, computed by ", SCRIPT_NAME, ".")
    headers = ["Measured anomaly on the inversion grid (nT)", "Map predicted by the model (nT)"]

    run_sheet(sheet, run, title, source, "Cells of the geological body", "Magnetization contrast (A/m)", headers, [run.data, run.predicted])

    return nothing

end

### Row of a zone on the Settings tab. The zones are listed deposit by deposit, from SETTING_ROWS.zone down.

function zone_row(zones, deposit, zone)

    row = SETTING_ROWS.zone
    for (listed_deposit, _) in DEPOSITS, (listed_zone, _) in zones[listed_deposit]
        if listed_deposit == deposit && listed_zone == zone
            return row
        end
        row += 1
    end

    error("the zone $(zone) of $(deposit) is not among the zones of the geological bodies")

end

### Table of the published depths of the three deposits.
const PUBLISHED_DEPTHS_FILE = joinpath(FOLDERS.data, "00 Regional and Reference", "Deposit Databases", "Published Depths of the Three Mines (2026)", "published_depths.csv")

function settings_sheet(sheet, zones)

    ### 1) Place the title and the source.

    place!(sheet, 1, 1, "Data: Settings of the code base and published depths."; bold = true)
    place!(sheet, 2, 1, "Source: julia/src/forward_model/config.jl, julia/src/inversion_model/config.jl, julia/src/archetypes/config.jl, and published_depths.csv.")

    ### 2) Place the settings of the synthetic deposit, the two limits and the noise level of the measured maps.

    place_row!(sheet, 4, ["Synthetic deposit and limits", "Value", "Unit"]; bold = true)
    place_row!(sheet, SETTING_ROWS.field, ["Strength of the Earth's field, synthetic survey", Config.SYNTHETIC_FIELD.strength_nanotesla, "nT"])
    place_row!(sheet, SETTING_ROWS.chi, ["Susceptibility of the synthetic deposit", Config.BODY.chi, "SI"])
    place_row!(sheet, SETTING_ROWS.depth_limit, ["Limit on the depth error", InversionModel.SCORE.depth_limit_percent, "%"])
    place_row!(sheet, SETTING_ROWS.moment_limit, ["Limit on the moment error", InversionModel.SCORE.moment_limit_percent, "%"])
    place_row!(sheet, 9, ["Noise level assumed for the measured maps", NOISE_LEVELS.measured, "nT"])

    ### 3) Place the header rows of the four tables of the deposits.

    place_row!(sheet, 11, ["Deposit", "Published top (m)", "Published bottom (m)", "Source of the top", "Source of the bottom"]; bold = true)
    place_row!(sheet, 16, ["Deposit", "Half-width of the inversion window (m)", "Observation points per side", "Cell size (m)"]; bold = true)
    place_row!(sheet, 21, ["Deposit", "Strength of the Earth's field (nT)"]; bold = true)
    place_row!(sheet, 26, ["Deposit", "Zone of the geological body", "Susceptibility (SI)"]; bold = true)

    ### 4) Place the rows of each deposit: Its published depths, its inversion window, its field strength and its zones.

    published = read_table(PUBLISHED_DEPTHS_FILE)
    for (index, (deposit, _)) in enumerate(DEPOSITS)
        row = published[index]
        if row["mine"] != deposit
            error("the table of published depths does not list the deposits in the expected order")
        end
        place_row!(sheet, SETTING_ROWS.published + index - 1, [deposit, parse(Float64, row["top_low_meters"]), parse(Float64, row["bottom_low_meters"]), row["top_source"], row["bottom_source"]])
        block = InversionModel.MINE_BLOCKS[deposit]
        place_row!(sheet, SETTING_ROWS.window + index - 1, [deposit, block.half_width_meters, block.n_per_side, block.cell_meters])
        place_row!(sheet, SETTING_ROWS.strength + index - 1, [deposit, Config.FIELDS[deposit].strength_nanotesla])
        for (zone, chi) in zones[deposit]
            place_row!(sheet, zone_row(zones, deposit, zone), [deposit, zone, chi])
        end
    end

    ### 5) Set the column widths.

    set_widths!(sheet, [(1, 46), (2, 32), (3, 26), (4, 26), (5, 60)])

    return nothing

end

### Fill the data tab of the full map of Ernest Henry: North down the first column, east across the header row.

function full_map_sheet(sheet, map)

    ### 1) Read the coordinates and the values of the map.

    north = map["north_meters"]
    east = map["east_meters"]
    values = map["magnetic_anomaly_nanotesla"]

    ### 2) Place the title, the source and the header row of east coordinates.

    place!(sheet, 1, 1, "Data: Ernest Henry, the measured map at its full resolution (nT)."; bold = true)
    place!(sheet, 2, 1, "Source: data/01 Ernest Henry, Queensland/magnetic_map.npz. Rows run south to north and columns west to east, from the published position of the deposit.")
    place!(sheet, ROWS.map_header, 1, "North (m) down, east (m) across"; bold = true)
    for (index, value) in enumerate(east)
        place!(sheet, ROWS.map_header, 1 + index, Float64(value); bold = true)
    end

    ### 3) Place the north coordinate and the values of each row of the map.

    for i in eachindex(north)
        place!(sheet, ROWS.map_first + i - 1, 1, Float64(north[i]))
        for j in eachindex(east)
            place!(sheet, ROWS.map_first + i - 1, 1 + j, Float64(values[i, j]))
        end
    end

    ### 4) Keep the header row and the first column in view, and set the column width.

    XLSX.freezePanes(sheet, "B$(ROWS.map_first)")
    set_widths!(sheet, [(1, 28)])

    return nothing

end

### --------------------------------------------------------------------------------------------------------------------
### Part 4: Pieces shared by the table and figure tabs.
### --------------------------------------------------------------------------------------------------------------------

### Place the title and the calculations of the block of one inversion: A label and a formula on each row from ROWS.calculation_first
### down. Each entry is (key, label, formula, number format). Returns the address of each value by its key.

function place_calculations!(sheet, column, title, entries)

    if ROWS.calculation_first + length(entries) > ROWS.work_header
        error("a block has more calculations than the layout leaves room for")
    end

    place!(sheet, 3, column, title; bold = true)
    addresses = Dict{String,String}()
    for (index, (key, label, formula, format)) in enumerate(entries)
        place!(sheet, ROWS.calculation_first + index - 1, column, label)
        place!(sheet, ROWS.calculation_first + index - 1, column + 1, formula; format = format)
        addresses[key] = calculation(column, index - 1)
    end

    return addresses

end

### Place the working rows of a block, one per cell of a data tab. work lists the working columns in order, each as (header, 
### formula of a row). The formula is a function of the row on the present tab and of the row of the cell on the data tab.

function place_work!(sheet, column, work, count)

    for (offset, (header, formula)) in enumerate(work)
        place!(sheet, ROWS.work_header, column + offset - 1, header; bold = true)
        for index in 1:count
            place!(sheet, ROWS.work_first + index - 1, column + offset - 1, formula(ROWS.work_first + index - 1, ROWS.data_first + index - 1))
        end
    end

    return nothing

end

### Widths of the columns of a block of a given number of columns, with a narrow column after it.
block_widths(column, count) = vcat([(column, 50)], [(column + offset, 20) for offset in 1:(count - 1)], [(column + count, 3)])

### The four working columns. Volume of a cell, from the six columns of its edges on the data tab.

function volume_work(tab, edge_column, header)

    edge(offset, data_row) = on(tab, address(edge_column + offset, data_row))
    formula(row, data_row) = string("=(", edge(1, data_row), "-", edge(0, data_row), ")*(", edge(3, data_row), "-", edge(2, data_row), ")*(", edge(5, data_row), "-", edge(4, data_row), ")")

    return (header, formula)

end

### Moment of a cell: Its magnetization on the data tab times its volume on the present tab, as an absolute value or not.

function moment_work(tab, M_column, volume_column, header; absolute = true)

    function formula(row, data_row)

        product = string(on(tab, address(M_column, data_row)), "*", address(volume_column, row))
        if absolute
            return string("=ABS(", product, ")")
        end

        return string("=", product)

    end

    return (header, formula)

end

### Center depth of a cell: The mean of its top and its bottom.

function depth_work(tab, edge_column)

    formula(row, data_row) = string("=(", on(tab, address(edge_column + 4, data_row)), "+", on(tab, address(edge_column + 5, data_row)), ")/2")

    return ("Center depth (m)", formula)

end

### Fraction of the volume of a cell which lies inside an outline. The outline is six addresses on the present tab:
### North start and end, east start and end, top and bottom.

function fraction_work(tab, volume_column, outline, header)

    function formula(row, data_row)

        edge(offset) = on(tab, address(COLUMNS.cell + offset, data_row))
        overlaps = [string("MAX(0,MIN(", edge(2 * axis - 1), ",", outline[2 * axis], ")-MAX(", edge(2 * axis - 2), ",", outline[2 * axis - 1], "))") for axis in 1:3]

        return string("=", join(overlaps, "*"), "/", address(volume_column, row))

    end

    return (header, formula)

end

### Calculations of an outline, from the second set of cells of a data tab. They are the first six of a block.

function outline_entries(tab, count, what)

    column(offset) = data_column(tab, COLUMNS.second + offset, count)

    return [
        ("north_start", "Outline of $(what): North, start (m).", string("=MIN(", column(0), ")"), "#,##0"),
        ("north_end", "Outline of $(what): North, end (m).", string("=MAX(", column(1), ")"), "#,##0"),
        ("east_start", "Outline of $(what): East, start (m).", string("=MIN(", column(2), ")"), "#,##0"),
        ("east_end", "Outline of $(what): East, end (m).", string("=MAX(", column(3), ")"), "#,##0"),
        ("top", "Top of $(what) (m)", string("=MIN(", column(4), ")"), "#,##0"),
        ("bottom", "Bottom of $(what) (m)", string("=MAX(", column(5), ")"), "#,##0"),
    ]

end

### Place a small table at the top left: A bold title, a bold header row, then the rows. formats gives one number format
### per column, or one list of them per row. Returns its first body row.

function place_table!(sheet, first_row, title, headers, rows; formats = nothing)

    place!(sheet, first_row, 1, title; bold = true)
    place_row!(sheet, first_row + 1, headers; bold = true)

    for (index, values) in enumerate(rows)
        row_formats = formats
        if formats !== nothing && first(formats) isa AbstractVector
            row_formats = formats[index]
        end
        place_row!(sheet, first_row + 1 + index, values; formats = row_formats)
    end

    return first_row + 2

end

### Place a list of numbers quoted in the text. Each entry is (where in the report, quantity, formula, number format).

function place_text_numbers!(sheet, first_row, title, entries)

    rows = [Any[place, quantity, formula] for (place, quantity, formula, _) in entries]
    formats = [["", "", format] for (_, _, _, format) in entries]

    place_table!(sheet, first_row, title, ["Where in the report", "Quantity", "Excel value"], rows; formats = formats)

    return nothing

end

### --------------------------------------------------------------------------------------------------------------------
### Part 5: The table and figure tabs.
### --------------------------------------------------------------------------------------------------------------------

### Note under the title of a table tab.
const BLOCK_NOTE = "Top left: The table. To the right: One block per inversion, with its calculations and one working row per cell."

function table_31_sheet(sheet, synthetic)

    ### 1) Place the title and the note.

    place!(sheet, 1, 1, "Table 3.1. Recovery of the synthetic deposit at three depths, with 12 nT of noise"; bold = true)
    place!(sheet, 2, 1, BLOCK_NOTE)

    ### 2) Place one block per inversion to the right: Its calculations and one working row per cell.

    widths = [(1, 30), (2, 62), (3, 22), (4, 22), (5, 22), (6, 10), (7, 3)]
    blocks = Dict{Int,Dict{String,String}}()
    tops = [100, 600, 1100]
    for (index, top) in enumerate(tops)
        run = synthetic[(top, 12)]
        tab = run.tab
        count = length(run.M)
        c = 8 + 4 * (index - 1)

        M_values = data_column(tab, COLUMNS.M, count)
        true_M = data_column(tab, COLUMNS.second_M, length(run.second_M))
        clean = data_column(tab, COLUMNS.map + 2, size(run.points, 1))

        volume = work_column(c, count)
        moment = work_column(c + 1, count)
        fraction = work_column(c + 2, count)

        entries = vcat(outline_entries(tab, length(run.second_M), "the true deposit"), [
            ("center", "Center depth: (Top + bottom) / 2 (m).", string("=(", calculation(c, 4), "+", calculation(c, 5), ")/2"), "#,##0"),
            ("peak", "Peak anomaly: Largest absolute value of the noise-free map (nT).", string("=MAX(MAX(", clean, "),-MIN(", clean, "))"), "0.0"),
            ("max_M", "Maximum recovered magnetization (A/m)", string("=MAX(", M_values, ")"), "0.000"),
            ("share", "Share of the recovered moment inside the outline (%)", string("=100*SUMPRODUCT(", moment, ",", fraction, ")/SUM(", moment, ")"), "0.0"),
            ("outside", "Share outside the outline: 100 - share inside (%).", string("=100-", calculation(c, 9)), "0.0"),
            ("mean_inside", "Mean recovered magnetization inside the outline (A/m)", string("=SUMPRODUCT(", M_values, ",", fraction, ",", volume, ")/SUMPRODUCT(", fraction, ",", volume, ")"), "0.000"),
            ("true_M", "True magnetization of the deposit (A/m)", string("=MAX(", true_M, ")"), "0.000"),
            ("ratio", "Mean inside as a share of the true magnetization (%)", string("=100*", calculation(c, 11), "/", calculation(c, 12)), "0.0"),
        ])

        title = "Inversion: Center $(top + 450) m, 12 nT (data tab $(tab))."
        blocks[top] = place_calculations!(sheet, c, title, entries)
        place_work!(sheet, c, [volume_work(tab, COLUMNS.cell, "Volume of the cell (m3)"), moment_work(tab, COLUMNS.M, c, "Absolute moment (A m2)"), fraction_work(tab, c, [calculation(c, offset) for offset in 0:5], "Fraction inside the outline")], count)
        append!(widths, block_widths(c, 3))
    end

    ### 3) Place the table at the top left, with its values rounded as the report prints them.

    headers = ["Center depth (m)", "Peak anomaly (nT)", "Maximum recovered magnetization (A/m)", "Share of recovered moment inside the outline (%)"]
    digits = [("center", 0), ("peak", 0), ("max_M", 1), ("share", 0)]
    rows = [[string("=ROUND(", blocks[top][key], ",", digit, ")") for (key, digit) in digits] for top in tops]
    place_table!(sheet, 4, "The table, with its values rounded as the report prints them", headers, rows; formats = ["#,##0", "0", "0.0", "0"])

    ### 4) Place the constant and the numbers quoted in the text.

    place!(sheet, 10, 1, "Constant used below"; bold = true)
    place_row!(sheet, 11, ["Permeability of free space (T m/A)", "4 x pi x 1e-7", "=4*PI()*0.0000001"]; formats = ["", "", "0.0000E+00"])
    chi = setting(2, SETTING_ROWS.chi)
    strength = setting(2, SETTING_ROWS.field)
    deep = blocks[1100]
    place_text_numbers!(sheet, 13, "Numbers quoted in the text", [
        ("Table 3.1, caption", "True magnetization: Chi / (1 + chi) x F / mu0, with F in tesla (A/m).", string("=", chi, "/(1+", chi, ")*", strength, "*0.000000001/", fixed(3, 11)), "0.00"),
        ("Section 3.3", "Mean recovered magnetization inside the outline, center 1550 m (A/m)", string("=", deep["mean_inside"]), "0.00"),
        ("Section 3.3", "That mean as a share of the true magnetization (%)", string("=", deep["ratio"]), "0"),
        ("Section 3.3", "Share of the recovered moment outside the outline, center 1550 m (%)", string("=", deep["outside"]), "0"),
    ])

    ### 5) Set the column widths.

    set_widths!(sheet, widths)

    return nothing

end

function table_32_sheet(sheet, deposits)

    ### 1) Place the title and the note.

    place!(sheet, 1, 1, "Table 3.2. Fit and location of the recovered magnetization at the three deposits"; bold = true)
    place!(sheet, 2, 1, BLOCK_NOTE)

    ### 2) Place one block per inversion to the right: Its calculations and one working row per cell.

    widths = [(1, 30), (2, 62), (3, 24), (4, 24), (5, 24), (6, 10), (7, 3)]
    blocks = Dict{Tuple{String,String},Dict{String,String}}()
    index = 0
    for (deposit, _) in DEPOSITS, (reference_model, reference_label) in REFERENCES
        run = deposits[(deposit, reference_model)]
        tab = run.tab
        count = length(run.M)
        c = 8 + 5 * index
        index += 1

        measured = data_column(tab, COLUMNS.map + 2, size(run.points, 1))
        predicted = data_column(tab, COLUMNS.map + 3, size(run.points, 1))

        moment = work_column(c + 1, count)
        depth = work_column(c + 2, count)
        fraction = work_column(c + 3, count)

        entries = vcat(outline_entries(tab, length(run.second_M), "the geological body"), [
            ("rms", "Root-mean-square residual: Measured map against predicted map (nT).", string("=SQRT(SUMXMY2(", measured, ",", predicted, ")/COUNT(", measured, "))"), "0.00"),
            ("share", "Share of the recovered moment inside the geological body (%)", string("=100*SUMPRODUCT(", moment, ",", fraction, ")/SUM(", moment, ")"), "0.0"),
            ("outside", "Share outside the geological body: 100 - share inside (%).", string("=100-", calculation(c, 7)), "0.0"),
            ("center_inside", "Centroid depth of the part inside the geological body (m)", string("=SUMPRODUCT(", moment, ",", fraction, ",", depth, ")/SUMPRODUCT(", moment, ",", fraction, ")"), "#,##0.0"),
        ])

        title = "Inversion: $(deposit), $(reference_label) (data tab $(tab))."
        blocks[(deposit, reference_model)] = place_calculations!(sheet, c, title, entries)
        place_work!(sheet, c, [volume_work(tab, COLUMNS.cell, "Volume of the cell (m3)"), moment_work(tab, COLUMNS.M, c, "Absolute moment (A m2)"), depth_work(tab, COLUMNS.cell), fraction_work(tab, c, [calculation(c, offset) for offset in 0:5], "Fraction inside the body")], count)
        append!(widths, block_widths(c, 4))
    end

    ### 3) Place the table at the top left, with its values rounded as the report prints them.

    headers = ["Deposit", "Root-mean-square residual, no reference (nT)", "Root-mean-square residual, with geological body (nT)", "Share inside the geological body, no reference (%)", "Share inside the geological body, with geological body (%)"]
    rows = Vector{Any}[]
    for (deposit, _) in DEPOSITS
        none = blocks[(deposit, "none")]
        body = blocks[(deposit, "archetype")]
        push!(rows, [deposit, string("=ROUND(", none["rms"], ",0)"), string("=ROUND(", body["rms"], ",0)"), string("=ROUND(", none["share"], ",1)"), string("=ROUND(", body["share"], ",1)")])
    end
    place_table!(sheet, 4, "The table, with its values rounded as the report prints them", headers, rows; formats = ["", "0", "0", "0.0", "0.0"])

    ### 4) Place the numbers quoted in the text.

    outside = join([blocks[(deposit, reference_model)]["outside"] for (deposit, _) in DEPOSITS for (reference_model, _) in REFERENCES], ",")
    place_text_numbers!(sheet, 10, "Numbers quoted in the text", [
        ("Section 3.4", "Smallest share outside the geological body, over the six inversions (%)", string("=MIN(", outside, ")"), "0"),
        ("Section 3.4", "Largest share outside the geological body, over the six inversions (%)", string("=MAX(", outside, ")"), "0"),
    ])

    ### 5) Set the column widths.

    set_widths!(sheet, widths)

    return blocks

end

function table_33_sheet(sheet, deposits)

    ### 1) Place the title and the note.

    place!(sheet, 1, 1, "Table 3.3. Recovered centroid depths of the three deposits against their published center depths"; bold = true)
    place!(sheet, 2, 1, BLOCK_NOTE)

    ### 2) Place one block per inversion to the right: Its calculation and one working row per cell.

    widths = [(1, 30), (2, 62), (3, 22), (4, 22), (5, 22), (6, 22), (7, 22), (8, 3)]
    blocks = Dict{Tuple{String,String},Dict{String,String}}()
    index = 0
    for (deposit, _) in DEPOSITS, (reference_model, reference_label) in REFERENCES
        run = deposits[(deposit, reference_model)]
        tab = run.tab
        count = length(run.M)
        c = 9 + 4 * index
        index += 1

        moment = work_column(c + 1, count)
        depth = work_column(c + 2, count)
        entries = [("center", "Recovered centroid depth, whole block (m)", string("=SUMPRODUCT(", moment, ",", depth, ")/SUM(", moment, ")"), "#,##0.0")]

        title = "Inversion: $(deposit), $(reference_label) (data tab $(tab))."
        blocks[(deposit, reference_model)] = place_calculations!(sheet, c, title, entries)
        place_work!(sheet, c, [volume_work(tab, COLUMNS.cell, "Volume of the cell (m3)"), moment_work(tab, COLUMNS.M, c, "Absolute moment (A m2)"), depth_work(tab, COLUMNS.cell)], count)
        append!(widths, block_widths(c, 3))
    end

    ### 3) Place the table at the top left twice: Not rounded, and rounded as the report prints it.

    headers = ["Deposit", "Published center (m)", "Recovered, no reference (m)", "Error (%)", "Recovered, with geological body (m)", "Error (%)"]
    exact = 6
    first = 12
    exact_rows = Vector{Any}[]
    rounded_rows = Vector{Any}[]
    for (i, (deposit, _)) in enumerate(DEPOSITS)
        row = exact + i - 1
        published_row = SETTING_ROWS.published + i - 1
        push!(exact_rows, [deposit, string("=(", setting(2, published_row), "+", setting(3, published_row), ")/2"), string("=", blocks[(deposit, "none")]["center"]), "=100*(C$(row)-B$(row))/B$(row)", string("=", blocks[(deposit, "archetype")]["center"]), "=100*(E$(row)-B$(row))/B$(row)", "=C$(row)-E$(row)"])

        rounded = first + i - 1
        push!(rounded_rows, [deposit, "=ROUND(B$(row),-1)", "=ROUND(C$(row),0)", "=ROUND(100*(C$(rounded)-B$(rounded))/B$(rounded),0)", "=ROUND(E$(row),0)", "=ROUND(100*(E$(rounded)-B$(rounded))/B$(rounded),0)"])
    end
    place_table!(sheet, exact - 2, "The table, not rounded", vcat(headers, ["Change from the reference model (m)"]), exact_rows; formats = ["", "#,##0.0", "#,##0.0", "+0.0;-0.0", "#,##0.0", "+0.0;-0.0", "0.0"])
    place_table!(sheet, first - 2, "The table, with its values rounded as the report prints them (errors from the rounded centers)", headers, rounded_rows; formats = ["", "#,##0", "#,##0", "+0;-0", "#,##0", "+0;-0"])

    ### 4) Place the note on rounding and the numbers quoted in the text.

    place!(sheet, 16, 1, "The report prints the published center to the nearest 10 m and the recovered centers to the nearest 1 m, and its errors follow from those.")
    place_text_numbers!(sheet, 18, "Numbers quoted in the text", [
        ("Sections 3.4 and 3.6", "Smallest change of the centroid from the reference model (m)", "=MIN(G$(exact):G$(exact + 2))", "0"),
        ("Sections 3.4 and 3.6", "Largest change of the centroid from the reference model (m)", "=MAX(G$(exact):G$(exact + 2))", "0"),
        ("Section 3.6", "Smallest error with no reference model (%)", "=MIN(D$(first):D$(first + 2))", "0"),
        ("Section 3.6", "Largest error with no reference model (%)", "=MAX(D$(first):D$(first + 2))", "0"),
    ])

    ### 5) Set the column widths.

    set_widths!(sheet, widths)

    return exact

end

function figure_31_sheet(sheet, synthetic)

    ### 1) Place the title and the note.

    place!(sheet, 1, 1, "Figure 3.1. Depth and moment errors of the seven synthetic deposits, at 5 nT and 12 nT of noise"; bold = true)
    place!(sheet, 2, 1, "Top left: The values plotted. To the right: One block per inversion, with its calculations and one working row per cell.")

    ### 2) Place one block per inversion to the right: Its calculations and one working row per cell.

    widths = [(1, 30), (2, 62), (3, 20), (4, 20), (5, 20), (6, 20), (7, 20), (8, 18)]
    blocks = Dict{Tuple{Int,Int},Dict{String,String}}()

    ### The 14 inversions in the order of the report: At 5 nT and then at 12 nT, each from the shallowest center to the deepest.
    order = [(round(Int, top_meters), noise_level) for noise_level in NOISE_LEVELS.synthetic for top_meters in InversionModel.SWEEP.top_meters]
    for (index, (top, noise_level)) in enumerate(order)
        run = synthetic[(top, noise_level)]
        tab = run.tab
        count = length(run.M)
        second_count = length(run.second_M)

        ### Each block takes nine columns, and the first block starts at column I (column 9).
        c = 9 + 9 * (index - 1)

        ### The inverted map and the predicted map, columns T and U of the data tab, which the residual compares.
        inverted = data_column(tab, COLUMNS.map + 3, size(run.points, 1))
        predicted = data_column(tab, COLUMNS.map + 4, size(run.points, 1))

        ### Columns of the working rows which the calculations sum over. The volume columns are not summed directly.
        signed = work_column(c + 1, count)
        moment = work_column(c + 2, count)
        depth = work_column(c + 3, count)
        true_moment = work_column(c + 6, second_count)
        true_depth = work_column(c + 7, second_count)

        ### The test of both errors against their limits on the Settings tab, used by the last calculation of the block.
        limits = string("ABS(", calculation(c, 4), ")<=", setting(2, SETTING_ROWS.depth_limit), ",ABS(", calculation(c, 5), ")<=", setting(2, SETTING_ROWS.moment_limit))
        entries = [
            ("true_center", "True center depth: Moment-weighted depth of the true cells (m).", string("=SUMPRODUCT(", true_moment, ",", true_depth, ")/SUM(", true_moment, ")"), "#,##0.0"),
            ("true_moment", "True magnetic moment: Sum over the true cells (A m2).", string("=SUM(", true_moment, ")"), "0.0000E+00"),
            ("center", "Recovered centroid depth (m)", string("=SUMPRODUCT(", moment, ",", depth, ")/SUM(", moment, ")"), "#,##0.0"),
            ("moment", "Recovered magnetic moment: Sum over the cells (A m2).", string("=SUM(", signed, ")"), "0.0000E+00"),
            ("depth_error", "Depth error: 100 x (recovered - true) / true (%).", string("=100*(", calculation(c, 2), "-", calculation(c, 0), ")/", calculation(c, 0)), "+0.0;-0.0"),
            ("moment_error", "Moment error: 100 x (recovered - true) / true (%).", string("=100*(", calculation(c, 3), "-", calculation(c, 1), ")/", calculation(c, 1)), "+0.0;-0.0"),
            ("rms", "Root-mean-square residual: Inverted map against predicted map (nT).", string("=SQRT(SUMXMY2(", inverted, ",", predicted, ")/COUNT(", inverted, "))"), "0.00"),
            ("passes", "Within both limits of the Settings tab", string("=IF(AND(", limits, "),\"passes\",\"fails\")"), ""),
        ]

        title = "Inversion: Center $(top + 450) m, $(noise_level) nT (data tab $(tab))."
        blocks[(top, noise_level)] = place_calculations!(sheet, c, title, entries)

        ### The working rows of the recovered cells start at the first column of the block, and those of the true cells five columns to the right.
        place_work!(sheet, c, [volume_work(tab, COLUMNS.cell, "Volume of the cell (m3)"), moment_work(tab, COLUMNS.M, c, "Moment (A m2)"; absolute = false), moment_work(tab, COLUMNS.M, c, "Absolute moment (A m2)"), depth_work(tab, COLUMNS.cell)], count)
        place_work!(sheet, c + 5, [volume_work(tab, COLUMNS.second, "Volume of the true cell (m3)"), moment_work(tab, COLUMNS.second_M, c + 5, "Moment of the true cell (A m2)"; absolute = false), depth_work(tab, COLUMNS.second)], second_count)

        ### The widths of the nine columns of the block.
        append!(widths, block_widths(c, 4), [(c + offset, 20) for offset in 5:7], [(c + 8, 3)])
    end

    ### 3) Place the values plotted at the top left.

    headers = ["Noise (nT)", "Data tab", "True center (m)", "Recovered center (m)", "Depth error (%)", "Moment error (%)", "Root-mean-square residual (nT)", "Within both limits"]
    rows = Vector{Any}[]
    for (top, noise_level) in order
        block = blocks[(top, noise_level)]
        push!(rows, vcat(Any[noise_level, synthetic[(top, noise_level)].tab], [string("=", block[key]) for key in ["true_center", "center", "depth_error", "moment_error", "rms", "passes"]]))
    end
    first = place_table!(sheet, 4, "Values plotted, from the Excel formulas", headers, rows; formats = ["", "", "#,##0", "#,##0.0", "+0.0;-0.0", "+0.0;-0.0", "0.00", ""])

    ### 4) Place the numbers quoted in Section 3.2.

    first_5, last_5, first_12, last_12 = first, first + 6, first + 7, first + 13
    largest(column, a, b) = "=MAX(MAX($(column)$(a):$(column)$(b)),-MIN($(column)$(a):$(column)$(b)))"
    place_text_numbers!(sheet, 21, "Numbers quoted in Section 3.2", [
        ("Section 3.2", "Number of synthetic inversions", "=COUNT(G$(first_5):G$(last_12))", "0"),
        ("Section 3.2", "Shallowest true center (m)", "=MIN(C$(first_5):C$(last_12))", "#,##0"),
        ("Section 3.2", "Deepest true center (m)", "=MAX(C$(first_5):C$(last_12))", "#,##0"),
        ("Section 3.2", "Largest absolute depth error at 5 nT (%)", largest("E", first_5, last_5), "0.0"),
        ("Section 3.2", "Largest absolute moment error at 5 nT (%)", largest("F", first_5, last_5), "0.0"),
        ("Section 3.2", "Largest absolute depth error at 12 nT (%)", largest("E", first_12, last_12), "0.0"),
        ("Section 3.2", "Moment error at 12 nT, center 550 m (%)", "=F$(first_12)", "0"),
        ("Section 3.2", "Moment error at 12 nT, center 700 m (%)", "=F$(first_12 + 1)", "0"),
        ("Section 3.2", "Smallest residual at 5 nT (nT)", "=MIN(G$(first_5):G$(last_5))", "0.00"),
        ("Section 3.2", "Largest residual at 5 nT (nT)", "=MAX(G$(first_5):G$(last_5))", "0.00"),
        ("Section 3.2", "Smallest residual at 12 nT (nT)", "=MIN(G$(first_12):G$(last_12))", "0.00"),
        ("Section 3.2", "Largest residual at 12 nT (nT)", "=MAX(G$(first_12):G$(last_12))", "0.00"),
    ])

    ### 5) Set the column widths.

    set_widths!(sheet, widths)

    return first

end

function figure_34_sheet(sheet, deposits, zones)

    ### 1) Place the title, the note and the permeability of free space.

    place!(sheet, 1, 1, "Figure 3.4. Geological bodies of the three deposits: Magnetization contrast of each zone, and extent of each body."; bold = true)
    place!(sheet, 2, 1, "Contrast of a zone: Its magnetization minus that of the host rock (Eq. 2.8). Magnetization: Chi / (1 + chi) x F / mu0, with F in tesla.")
    place_row!(sheet, 4, ["Permeability of free space (T m/A)", "4 x pi x 1e-7", "=4*PI()*0.0000001"]; formats = ["", "", "0.0000E+00"])

    ### 2) Place the magnetization contrast of each zone of each geological body.

    place!(sheet, 6, 1, "Magnetization contrasts"; bold = true)
    place_row!(sheet, 7, ["Deposit", "Zone", "Field strength (nT)", "Susceptibility (SI)", "Magnetization (A/m)", "Contrast against the host (A/m)", "Rounded as in the legend"]; bold = true)
    row = 8
    for (index, (deposit, _)) in enumerate(DEPOSITS)
        host_row = row
        for (zone, _) in zones[deposit]
            place_row!(sheet, row, [deposit, zone, string("=", setting(2, SETTING_ROWS.strength + index - 1)), string("=", setting(3, zone_row(zones, deposit, zone))), string("=D$(row)/(1+D$(row))*C$(row)*0.000000001/", fixed(3, 4))]; formats = ["", "", "#,##0", "0.0000", "0.000"])
            if row != host_row
                place!(sheet, row, 6, "=E$(row)-E$(host_row)"; format = "+0.000;-0.000;0.000")
                place!(sheet, row, 7, "=ROUND(F$(row),1)"; format = "+0.0;-0.0;0.0")
            end
            row += 1
        end
    end

    ### 3) Place the extent of each geological body.

    rows = Vector{Any}[]
    for (index, (deposit, _)) in enumerate(DEPOSITS)
        run = deposits[(deposit, "none")]
        second_count = length(run.second_M)
        q = row + 2 + index
        push!(rows, [deposit, run.tab, string("=MIN(", data_column(run.tab, COLUMNS.second + 4, second_count), ")"), string("=MAX(", data_column(run.tab, COLUMNS.second + 5, second_count), ")"), "=(C$(q)+D$(q))/2"])
    end
    place_table!(sheet, row + 1, "Extent of each geological body, from the cells of the body on the data tabs", ["Deposit", "Data tab", "Top (m)", "Bottom (m)", "Center (m)"], rows; formats = ["", "", "#,##0", "#,##0", "#,##0"])

    ### 4) Set the column widths.

    set_widths!(sheet, [(1, 16), (2, 30), (3, 18), (4, 18), (5, 18), (6, 26), (7, 22)])

    return nothing

end

function figure_37_sheet(sheet, first_31, exact_33, blocks_32)

    ### 1) Place the title and the note.

    place!(sheet, 1, 1, "Figure 3.7. Recovered centroid depth against the true or published center depth"; bold = true)
    place!(sheet, 2, 1, "The values plotted are computed on the tabs Figure 3.1, Table 3.2 and Table 3.3, and are linked here. The band is the true depth plus and minus the limit of the Settings tab.")

    ### 2) Place the synthetic deposits, linked from the tab Figure 3.1.

    limit = setting(2, SETTING_ROWS.depth_limit)
    rows = Vector{Any}[]
    index = 0
    for noise_level in NOISE_LEVELS.synthetic, _ in InversionModel.SWEEP.top_meters
        row = 6 + index
        source_row = first_31 + index
        index += 1
        push!(rows, [noise_level, string("=", on(TABS.figure_31, "C$(source_row)")), string("=", on(TABS.figure_31, "D$(source_row)")), string("=B$(row)*(1-", limit, "/100)"), string("=B$(row)*(1+", limit, "/100)"), "=IF(AND(C$(row)>=D$(row),C$(row)<=E$(row)),\"inside\",\"outside\")"])
    end
    headers = ["Noise (nT)", "True center (m)", "Recovered center (m)", "Lower edge of the band (m)", "Upper edge of the band (m)", "Inside the band"]
    place_table!(sheet, 4, "Synthetic deposits", headers, rows; formats = ["", "#,##0", "#,##0.0", "#,##0.0", "#,##0.0", ""])

    ### 3) Place the three deposits, linked from the tabs Table 3.2 and Table 3.3.

    rows = Vector{Any}[]
    for (i, (deposit, _)) in enumerate(DEPOSITS)
        row = 24 + i - 1
        source_row = exact_33 + i - 1
        inside = blocks_32[(deposit, "none")]
        push!(rows, [deposit, string("=", on(TABS.table_33, "B$(source_row)")), string("=", on(TABS.table_33, "C$(source_row)")), string("=", on(TABS.table_32, inside["center_inside"])), string("=", on(TABS.table_32, inside["share"])), string("=IF(ABS(C$(row)-B$(row))<=B$(row)*", limit, "/100,\"inside\",\"outside\")")])
    end
    headers = ["Deposit", "Published center (m)", "Recovered centroid, whole block (m)", "Recovered centroid, inside the body (m)", "Share of the moment inside the body (%)", "Whole-block centroid inside the band"]
    place_table!(sheet, 22, "The three deposits, with no reference model", headers, rows; formats = ["", "#,##0.0", "#,##0.0", "#,##0.0", "0.0", ""])

    ### 4) Set the column widths.

    set_widths!(sheet, [(1, 16), (2, 22), (3, 34), (4, 36), (5, 36), (6, 34)])

    return nothing

end

function text_numbers_sheet(sheet, map)

    ### 1) Place the title, and set the addresses of the full map of Ernest Henry on its data tab.

    north_count = length(map["north_meters"])
    east_count = length(map["east_meters"])
    place!(sheet, 1, 1, "Numbers quoted in the text of Section 3.4 which belong to no table or figure"; bold = true)
    north = on(TABS.full_map, span(1, ROWS.map_first, ROWS.map_first + north_count - 1))
    east = on(TABS.full_map, string(fixed(2, ROWS.map_header), ":", fixed(1 + east_count, ROWS.map_header)))
    area = on(TABS.full_map, string(fixed(2, ROWS.map_first), ":", fixed(1 + east_count, ROWS.map_first + north_count - 1)))

    ### 2) Place the calculations on the map inside the inversion window.

    place!(sheet, 3, 1, "Calculations on the full-resolution map of Ernest Henry"; bold = true)
    place_row!(sheet, 4, [nothing, "Half-width of the inversion window (m)", string("=", setting(2, SETTING_ROWS.window))]; formats = ["", "", "#,##0"])
    place_row!(sheet, 5, [nothing, "First row of the map inside the window", string("=MATCH(-C4,", north, ",1)+IF(INDEX(", north, ",MATCH(-C4,", north, ",1))=-C4,0,1)")])
    place_row!(sheet, 6, [nothing, "Last row of the map inside the window", string("=MATCH(C4,", north, ",1)")])
    place_row!(sheet, 7, [nothing, "First column of the map inside the window", string("=MATCH(-C4,", east, ",1)+IF(INDEX(", east, ",1,MATCH(-C4,", east, ",1))=-C4,0,1)")])
    place_row!(sheet, 8, [nothing, "Last column of the map inside the window", string("=MATCH(C4,", east, ",1)")])
    place_row!(sheet, 9, [nothing, "Largest value of the map between those rows and columns (nT)", string("=MAX(INDEX(", area, ",C5,C7):INDEX(", area, ",C6,C8))")]; formats = ["", "", "#,##0.0"])

    ### 3) Place the numbers quoted in the text.

    first_cell = deposit_tab("EH", "no reference")
    place_text_numbers!(sheet, 11, "Numbers quoted in the text", [
        ("Section 3.4", "Largest measured anomaly at Ernest Henry, inside the window (nT)", "=C9", "#,##0"),
        ("Section 3.4", "Cell size at Ernest Henry: North end minus north start of the first cell (m).", string("=", on(first_cell, address(2, ROWS.data_first)), "-", on(first_cell, address(1, ROWS.data_first))), "0"),
    ])

    ### 4) Set the column widths.

    set_widths!(sheet, [(1, 22), (2, 70), (3, 16)])

    return nothing

end

function readme_sheet(sheet)

    ### Each entry is one row of the README tab, as (first column, second column). A row with no second column is a
    ### heading, placed in bold, and a row of two nothing values is left empty.
    lines = [

        ### The title of the workbook.
        ("EPS 233 final project: The values of the Results section, produced by Excel formulas.", nothing),
        (nothing, nothing),

        ### The tabs in their order, with what each holds. The two dividers separate the tabs of formulas from the tabs of data.
        ("Order of the tabs", nothing),
        ("README", "This tab."),
        (TABS.divider_tables, "A divider. The tabs after it hold Excel formulas only."),
        (TABS.table_31, "Table 3.1 and the numbers of Section 3.3."),
        (TABS.table_32, "Table 3.2 and the shares outside the geological body quoted in Section 3.4."),
        (TABS.table_33, "Table 3.3 and the ranges quoted in Sections 3.4 and 3.6."),
        (TABS.figure_31, "The values plotted in Figure 3.1 and the numbers of Section 3.2."),
        (TABS.figure_34, "The magnetization contrasts in the legend of Figure 3.4 (Eq. 2.8) and the extent of each geological body."),
        (TABS.figure_37, "The values plotted in Figure 3.7, linked from the tabs which compute them."),
        (TABS.text_numbers, "Two numbers of Section 3.4 which belong to no table or figure."),
        (TABS.divider_data, "A divider. The tabs after it hold data only, with no formulas."),
        (TABS.settings, "Field strengths, susceptibilities, limits, published depths and windows, from the configuration files."),
        ("Syn <center> m <noise> nT", "One tab per synthetic inversion: Cells and recovered magnetization, true cells, and maps."),
        ("EH, OD, SS no reference", "One tab per deposit: Inversion of the measured map with no reference model."),
        ("EH, OD, SS with body", "The same with the geological body as the reference model."),
        (TABS.full_map, "The measured map of Ernest Henry at full resolution."),
        (nothing, nothing),

        ### How a table or figure tab is laid out.
        ("How a table or figure tab is laid out", nothing),
        ("Top left", "The table or the values plotted, from the Excel formulas, and the numbers quoted in the text."),
        ("To the right", "One block per inversion: Its calculations, and below them one working row per cell of that inversion."),
        (nothing, nothing),

        ### What enters the workbook as data, rather than as an Excel formula.
        ("What enters as data", nothing),
        ("Recovered magnetization", "The output of the 3-D inversion, which Excel cannot run (julia/results)."),
        ("Predicted and noise-free maps", "A kernel matrix of the project code times a magnetization, computed when the workbook is built."),
        ("Everything else", "Cells, measured maps, settings and published depths, as the code base holds them."),
        (nothing, nothing),

        ### Notes on how the workbook compares with the submitted report, and on the script which builds it.
        ("Notes", nothing),
        ("Comparison with the report", "The workbook does not list the values printed in the report. Each table is rounded as the report prints it, for comparison by eye."),
        ("Geological bodies", "Those of the present code. Each fills its outline, so the outline stands for the body in the fraction of a cell."),
        ("Table 3.2 shares", "The shares of this workbook differ from those printed in the report. The printed values appear to come from earlier geological bodies."),
        ("Blocks of the deposits", "The saved inversions used deeper blocks than the present code builds. This workbook does not address that."),
        ("Built by", string(SCRIPT_NAME, ", from julia/results, data/ and the configuration files in julia/src.")),
    ]

    ### Place the rows from the top of the tab, the headings in bold.
    for (index, (first_text, second_text)) in enumerate(lines)
        place!(sheet, index, 1, first_text; bold = second_text === nothing)
        place!(sheet, index, 2, second_text)
    end

    set_widths!(sheet, [(1, 30), (2, 110)])

    return nothing

end

### --------------------------------------------------------------------------------------------------------------------
### Part 6: Build the workbook.
### --------------------------------------------------------------------------------------------------------------------

function main()

    ### 1) Read the inversions and compute the maps which the workbook needs.

    println("reading the saved inversions and computing their maps")
    synthetic = read_synthetic_runs()
    deposits = read_deposit_runs()
    map = read_magnetic_map(FOLDERS.data, "Ernest Henry")
    zones = Dict(deposit => zones_of(deposit) for (deposit, _) in DEPOSITS)

    ### 2) Fill the tabs in their order: The README, the tables and figures, then the data.

    println("writing the tabs")

    ### Create the workbook with its first tab, README. new_tab adds each further tab at the end, so the tabs appear in the order in which they are filled below.
    workbook = XLSX.newxlsx("README")
    new_tab(name) = XLSX.addsheet!(workbook, name)

    readme_sheet(workbook["README"])

    ### The divider, then the tabs of the tables and figures. Table 3.2, Table 3.3 and Figure 3.1 return the positions of their values, which the tab of Figure 3.7 links to.
    place!(new_tab(TABS.divider_tables), 1, 1, "The tabs to the right of this one hold the tables and figures."; bold = true)
    table_31_sheet(new_tab(TABS.table_31), synthetic)
    blocks_32 = table_32_sheet(new_tab(TABS.table_32), deposits)
    exact_33 = table_33_sheet(new_tab(TABS.table_33), deposits)
    first_31 = figure_31_sheet(new_tab(TABS.figure_31), synthetic)
    figure_34_sheet(new_tab(TABS.figure_34), deposits, zones)
    figure_37_sheet(new_tab(TABS.figure_37), first_31, exact_33, blocks_32)
    text_numbers_sheet(new_tab(TABS.text_numbers), map)

    ### The divider, then the tabs of data. The formulas above refer to these tabs by name, and Excel computes them once the file is opened.
    place!(new_tab(TABS.divider_data), 1, 1, "The tabs to the right of this one hold data only, as the project scripts saved or computed it."; bold = true)
    settings_sheet(new_tab(TABS.settings), zones)

    ### One data tab per synthetic inversion, at 5 nT and then at 12 nT, each from the shallowest center to the deepest.
    for noise_level in NOISE_LEVELS.synthetic, top_meters in InversionModel.SWEEP.top_meters
        top = round(Int, top_meters)
        run = synthetic[(top, noise_level)]
        synthetic_sheet(new_tab(run.tab), run, top, noise_level)
    end

    ### One data tab per inversion of a measured map, with no reference model and then with the geological body.
    for (deposit, _) in DEPOSITS, (reference_model, _) in REFERENCES
        run = deposits[(deposit, reference_model)]
        deposit_sheet(new_tab(run.tab), run, deposit, reference_model)
    end
    full_map_sheet(new_tab(TABS.full_map), map)

    ### 3) Save the workbook.

    XLSX.writexlsx(OUTPUT_FILE, workbook; overwrite = true)
    println("saved: ", relpath(OUTPUT_FILE, FOLDERS.top))

    return nothing

end

main()
