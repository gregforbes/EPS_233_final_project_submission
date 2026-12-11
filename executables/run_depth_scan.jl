#=

Here, we run the depth scan - the geological body of each deposit is placed at increasing depth, and the peak anomaly
from the forward model is recorded at each depth.

The detection limit is taken as the depth at which the peak anomaly decreases to DETECTION_NOISE_MULTIPLE times the
noise level of the map. This saves results/depth_scan.csv and results/depth_scan_limits.csv.

The following includes examples of the Julia bash commands to run this script:
    julia --project=. executables/run_depth_scan.jl                     # this scans every deposit
    julia --project=. executables/run_depth_scan.jl --mine Sunnyside    # this solely scans one deposit

=#

using ArgParse
using Printf

### Load ROOT, SRC, the project modules and mine_label (src/helper/inversion_run.jl)

include(joinpath(dirname(@__DIR__), "src", "helper", "inversion_run.jl"))

### Settings of the depth scan

### A body is considered detectable while its peak anomaly is at least this multiple of the map noise
const DETECTION_NOISE_MULTIPLE = 3.0

### Scan grid: the extent of the forward-model grid (GRID), with this point spacing
const SCAN_SPACING_METERS = 100.0

### Depths to the top: the depth of the deposit, then every FINE_STEP_METERS down to FINE_LIMIT_METERS ...
const FINE_STEP_METERS = 100.0
const FINE_LIMIT_METERS = 3000.0

### ... then every COARSE_STEP_METERS, until the peak anomaly is below the noise level or COARSE_LIMIT_METERS is reached
const COARSE_STEP_METERS = 250.0
const COARSE_LIMIT_METERS = 15000.0

### Output tables and their columns

scan_path() = joinpath(ROOT, "results", "depth_scan.csv")
limits_path() = joinpath(ROOT, "results", "depth_scan_limits.csv")

const SCAN_COLUMNS = (
    "mine",
    "top_meters",
    "center_meters",
    "largest_anomaly_nanotesla",
    "noise_nanotesla",
    "anomaly_over_noise",
)
const LIMITS_COLUMNS = (
    "mine",
    "real_top_meters",
    "largest_anomaly_at_real_depth_nanotesla",
    "noise_nanotesla",
    "detection_level_nanotesla",
    "limit_top_meters",
    "limit_center_meters",
    "deepest_scanned_top_meters",
    "status",
)

### Return a copy of the cells shifted down by shift_meters (columns 5 and 6: top and bottom, positive down)

function buried(cells, shift_meters)

    deeper = copy(cells)
    deeper[:, 5:6] .+= shift_meters

    return deeper

end

### Return the next depth to the top after top_meters: fine steps first, then coarse steps

function next_top(top_meters)

    if top_meters < FINE_LIMIT_METERS

        ### Next multiple of FINE_STEP_METERS below this top (the depth of the deposit may lie between two multiples)

        next_mark_meters = (floor(top_meters / FINE_STEP_METERS) + 1) * FINE_STEP_METERS
        return min(next_mark_meters, FINE_LIMIT_METERS)

    end

    return top_meters + COARSE_STEP_METERS

end

### Estimate the depth to the top at which the peak anomaly decreases to level_nanotesla, by linear interpolation
### between the last scanned depth at or above the level and the next one. Returns the limit and a status

function detection_limit(tops_meters, largest_nanotesla, level_nanotesla)

    ### 1) Find the deepest scanned depth which is still detectable

    last_detected = findlast(largest_nanotesla .>= level_nanotesla)
    if last_detected === nothing
        return NaN, "never detected"
    end
    if last_detected == length(tops_meters)
        return NaN, "still detected at the deepest scanned top"
    end

    ### 2) Interpolate linearly between that depth and the next

    top_above = tops_meters[last_detected]
    top_below = tops_meters[last_detected + 1]
    anomaly_above = largest_nanotesla[last_detected]
    anomaly_below = largest_nanotesla[last_detected + 1]
    share = (anomaly_above - level_nanotesla) / (anomaly_above - anomaly_below)

    return top_above + share * (top_below - top_above), "found"

end

### Scan one deposit: the peak anomaly of its geological body at every depth of the scan. Returns the rows of the scan
### table and the single row of the limits table

function scan_mine(mine)

    ### 1) Set up the field of the deposit (vertical where its map is reduced to pole), its survey, and its geological
    ### body relative to the host rock

    field = Config.FIELDS[mine]
    fhat = Utils.dircos(field)
    survey = Config.SURVEYS[mine]
    noise_nanotesla = survey.map_noise_nanotesla
    archetype = Archetypes.archetype_body(mine; relative_to_host = true)
    real_top_meters = archetype.mine.depth_meters

    ### 2) Omit cubes with no magnetization contrast against the host, since they do not contribute to the anomaly

    magnetic = archetype.M .!= 0.0
    cells = archetype.cells[magnetic, :]
    M = archetype.M[magnetic]

    ### 3) Compute the offset of the center of the body below its top

    center, _ = InversionModel.source_summary(cells, M)
    center_below_top_meters = center[3] - real_top_meters

    ### 4) Build the observation points at the survey height

    half_width_meters = Config.GRID.half_width_meters
    n_per_side = round(Int, 2 * half_width_meters / SCAN_SPACING_METERS) + 1
    P = Utils.observation_grid(half_width_meters, n_per_side, survey.clearance_meters)

    ### 5) Scan one depth at a time, until the peak anomaly is below the noise level

    tops_meters = Float64[]
    largest_nanotesla = Float64[]
    top_meters = real_top_meters
    while true

        dT = Model.forward(P, buried(cells, top_meters - real_top_meters), M, fhat)
        push!(tops_meters, top_meters)
        push!(largest_nanotesla, maximum(abs.(dT)))
        if top_meters >= FINE_LIMIT_METERS
            if largest_nanotesla[end] < noise_nanotesla || top_meters >= COARSE_LIMIT_METERS
                break
            end
        end
        top_meters = next_top(top_meters)

    end

    ### 6) Estimate the detection limit

    level_nanotesla = DETECTION_NOISE_MULTIPLE * noise_nanotesla
    limit_top_meters, status = detection_limit(tops_meters, largest_nanotesla, level_nanotesla)
    @printf(
        "%s: %d depths, top %.0f to %.0f m; largest anomaly %.0f nT at its own depth; limit %.0f m to the top (%s)\n",
        mine,
        length(tops_meters),
        tops_meters[1],
        tops_meters[end],
        largest_nanotesla[1],
        limit_top_meters,
        status
    )
    flush(stdout)

    ### 7) Assemble the rows

    scan_rows = [
        (
            mine,
            tops_meters[row],
            tops_meters[row] + center_below_top_meters,
            largest_nanotesla[row],
            noise_nanotesla,
            largest_nanotesla[row] / noise_nanotesla,
        ) for row in eachindex(tops_meters)
    ]
    limits_row = (
        mine,
        real_top_meters,
        largest_nanotesla[1],
        noise_nanotesla,
        level_nanotesla,
        limit_top_meters,
        limit_top_meters + center_below_top_meters,
        tops_meters[end],
        status,
    )

    return scan_rows, limits_row

end

### Save a table: a header line, then one line per row

function save_table(path, columns, rows)

    mkpath(dirname(path))
    open(path, "w") do io

        println(io, join(columns, ","))
        for row in rows

            println(io, join(row, ","))

        end

    end

    return path

end

function main()

    ### 1) Parse the command-line options: --mine

    settings = ArgParseSettings(
        description = "Bury each mine's archetype deeper and find the depth at which its anomaly is lost in noise.",
    )

    @add_arg_table! settings begin
        "--mine"
            help = "one mine's name, such as Sunnyside or Olympic Dam or Ernest Henry. Left out: the three mines"
            default = ""
            range_tester = is_mine
    end

    options = parse_args(ARGS, settings)

    ### 2) Select the deposits to scan: the one requested, otherwise every deposit of the project, shallowest first

    mines = [mine.name for mine in Archetypes.MINES]
    if options["mine"] != ""
        mines = [options["mine"]]
    end

    ### 3) Run the scan

    println("depth scan: detected while the largest anomaly is at least $(DETECTION_NOISE_MULTIPLE) x the map's noise")
    scan_rows = []
    limits_rows = []
    for mine in mines

        mine_rows, limits_row = scan_mine(mine)
        append!(scan_rows, mine_rows)
        push!(limits_rows, limits_row)

    end

    ### 4) Save the two tables

    println("saved: $(relpath(save_table(scan_path(), SCAN_COLUMNS, scan_rows), ROOT))")
    println("saved: $(relpath(save_table(limits_path(), LIMITS_COLUMNS, limits_rows), ROOT))")

end

main()
