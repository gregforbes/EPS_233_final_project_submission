#=

Here, we define the six validation cases - one cell, a few cells, and all cells, each run with the dipole and the prism
kernel.

Each case is the body alone, at its own magnetization, with no host rock.

=#

### Number of cells
const SIZES = ("one", "few", "all")

### Cases 1 to 3, then cases 4 to 6
const CASE_KERNELS = ("dipole", "prism")

const PLURAL = Dict("dipole" => "dipoles", "prism" => "prisms")

### One validation case: a set of cells, their magnetizations, and the kernel applied to them
struct Case

    ### 1 to 6
    number::Int

    ### one, few or all
    size::String

    ### dipole or prism
    kernel::String

    ### (n_cells, 6) rows of x1, x2, y1, y2, z_top, z_bottom
    cells::Matrix{Float64}

    ### (n_cells,) magnetization of each cell, A/m
    M::Vector{Float64}

    ### [(name, cells), ...] for plotting
    zones::Vector{Tuple{String,Matrix{Float64}}}

    ### (cells, M): the same volume divided into different prisms
    recut::Tuple{Matrix{Float64},Vector{Float64}}

end

function Base.getproperty(case::Case, property::Symbol)

    if property === :name
        how_many, kernel = getfield(case, :size), getfield(case, :kernel)
        return how_many == "one" ? "one $(kernel)" : "$(how_many) $(PLURAL[kernel])"
    elseif property === :slug
        return "case_$(getfield(case, :number))_$(replace(case.name, " " => "_"))"
    end
    return getfield(case, property)

end

Base.propertynames(::Case) = (fieldnames(Case)..., :name, :slug)

### Return the induced magnetization of the body, in A/m
function rock_magnetization(chi)

    return Float64(induced_magnetization(chi, SYNTHETIC_FIELD.strength_nanotesla))

end

one_row(limits) = reshape(collect(Float64, limits), 1, :)

### A single cube of the body. Re-division: the same cube as 8 half-size cubes
function one_cell()

    limits = VALIDATION.one_cell_limits_meters
    x1, x2, y1, y2, z_top, z_bottom = limits
    edge = x2 - x1
    if (y2 - y1) != edge || (z_bottom - z_top) != edge
        throw(ArgumentError("the one-cell case must be a cube"))
    end
    M_body = rock_magnetization(BODY.chi)
    cells = one_row(limits)
    M = [M_body]
    pieces = cube_cells(limits..., edge / 2)
    recut = (pieces, fill(M_body, size(pieces, 1)))
    return cells, M, [("body", cells)], recut

end

### A small block of the body, divided into cubes. Re-division: the whole block as one prism
function few_cells()

    limits = VALIDATION.few_cells_limits_meters
    M_body = rock_magnetization(BODY.chi)
    cells = cube_cells(limits..., BODY.cell_size_meters)
    M = fill(M_body, size(cells, 1))
    recut = (one_row(limits), [M_body])
    return cells, M, [("body", cells)], recut

end

### The whole synthetic body, at a single magnetization. Re-division: the box of the body as one large prism
function all_cells()

    cells = build_body()
    M_body = rock_magnetization(BODY.chi)
    M = fill(M_body, size(cells, 1))
    recut = (one_row(shell_limits_meters(BODY)), [M_body])
    return cells, M, [("body", cells)], recut

end

const GROUND = Dict("one" => one_cell, "few" => few_cells, "all" => all_cells)

### Build the six cases, in order: dipoles (one, few, all), then prisms (one, few, all)
function build_cases()

    cases = Case[]
    for kernel in CASE_KERNELS
        for how_many in SIZES
            cells, M, zones, recut = GROUND[how_many]()
            push!(cases, Case(length(cases) + 1, how_many, kernel, cells, M, zones, recut))
        end
    end
    return cases

end

### Return the case with the same cells and the other kernel (1 with 4, 2 with 5, 3 with 6)
function partner(case, cases)

    return first(c for c in cases if c.size == case.size && c.kernel != case.kernel)

end

### Return the observation points and the direction of Earth's field shared by every case
function survey(n_per_side = GRID.n_per_side)

    fhat = dircos(SYNTHETIC_FIELD.inclination_degrees, SYNTHETIC_FIELD.declination_degrees)
    P = observation_grid(GRID.half_width_meters, n_per_side, SYNTHETIC_SURVEY.clearance_meters)
    return P, fhat

end

### Run the forward model for one case: its total-field anomaly at every point in P, in nT
function run_case(case, P, fhat)

    return forward(P, case.cells, case.M, fhat; kernel = case.kernel)

end

### Run the forward model for every case. Returns a Dict: case number => anomaly map
function run_cases(cases, P, fhat)

    return Dict(case.number => run_case(case, P, fhat) for case in cases)

end
