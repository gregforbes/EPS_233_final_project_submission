#=

Here, we define the checks on the forward model which require no inversion. Each check computes the same quantity in two
ways and reports the largest difference, as a percentage of the largest |dT| on the map of the case.

The following lists the checks:
    reference  the map against an independent evaluation of Eq. 9.18, at a few sensors
    kernels    the dipole map against the prism map for the same cells
    adding up  the sum of the single-cell maps against all cells together (superposition)
    recut      the same volume divided into different prisms (prisms only)
    scaling    every magnetization multiplied by a factor
    symmetry   the map against its east-west mirror image

=#

const CHECKS = ("reference", "kernels", "adding up", "recut", "scaling", "symmetry")
const PASS, FAIL, NOT_APPLICABLE = "pass", "FAIL", "n/a"

### A point within this distance of a grid point is treated as lying on it
const ON_GRID_METERS = 1e-6

### Outcome of one check on one case
struct Check

    name::String

    ### pass, FAIL or n/a
    status::String

    ### Largest difference, in percent of the largest |dT| on the map; NaN when n/a
    gap_percent::Float64

    ### Largest difference allowed; NaN when n/a
    limit_percent::Float64

    ### What was compared, or why the check does not apply
    note::String

end

### Build a Check from two arrays which should be equal. scale is the largest |dT| on the map
function compare(name, a, b, scale, limit_percent, note)

    gap_percent = 100 * maximum(abs.(a .- b)) / scale
    status = gap_percent <= limit_percent ? PASS : FAIL
    return Check(name, status, gap_percent, limit_percent, note)

end

### Build a Check which does not apply to this case
function skip_check(name, note)

    return Check(name, NOT_APPLICABLE, NaN, NaN, note)

end

### Total-field anomaly (nT) from Blakely Eq. 9.18, written out component by component.
###   n_fill = 1   one dipole at the cell center: an independent evaluation of the dipole kernel
###   n_fill > 1   the cell volume summed numerically: a prism, without Eq. 9.19
function reference_anomaly(points, cells, M, fhat, mhat, n_fill)

    fractions = ((0:(n_fill - 1)) .+ 0.5) ./ n_fill
    ma, mb, mc = mhat
    fa, fb, fc = fhat
    total = zeros(size(points, 1))
    for (cell, Mj) in zip(eachrow(cells), M)
        x1, x2, y1, y2, z_top, z_bottom = cell
        volume = (x2 - x1) * (y2 - y1) * (z_bottom - z_top)

        ### A m^2, of each point dipole
        moment = Mj * volume / n_fill^3

        qx = reshape(x1 .+ fractions .* (x2 - x1), :, 1, 1)
        qy = reshape(y1 .+ fractions .* (y2 - y1), 1, :, 1)
        qz = reshape(z_top .+ fractions .* (z_bottom - z_top), 1, 1, :)
        for k in axes(points, 1)
            px, py, pz = points[k, 1], points[k, 2], points[k, 3]
            rx = px .- qx
            ry = py .- qy
            rz = pz .- qz
            r = @. sqrt(rx * rx + ry * ry + rz * rz)
            m_dot_r = @. (ma * rx + mb * ry + mc * rz) / r
            strength = @. CM * moment / r^3
            bx = @. strength * (3 * m_dot_r * rx / r - ma)
            by = @. strength * (3 * m_dot_r * ry / r - mb)
            bz = @. strength * (3 * m_dot_r * rz / r - mc)
            total[k] += T2NT * sum(@. fa * bx + fb * by + fc * bz)
        end
    end
    return total

end

### Return the rows of P at the given (north, east) positions. Each position must lie on the grid
function grid_indices(P, north_east)

    rows = Int[]
    for (north, east) in north_east
        distance = abs.(P[:, 1] .- north) .+ abs.(P[:, 2] .- east)
        k = argmin(distance)
        if distance[k] > ON_GRID_METERS
            throw(ArgumentError("reference point ($(north), $(east)) m is not on the observation grid"))
        end
        push!(rows, k)
    end
    return rows

end

### Check the map against the reference calculation, at the sensors listed in config.jl
function check_reference(case, dT, P, fhat)

    rows = grid_indices(P, VALIDATION.reference_points_meters)
    n_fill = case.kernel == "dipole" ? 1 : VALIDATION.prism_fill_per_side
    reference = reference_anomaly(P[rows, :], case.cells, case.M, fhat, fhat, n_fill)
    if case.kernel == "dipole"
        note = "Eq. 9.18 written out a second time, at $(length(rows)) sensors"
    else
        note = "each prism filled with $(thousands(n_fill^3)) point dipoles (Eq. 9.18), at $(length(rows)) sensors"
    end
    return compare("reference", dT[rows], reference, maximum(abs.(dT)), VALIDATION.reference_limit_percent, note)

end

### Check the dipole map against the prism map for the same cells
function check_kernels(case, dT, dT_partner, partner_case)

    note = "against case $(partner_case.number) ($(partner_case.name)), same cells"
    return compare("kernels", dT, dT_partner, maximum(abs.(dT)), VALIDATION.kernel_limit_percent, note)

end

### The map of a case is Psi M for all cells together. Each cell is also run separately and the single-cell maps are
### summed. The two must agree (superposition)
function check_adding_up(case, dT, P, fhat)

    n_cells = size(case.cells, 1)
    if n_cells == 1
        return skip_check("adding up", "one cell: nothing to add")
    end
    one_by_one = zeros(size(P, 1))
    for j in 1:n_cells
        one_by_one .+= forward(P, case.cells[j:j, :], case.M[j:j], fhat; kernel = case.kernel)
    end
    note = "the sum of $(n_cells) one-cell maps against Psi M for all $(n_cells) cells"
    return compare("adding up", one_by_one, dT, maximum(abs.(dT)), VALIDATION.exact_limit_percent, note)

end

### The same volume divided into different prisms must produce the same map. Prisms only
function check_recut(case, dT, P, fhat)

    if case.kernel != "prism"
        return skip_check("recut", "dipoles: one dipole for a larger block is an approximation, not the same map")
    end
    cells, M = case.recut
    recut = forward(P, cells, M, fhat; kernel = "prism")
    note = "$(size(case.cells, 1)) prism(s) against the same rock as $(size(cells, 1)) prism(s)"
    return compare("recut", dT, recut, maximum(abs.(dT)), VALIDATION.exact_limit_percent, note)

end

### Multiply every magnetization by a factor: the map must scale by the same factor
function check_scaling(case, dT, P, fhat)

    factor = VALIDATION.scaling_factor
    scaled = forward(P, case.cells, factor .* case.M, fhat; kernel = case.kernel)
    note = @sprintf("M x %g against dT x %g", factor, factor)
    return compare("scaling", scaled, factor .* dT, factor * maximum(abs.(dT)), VALIDATION.exact_limit_percent, note)

end

### True if the cells and their magnetizations are unchanged when east and west are exchanged
function mirrors_east_west(cells, M)

    mirrored = copy(cells)
    mirrored[:, 3] = -cells[:, 4]
    mirrored[:, 4] = -cells[:, 3]
    here = sortslices(hcat(cells, M); dims = 1)
    there = sortslices(hcat(mirrored, M); dims = 1)
    return all(@. abs(here - there) <= 1e-8 + 1e-5 * abs(there))

end

### Check the map against its east-west mirror image. Valid when the declination is zero
function check_symmetry(case, dT)

    if SYNTHETIC_FIELD.declination_degrees != 0
        return skip_check("symmetry", "declination is not zero: no mirror symmetry expected")
    end
    if !mirrors_east_west(case.cells, case.M)
        return skip_check("symmetry", "the cells are not the same east and west of center")
    end
    n_per_side = round(Int, sqrt(length(dT)))
    if n_per_side * n_per_side != length(dT)
        throw(ArgumentError("the symmetry check needs a square observation grid"))
    end

    ### Rows: north, columns: east
    grid = permutedims(reshape(dT, n_per_side, n_per_side))

    note = "the map against its east-west mirror image"
    return compare("symmetry", grid, grid[:, end:-1:1], maximum(abs.(dT)), VALIDATION.exact_limit_percent, note)

end

### Run every check on every case. Returns a Dict: case number => [Check, ...] in the order of CHECKS
function run_checks(cases, maps, P, fhat)

    results = Dict{Int,Vector{Check}}()
    for case in cases
        dT = maps[case.number]
        other = partner(case, cases)
        results[case.number] = [
            check_reference(case, dT, P, fhat),
            check_kernels(case, dT, maps[other.number], other),
            check_adding_up(case, dT, P, fhat),
            check_recut(case, dT, P, fhat),
            check_scaling(case, dT, P, fhat),
            check_symmetry(case, dT),
        ]
    end
    return results

end

### Return [(case number, Check), ...] for every check which failed, in case order
function failures(results)

    return [(number, c) for number in sort(collect(keys(results))) for c in results[number] if c.status == FAIL]

end
