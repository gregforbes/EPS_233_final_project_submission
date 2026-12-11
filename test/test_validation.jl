#=

Here, we test the six validation cases on a coarser grid, for a shorter run time, with one cell verified by hand.

The following is the Julia bash command to run these tests:
    julia --project=. test/test_validation.jl

=#

const ROOT = dirname(@__DIR__)

push!(LOAD_PATH, joinpath(ROOT, "src"))

using Printf
using Test

using ForwardModel
using ForwardModel: CM, T2NT
using Validation
using Validation: check_adding_up, check_kernels, check_recut, check_reference, check_scaling, check_symmetry, grid_indices

### A single 100 m cube with the IGRF field and the 228.6 m clearance of the survey (0.541 nT with the earlier
### placeholder values)
const DOC_EXAMPLE_NANOTESLA = 0.554

const DOC_EXAMPLE_TOLERANCE_NANOTESLA = 0.001

### A map which is 0.1 % too large: the exact checks must detect it
const SMALL_ERROR = 1.001

### A map which is 1 % too large: the dipole-against-prism check must detect it
const LARGE_ERROR = 1.01

function box_volume(limits)

    x1, x2, y1, y2, z_top, z_bottom = limits
    return (x2 - x1) * (y2 - y1) * (z_bottom - z_top)

end

cases = build_cases()
P, fhat = survey(VALIDATION.quick_n_per_side)
maps = run_cases(cases, P, fhat)
checks = run_checks(cases, maps, P, fhat)
by_number = Dict(case.number => case for case in cases)

### 1) The cases are the six requested, in order

@test [case.name for case in cases] == ["one dipole", "few dipoles", "all dipoles", "one prism", "few prisms", "all prisms"]
cell_volume = BODY.cell_size_meters^3
expected_cells = Dict(
    "one" => 1,
    "few" => round(Int, box_volume(VALIDATION.few_cells_limits_meters) / cell_volume),
    "all" => round(Int, box_volume(shell_limits_meters(BODY)) / cell_volume),
)
for case in cases
    @test size(case.cells, 1) == expected_cells[case.size]
    @test expected_cells["one"] < expected_cells["few"] < expected_cells["all"]
    other = partner(case, cases)
    @test other.kernel != case.kernel && other.cells == case.cells

    ### The re-divided version of each case holds the same total magnetic moment

    recut_cells, recut_M = case.recut
    moment = sum(M * box_volume(cell) for (cell, M) in zip(eachrow(case.cells), case.M))
    recut_moment = sum(M * box_volume(cell) for (cell, M) in zip(eachrow(recut_cells), recut_M))
    @test isapprox(moment, recut_moment; rtol = 1e-12)
end

### 2) Every check passes, and the only checks which do not apply are the expected ones

@test isempty(failures(checks))
for case in cases
    for (name, c) in zip(CHECKS, checks[case.number])
        @test c.name == name
        skipped =
            (name == "adding up" && case.size == "one") ||
            (name == "recut" && case.kernel == "dipole") ||

            ### No east-west mirror symmetry unless the declination is zero
            (name == "symmetry" && SYNTHETIC_FIELD.declination_degrees != 0)

        @test c.status == (skipped ? NOT_APPLICABLE : PASS)
    end
end

### 3) One cell by hand. Sensor directly above the cube, magnetization along the field:
### dT = C_m * (M * volume) / r^3 * (3 sin^2 I - 1)        (Blakely Eq. 9.18, then Eq. 8.24)

limits = VALIDATION.one_cell_limits_meters

@test limits[1] + limits[2] == 0 && limits[3] + limits[4] == 0

depth = (limits[5] + limits[6]) / 2
r = depth + SYNTHETIC_SURVEY.clearance_meters
M_core = Float64(induced_magnetization(BODY.chi, SYNTHETIC_FIELD.strength_nanotesla))
sin_I = sin(deg2rad(SYNTHETIC_FIELD.inclination_degrees))
by_hand = T2NT * CM * M_core * box_volume(limits) / r^3 * (3 * sin_I^2 - 1)
above = grid_indices(P, [(0, 0)])[1]
one_dipole = maps[1][above]
one_prism = maps[4][above]
@test isapprox(one_dipole, by_hand; rtol = 1e-12)
@test abs(by_hand - DOC_EXAMPLE_NANOTESLA) < DOC_EXAMPLE_TOLERANCE_NANOTESLA
@test abs(one_prism - DOC_EXAMPLE_NANOTESLA) < DOC_EXAMPLE_TOLERANCE_NANOTESLA

### 4) The checks can fail: each one is given a map which is slightly incorrect

n = VALIDATION.quick_n_per_side
caught = []
for case in cases
    dT = maps[case.number]
    other = partner(case, cases)

    ### Rows: north, columns: east
    grid = permutedims(reshape(dT, n, n))

    ### The whole map shifted one column east
    shifted = vec(permutedims(circshift(grid, (0, 1))))

    spoiled = [
        check_reference(case, SMALL_ERROR .* dT, P, fhat),
        check_kernels(case, dT, LARGE_ERROR .* maps[other.number], other),
        check_adding_up(case, SMALL_ERROR .* dT, P, fhat),
        check_recut(case, SMALL_ERROR .* dT, P, fhat),
        check_scaling(case, SMALL_ERROR .* dT, P, fhat),
        check_symmetry(case, shifted),
    ]
    for (good, bad) in zip(checks[case.number], spoiled)
        if good.status == NOT_APPLICABLE
            @test bad.status == NOT_APPLICABLE
        else
            @test bad.status == FAIL

            push!(caught, (case.number, bad.name))
        end
    end
end

println(@sprintf("%-16s%6s  ", "case", "cells") * join(@sprintf("%-11s", name) for name in CHECKS))
for case in cases
    statuses = join(@sprintf("%-11s", c.status) for c in checks[case.number])
    println(@sprintf("%-16s%6d  ", "$(case.number) $(case.name)", size(case.cells, 1)) * statuses)
end
@printf("\none cell, sensor directly above: by hand %.4f nT, dipole %.4f nT, prism %.4f nT\n", by_hand, one_dipole, one_prism)
println("each check caught a wrong map in every case it applies to ($(length(caught)) tries)")
println("all checks passed")
