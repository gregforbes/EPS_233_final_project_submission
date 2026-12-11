#=

Here, we test the Archetypes module, which builds the geological bodies of the three deposits.

The following is the Julia bash command to run these tests:
    julia --project=. test/test_archetypes.jl

=#

const ROOT = dirname(@__DIR__)

push!(LOAD_PATH, joinpath(ROOT, "src"))

using Printf
using Test

### Write figures to files, without opening windows (before `using ForwardModel`)
ENV["MPLBACKEND"] = "Agg"

using ForwardModel
using ForwardModel: FIELDS
using Archetypes

### A coarse grid of observation points is used, so that the checks run in seconds
const POINTS_PER_SIDE = 31

fhat = dircos(SYNTHETIC_FIELD.inclination_degrees, SYNTHETIC_FIELD.declination_degrees)
P = observation_grid(GRID.half_width_meters, POINTS_PER_SIDE, SYNTHETIC_SURVEY.clearance_meters)

### True when every element of a is close to b (the same rule as numpy.allclose)
allclose(a, b) = all(@. abs(a - b) <= 1e-8 + 1e-5 * abs(b))

### 1) Settings

@test length(ARCHETYPES) == 3
@test length(unique(archetype.key for archetype in ARCHETYPES)) == 3
@test count(archetype -> archetype.deposit_type == "porphyry", ARCHETYPES) == 1
@test count(archetype -> archetype.deposit_type == "iron oxide copper-gold", ARCHETYPES) == 2

@test length(MINES) == 3
@test length(unique(mine.name for mine in MINES)) == 3
@test issorted([mine.depth_meters for mine in MINES])
@test all(mine.archetype_basis in ARCHETYPE_BASES for mine in MINES)
types = [find_archetype(mine.archetype).deposit_type for mine in MINES]
@test count(==("porphyry"), types) == 1
@test count(==("iron oxide copper-gold"), types) == 2

### Every value states its basis; every zone is a valid box on whole cubes, with a non-negative susceptibility
for archetype in ARCHETYPES

    @test archetype.host_chi_basis in VALUE_BASES
    @test archetype.host_chi >= 0
    for zone in archetype.zones

        @test zone.size_basis in VALUE_BASES
        @test zone.chi_basis in VALUE_BASES
        @test zone.chi >= 0
        @test zone.half_width_meters > 0
        @test zone.bottom_offset_meters > zone.top_offset_meters
        @test all(isinteger(length / CELL_SIZE_METERS) for length in (zone.half_width_meters, zone.top_offset_meters, zone.bottom_offset_meters))

    end

end
counts = basis_counts()
@test sum(values(counts)) == sum(1 + 2 * length(archetype.zones) for archetype in ARCHETYPES)

### 2) Susceptibility from magnetization, and the inverse

for magnetization in (0.0, 2.0, 3.0, 5.0)
    @test isapprox(induced_magnetization(chi_from_magnetization(magnetization), FIELDS["Sunnyside"].strength_nanotesla), magnetization; atol = 1e-12)
end

### 3) The geological body of each deposit

for mine in MINES

    body = archetype_body(mine)
    cells = body.cells

    @test size(cells, 2) == 6
    @test length(body.M) == length(body.chi) == length(body.zone_names) == size(cells, 1)

    @test allclose(cells[:, 2] .- cells[:, 1], CELL_SIZE_METERS)
    @test allclose(cells[:, 4] .- cells[:, 3], CELL_SIZE_METERS)
    @test allclose(cells[:, 6] .- cells[:, 5], CELL_SIZE_METERS)

    @test length(unique(eachrow(cells))) == size(cells, 1)

    @test minimum(cells[:, 5]) == mine.depth_meters
    @test minimum(cells[:, 5]) > -SYNTHETIC_SURVEY.clearance_meters

    ### Every zone is present, and the last zone is complete: its number of cubes equals its volume divided by the
    ### volume of a cube
    @test Set(body.zone_names) == Set(zone.name for zone in body.archetype.zones)
    last_zone = body.archetype.zones[end]
    last_volume = (2 * last_zone.half_width_meters)^2 * (last_zone.bottom_offset_meters - last_zone.top_offset_meters)
    @test count(==(last_zone.name), body.zone_names) == last_volume / CELL_SIZE_METERS^3

    @test archetype_body(mine.name).cells == cells

end

### 4) Invalid input must raise an error

@test_throws ArgumentError find_mine("no such mine")
@test_throws ArgumentError find_archetype("P9")
@test_throws ArgumentError archetype_body("Sunnyside"; cell_size_meters = 300.0)

### 5) Every zone at its own magnetization, compared with its contrast against the host

mine = find_mine("Olympic Dam")
own = archetype_body(mine)
contrast = archetype_body(mine; relative_to_host = true)
host_M = induced_magnetization(own.archetype.host_chi, ForwardModel.Config.FIELDS[mine.name].strength_nanotesla)

@test own.cells == contrast.cells
@test allclose(own.M .- contrast.M, host_M)

### The two maps differ by the map of the same cells at the magnetization of the host
map_own = forward(P, own.cells, own.M, fhat)
map_contrast = forward(P, contrast.cells, contrast.M, fhat)
map_host = forward(P, own.cells, fill(host_M, size(own.cells, 1)), fhat)
@test allclose(map_own .- map_contrast, map_host)

### 6) The forward model runs on the geological body of every deposit. The contrast against the host is what a survey
### measures

println("mine              archetype   depth (m)   cells   largest |anomaly| (nT)   at the center (nT)")
center_point = (POINTS_PER_SIDE * POINTS_PER_SIDE + 1) ÷ 2
for mine in MINES

    body = archetype_body(mine; relative_to_host = true)
    anomaly = forward(P, body.cells, body.M, fhat)
    @test all(isfinite, anomaly)
    @printf(
        "%-17s %-9s %11.0f %7d %24.1f %19.1f\n",
        mine.name,
        mine.archetype,
        mine.depth_meters,
        size(body.cells, 1),
        maximum(abs.(anomaly)),
        anomaly[center_point],
    )

end

println("all checks passed")
