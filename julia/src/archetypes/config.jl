#=

Here, we define the settings of the geological bodies - three representative bodies, and the three deposits which use
them.

A geological body consists of a few zones. Each zone is assumed to be a box centered on the deposit, square in plan,
with its own susceptibility. Zones are listed outermost first, and offsets are measured down from the top of the
deposit.

The following lists the basis which every size and every susceptibility states:
    published   a value given by a source for this type of rock or body
    converted   derived here from a published value
    assumed     chosen here, where no source gives a value

The values were taken from secondary summaries of the sources and should be verified against the originals.

Coordinates: x north, y east, z down, in meters.

=#

### Edge length of the cubes into which a geological body is divided. Every zone limit must be a whole number of cubes
const CELL_SIZE_METERS = 200.0

### Basis of a size or a susceptibility
const VALUE_BASES = ("published", "converted", "assumed")

### Basis of the choice of geological body for a deposit: a paper, or the deposit type together with the map (type and
### map)
const ARCHETYPE_BASES = ("paper", "type and map")

### One zone of a geological body: a box centered on the deposit
@kwdef struct ZoneConfig

    name::String

    ### Half width of the box, which is square in plan
    half_width_meters::Float64

    ### Top and bottom of the box, measured down from the top of the deposit
    top_offset_meters::Float64
    bottom_offset_meters::Float64

    ### Basis of the three sizes
    size_basis::String

    ### Susceptibility of the zone's rock (SI, dimensionless)
    chi::Float64

    ### Basis of the susceptibility
    chi_basis::String

end

### A geological body: the host rock and its zones, outermost first
@kwdef struct ArchetypeConfig

    ### Short name used by the deposits: P1, I1, I2
    key::String

    name::String

    ### porphyry or iron oxide copper-gold, as in the deposit tables
    deposit_type::String

    ### Expected expression in the magnetic map
    expected_signature::String

    ### Susceptibility of the host rock (SI), and its basis
    host_chi::Float64
    host_chi_basis::String

    zones::Vector{ZoneConfig}

end

### A deposit: its confirmed depth, and the geological body built at that depth
@kwdef struct MineConfig

    name::String

    ### Depth from the surface to the top of the deposit, as plotted in the figures
    depth_meters::Float64

    ### Key of its geological body
    archetype::String

    ### Basis of the choice of geological body
    archetype_basis::String

end

### Susceptibility of a rock from its induced magnetization (A/m) in the field of Sunnyside. P1, the geological body of
### Sunnyside, is the only one whose magnetizations are converted. The conversion is the inverse of
### Magnetization.induced_magnetization, M = chi / (1 + chi) * F / mu0
function chi_from_magnetization(magnetization_amperes_per_meter, strength_nanotesla = Config.FIELDS["Sunnyside"].strength_nanotesla)

    field_amperes_per_meter = strength_nanotesla * Config.NT2T / Config.MU0
    return magnetization_amperes_per_meter / (field_amperes_per_meter - magnetization_amperes_per_meter)

end

### P1. Porphyry with magnetite-destructive alteration: the Lowell and Guilbert zoning, as in the Arizona deposits.
### Magnetizations: the hypothetical deposit of the USGS porphyry model (SIR 2010-5070-B, Fig. F2), in A/m,
### induced only: unaltered volcanic rock 3, potassic volcanic rock 5, sericitic 0, propylitic inside the pyrite
### zone 3.
### Sizes: Lowell and Guilbert (1970) as reported in the CSIRO manual: ore about 1000 m by 1800 m, with alteration
### about 800 m beyond the ore. The plan is assumed to be square and the limits are rounded to whole cubes.
### Height: 1000 m, the published 969 m at Sunnyside (porphyry from 928 m to the end of the hole at 1897 m; Barksdale
### Resources 2023; Turner and Dufresne 2026) rounded up to whole cubes
const PORPHYRY_MAGNETITE_DESTROYED = ArchetypeConfig(
    key = "P1",
    name = "porphyry, magnetite-destroyed",
    deposit_type = "porphyry",
    expected_signature = "a ring-shaped low around a weak central high",
    host_chi = chi_from_magnetization(3.0),
    host_chi_basis = "converted",
    zones = [
        ZoneConfig(
            name = "propylitic halo",
            half_width_meters = 1600.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 1000.0,
            size_basis = "converted",
            chi = chi_from_magnetization(3.0),
            chi_basis = "converted",
        ),
        ZoneConfig(
            name = "sericitic shell",
            half_width_meters = 800.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 1000.0,
            size_basis = "converted",
            chi = 0.0,
            chi_basis = "published",
        ),
        ZoneConfig(
            name = "potassic core",
            half_width_meters = 400.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 1000.0,
            size_basis = "assumed",
            chi = chi_from_magnetization(5.0),
            chi_basis = "converted",
        ),
    ],
)

### I1. Iron oxide copper-gold with a magnetite pipe: Ernest Henry.
### Susceptibilities: the table of the CSIRO manual for these systems: felsic host 0.006, deep potassic zone with
### 3.5 % magnetite 0.137, massive magnetite lens (60 % magnetite) 0.9. The lens value is not specific to
### Ernest Henry.
### Sizes: the pipe from the Northwest Mineral Province Deposit Atlas: about 400 m by 200 m. The pipe is assumed
### to be square and vertical, and its plunge is not represented.
### Height: 1000 m, from the published top (30 to 60 m of cover; Lilly) to the published bottom (deposit
### developed to just over 1 km; Savage and others 2022)
const IOCG_MAGNETITE_PIPE = ArchetypeConfig(
    key = "I1",
    name = "iron oxide copper-gold, magnetite pipe",
    deposit_type = "iron oxide copper-gold",
    expected_signature = "a very strong high, wider than the orebody",
    host_chi = 0.006,
    host_chi_basis = "published",
    zones = [
        ZoneConfig(
            name = "magnetite-bearing wall rock",
            half_width_meters = 600.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 1000.0,
            size_basis = "assumed",
            chi = 0.137,
            chi_basis = "published",
        ),
        ZoneConfig(
            name = "magnetite pipe",
            half_width_meters = 200.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 1000.0,
            size_basis = "converted",
            chi = 0.9,
            chi_basis = "assumed",
        ),
    ],
)

### I2. Iron oxide copper-gold with a hematite breccia: Olympic Dam and similar deposits.
### Susceptibilities: the table of the CSIRO manual for these systems: felsic host 0.006, inner hematite halo 0.084,
### hematite breccia 0.042, deep potassic zone with 3.5 % magnetite 0.137.
### Zoning: hematite at the center, magnetite at depth (Reynolds 2000, on Olympic Dam).
### Sizes: Olympic Dam extends more than 5 km by 3 km. Considerably smaller widths are assumed, to fit the map.
### Height: 800 m, taken from the published range of 500 m to over 1000 m (Ehrig and others 2021), divided
### equally (assumed) between the hematite zones above and the magnetite zone below
const IOCG_HEMATITE_BRECCIA = ArchetypeConfig(
    key = "I2",
    name = "iron oxide copper-gold, hematite breccia",
    deposit_type = "iron oxide copper-gold",
    expected_signature = "a broad, moderate high from magnetite below the ore",
    host_chi = 0.006,
    host_chi_basis = "published",
    zones = [
        ZoneConfig(
            name = "deep magnetite zone",
            half_width_meters = 800.0,
            top_offset_meters = 400.0,
            bottom_offset_meters = 800.0,
            size_basis = "assumed",
            chi = 0.137,
            chi_basis = "published",
        ),
        ZoneConfig(
            name = "hematite halo",
            half_width_meters = 800.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 400.0,
            size_basis = "assumed",
            chi = 0.084,
            chi_basis = "published",
        ),
        ZoneConfig(
            name = "hematite breccia",
            half_width_meters = 400.0,
            top_offset_meters = 0.0,
            bottom_offset_meters = 400.0,
            size_basis = "assumed",
            chi = 0.042,
            chi_basis = "published",
        ),
    ],
)

### The three geological bodies
const ARCHETYPES = (PORPHYRY_MAGNETITE_DESTROYED, IOCG_MAGNETITE_PIPE, IOCG_HEMATITE_BRECCIA)

### The three deposits, shallowest first. Depths are the published tops cited in the report: Ernest Henry 30 m
### (30 to 60 m of cover; Lilly), Olympic Dam 350 m (Anderson 1979), Sunnyside 928 m (Barksdale Resources 2023).
### With the heights of the geological bodies, the bodies span 30 to 1030 m, 350 to 1150 m and 928 to 1928 m
const MINES = (
    MineConfig(name = "Ernest Henry", depth_meters = 30.0, archetype = "I1", archetype_basis = "paper"),
    MineConfig(name = "Olympic Dam", depth_meters = 350.0, archetype = "I2", archetype_basis = "paper"),
    MineConfig(name = "Sunnyside", depth_meters = 928.0, archetype = "P1", archetype_basis = "type and map"),
)

### Known host rock near a deposit: the western block, the reference model for the measured map of Sunnyside
### with --reference western-block

### A body known before the inversion, for the reference model of the measured map of Sunnyside: the Jurassic
### granite and hornblende-rich rock mapped southwest of the deposit (2026 technical report, Figure 7-3).
### PLACEHOLDERS: the outline is a rectangle taken from that figure; the magnetization and the thickness were
### fitted to the measured map, which constrains neither well
Base.@kwdef struct WesternBlockConfig

    ### Southern and northern edges, measured north from the center of the map
    south_meters::Float64 = -3000.0
    north_meters::Float64 = 0.0

    ### Western and eastern edges, measured east from the center of the map
    west_meters::Float64 = -3000.0
    east_meters::Float64 = -2000.0

    ### Top and bottom, below the ground surface
    top_meters::Float64 = 0.0
    bottom_meters::Float64 = 500.0

    ### Magnetization relative to the surrounding rock
    magnetization_amperes_per_meter::Float64 = 2.5

end

const WESTERN_BLOCK = WesternBlockConfig()

### Return the geological body with this key. An unknown key raises an error
function find_archetype(key)

    for archetype in ARCHETYPES
        if archetype.key == key
            return archetype
        end
    end
    throw(ArgumentError("no archetype \"$(key)\"; the archetypes are $(join((a.key for a in ARCHETYPES), ", "))"))

end

### Return the deposit with this name. An unknown name raises an error
function find_mine(name)

    for mine in MINES
        if mine.name == name
            return mine
        end
    end
    throw(ArgumentError("no mine \"$(name)\"; the mines are $(join((m.name for m in MINES), ", "))"))

end

### Count the values of the geological bodies by basis: the sizes and susceptibility of every zone, and the
### susceptibility of every host. Returns a Dict: basis => count
function basis_counts()

    counts = Dict(basis => 0 for basis in VALUE_BASES)
    for archetype in ARCHETYPES
        counts[archetype.host_chi_basis] += 1
        for zone in archetype.zones
            counts[zone.size_basis] += 1
            counts[zone.chi_basis] += 1
        end
    end
    return counts

end
