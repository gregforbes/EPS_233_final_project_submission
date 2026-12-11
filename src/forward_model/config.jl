#=

Here, we define the settings of the magnetic forward model - the physical constants, Earth's field at each deposit
(FIELDS), the survey flown over each deposit (SURVEYS), and the synthetic deposit and its map.

The synthetic deposit uses the field and survey height of Sunnyside. A value marked PLACEHOLDER is assumed and is not a
measurement.

Coordinates: x north, y east, z down, in meters.

=#

module Config

### Exported names: constants, settings types, their helpers, and the settings

export MU0,
    CM,
    T2NT,
    NT2T,
    KERNELS,
    DEFAULT_KERNEL,
    FieldConfig,
    SurveyConfig,
    GridConfig,
    BodyConfig,
    ValidationConfig,
    shell_limits_meters,
    FIELDS,
    SYNTHETIC_FIELD,
    SURVEYS,
    SYNTHETIC_SURVEY,
    GRID,
    BODY,
    VALIDATION

### Physical constants (SI)

### Permeability of free space, T m / A
const MU0 = 4e-7 * pi

### Blakely's C_m in SI (= 1e-7)
const CM = MU0 / (4 * pi)

### Tesla to nanotesla, and nanotesla to tesla
const T2NT = 1e9
const NT2T = 1e-9

### Model options

### prism is exact; dipole is a faster approximation, valid for cube-like cells
const KERNELS = ("prism", "dipole")
const DEFAULT_KERNEL = "prism"

### Earth's field at one deposit at the time of its survey. The defaults are those of Sunnyside, for the 1996 Patagonia
### survey: IGRF, 15 Nov 1996, about 1.8 km above sea level
@kwdef struct FieldConfig

    strength_nanotesla::Float64 = 48442.0
    inclination_degrees::Float64 = 58.22
    declination_degrees::Float64 = 11.53

    ### True where the map of the deposit is reduced to pole: such a map is modeled with a vertical field (Utils.dircos)
    reduced_to_pole::Bool = false

    ### Reference: computed with the Python package ppigrf, called through PyCall in other/run_igrf.jl

end

### Survey geometry and noise
@kwdef struct SurveyConfig

    ### 1996 Patagonia survey (USGS 4191), draped 750 ft (228.6 m) above terrain
    clearance_meters::Float64 = 228.6

    ### Error of the final map, assumed to be 12 nT, the cap on the leveling corrections (Sial appendix to Phillips
    ### 2002, USGS OFR 02-98, sec. 4.2; https://pubs.usgs.gov/of/2002/0098/APPENDIX.HTM). It is also the misfit target
    ### of the inversion
    map_noise_nanotesla::Float64 = 12.0

    ### Reference: USGS (2000), Open-File Report 00-155, survey table (https://doi.org/10.3133/ofr00155)

end

### Observation grid for the synthetic run. PLACEHOLDER
@kwdef struct GridConfig

    ### The map extends from -3000 m to +3000 m, north and east
    half_width_meters::Float64 = 3000

    ### Observation points per side, at 50 m spacing (121 x 121 = 14,641)
    n_per_side::Int = 121

    ### The comparison with a measured map is also evaluated within this distance of the deposit, north and east
    near_half_width_meters::Float64 = 1000.0

end

### Synthetic porphyry-style body, built from cubes. PLACEHOLDER
@kwdef struct BodyConfig

    ### Edge length of each cube
    cell_size_meters::Float64 = 100

    ### Altered shell, a box of cubes: south, north, west and east faces, then top and bottom
    shell_x1_meters::Float64 = -500
    shell_x2_meters::Float64 = 500
    shell_y1_meters::Float64 = -500
    shell_y2_meters::Float64 = 500
    shell_top_meters::Float64 = 400
    shell_bottom_meters::Float64 = 1300

    ### Susceptibility of the whole body (SI, dimensionless). PLACEHOLDER: rounded from Clark (2014), Table 9
    chi::Float64 = 0.05

end

### x1, x2, y1, y2, z_top, z_bottom of the shell box
function shell_limits_meters(body::BodyConfig)

    return (
        body.shell_x1_meters,
        body.shell_x2_meters,
        body.shell_y1_meters,
        body.shell_y2_meters,
        body.shell_top_meters,
        body.shell_bottom_meters,
    )

end

### The six validation cases and the limits which their checks must meet. PLACEHOLDER
### Three sets of cells (one, a few, all), each run as dipoles and as prisms
### The one-cell and few-cell sets use the susceptibility of the body (BODY.chi); the third is the whole body (BODY)
### Every difference is a percentage of the largest |dT| on the map of that case
@kwdef struct ValidationConfig

    ### Cells

    ### A single 100 m cube
    one_cell_limits_meters::NTuple{6,Float64} = (-50, 50, -50, 50, 450, 550)

    ### Divided into cubes of BODY.cell_size_meters: 8
    few_cells_limits_meters::NTuple{6,Float64} = (-100, 100, -100, 100, 400, 600)

    ### Reference calculation

    ### (north, east) of the sensors at which it is evaluated; each must lie on the grid
    reference_points_meters::NTuple{9,NTuple{2,Float64}} = (
        (0, 0),
        (500, 0),
        (-500, 0),
        (0, 500),
        (0, -500),
        (1000, 1000),
        (-1500, 500),
        (2000, -2000),
        (-3000, 3000),
    )

    ### Each prism is filled with 10 x 10 x 10 point dipoles
    prism_fill_per_side::Int = 10

    ### Scaling check

    ### Factor applied to every magnetization
    scaling_factor::Float64 = 2.0

    ### Largest difference allowed in each check, in percent

    ### Map against the reference calculation
    reference_limit_percent::Float64 = 0.001

    ### Dipoles against prisms: an approximation, so the limit is looser
    kernel_limit_percent::Float64 = 0.1

    ### Superposition, re-division, scaling, symmetry: rounding error only
    exact_limit_percent::Float64 = 1e-6

    ### Coarser grid of the test (test/test_validation.jl), for a shorter run time

    ### Observation points per side, at 100 m spacing
    quick_n_per_side::Int = 61

end

### Settings

### Earth's field at each of the three deposits, keyed by the deposit name as in archetypes/config.jl: the IGRF at the
### deposit, on the date and at the height noted above each entry. The angles are the true ones, also where the map is
### reduced to pole. The basis of each date and height is given in other/run_igrf.jl (SURVEYS)
const FIELDS = Dict(
    ### IGRF, 1 Jan 2005, 0.3 km: the date and height used by the reduction to pole of the Australian grid
    "Ernest Henry" => FieldConfig(strength_nanotesla = 50645.0, inclination_degrees = -50.78, declination_degrees = 6.47, reduced_to_pole = true),
    ### IGRF, 1 Jan 2005, 0.3 km: as for Ernest Henry
    "Olympic Dam" => FieldConfig(strength_nanotesla = 57146.0, inclination_degrees = -62.90, declination_degrees = 6.80, reduced_to_pole = true),
    ### IGRF, 15 Nov 1996, 1.8 km: the 1996 Patagonia survey (the defaults of FieldConfig)
    "Sunnyside" => FieldConfig(),
)

### Field of the synthetic deposit. Its values are those of Sunnyside, the deepest and highest-flown of the three
### deposits, which is likely the most demanding case
const SYNTHETIC_FIELD = FieldConfig(
    strength_nanotesla = 48442.0,
    inclination_degrees = 58.22,
    declination_degrees = 11.53
)

### Survey flown over each deposit, keyed by the deposit name
const SURVEYS = Dict(
    ### PLACEHOLDER: assumed to be 80 m. The Australian grid merges many surveys and reports no single flying height
    "Ernest Henry" => SurveyConfig(clearance_meters = 80.0),
    ### PLACEHOLDER: as for Ernest Henry
    "Olympic Dam" => SurveyConfig(clearance_meters = 80.0),
    ### 1996 Patagonia survey (the defaults of SurveyConfig)
    "Sunnyside" => SurveyConfig(),
)

### Survey of the synthetic deposit. Its values are those of Sunnyside, as for its field
const SYNTHETIC_SURVEY = SurveyConfig(clearance_meters = 228.6, map_noise_nanotesla = 12.0)

const GRID = GridConfig()
const BODY = BodyConfig()
const VALIDATION = ValidationConfig()

end
