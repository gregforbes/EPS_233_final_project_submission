#=

Here, we define the settings of the inversion model. The values were selected on the synthetic cases.

=#

### Inversion options

### 2d: a single sheet of cells at the Euler depth. 3d: a block of cells over the full depth range
const DIMENSIONS = ("2d", "3d")

const DEFAULT_DIMENSION = "2d"

### Reference model of the 3-D inversion. none: zero everywhere. western-block: the rock unit in WESTERN_BLOCK
### (src/archetypes/config.jl). archetype: the geological body of the deposit. archetype-deep: the same body placed too
### deep, as a deliberately incorrect hypothesis
const REFERENCES = ("none", "western-block", "archetype", "archetype-deep")

### Depth offset of the incorrect hypothesis
const WRONG_DEPTH_SHIFT_METERS = 500.0

const DEFAULT_REFERENCE = "none"

### Step 3: depth from Euler's equation (Blakely section 10.3.2, pp. 243-244)
Base.@kwdef struct EulerConfig

    ### Structural index n: 3 for a compact source such as a dipole (Blakely Table 10.1)
    structural_index::Float64 = 3.0

    ### Edge length of the square window moved across the map
    window_meters::Float64 = 1000.0

    ### Fraction of the windows retained, ranked by anomaly strength
    keep_fraction::Float64 = 0.1

    ### Reject a solution farther than this, north or east, from the center of its window
    max_offset_meters::Float64 = 500.0

    ### With a target location: use only the windows centered within this distance of it
    target_radius_meters::Float64 = 500.0

    ### Padding added to the map, tapered to zero, before each Fourier transform
    pad_meters::Float64 = 3000.0

    ### Upward continuation applied to noisy data, to reduce the noise in the gradients
    continue_up_meters::Float64 = 400.0

end

### Step 4: magnetization of a layer by least squares (Blakely section 10.2.1, Eq. 10.7)
Base.@kwdef struct LayerConfig

    ### Cell width of the layer; Blakely (p. 220) recommends about the depth or more
    cell_width_meters::Float64 = 750.0

    ### Thickness of the layer, centered on the Euler depth
    thickness_meters::Float64 = 100.0

    ### Weight of the regularization term in the least-squares solve; 0 disables it
    damping::Float64 = 0.0

end

### The 3-D inversion: magnetization of a block of cells (Li and Oldenburg 1996, Geophysics 61, 394-408)
Base.@kwdef struct BlockConfig

    ### Cell width, north and east
    cell_width_meters::Float64 = 250.0

    ### Cell height
    cell_height_meters::Float64 = 250.0

    ### Bottom of the block, measured from the ground surface
    bottom_meters::Float64 = 2000.0

    ### Depth weighting w(z) = (z + z0)^-1.5 (their Eq. 18), with z0 the sensor height. 0 disables it
    depth_exponent::Float64 = 1.5

    ### Coefficients of the model objective (their Eq. 2): the size penalty (their alpha_s) ...
    alpha_size::Float64 = 1.0

    ### ... and the roughness penalties to the north, to the east and downward (their alpha_x, alpha_y, alpha_z).
    ### Roughness is measured per cell, not per meter. 0 disables a term. alpha_down here applies to a noise-free map; a
    ### noise case (NOISE_CASES) sets its own value
    alpha_north::Float64 = 1.0
    alpha_east::Float64 = 1.0
    alpha_down::Float64 = 1.0

    ### Lower bound on M (positivity, their Eq. 11). nothing: no bound
    lower_amperes_per_meter::Union{Float64,Nothing} = 0.0

    ### Regularization weight when no noise level is given
    damping::Float64 = 1e-3

    ### With a noise level: the largest of these values whose misfit does not exceed the noise level is used
    damping_ladder::Tuple{Vararg{Float64}} = (1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)

    ### Maximum number of iterations of the bounded solve
    max_iterations::Int = 5000

    ### Convergence tolerance: the relative change in M over one step
    tolerance::Float64 = 1e-7

end

### Scoring of the inversion against the model which produced the map
Base.@kwdef struct ScoreConfig

    ### Seed of the random noise added in the noisy runs
    noise_seed::Int = 0

    ### Largest depth error accepted as recovered: the recovered center within 15% of the true center depth. The 15%
    ### follows the cutoff which Phillips (2002, USGS OFR 02-98) applied to magnetic depth estimates in the same survey
    ### area
    depth_limit_percent::Float64 = 15.0

    ### Largest error in the total magnetic moment accepted as recovered: the same 15%, which is assumed
    moment_limit_percent::Float64 = 15.0

end

### Depth validation of executables/run_inversion_synthetic.jl (--validate): the synthetic deposit placed at a series of
### depths, with each map inverted and scored against the true values
Base.@kwdef struct SweepConfig

    ### Depths to the top of the deposit, one inversion each. The deposit keeps its footprint, height and susceptibility
    ### (BODY in src/forward_model/config.jl). At these depths it remains inside the block of the 3-D inversion
    ### (BLOCK.bottom_meters)
    top_meters::Tuple{Vararg{Float64}} = (100.0, 250.0, 400.0, 600.0, 800.0, 1000.0, 1100.0)

end

### A noise case: a noise level and the corresponding setting of the 3-D inversion
Base.@kwdef struct NoiseCaseConfig

    ### Noise level of the map, nT: added to a synthetic map, and used as the misfit target of the 3-D inversion
    map_noise_nanotesla::Float64

    ### Downward roughness penalty at this noise level (their alpha_z); it replaces BLOCK.alpha_down
    alpha_down::Float64

end

### Window and cell of the 3-D inversion for one deposit
Base.@kwdef struct MineBlockConfig

    ### Half-width of the square window of observation points, and of the block under it, m
    half_width_meters::Float64

    ### Observation points along each side of the window
    n_per_side::Int

    ### Width and height of one cell of the block, m
    cell_meters::Float64

end

const EULER = EulerConfig()
const LAYER = LayerConfig()
const BLOCK = BlockConfig()
const SCORE = ScoreConfig()
const SWEEP = SweepConfig()

### The two noise cases, keyed by the noise level in whole nT; no other value is supported. The scripts in executables/
### take the noise level and alpha_down from here (--noise 5 or --noise 12), not from src/forward_model/config.jl
const NOISE_CASES = Dict(
    5 => NoiseCaseConfig(map_noise_nanotesla = 5.0, alpha_down = 1.0),
    12 => NoiseCaseConfig(map_noise_nanotesla = 12.0, alpha_down = 0.1),
)

### Default case when --noise is omitted: the noise level of the survey map
const DEFAULT_NOISE_CASE = 12

### Window and cell for each connected deposit, by name. A shallow body is given a smaller window and smaller cells,
### close to the resolution of its map
const MINE_BLOCKS = Dict(
    ### Body top at 30 m: half the standard window and half the standard cell
    ### 38 points over 3,000 m: 81 m spacing, close to the 80 m resolution of the map, which is interpolated onto them
    "Ernest Henry" => MineBlockConfig(half_width_meters = 1500.0, n_per_side = 38, cell_meters = 125.0),
    ### Standard window (GRID in src/forward_model/config.jl) and standard cell (BLOCK)
    "Olympic Dam" => MineBlockConfig(half_width_meters = 3000.0, n_per_side = 121, cell_meters = 250.0),
    ### Same as Olympic Dam
    "Sunnyside" => MineBlockConfig(half_width_meters = 3000.0, n_per_side = 121, cell_meters = 250.0),
)

### Copy of a settings object with selected fields changed: with_changes(EULER; window_meters = 500.0)
function with_changes(config; changes...)

    names = fieldnames(typeof(config))
    return typeof(config)(; (name => get(changes, name, getfield(config, name)) for name in names)...)

end
