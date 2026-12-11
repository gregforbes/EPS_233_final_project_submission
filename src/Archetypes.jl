#=

Here, we define the module for the geological bodies of copper deposits - a representative magnetic body for each type
of deposit, built at the depth of a deposit.

The settings are in archetypes/config.jl, and the construction of a body is in archetypes/body.jl.

The following is how the module is loaded:
    using Archetypes

=#

module Archetypes

### Load what the module uses from the forward model: the field and constants, the cube builder, and the conversion from
### susceptibility to magnetization
using ForwardModel: Config, Utils, Magnetization

include("archetypes/config.jl")

include("archetypes/body.jl")

export ZoneConfig,
    ArchetypeConfig,
    MineConfig,
    CELL_SIZE_METERS,
    VALUE_BASES,
    ARCHETYPE_BASES,
    ARCHETYPES,
    MINES,
    WESTERN_BLOCK,
    chi_from_magnetization,
    find_archetype,
    find_mine,
    basis_counts,
    zone_limits_meters,
    archetype_body

end
