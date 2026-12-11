#=

Here, we build the synthetic deposit of the forward model as a list of cells (x1, x2, y1, y2, z_top, z_bottom), in
meters.

The geological body of a deposit is built in src/archetypes/.

=#

module Body

using ..Config: BODY, shell_limits_meters
using ..Utils: cube_cells

export build_body

### Return the synthetic deposit: a single body divided into cubes

function build_body(body = BODY)

    return cube_cells(shell_limits_meters(body)..., body.cell_size_meters)

end

end
