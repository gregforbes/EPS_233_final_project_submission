#=

Here, we define the general utilities of the forward model - directions, grids, cells and number formatting.

Axes: x north, y east, z down, in meters. Points are rows of a matrix (n, 3), and cells are rows of a matrix (n, 6).

=#

module Utils

using ..Config: FieldConfig

export dircos,
    linspace,
    observation_grid,
    cube_cells,
    block_cells,
    as_points,
    as_cells,
    thousands

### Unit vector (north, east, down) from inclination and declination in degrees
function dircos(inclination_degrees, declination_degrees = 0.0)

    i, d = deg2rad(inclination_degrees), deg2rad(declination_degrees)
    return [cos(i) * cos(d), cos(i) * sin(d), sin(i)]

end

### Unit vector (north, east, down) of the field with which the map of a deposit is modeled:
### vertical where the map is reduced to pole, the true field direction otherwise
function dircos(field::FieldConfig)

    field.reduced_to_pole && return [0.0, 0.0, 1.0]
    return dircos(field.inclination_degrees, field.declination_degrees)

end

### n evenly spaced values from start to stop, both included (as numpy.linspace)
function linspace(start, stop, n::Integer)

    n == 1 && return [float(start)]
    step = (stop - start) / (n - 1)
    values = [start + k * step for k in 0:(n - 1)]
    values[end] = stop
    return values

end

### Square grid of n x n points centered on the origin, at a constant height; returns (n*n, 3)
function observation_grid(half_width_meters, n::Integer, height_above_ground_meters)

    ### 1) Compute the positions along each side

    xs = linspace(-half_width_meters, half_width_meters, n)

    ### 2) Build one row per point: north, east, z

    P = Matrix{Float64}(undef, n * n, 3)
    for i in 1:n, j in 1:n
        row = (i - 1) * n + j
        P[row, 1] = xs[i]
        P[row, 2] = xs[j]
        P[row, 3] = -float(height_above_ground_meters)
    end
    return P

end

### Divide the box [x0,x1] x [y0,y1] x [z0,z1] into cubes of edge length `size`
function cube_cells(x0, x1, y0, y1, z0, z1, size)

    ### 1) Find the start of each cube along one side

    starts(a, b) = [a + k * size for k in 0:(ceil(Int, (b - a) / size) - 1)]

    ### 2) Build one row per cube

    rows = [[x, x + size, y, y + size, z, z + size] for x in starts(x0, x1) for y in starts(y0, y1) for z in starts(z0, z1)]
    return Matrix{Float64}(permutedims(reduce(hcat, rows)))

end

### Divide the ground beneath the map into equal boxes: a block from top_meters down to bottom_meters
function block_cells(
    half_width_meters,
    bottom_meters,
    cell_width_meters,
    cell_height_meters;
    top_meters = 0.0,
)

    ### 1) Compute the number of boxes horizontally and vertically

    per_side = max(round(Int, 2 * half_width_meters / cell_width_meters), 1)
    layers = max(round(Int, (bottom_meters - top_meters) / cell_height_meters), 1)

    ### 2) Compute the box edges horizontally and vertically

    edges = linspace(-half_width_meters, half_width_meters, per_side + 1)
    depths = linspace(top_meters, bottom_meters, layers + 1)

    ### 3) Build one row per box

    rows = [
        [edges[i], edges[i + 1], edges[j], edges[j + 1], depths[k], depths[k + 1]] for i in 1:per_side for j in 1:per_side
        for k in 1:layers
    ]
    return Matrix{Float64}(permutedims(reduce(hcat, rows)))

end

### Observation points as a Float64 matrix (n, 3); one point may be given as a vector
function as_points(P)

    return P isa AbstractVector ? reshape(collect(Float64, P), 1, :) : Matrix{Float64}(P)

end

### Cells as a Float64 matrix (n, 6); one cell may be given as a vector
function as_cells(cells)

    return cells isa AbstractVector ? reshape(collect(Float64, cells), 1, :) : Matrix{Float64}(cells)

end

### A number rounded to an integer and written with thousands separators: 14641 -> 14,641
function thousands(value)

    digits = string(abs(round(Int, value)))
    grouped = replace(digits, r"(?<=\d)(?=(\d{3})+$)" => ",")
    return (round(Int, value) < 0 ? "-" : "") * grouped

end

end
