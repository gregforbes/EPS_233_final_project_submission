#=

Here, we convert a deposit and its geological body into the input of the forward model - cells, with one magnetization
per cell.

The magnetization is assumed to be induced only, along Earth's field.

=#

### Tolerance, in meters, for a length to count as a whole number of cubes
const WHOLE_CUBE_TOLERANCE_METERS = 1e-6

### x1, x2, y1, y2, z_top, z_bottom of a zone, with the top of the deposit at depth_meters
function zone_limits_meters(zone::ZoneConfig, depth_meters)

    half_width_meters = zone.half_width_meters
    return (
        -half_width_meters,
        half_width_meters,
        -half_width_meters,
        half_width_meters,
        depth_meters + zone.top_offset_meters,
        depth_meters + zone.bottom_offset_meters,
    )

end

### True when the point (north, east, down) lies inside the box
function inside(point, limits)

    x1, x2, y1, y2, top_meters, bottom_meters = limits
    return x1 < point[1] < x2 && y1 < point[2] < y2 && top_meters < point[3] < bottom_meters

end

### True when the length is a whole number of cubes
function whole_cubes(length_meters, cell_size_meters)

    return abs(length_meters / cell_size_meters - round(length_meters / cell_size_meters)) * cell_size_meters < WHOLE_CUBE_TOLERANCE_METERS

end

### Divide the geological body of a deposit into cubes
function archetype_body(mine::MineConfig; cell_size_meters = CELL_SIZE_METERS, relative_to_host = false)

    ### 1) Find the geological body, and the box of each zone at the depth of the deposit

    archetype = find_archetype(mine.archetype)
    limits = [zone_limits_meters(zone, mine.depth_meters) for zone in archetype.zones]

    ### 2) Find the box which encloses every zone

    box = (
        minimum(limit[1] for limit in limits),
        maximum(limit[2] for limit in limits),
        minimum(limit[3] for limit in limits),
        maximum(limit[4] for limit in limits),
        minimum(limit[5] for limit in limits),
        maximum(limit[6] for limit in limits),
    )

    ### 3) Check that every zone limit coincides with a cube face, so that each cube lies entirely inside or outside a
    ### zone

    for (zone, limit) in zip(archetype.zones, limits)
        steps = (limit[1] - box[1], limit[2] - box[1], limit[3] - box[3], limit[4] - box[3], limit[5] - box[5], limit[6] - box[5])
        if !all(whole_cubes(step, cell_size_meters) for step in steps)
            throw(ArgumentError("zone \"$(zone.name)\" of $(archetype.key) does not fall on cubes of $(cell_size_meters) m"))
        end
    end

    ### 4) Build every cube of the box. Each cube takes the last zone which contains its center, and a cube in no zone
    ### is omitted

    cubes = Utils.cube_cells(box..., cell_size_meters)
    zone_of_cube = zeros(Int, size(cubes, 1))
    for row in axes(cubes, 1)
        center = ((cubes[row, 1] + cubes[row, 2]) / 2, (cubes[row, 3] + cubes[row, 4]) / 2, (cubes[row, 5] + cubes[row, 6]) / 2)
        for (index, limit) in enumerate(limits)
            if inside(center, limit)
                zone_of_cube[row] = index
            end
        end
    end
    kept = zone_of_cube .> 0
    cells = cubes[kept, :]
    zone_of_cell = zone_of_cube[kept]

    ### 5) Compute the susceptibility and induced magnetization of each cell, in the field of the deposit

    strength_nanotesla = Config.FIELDS[mine.name].strength_nanotesla
    chi = [archetype.zones[index].chi for index in zone_of_cell]
    M = Magnetization.induced_magnetization.(chi, strength_nanotesla)
    if relative_to_host
        M = M .- Magnetization.induced_magnetization(archetype.host_chi, strength_nanotesla)
    end

    return (
        cells = cells,
        M = M,
        chi = chi,
        zone_names = [archetype.zones[index].name for index in zone_of_cell],
        mine = mine,
        archetype = archetype,
    )

end

### The same, with the deposit given by name
function archetype_body(mine_name::AbstractString; keywords...)

    return archetype_body(find_mine(mine_name); keywords...)

end
