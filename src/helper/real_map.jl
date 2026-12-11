#=

Here, we read the measured magnetic map of a deposit from the data folder and interpolate it onto the points of the
forward model.

The map is on true east and north axes, in <number> <mine>, <region>/magnetic_map.npz.

=#

const MAP_FILE_NAME = "magnetic_map.npz"

### Read the saved map from the numbered folder whose name contains `mine_name`: every array and number in the file, by
### name
function read_magnetic_map(data_folder, mine_name)

    folder = only(filter(contains(mine_name), readdir(data_folder)))
    path = joinpath(data_folder, folder, MAP_FILE_NAME)

    return npzread(path)

end

### Return the value of the map at one point, by bilinear interpolation between the four surrounding cell centers
function value_at(values, east_meters, north_meters, east, north)

    ### 1) Find the cell immediately southwest of the point, and the fractional position of the point toward the next
    ### cell (0 to 1)

    cell_meters = east_meters[2] - east_meters[1]
    column = (east - east_meters[1]) / cell_meters
    row = (north - north_meters[1]) / cell_meters
    i = floor(Int, row) + 1
    j = floor(Int, column) + 1
    north_share = row - floor(row)
    east_share = column - floor(column)

    ### 2) Interpolate between the two southern corners, the two northern corners, then south and north

    value_south = values[i, j] * (1 - east_share) + values[i, j + 1] * east_share
    value_north = values[i + 1, j] * (1 - east_share) + values[i + 1, j + 1] * east_share

    return value_south * (1 - north_share) + value_north * north_share

end

### Interpolate the measured map of a deposit onto the model points: returns (axis, real_map).
### axis is north and east in meters from the deposit; real_map is indexed [north, east] in nT.
### No background level is removed, since it has not been established whether the median of a map is regional
### or due to the deposit
function load_real_map(data_folder, mine_name, half_width_meters, n_per_side)

    ### 1) Read the saved map and build the model axis

    saved = read_magnetic_map(data_folder, mine_name)
    axis = collect(range(-half_width_meters, half_width_meters; length = n_per_side))

    ### 2) Interpolate the map at every model point (rows run south to north)

    values = saved["magnetic_anomaly_nanotesla"]
    east_meters = saved["east_meters"]
    north_meters = saved["north_meters"]
    real_map = [value_at(values, east_meters, north_meters, east, north) for north in axis, east in axis]

    return axis, real_map

end
