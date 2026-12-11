#=

Here, we compute the quantities for comparing an inversion with the body which produced the map - the center and total
magnetic moment of the true source, the axes of a square grid of points, and the survey noise.

=#

### Return the true source as its center (north, east, depth) and its total magnetic moment (A m^2: magnetization times
### volume, summed over the cells)
function source_summary(cells, M)

    cells = cells isa AbstractVector ? reshape(cells, 1, :) : cells
    moments = collect(Float64, M) .* volumes(cells)
    centers = hcat((cells[:, 1] .+ cells[:, 2]) ./ 2, (cells[:, 3] .+ cells[:, 4]) ./ 2, (cells[:, 5] .+ cells[:, 6]) ./ 2)
    center = vec(sum(centers .* moments; dims = 1)) ./ sum(moments)
    return center, sum(moments)

end

### Return the north axis, east axis and observation level of a square grid of points made by observation_grid
function grid_axes(P)

    n = round(Int, sqrt(size(P, 1)))
    if n * n != size(P, 1)
        throw(ArgumentError("the inversion needs a square observation grid"))
    end
    return P[1:n:end, 1], P[1:n, 2], Float64(P[1, 3])

end

### Return random noise with standard deviation noise_nanotesla. The seed is fixed, so every run draws the same values
function survey_noise(n_points, noise_nanotesla)

    return noise_nanotesla .* randn(Xoshiro(SCORE.noise_seed), n_points)

end
