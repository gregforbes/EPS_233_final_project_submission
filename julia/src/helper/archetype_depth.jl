#=

Here, we compute the share of the magnetization recovered by a 3-D inversion which lies inside the geological body of a
deposit, and its centroid depth there.

The centroid of the whole block moves toward the bottom of the block wherever the inversion places magnetization at
depth, while the centroid inside the geological body solely concerns the volume named by the hypothesis.

=#

### Return the fraction of each block cell's volume which lies inside the cubes of the geological body: 0 (outside) to 1
### (entirely inside)

function archetype_share(cells, archetype_cells)

    ### Distribute each cube among the cells of the block, as for a reference model, with 1 in place of its
    ### magnetization

    return InversionModel.reference_from_cells(cells, archetype_cells, ones(size(archetype_cells, 1)))

end

### Locate the recovered magnetization inside the geological body. Returns two numbers: the depth of its centroid there,
### in meters, and the share of the block's total |moment| which lies inside the geological body, in percent. Each cell
### is weighted by the magnitude of its moment (as in InversionModel.magnetization_summary) times its fraction inside
### the body

function depth_inside_archetype(cells, M, archetype_cells)

    ### 1) Compute the magnitude of the moment of every cell, and the part of it inside the geological body

    moments = abs.(M .* InversionModel.volumes(cells))
    inside = moments .* archetype_share(cells, archetype_cells)

    ### 2) No moment inside the body: no centroid

    if sum(inside) == 0
        return NaN, 0.0
    end

    ### 3) Compute the centroid depth and the share

    depths = (cells[:, 5] .+ cells[:, 6]) ./ 2
    center_meters = sum(depths .* inside) / sum(inside)
    share_percent = 100.0 * sum(inside) / sum(moments)

    return center_meters, share_percent

end
