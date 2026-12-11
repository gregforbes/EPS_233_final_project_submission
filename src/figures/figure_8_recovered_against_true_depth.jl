#=

Here, we draw Figure 8 (Figure 3.7 of the report) - the depth recovered by the inversion against the true or published
depth, for the synthetic deposit and the three deposits. A point on the diagonal is a depth recovered exactly.

Each deposit is drawn at its published center, with two recovered depths, which are the centroid of the whole block and
the centroid of the part inside its geological body.

This reads the two validation tables, the three results with no reference model, and the table of published depths.

=#

### Reference model of the measured-map inversions drawn here: none, so that no hypothesis about depth is introduced
const DEPTH_FIGURE_REFERENCE = "none"

### Compute the two depths given by the 3-D inversion of the measured map of a deposit: the centroid of the whole block,
### and the centroid of the part inside the geological body of the deposit. Returns (whole_block_meters,
### inside_archetype_meters, share_inside_percent)

function mine_depths(mine)

    saved = read_real_result(mine, DEPTH_FIGURE_REFERENCE)
    archetype = Archetypes.archetype_body(mine; relative_to_host = true)
    cells = saved["cells_meters"]
    M = saved["M_amperes_per_meter"]
    inside_meters, share_percent = depth_inside_archetype(cells, M, archetype.cells)

    return saved["center_meters"][3], inside_meters, share_percent

end

### Draw Figure 8: recovered center depth against true (synthetic) or published (deposits) center depth

function figure_8_recovered_against_true_depth(data_folder)

    ### 1) Read the inputs: the validation tables, the recovered depths of the deposits, and their published depths

    tables = Dict(noise_level => read_validation_table(noise_level) for noise_level in FIGURE_NOISE_LEVELS)
    recovered = Dict(mine => mine_depths(mine) for mine in FIGURE_MINES)
    published = read_published_depths(data_folder)

    ### 2) Set the range of the axes: beyond the deepest point drawn, rounded up to 250 m

    deepest_meters = maximum(depths[1] for depths in values(recovered))
    for mine in FIGURE_MINES
        deepest_meters = max(deepest_meters, published[mine].midpoint_high_meters)
    end
    axis_meters = 250.0 * (ceil(deepest_meters / 250.0) + 1)

    fig = new_figure(6.3)
    ax = fig.subplots()

    ### 3) Draw the diagonal and the band of the pass limit around it

    limit = InversionModel.SCORE.depth_limit_percent / 100.0
    ends = [0.0, axis_meters]
    band_label = "Within $(round(Int, 100 * limit))%"
    ax.fill_between(ends, (1 - limit) .* ends, (1 + limit) .* ends; color = BAND_GREY, zorder = 0, label = band_label)
    ax.plot(ends, ends; color = GREY, linewidth = 1.2, zorder = 1, label = "Recovered = true")

    ### 4) Draw the synthetic deposit: one line per noise case

    for noise_level in FIGURE_NOISE_LEVELS

        rows = tables[noise_level]
        ax.plot(
            column(rows, "true_center_meters"),
            column(rows, "found_center_meters");
            color = NOISE_COLORS[noise_level],
            marker = NOISE_MARKERS[noise_level],
            label = "Synthetic, $(noise_level) nT noise"
        )

    end

    ### 5) Draw the deposits: a bar across the published range at each of the two recovered depths

    for (index, mine) in enumerate(FIGURE_MINES)

        whole_meters, inside_meters, _ = recovered[mine]
        range_meters = [published[mine].midpoint_low_meters, published[mine].midpoint_high_meters]
        whole_label = nothing
        inside_label = nothing
        if index == 1
            whole_label = "Deposit, whole block"
            inside_label = "Deposit, inside geological body"
        end
        ax.plot(
            range_meters,
            [whole_meters, whole_meters];
            color = GREEN,
            marker = "^",
            markersize = 9,
            label = whole_label
        )
        ax.plot(
            range_meters,
            [inside_meters, inside_meters];
            color = GREEN,
            marker = "^",
            markersize = 9,
            markerfacecolor = "white",
            markeredgewidth = 2.0,
            linestyle = "--",
            label = inside_label
        )

        ### A thin line joins the two depths of a deposit, and its name is placed above the whole-block depth

        middle_meters = sum(range_meters) / 2
        ax.plot(
            [middle_meters, middle_meters],
            [inside_meters, whole_meters];
            color = GREEN,
            linewidth = 1.0,
            linestyle = ":"
        )
        ax.annotate(
            mine,
            (middle_meters, whole_meters);
            xytext = (0, 9),
            textcoords = "offset points",
            color = GREEN,
            ha = "center",
            va = "bottom"
        )

    end

    ### 6) Set the axes

    ax.set_xlim(0.0, axis_meters)
    ax.set_ylim(0.0, axis_meters)
    ax.set_aspect("equal")
    ax.set_xlabel("True or published center depth (m)")
    ax.set_ylabel("Recovered center depth (m)")
    ax.legend(loc = "lower right")

    return save_figure(fig, "figure_8_recovered_against_true_depth")

end
