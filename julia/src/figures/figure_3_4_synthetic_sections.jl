#=

Here, we draw Figures 3 and 4 (Figures 3.2 and 3.3 of the report) - vertical east-west sections of the block recovered
by the 3-D inversion, with the outline of the true deposit.

Figure 3 shows the recovered magnetization as a fraction of its peak, while Figure 4 shows the true deposit, the
recovered magnetization and their difference, in A/m.

This reads results/inversion_synthetic_top_<depth>m_noise_<case>nT_3d.npz.

=#

### Half width of a panel, m: the true deposit and the adjacent rock, not the whole block
const SECTION_HALF_WIDTH_METERS = 1500.0

### Noise case of the single row of Figure 3, by its noise level in nT (one of FIGURE_NOISE_LEVELS)
const FIGURE_3_NOISE_LEVEL = 12

### Offset of the single East label of a figure below its tick labels, in points
const SHARED_LABEL_PAD_POINTS = 10.0

### Offset of the note below the outline of the true deposit in Figure 3, in points
const OUTLINE_NOTE_GAP_POINTS = 8.0

### Take an east-west section through the deposit for one depth of the depth validation. Returns a named tuple: the
### edges of the section, the recovered and the true magnetization on it (A/m, indexed [depth, east]), the limits of the
### true deposit, and the depth to its center (the midpoint of its top and bottom)

function validation_section(top_meters, noise_level)

    ### 1) Read the recovered model and the body which produced the map

    saved = read_validation_model(top_meters, noise_level)
    cells = saved["cells_meters"]
    true_cells = saved["true_cells_meters"]

    ### 2) Place the true deposit on the cells of the block, with each cube distributed among the cells which it fills

    true_on_block = InversionModel.reference_from_cells(cells, true_cells, saved["true_M_amperes_per_meter"])

    ### 3) Take the two sections

    east_edges, depth_edges, found = section(cells, saved["M_amperes_per_meter"])
    _, _, truth = section(cells, true_on_block)

    ### 4) Compute the limits of the true deposit and the depth to its center

    limits = body_limits(true_cells)
    _, _, _, _, top, bottom = limits

    return (
        east_edges = east_edges,
        depth_edges = depth_edges,
        found = found,
        truth = truth,
        limits = limits,
        center_meters = (top + bottom) / 2,
    )

end

### Title of a column: the depth to the center of its true deposit, as "Center 1,050 m"

center_title(cut) = "Center $(with_unit(cut.center_meters, "m"))"

### Middle panel of a row, which carries the single East label of the row

middle_column(count_columns) = div(count_columns + 1, 2)

### Draw one section in an axes, east and depth in m. Returns the colored mesh, for a color bar

function draw_section(ax, east_edges, depth_edges, grid; color_map, low, high)

    mesh = ax.pcolormesh(east_edges, depth_edges, grid; cmap = color_map, vmin = low, vmax = high)
    ax.set_xlim(-SECTION_HALF_WIDTH_METERS, SECTION_HALF_WIDTH_METERS)
    ax.set_ylim(depth_edges[end], depth_edges[1])
    ax.set_xticks([-1000, 0, 1000])

    return mesh

end

### Draw the outline of the true deposit on a section: its west and east faces, its top and its bottom

function draw_outline(ax, limits, color)

    _, _, west, east, top, bottom = limits
    xs = [west, east, east, west, west]
    ys = [top, top, bottom, bottom, top]
    ax.plot(xs, ys; color = color, linewidth = 2.0, clip_on = false)

    return nothing

end

### Draw Figure 3: the recovered magnetization, as a fraction of its peak, for the 12 nT noise case, with one row and
### one panel per depth

function figure_3_synthetic_sections()

    ### 1) Read the section of every panel before drawing

    cuts = [validation_section(top_meters, FIGURE_3_NOISE_LEVEL) for top_meters in SECTION_TOPS_METERS]

    ### 2) Draw the panels

    fig = new_figure(3.7)
    axes = fig.subplots(1, length(cuts); sharex = true, sharey = true)
    mesh = nothing
    for (ax, cut) in zip(axes, cuts)

        peak = maximum(cut.found)
        mesh = draw_section(
            ax,
            cut.east_edges,
            cut.depth_edges,
            cut.found ./ peak;
            color_map = MAGNITUDE_COLOR_MAP,
            low = 0.0,
            high = 1.0
        )
        draw_outline(ax, cut.limits, OUTLINE_RED)

        ### Panel title, two centered lines: the depth to the center of the true deposit, and the peak magnetization

        ax.set_title(@sprintf("%s\nPeak %.1f A/m", center_title(cut), peak); loc = "center", fontsize = TEXT_POINTS)

    end

    ### 3) Set the axis labels: depth on the first panel, and a single East label under the middle panel

    axes[1].set_ylabel("Depth (m)")
    axes[middle_column(length(cuts))].set_xlabel("East (m)"; labelpad = SHARED_LABEL_PAD_POINTS)

    ### 4) Label the outline (the note is placed under the outline of the first panel) and add the color bar

    _, _, west, east, _, bottom = cuts[1].limits
    axes[1].annotate(
        "True\ndeposit",
        ((west + east) / 2, bottom);
        xytext = (0, -OUTLINE_NOTE_GAP_POINTS),
        textcoords = "offset points",
        color = OUTLINE_RED,
        ha = "center",
        va = "top"
    )
    fig.colorbar(mesh; ax = axes, label = "Magnetization / peak", shrink = 0.75, aspect = 24)

    return save_figure(fig, "figure_3_synthetic_sections")

end

### Draw Figure 4 for one noise case: the true deposit, the recovered magnetization, and their difference, with one
### column per depth

function figure_4_one_noise_case(noise_level)

    ### 1) Read the section of every column and set the two color scales: one for the first two rows, one for the
    ### difference

    cuts = [validation_section(top_meters, noise_level) for top_meters in SECTION_TOPS_METERS]
    largest = maximum(max(maximum(cut.found), maximum(cut.truth)) for cut in cuts)
    largest_difference = maximum(maximum(abs.(cut.found .- cut.truth)) for cut in cuts)

    ### 2) Draw the panels: one row per quantity. The title of a column is the depth to the center of its true deposit,
    ### and the single East label is under the middle panel of the last row

    rows = (
        ("True", cut -> cut.truth, MAGNITUDE_COLOR_MAP, 0.0, largest),
        ("Recovered", cut -> cut.found, MAGNITUDE_COLOR_MAP, 0.0, largest),
        (
            "Recovered − true",
            cut -> cut.found .- cut.truth,
            DIVERGING_COLOR_MAP,
            -largest_difference,
            largest_difference,
        ),
    )
    fig = new_figure(7.4)
    axes = fig.subplots(length(rows), length(cuts); sharex = true, sharey = true)
    meshes = []
    for (row, (name, quantity, color_map, low, high)) in enumerate(rows)

        mesh = nothing
        for (index, cut) in enumerate(cuts)

            ax = axes[row, index]
            mesh = draw_section(
                ax,
                cut.east_edges,
                cut.depth_edges,
                quantity(cut);
                color_map = color_map,
                low = low,
                high = high
            )
            draw_outline(ax, cut.limits, OUTLINE_DARK)
            if row == 1
                ax.set_title(center_title(cut); loc = "center", fontsize = TEXT_POINTS)
            end
            if index == 1
                ax.set_ylabel("$(name)\nDepth (m)")
            end
            if row == length(rows) && index == middle_column(length(cuts))
                ax.set_xlabel("East (m)"; labelpad = SHARED_LABEL_PAD_POINTS)
            end

        end
        push!(meshes, mesh)

    end

    ### 3) Add the color bars: one beside the first two rows, one beside the difference

    fig.colorbar(meshes[1]; ax = vec(axes[1:2, :]), label = "Magnetization (A/m)", shrink = 0.8, aspect = 28)
    fig.colorbar(meshes[3]; ax = axes[3, :], label = "Difference (A/m)", aspect = 14)

    return save_figure(fig, "figure_4_synthetic_true_recovered_difference$(noise_label(noise_level))")

end

### Draw Figure 4: one image per noise case

function figure_4_synthetic_true_recovered_difference()

    ### Request every file before the first image is drawn, so that a missing file does not leave an incomplete set

    for noise_level in FIGURE_NOISE_LEVELS, top_meters in SECTION_TOPS_METERS

        need_file(validation_model_path(top_meters, noise_level), validation_command(noise_level))

    end

    return [figure_4_one_noise_case(noise_level) for noise_level in FIGURE_NOISE_LEVELS]

end
