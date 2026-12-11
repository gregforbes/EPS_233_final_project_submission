#=

Here, we draw Figure 6 (Figure 3.6 of the report) - vertical east-west sections through each deposit, which show the
geological body, the inversion with it as the reference model, and the inversion with no reference model.

The dashed line is the top of the deposit, and the solid line is the centroid of the magnetization shown.

This reads results/inversion_<mine>_real_reference_<archetype or none>_noise_12nT_3d.npz.

=#

### The two inversions drawn, top to bottom, and the label of each row
const SECTION_REFERENCES = ("archetype", "none")
const SECTION_ROW_LABELS = ("Archetype", "With reference", "No reference")

### Return the largest absolute magnetization on a section of the block

function largest_on_section(cells, values)

    _, _, grid = section(cells, values)

    return maximum(abs.(grid))

end

### Draw one section of the block of a deposit in an axes: the values in color, the top of the deposit (dashed), the
### centroid of the magnetization shown (solid), and a hatch on the marked cells. East and depth in km. Returns the
### colored mesh

function draw_mine_section(ax, cells, values, marked, top_meters, scale)

    ### 1) Draw the section in color

    east_edges, depth_edges, grid = section(cells, values)
    east_km = east_edges ./ 1000.0
    depth_km = depth_edges ./ 1000.0
    mesh = ax.pcolormesh(east_km, depth_km, grid; cmap = DIVERGING_COLOR_MAP, vmin = -scale, vmax = scale)

    ### 2) Draw the hatch: a cell of the section is marked if either of the cells averaged into it is marked

    patches = PyPlot.PyCall.pyimport("matplotlib.patches")
    _, _, share_marked = section(cells, Float64.(marked))
    for row in axes(share_marked, 1), index in axes(share_marked, 2)

        if share_marked[row, index] > 0

            corner = (east_km[index], depth_km[row])
            width = east_km[index + 1] - east_km[index]
            height = depth_km[row + 1] - depth_km[row]
            ax.add_patch(patches.Rectangle(corner, width, height; fill = false, hatch = "////", linewidth = 0.0))

        end

    end

    ### 3) Draw the two lines

    center, _ = InversionModel.magnetization_summary(cells, values)
    ax.axhline(top_meters / 1000.0; color = OUTLINE_DARK, linestyle = "--", linewidth = 1.2)
    ax.axhline(center[3] / 1000.0; color = OUTLINE_DARK, linewidth = 1.2)

    ### 4) Set the axes: depth downward

    ax.set_xlim(east_km[1], east_km[end])
    ax.set_ylim(depth_km[end], depth_km[1])

    return mesh

end

### Draw Figure 6: the geological body, the inversion with it as the reference model, and the inversion with no
### reference model, for the three deposits

function figure_6_mine_sections()

    ### 1) Read the six results before drawing

    results = Dict(
        (mine, reference) => read_real_result(mine, reference) for mine in FIGURE_MINES
        for reference in SECTION_REFERENCES
    )

    ### 2) Draw one column per deposit

    fig = new_figure(8.3)
    axes = fig.subplots(3, length(FIGURE_MINES); sharex = "col", sharey = "col")
    for (index, mine) in enumerate(FIGURE_MINES)

        with_reference = results[(mine, "archetype")]
        without_reference = results[(mine, "none")]
        cells = with_reference["cells_meters"]
        top_meters = Archetypes.find_mine(mine).depth_meters

        ### The three sets of values: the geological body on the cells of the block, and the two inversions.
        ### One color scale per column: the largest absolute magnetization on the three sections

        archetype_M = with_reference["reference_amperes_per_meter"]
        panels = (
            (archetype_M, falses(length(archetype_M)), nothing),
            (with_reference["M_amperes_per_meter"], isinf.(with_reference["chi"]), with_reference),
            (without_reference["M_amperes_per_meter"], isinf.(without_reference["chi"]), without_reference),
        )
        scale = maximum(largest_on_section(cells, values) for (values, _, _) in panels)

        mesh = nothing
        for (row, (values, marked, saved)) in enumerate(panels)

            ax = axes[row, index]
            mesh = draw_mine_section(ax, cells, values, marked, top_meters, scale)

            ### Title: the deposit on the first row, the misfit on the other two

            if saved === nothing
                ax.set_title(mine; fontsize = LABEL_POINTS, fontweight = "bold")
            else
                ax.set_title(@sprintf("Misfit %.0f nT", saved["rms_residual_nanotesla"]); fontsize = TEXT_POINTS)
            end
            if index == 1
                ax.set_ylabel("$(SECTION_ROW_LABELS[row])\nDepth (km)")
            end
            if row == 3
                ax.set_xlabel("East (km)")
            end

        end

        ### Set the ticks and the color bar of the column

        half_width_km = InversionModel.MINE_BLOCKS[mine].half_width_meters / 1000.0
        tick_km = floor(half_width_km * 2 / 3)
        axes[3, index].set_xticks([-tick_km, 0, tick_km])
        bar = fig.colorbar(mesh; ax = axes[:, index], location = "bottom", aspect = 14)
        bar.ax.locator_params(nbins = 3)

    end

    ### 3) Label the colors, the lines and the hatch, and name the inversions which did not reach their misfit target

    reference_results = Dict(mine => results[(mine, "archetype")] for mine in FIGURE_MINES)
    notes = (
        "Magnetization against host (A/m)",
        "Dashed: top of deposit. Solid: center. Hatched: too large to be induced.",
        misfit_note(reference_results),
    )
    fig.supxlabel(join(notes, "\n"); fontsize = TEXT_POINTS)

    return save_figure(fig, "figure_6_mine_sections")

end
