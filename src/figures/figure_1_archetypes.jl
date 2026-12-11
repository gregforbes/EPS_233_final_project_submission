#=

Here, we draw Figure 1 (Figure 3.4 of the report) - the geological body of each deposit in three dimensions underneath
the ground surface, with one box per zone and the magnetization of each zone relative to the host rock in the legend.

This reads no result file, as the zones are taken from src/archetypes/.

=#

### Viewing angles of each drawing: elevation above the horizon and rotation about the vertical, in degrees
const VIEW_ELEVATION_DEGREES = 18.0
const VIEW_AZIMUTH_DEGREES = -62.0

### Opacity of the faces of a zone: the outermost zone is the most transparent, so that the inner zones remain visible
const OUTER_ZONE_ALPHA = 0.25
const INNER_ZONE_ALPHA = 0.6

### A zone with the magnetization of its host is drawn without color
const SAME_AS_HOST_COLOR = "#d1d5db"

### Position in the color map assigned to the strongest zone of a deposit (1 would be the dark end)
const STRONGEST_ZONE_COLOR_SHARE = 0.85

### Return the six faces of a box, each a list of four corners (east, north, depth), in km

function box_faces(limits_meters)

    x1, x2, y1, y2, top, bottom = limits_meters ./ 1000.0
    corner(north, east, depth) = (east, north, depth)

    return [
        [corner(x1, y1, top), corner(x2, y1, top), corner(x2, y2, top), corner(x1, y2, top)],
        [corner(x1, y1, bottom), corner(x2, y1, bottom), corner(x2, y2, bottom), corner(x1, y2, bottom)],
        [corner(x1, y1, top), corner(x2, y1, top), corner(x2, y1, bottom), corner(x1, y1, bottom)],
        [corner(x1, y2, top), corner(x2, y2, top), corner(x2, y2, bottom), corner(x1, y2, bottom)],
        [corner(x1, y1, top), corner(x1, y2, top), corner(x1, y2, bottom), corner(x1, y1, bottom)],
        [corner(x2, y1, top), corner(x2, y2, top), corner(x2, y2, bottom), corner(x2, y1, bottom)],
    ]

end

### Return the magnetization of a zone relative to the host, in A/m, from the cubes of the body which carry the name of
### the zone

function zone_magnetization(body, zone_name)

    return first(body.M[body.zone_names .== zone_name])

end

### Draw the geological body of one deposit in an axes: the ground surface, then one box per zone. Returns the legend
### handles and labels, and the body drawn. half_width_km and deepest_km set the common extent drawn around every
### deposit

function draw_archetype(ax, mine, half_width_km, deepest_km)

    ### 1) Build the body relative to its host, its zones, and the color of each zone by its magnetization

    art3d = PyPlot.PyCall.pyimport("mpl_toolkits.mplot3d.art3d")
    patches = PyPlot.PyCall.pyimport("matplotlib.patches")
    body = Archetypes.archetype_body(mine; relative_to_host = true)
    color_scale = maximum(abs.(body.M)) / STRONGEST_ZONE_COLOR_SHARE

    ### 2) Draw the ground surface: a square outline at depth zero

    square = [-half_width_km, half_width_km, half_width_km, -half_width_km, -half_width_km]
    ax.plot(square, square[[2, 3, 4, 5, 2]], zeros(5); color = OUTLINE_DARK, linewidth = 1.2)

    ### 3) Draw one box per zone, outermost first

    handles = []
    labels = String[]
    for (index, zone) in enumerate(body.archetype.zones)

        M = zone_magnetization(body, zone.name)
        color = map_color(DIVERGING_COLOR_MAP, 0.5 + 0.5 * M / color_scale)
        if M == 0.0
            color = SAME_AS_HOST_COLOR
        end
        alpha = INNER_ZONE_ALPHA
        if index == 1
            alpha = OUTER_ZONE_ALPHA
        end
        limits = collect(Archetypes.zone_limits_meters(zone, body.mine.depth_meters))
        faces = art3d.Poly3DCollection(
            box_faces(limits);
            facecolor = color,
            edgecolor = OUTLINE_DARK,
            linewidth = 0.6,
            alpha = alpha
        )
        ax.add_collection3d(faces)
        push!(handles, patches.Patch(; facecolor = color, edgecolor = OUTLINE_DARK, alpha = max(alpha, 0.5)))
        strength = replace(@sprintf("%+.1f A/m", M), "-" => "\u2212")
        if M == 0.0
            strength = "same as host"
        end
        push!(labels, "$(uppercasefirst(zone.name))\n$(strength)")

    end

    ### 4) Set the axes: east and north horizontal, depth downward

    ax.set_xlim(-half_width_km, half_width_km)
    ax.set_ylim(-half_width_km, half_width_km)
    ax.set_zlim(deepest_km, 0.0)
    ax.set_xticks([-1, 0, 1])
    ax.set_yticks([-1, 0, 1])
    ax.set_zticks(0:floor(Int, deepest_km))
    ax.set_xlabel("East (km)"; labelpad = 8)
    ax.set_ylabel("North (km)"; labelpad = 4)
    ax.set_zlabel("Depth (km)"; labelpad = 2)
    ax.view_init(elev = VIEW_ELEVATION_DEGREES, azim = VIEW_AZIMUTH_DEGREES)
    ax.set_box_aspect((1.0, 1.0, 0.75); zoom = 0.98)

    ### Make the background of the axes transparent, so that the drawing of one row does not cover the labels of the row
    ### above

    ax.patch.set_alpha(0.0)

    return handles, labels, body

end

### Draw Figure 1: one row per deposit, with the drawing on the left and its name, depths and zones on the right

function figure_1_archetypes_3d()

    ### 1) Set a common extent for the three deposits, so that their sizes and depths are comparable: the width of the
    ### widest zone and the depth of the deepest base, each rounded up to half a kilometer

    bodies = [Archetypes.archetype_body(mine; relative_to_host = true) for mine in FIGURE_MINES]
    widest_meters = maximum(maximum(abs.(body.cells[:, 1:4])) for body in bodies)
    deepest_meters = maximum(maximum(body.cells[:, 6]) for body in bodies)
    half_width_km = ceil(widest_meters / 500.0) / 2
    deepest_km = ceil(deepest_meters / 500.0) / 2

    ### 2) Build the figure: three rows, each with a drawing and a column of text. Each color scale is specific to its
    ### deposit, and the legend gives the magnetization of every zone

    fig = figure(figsize = (FIGURE_WIDTH_INCHES, 8.4))
    for (row, mine) in enumerate(FIGURE_MINES)

        ### Drawing

        bottom = 1.0 - row / 3 + 0.03
        ax = fig.add_axes([-0.04, bottom - 0.005, 0.58, 0.32]; projection = "3d")
        handles, labels, body = draw_archetype(ax, mine, half_width_km, deepest_km)

        ### Text: the deposit, its center, top and base, and its zones

        top_meters = body.mine.depth_meters
        base_meters = maximum(body.cells[:, 6])
        fig.text(0.555, bottom + 0.265, mine; fontsize = TITLE_POINTS, fontweight = "bold", ha = "left", va = "center")
        center_meters = (top_meters + base_meters) / 2
        extent = "$(Utils.thousands(top_meters))–$(with_unit(base_meters, "m"))"
        depths = "Center $(with_unit(center_meters, "m")) ($(extent))"
        fig.text(0.555, bottom + 0.225, depths; fontsize = TEXT_POINTS, ha = "left", va = "center")
        fig.legend(
            handles,
            labels;
            loc = "upper left",
            bbox_to_anchor = (0.54, bottom + 0.205),
            fontsize = TEXT_POINTS,
            handlelength = 1.2,
            labelspacing = 0.6
        )

    end

    return save_figure(fig, "figure_1_archetypes_3d")

end
