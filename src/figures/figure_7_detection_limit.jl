#=

Here, we draw Figure 7 (not used in the report) - the peak anomaly of the geological body of each deposit against the
depth to its top, with the level underneath which it would likely not be distinguishable from noise.

This reads results/depth_scan.csv and results/depth_scan_limits.csv.

=#

### Draw Figure 7: peak anomaly against depth to the top, one curve per deposit, and the detection level

function figure_7_detection_limit()

    ### 1) Read the two tables of the depth scan

    scan = read_table(need_file(depth_scan_path(), depth_scan_command()))
    limits = read_table(need_file(depth_scan_limits_path(), depth_scan_command()))

    fig = new_figure(3.9)
    ax = fig.subplots()

    ### 2) Draw one curve per deposit, with a marker at the depth of the deposit, which is the first depth of its scan

    for limit in limits

        mine = limit["mine"]
        rows = [row for row in scan if row["mine"] == mine]
        tops_meters = column(rows, "top_meters")
        largest_nanotesla = column(rows, "largest_anomaly_nanotesla")
        label = "$(mine): limit $(with_unit(parse(Float64, limit["limit_top_meters"]), "m"))"
        ax.plot(tops_meters, largest_nanotesla; color = MINE_COLORS[mine], label = label)
        ax.plot(tops_meters[1], largest_nanotesla[1]; color = MINE_COLORS[mine], marker = "o", markersize = 9)

    end

    ### 3) Draw the detection level, which is shared by deposits whose maps have the same noise level

    levels_nanotesla = unique(column(limits, "detection_level_nanotesla"))
    noises_nanotesla = unique(column(limits, "noise_nanotesla"))
    for level_nanotesla in levels_nanotesla

        ax.axhline(level_nanotesla; color = GREY, linestyle = "--", linewidth = 1.5)

    end
    multiple = levels_nanotesla[1] / noises_nanotesla[1]
    ax.text(
        0.99,
        levels_nanotesla[1] * 1.12,
        @sprintf("%g × noise (%g nT)", multiple, levels_nanotesla[1]);
        transform = ax.get_yaxis_transform(),
        color = GREY,
        ha = "right",
        va = "bottom"
    )

    ### 4) Set the axes

    ax.set_yscale("log")
    ax.set_xlim(0.0, maximum(column(scan, "top_meters")))

    ### Upper limit of the anomaly axis: the next power of ten above the peak anomaly, so that no marker lies on the
    ### edge

    ax.set_ylim(top = 10.0^ceil(log10(maximum(column(scan, "largest_anomaly_nanotesla")))))
    ax.set_xlabel("Depth to top of the deposit (m)")
    ax.set_ylabel("Largest anomaly (nT)")
    ax.legend(loc = "upper right", title = "Marker: the mine's own depth")

    return save_figure(fig, "figure_7_detection_limit")

end
