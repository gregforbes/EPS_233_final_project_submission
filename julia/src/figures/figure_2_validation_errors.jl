#=

Here, we draw Figure 2 (Figure 3.1 of the report) - the errors in the recovered depth and total magnetic moment of the
synthetic deposit at seven depths, for each noise case, subject to the pass limits.

This reads results/inversion_depth_validation_noise_<case>nT_3d.csv.

=#

### Range of the error axis, in percent, on either side of zero
const ERROR_AXIS_PERCENT = 30.0

### Extension of the error axis below that range, in percent, to leave space for the legend under the band
const LEGEND_ROOM_PERCENT = 5.0

### Offset of the band label above the band, in percent
const LIMIT_LABEL_GAP_PERCENT = 1.5

### Draw Figure 2: error in depth (a) and in total magnetic moment (b) against the depth to the center, per
### noise case

function figure_2_synthetic_depth_and_moment_error()

    ### 1) Read the tables, one per noise case

    tables = Dict(noise_level => read_validation_table(noise_level) for noise_level in FIGURE_NOISE_LEVELS)

    ### 2) Draw the two panels: the quantity shown, the column it is read from, and the limit which a depth must meet to
    ### pass

    panels = (
        ("a", "Center depth", "depth_error_percent", InversionModel.SCORE.depth_limit_percent),
        ("b", "Magnetic moment", "moment_error_percent", InversionModel.SCORE.moment_limit_percent),
    )

    fig = new_figure(3.3)
    axes = fig.subplots(1, 2; sharey = true)
    for (ax, (letter, title, name, limit_percent)) in zip(axes, panels)

        ### Draw the band of the pass limit and the zero-error line

        ax.axhspan(-limit_percent, limit_percent; color = BAND_GREY, zorder = 0)
        ax.axhline(0.0; color = GREY, linewidth = 1.0, zorder = 1)

        ### Draw one line per noise case

        for noise_level in FIGURE_NOISE_LEVELS

            rows = tables[noise_level]
            ax.plot(
                column(rows, "true_center_meters"),
                column(rows, name);
                color = NOISE_COLORS[noise_level],
                marker = NOISE_MARKERS[noise_level],
                label = "$(noise_level) nT noise"
            )

        end

        ### Set the axes: a tick at every second center depth of the validation, and space under the band for the legend

        centers_meters = round.(column(first(values(tables)), "true_center_meters"))
        ax.set_xticks(centers_meters[1:2:end])
        ax.set_ylim(-ERROR_AXIS_PERCENT - LEGEND_ROOM_PERCENT, ERROR_AXIS_PERCENT)
        ax.set_xlabel("Depth to center (m)")
        ax.set_title(title)
        panel_letter(ax, letter)

    end

    ### 3) Label the band (the label is placed just above it: horizontal position in fractions of the panel width,
    ### vertical position in percent), the shared axis label, and the legend under the band

    limit_percent = InversionModel.SCORE.depth_limit_percent
    axes[1].text(
        0.97,
        limit_percent + LIMIT_LABEL_GAP_PERCENT,
        @sprintf("%g%% limit", limit_percent);
        transform = axes[1].get_yaxis_transform(),
        color = GREY,
        ha = "right",
        va = "bottom"
    )
    axes[1].set_ylabel("Error (%)")
    axes[2].legend(loc = "lower left", labelspacing = 0.15, borderaxespad = 0.2)

    return save_figure(fig, "figure_2_synthetic_depth_and_moment_error")

end
