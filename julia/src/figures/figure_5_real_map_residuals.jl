#=

Here, we draw Figure 5 (Figure 3.5 of the report) - the measured map minus the map predicted by the recovered
magnetization, over the window of each deposit.

This reads results/inversion_<mine>_real_reference_archetype_noise_12nT_3d.npz, and no fitting is performed here.

=#

### Reference model of the inversions whose residuals are drawn: the geological body
const RESIDUAL_FIGURE_REFERENCE = "archetype"

### The color scale of a panel ends at this quantile of the absolute residuals; larger values saturate
const RESIDUAL_COLOR_QUANTILE = 0.99

### Number of cells per forward-model call, to limit the size of the kernel matrix
const FORWARD_CELLS_AT_ONCE = 500

### Largest relative difference allowed between the residual drawn and the misfit saved by the inversion
const MISFIT_CHECK_FRACTION = 0.01

### Compute the map predicted by a saved model at the points of its deposit, as a grid indexed [north, east], in nT

function predicted_map(mine, saved)

    ### 1) Set up the field and the points of the deposit, as in executables/run_inversion_true_deposits.jl

    fhat = Utils.dircos(Config.FIELDS[mine])
    mine_block = InversionModel.MINE_BLOCKS[mine]
    n_per_side = mine_block.n_per_side
    P = Utils.observation_grid(mine_block.half_width_meters, n_per_side, Config.SURVEYS[mine].clearance_meters)

    ### 2) Run the forward model in batches of cells

    cells = saved["cells_meters"]
    M = saved["M_amperes_per_meter"]
    dT = zeros(size(P, 1))
    for first_cell in 1:FORWARD_CELLS_AT_ONCE:size(cells, 1)

        rows = first_cell:min(first_cell + FORWARD_CELLS_AT_ONCE - 1, size(cells, 1))
        dT .+= Model.forward(P, cells[rows, :], M[rows], fhat)

    end

    ### 3) Reshape as a grid: rows north, columns east

    return permutedims(reshape(dT, n_per_side, n_per_side))

end

### Compute the measured map minus the predicted one, in nT, indexed [north, east]. Raises an error if its
### root-mean-square value does not match the saved misfit

function real_map_residual(mine, saved)

    residual = saved["data_nanotesla"] .- predicted_map(mine, saved)
    misfit_nanotesla = sqrt(mean(residual .^ 2))
    saved_nanotesla = saved["rms_residual_nanotesla"]
    if abs(misfit_nanotesla - saved_nanotesla) > MISFIT_CHECK_FRACTION * saved_nanotesla

        error("$(mine): the residual drawn is $(misfit_nanotesla) nT rms; the inversion saved $(saved_nanotesla) nT")

    end

    return residual

end

### Draw Figure 5: the residual of the measured map of each deposit, one panel per deposit

function figure_5_real_map_residuals()

    ### 1) Read the three results before drawing

    results = Dict(mine => read_real_result(mine, RESIDUAL_FIGURE_REFERENCE) for mine in FIGURE_MINES)

    ### 2) Draw one panel per deposit

    fig = new_figure(3.9)
    axes = fig.subplots(1, length(FIGURE_MINES))
    for (ax, mine) in zip(axes, FIGURE_MINES)

        saved = results[mine]
        residual = real_map_residual(mine, saved)

        ### Set the color scale, symmetric about zero

        scale_nanotesla = quantile(vec(abs.(residual)), RESIDUAL_COLOR_QUANTILE)
        half_width_km = InversionModel.MINE_BLOCKS[mine].half_width_meters / 1000.0
        image = ax.imshow(
            residual;
            origin = "lower",
            extent = (-half_width_km, half_width_km, -half_width_km, half_width_km),
            cmap = DIVERGING_COLOR_MAP,
            vmin = -scale_nanotesla,
            vmax = scale_nanotesla
        )

        ### Mark the deposit at the center of its map

        ax.plot(0.0, 0.0; color = OUTLINE_DARK, marker = "+", markersize = 10, markeredgewidth = 1.5)

        ### Set the axes, the title and the color bar

        tick_km = floor(half_width_km * 2 / 3)
        ax.set_xticks([-tick_km, 0, tick_km])
        ax.set_yticks([-tick_km, 0, tick_km])
        ax.set_xlabel("East (km)")
        ax.set_title(@sprintf("%s\nMisfit %.0f nT", mine, saved["rms_residual_nanotesla"]); fontsize = TEXT_POINTS)
        bar = fig.colorbar(image; ax = ax, location = "bottom", extend = "both", aspect = 14)
        bar.ax.locator_params(nbins = 3)

    end
    axes[1].set_ylabel("North (km)")

    ### 3) Label the color scale, and name the inversions which did not reach their misfit target

    fig.supxlabel("Measured minus predicted (nT)\n$(misfit_note(results))"; fontsize = TEXT_POINTS)

    return save_figure(fig, "figure_5_real_map_residuals")

end
