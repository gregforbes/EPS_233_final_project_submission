#=

Here, we define the common style of the figures of the report.

A figure is FIGURE_WIDTH_INCHES wide, and no text may be smaller than SMALLEST_TEXT_POINTS, which save_figure verifies
before saving.

=#

using PyPlot

### Page

### Width of every figure, in inches: the text width of the report
const FIGURE_WIDTH_INCHES = 6.5

### Text sizes, in points: panel titles, axis labels, and all other text (ticks, legends, notes).
### All three equal the smallest size allowed, so that every piece of text in a figure is exactly 12 points
const TITLE_POINTS = 12
const LABEL_POINTS = 12
const TEXT_POINTS = 12

### Course requirement: no text under 12 points
const SMALLEST_TEXT_POINTS = 12

### Resolution of a saved image, in dots per inch
const SAVE_DOTS_PER_INCH = 300

### Folder in which the images are saved
const FIGURES_FOLDER = joinpath(ROOT, "figures")

### Colors

### The three series colors: the 5 nT case and Ernest Henry; the 12 nT case and Olympic Dam; the points of the deposits
### and Sunnyside
const BLUE = "#2b6cb0"
const ORANGE = "#c2410c"
const GREEN = "#15803d"

### Notes and reference lines; the band of the pass limits; the outline of a true body
const GREY = "#6b7280"
const BAND_GREY = "#e5e7eb"
const OUTLINE_RED = "#b91c1c"
const OUTLINE_DARK = "#111827"

### One color per noise case and one per deposit, the same in every figure
const NOISE_COLORS = Dict(5 => BLUE, 12 => ORANGE)
const NOISE_MARKERS = Dict(5 => "o", 12 => "s")
const MINE_COLORS = Dict("Ernest Henry" => BLUE, "Olympic Dam" => ORANGE, "Sunnyside" => GREEN)

### Color maps: one for a magnetization from zero upward, one for a quantity of either sign
const MAGNITUDE_COLOR_MAP = "Blues"
const DIVERGING_COLOR_MAP = "RdBu_r"

### One color of a color map: fraction 0 is its low end, 1 its high end. Returns (red, green, blue, alpha)

function map_color(color_map_name, fraction)

    color_map = PyPlot.PyCall.pycall(PyPlot.matplotlib.colormaps.get_cmap, PyPlot.PyCall.PyObject, color_map_name)

    return color_map(fraction)

end

### Set the matplotlib defaults to this style. Called once, before the first figure

function apply_figure_style()

    ### The matplotlib table of defaults, modified in place (modifying a copy would have no effect)

    settings = PyPlot.PyCall.PyDict(PyPlot.matplotlib."rcParams")
    settings["font.family"] = "DejaVu Sans"
    settings["font.size"] = TEXT_POINTS
    settings["axes.titlesize"] = TITLE_POINTS
    settings["axes.labelsize"] = LABEL_POINTS
    settings["xtick.labelsize"] = TEXT_POINTS
    settings["ytick.labelsize"] = TEXT_POINTS
    settings["legend.fontsize"] = TEXT_POINTS
    settings["legend.frameon"] = false
    settings["axes.spines.top"] = false
    settings["axes.spines.right"] = false
    settings["axes.titlelocation"] = "left"
    settings["lines.linewidth"] = 2.0
    settings["lines.markersize"] = 7.0
    settings["savefig.dpi"] = SAVE_DOTS_PER_INCH

    return nothing

end

### Return an empty figure of the report width and the requested height. matplotlib arranges the panels so that nothing
### overlaps

function new_figure(height_inches)

    return figure(figsize = (FIGURE_WIDTH_INCHES, height_inches), layout = "constrained")

end

### Draw a bold letter at the top left of a panel, outside its frame

function panel_letter(ax, letter)

    ax.text(
        -0.02,
        1.04,
        letter;
        transform = ax.transAxes,
        fontsize = TITLE_POINTS,
        fontweight = "bold",
        ha = "right",
        va = "bottom"
    )

    return nothing

end

### Return the smallest text size drawn in a figure, in points, over every visible, non-empty piece of text

function smallest_text_points(fig)

    ### 1) Draw once, so that every tick label exists

    fig.canvas.draw()

    ### 2) Check every piece of text and take the smallest size among those which are visible

    smallest = Inf
    for text in fig.findobj(PyPlot.matplotlib.text.Text)

        if text.get_visible() && strip(text.get_text()) != ""
            smallest = min(smallest, text.get_fontsize())
        end

    end

    return smallest

end

### Save a figure as figures/<name>.png and close it. A figure with text under SMALLEST_TEXT_POINTS is not saved. The
### image is exactly FIGURE_WIDTH_INCHES wide, since nothing is trimmed, so the sizes on the page are the sizes set here

function save_figure(fig, name)

    ### 1) Check the requirement on text size

    smallest = smallest_text_points(fig)
    if smallest < SMALLEST_TEXT_POINTS

        close(fig)
        error("figure $(name) has text of $(smallest) points; the smallest allowed is $(SMALLEST_TEXT_POINTS)")

    end

    ### 2) Save and close

    mkpath(FIGURES_FOLDER)
    path = joinpath(FIGURES_FOLDER, name * ".png")
    fig.savefig(path; dpi = SAVE_DOTS_PER_INCH)
    close(fig)
    @printf("    saved: %s (smallest text %g points)\n", relpath(path, ROOT), smallest)

    return path

end
