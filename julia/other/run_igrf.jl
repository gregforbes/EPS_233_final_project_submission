#=

Here, we compute Earth's field at each of the three deposits at the time of its magnetic survey, from the IGRF - this is
the source of the values in FIELDS (src/forward_model/config.jl).

The field is computed with the Python package ppigrf, called through PyCall.

The following is the Julia bash command to run this script:
    julia --project=. other/run_igrf.jl

=#

using Printf

ROOT = dirname(@__DIR__)
SRC = joinpath(ROOT, "src")

### Basis of a survey date or height
const SURVEY_BASES = ("survey report", "source metadata", "assumed")

### Date and height above sea level of the survey of each deposit, shallowest deposit first
const SURVEYS = (
    (mine = "Ernest Henry", date = (2005, 1, 1), date_basis = "source metadata", height_kilometers = 0.3, height_basis = "source metadata"),
    (mine = "Olympic Dam", date = (2005, 1, 1), date_basis = "source metadata", height_kilometers = 0.3, height_basis = "source metadata"),
    (mine = "Sunnyside", date = (1996, 11, 15), date_basis = "survey report", height_kilometers = 1.8, height_basis = "survey report"),
)

### Load the project modules (the plotting backend must be set first)

push!(LOAD_PATH, SRC)
ENV["MPLBACKEND"] = "Agg"

using ForwardModel: Config
using NPZ
using PyPlot: PyCall

### The position and map type of each deposit are read from its map file in the data folder (src/helper/real_map.jl)

include(joinpath(SRC, "helper", "real_map.jl"))

### Compute Earth's field from the IGRF: strength (nT), inclination and declination (degrees)
function igrf_field(latitude_degrees, longitude_degrees, height_kilometers, date)

    ### 1) Compute the east, north and up components of the field, in nT

    ppigrf = PyCall.pyimport("ppigrf")
    when = PyCall.pyimport("datetime").datetime(date...)
    east, north, up = (first(part) for part in ppigrf.igrf(
        longitude_degrees,
        latitude_degrees,
        height_kilometers,
        when
    ))

    ### 2) Convert to strength, inclination (down from horizontal) and declination (east of north)

    strength_nanotesla = sqrt(east^2 + north^2 + up^2)
    inclination_degrees = asind(-up / strength_nanotesla)
    declination_degrees = atand(east, north)

    return strength_nanotesla, inclination_degrees, declination_degrees

end

### Map type in words
function map_type(reduced_to_pole)

    return reduced_to_pole ? "reduced to pole" : "total field"

end

function main()

    data_folder = joinpath(dirname(ROOT), "data")
    println("IGRF at each mine on its survey's date and at its height; what config.jl (FIELDS) holds is in brackets")
    @printf(
        "%-15s %-11s %-16s %5s %-16s %16s %16s %16s  %s\n",
        "mine",
        "date",
        "(rests on)",
        "km",
        "(rests on)",
        "strength nT",
        "inclination deg",
        "declination deg",
        "map",
    )
    for survey in SURVEYS

        ### 1) Compute the IGRF at the deposit

        saved = read_magnetic_map(data_folder, survey.mine)
        strength_nanotesla, inclination_degrees, declination_degrees = igrf_field(
            saved["mine_latitude_degrees"],
            saved["mine_longitude_degrees"],
            survey.height_kilometers,
            survey.date
        )

        ### 2) Print it beside the values held in config.jl

        field = Config.FIELDS[survey.mine]
        @printf(
            "%-15s %-11s %-16s %5.1f %-16s %7.0f [%6.0f] %7.2f [%6.2f] %7.2f [%6.2f]  %s [%s]\n",
            survey.mine,
            @sprintf("%d-%02d-%02d", survey.date...),
            survey.date_basis,
            survey.height_kilometers,
            survey.height_basis,
            strength_nanotesla,
            field.strength_nanotesla,
            inclination_degrees,
            field.inclination_degrees,
            declination_degrees,
            field.declination_degrees,
            map_type(saved["reduced_to_pole"] == 1),
            map_type(field.reduced_to_pole),
        )

    end

end

main()
