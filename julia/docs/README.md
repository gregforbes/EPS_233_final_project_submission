# EPS 233 project code

Here, we estimate the depth of buried copper deposits from airborne magnetic surveys. The code is written in Julia
and is run from the `julia/` folder.

## Folders

- `executables/` - the scripts which are run. `main.jl` runs every other script, one after another.
- `src/forward_model/` - the magnetic forward model (from a body to its map of anomalies).
- `src/inversion_model/` - the inversion (from a map of anomalies back to the magnetization underneath).
- `src/archetypes/` - the geological bodies of the three deposits (Ernest Henry, Olympic Dam and Sunnyside).
- `src/validation/` - the checks on the forward model.
- `src/figures/` - the figures of the report.
- `src/helper/` - functions shared by the scripts.
- `test/` - three test files.
- `other/run_igrf.jl` - Earth's field at each deposit.
- `results/` and `figures/` - what the scripts save.

Each file starts with a short description of what it does. The settings are in the three `config.jl` files.

## Running

The packages are listed in `Project.toml` (ArgParse, FFTW, NPZ, Proj, PyPlot and Shapefile).

    julia --project=. executables/main.jl                         # runs everything, with the default options
    julia --project=. executables/run_forward_model.jl            # solely the forward model

The report uses the 3-D inversion, which is not the default option, so it is run as follows:

    julia --project=. executables/run_inversion_synthetic.jl --inversion 3d --validate --noise 5
    julia --project=. executables/run_inversion_synthetic.jl --inversion 3d --validate --noise 12
    julia --project=. executables/run_inversion_true_deposits.jl --mine "Ernest Henry" --inversion 3d --reference none --noise 12
    julia --project=. executables/run_inversion_true_deposits.jl --mine "Ernest Henry" --inversion 3d --reference archetype --noise 12

The last two are repeated with `--mine "Olympic Dam"` and `--mine Sunnyside`. The figures are then drawn with:

    julia --project=. executables/run_figures.jl

## Tests

    julia --project=. test/test_archetypes.jl
    julia --project=. test/test_validation.jl
    julia --project=. test/test_inversion_model.jl

## Figures of the report

| Report figure | File in `src/figures/` |
| 3.1 | `figure_2_validation_errors.jl` |
| 3.2 and 3.3 | `figure_3_4_synthetic_sections.jl` |
| 3.4 | `figure_1_archetypes.jl` |
| 3.5 | `figure_5_real_map_residuals.jl` |
| 3.6 | `figure_6_mine_sections.jl` |
| 3.7 | `figure_8_recovered_against_true_depth.jl` |
