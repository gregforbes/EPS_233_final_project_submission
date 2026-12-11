#=

Here, we run the entire project - this runs every other script in the executables/ directory, run one after another.

The following includes examples of the Julia bash commands to run all scripts and run individual scripts:
    julia --project=. main.jl                            # this runs everything
    julia --project=. main.jl --only run_forward_model   # this solely runs the forward model
    julia --project=. main.jl --only run_figures         # this solely draws the report's figures

=#

### Uploading packages we need - solely using the argument parsing package to read bash command arguments.

using ArgParse   # reads the incoming bash commands 

### Setting up the path directories for the this file

const DIR  = @__DIR__                           # the julia/executables/ directory
const ROOT = dirname(DIR)                       # the julia/ directory

### Every script, in the order it runs. The forward model goes first: the synthetic inversion reads the file it saves.
### The figures go last: they read what the other scripts saved. Each script runs here with its default options, and the
### figures need the 3-D runs listed in run_figures.jl's header: for each of those not yet made, run_figures.jl prints the command

const RUN_ORDER = [
    "run_forward_model",            # saves results/forward_model_synthetic.npz
    "run_inversion_synthetic",      # reads it; inverts the model's map
    "run_inversion_true_deposits",  # inverts Sunnyside's measured map
    "run_depth_scan",               # saves results/depth_scan.csv and depth_scan_limits.csv
    "run_figures",                  # reads results/; saves the report's figures in figures/
]

### Run one script as its own process, as if typed at the command line. True if it succeeded.

function run_script(name)

    ### 1) The script's full path: the julia/executables/ directory and the script's file

    path = joinpath(DIR, name * ".jl")

    ### 2) The command, in bash format for execution (built, not yet run)

    program = Base.julia_cmd()                 # bash command build via Julia
    project = "--project=$(ROOT)"              # using the root folder's (julia/) packages (Project.toml)
    command = `$(program) $(project) $(path)`  # running the following: julia --project=<julia folder> <script>

    ### 3) Run the script, its output and errors shown on the terminal, and report whether it ended without error

    return success(pipeline(command; stdout = stdout, stderr = stderr))

end

function main()

    ### 1) Reading in the bash command inputs

    ### Creating the option list, starting empty, with a short description of this.

    settings = ArgParseSettings(description = "Run every script in executables/, one after another.")

    ### Adding the option to the option list: --only (which scripts to run)

    @add_arg_table! settings begin
        "--only"                                  # which scripts to run
            help = "which scripts to run"         # the text shown when you run main.jl --help
            nargs = '+'                           # must have one or more names in the list
            arg_type = String                     # each word is read as text
            default = RUN_ORDER                   # if --only is not typed, we use all scripts
            range_tester = in(RUN_ORDER)          # each word must be a real script name, or it outputs an error
    end

    ### Parsing the arguments typed after main.jl with the option list developed

    options = parse_args(ARGS, settings)

    ### 2) Deciding which scripts to run: those requested, kept in RUN_ORDER's order

    to_run = [n for n in RUN_ORDER if n in options["only"]]

    ### 3) Run each script, its name shown first (flush: before the script's own output)

    for (k, name) in enumerate(to_run)

        println("\n$(k) of $(length(to_run)): $(name).jl")
        flush(stdout)
        run_script(name)

    end

end

### Executing the main.jl file, subject to the command line options

main()
