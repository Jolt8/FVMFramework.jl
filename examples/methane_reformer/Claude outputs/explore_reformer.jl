#=
For trying designs by hand: change anything in the two blocks below, run the file, read the summary.

Usage (from the repo root, or just run it in the REPL):
    julia --project=. --threads=auto "examples/methane_reformer/Claude outputs/explore_reformer.jl"

Outputs, in this folder: explored_reformer_summary.md, explored_reformer_stations.csv and explored_reformer_monte_carlo.csv
=#

include(joinpath(@__DIR__, "methane_reformer_model.jl"))

# ---------------------------------------------------------------------------------------------------------------------
# Change these
# ---------------------------------------------------------------------------------------------------------------------

# 304 or 310, this also picks the matching design below
my_steel_type = 304

# The design variables. Values can carry any unit. The pipes, inlet pressure and catalyst size are fixed in the model file
design_for_304 = (
    steam_to_carbon_ratio = 4.4,
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.95, # multiplier on the fuel needed for the reforming reaction alone
    excess_air_ratio = 2.67, # total air, anything above primary_air_ratio is dilution air
    bed_length = 0.994u"m", # the pipes are one bed gap (6 mm) longer, so 1000 mm
)

design_for_310 = (
    steam_to_carbon_ratio = 3.55,
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.75,
    excess_air_ratio = 2.28,
    bed_length = 0.744u"m", # 750 mm pipes
)

my_design = my_steel_type == 304 ? design_for_304 : design_for_310

# Replaces any fixed property, for example: my_overrides = (chimney_height = 3.0u"m", reformer_inlet_pressure = 1.8u"bar")
my_overrides = (;)

run_the_monte_carlo = true
n_monte_carlo_samples = 500
my_system = merge(system, (n_stations = 200, air_supply = :blower, steel_type = my_steel_type))

# ---------------------------------------------------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------------------------------------------------
my_properties = build_properties(merge(fixed_properties, my_overrides), uncertainties, optimized_parameters; design = my_design, steel_type = my_system.steel_type)

design = run_design(my_properties, my_system)

report = "# Explored reformer design\n\n" * (design.results === nothing ? "" : "### Cut list\n\n" * cut_list(design, my_system) * "\n") * design_report(design, my_system)

if design.results !== nothing
    write_station_csv(joinpath(@__DIR__, "explored_reformer_stations.csv"), design)

    if run_the_monte_carlo
        monte_carlo = run_monte_carlo(design, my_system, uncertainties; n_samples = n_monte_carlo_samples)
        write_monte_carlo_csv(joinpath(@__DIR__, "explored_reformer_monte_carlo.csv"), monte_carlo)

        report *= "\n## Monte Carlo\n\n" * monte_carlo_report(monte_carlo, design.p, my_system)
    end
end

write(joinpath(@__DIR__, "explored_reformer_summary.md"), report)
println(report)
