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

# 304 or 310, this also picks the matching design below. Both use the same pipes
my_steel_type = 304

# Any names from STANDARD_PIPES, or nothing to use the three mass fluxes in my_design instead
my_pipes = (syngas_return = "2-1/2 5S", reformer = "3 5S", sleeve = "4 5S")

# The design variables. Values can carry any unit
# 800 mm long
design_for_304 = (
    steam_to_carbon_ratio = 4.7,
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.95, # multiplier on the fuel needed for the reforming reaction alone
    excess_air_ratio = 2.60, # total air, anything above primary_air_ratio is dilution air
    reformer_inlet_pressure = 1.65u"bar",
    catalyst_mass_per_molar_methane_feed = 105.0u"kg/(mol/s)", # with fixed pipes this sets the length
    reformer_gap_to_effective_catalyst_diameter_ratio = 6.1,
)

# 600 mm long
design_for_310 = (
    steam_to_carbon_ratio = 4.5,
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.75,
    excess_air_ratio = 2.20,
    reformer_inlet_pressure = 1.55u"bar",
    catalyst_mass_per_molar_methane_feed = 78.7u"kg/(mol/s)",
    reformer_gap_to_effective_catalyst_diameter_ratio = 6.2,
)

# Only used when my_pipes is nothing
mass_fluxes = (
    combustor_section_inlet_mass_flux = 3.9u"kg/(m^2*s)",
    reformer_section_inlet_superficial_mass_flux = 0.7u"kg/(m^2*s)",
    syngas_return_section_inlet_mass_flux = 0.31u"kg/(m^2*s)",
)

my_design = merge(my_steel_type == 304 ? design_for_304 : design_for_310, mass_fluxes)

# Replaces any fixed property, for example: my_overrides = (chimney_height = 3.0u"m", syngas_return_wall_thickness = 2.0u"mm")
my_overrides = (;)

run_the_monte_carlo = true
n_monte_carlo_samples = 500
my_system = merge(system, (n_stations = 200, air_supply = :blower, steel_type = my_steel_type, pipes = my_pipes))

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
