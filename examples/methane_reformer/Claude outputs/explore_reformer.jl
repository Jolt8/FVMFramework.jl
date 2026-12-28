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

# The design variables. Values can carry any unit
my_design = (
    guessed_flue_gas_max_wall_temperature = 1171.15u"K", # what the tube's wall thickness is sized for
    steam_to_carbon_ratio = 3.98,
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.22, # multiplier on the fuel needed for the reforming reaction alone
    excess_air_ratio = 2.32, # total air, anything above primary_air_ratio is dilution air
    combustor_section_inlet_mass_flux = 3.91u"kg/(m^2*s)",
    reformer_inlet_pressure = 2.24u"bar",
    catalyst_mass_per_molar_methane_feed = 104.0u"kg/(mol/s)",
    reformer_gap_to_effective_catalyst_diameter_ratio = 6.4,
    reformer_section_inlet_superficial_mass_flux = 0.97u"kg/(m^2*s)",
    syngas_return_section_inlet_mass_flux = 0.32u"kg/(m^2*s)",
)

# Replaces any fixed property, for example: my_overrides = (chimney_height = 3.0u"m", syngas_return_wall_thickness = 2.0u"mm")
my_overrides = (
    chimney_height = 0.0u"m",
)

run_the_monte_carlo = true
n_monte_carlo_samples = 500
my_system = merge(system, (n_stations = 200, air_supply = :blower))

# ---------------------------------------------------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------------------------------------------------
my_properties = build_properties(merge(fixed_properties, my_overrides), uncertainties, optimized_parameters; design = my_design)

design = run_design(my_properties, my_system)

report = "# Explored reformer design\n\n" * design_report(design, my_system)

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
