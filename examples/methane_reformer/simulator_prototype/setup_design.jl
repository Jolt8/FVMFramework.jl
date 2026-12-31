# Loads the steady-state model and builds the 304 design from explore_reformer.jl
const MODEL = joinpath(@__DIR__, "..", "Claude outputs", "methane_reformer_model.jl")
include(MODEL)
design_for_304 = (steam_to_carbon_ratio = 4.4, extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = 3.95, excess_air_ratio = 2.67, bed_length = 0.994u"m")
make_system(n) = merge(system, (n_stations = n, air_supply = :blower, steel_type = 304))
make_p() = build_properties(fixed_properties, uncertainties, optimized_parameters; design = design_for_304, steel_type = 304)
