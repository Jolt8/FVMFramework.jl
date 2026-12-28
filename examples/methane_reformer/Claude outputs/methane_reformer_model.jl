#=
Methane reformer model: inputs, sizing, station physics, the solver, economics and Monte Carlo.

Finished version of ../detailed_methane_reformer.jl, which is left alone as the logbook (the design reasoning is written there).
Including this file runs nothing. Use one of:
    explore_reformer.jl    change variables by hand, look at the station results, optionally run Monte Carlo
    optimize_reformer.jl   search the design variables, then Monte Carlo the best designs

How one design is run:
    p = build_properties(...)                  inputs with units -> one ComponentVector in plain SI
    stations, geometry = size_reformer!(p, system)   sizes the hardware, runs ONCE per design
    solution = rate_reformer!(p, stations, system)   finds how that fixed hardware performs, runs once per Monte Carlo sample
    results = get_results(p, stations, solution, system)

Units: inputs below can carry units, everything inside the functions is plain SI (m, kg, s, K, Pa, J, W, mol). Money is USD.
Enthalpy: includes heats of formation, so reactions change the temperature but never the enthalpy. There is no heat of reaction term.
Stations: index 1 is the top. The bed flows down (1 -> end), the syngas and the flue gas flow up (end -> 1).
    The last system.n_endcap_stations are the end region beside the grate: the flue gas heats them, but there's no return pipe heat exchange.
=#

using Unitful
using ComponentArrays
using ForwardDiff
using LinearAlgebra
using Printf
using Random
using Statistics

# system.steel_type picks the alloy and system.pipes the standard pipe sizes. Both have to reach build_properties and run_design:
#     p = build_properties(...; steel_type = my_system.steel_type)

const REFORMER_FOLDER = dirname(@__DIR__)

include(joinpath(REFORMER_FOLDER, "llm_developed_helper_scripts", "combustion_gas_properties.jl"))
include(joinpath(REFORMER_FOLDER, "llm_developed_helper_scripts", "reforming_gas_properties.jl"))
include(joinpath(REFORMER_FOLDER, "llm_developed_helper_scripts", "xu_froment_kinetics.jl"))

const STEFAN_BOLTZMANN = 5.670374e-8 # [W/(m^2*K^4)]
const GRAVITY = 9.81 # [m/s^2]

# =====================================================================================================================
# 1. INPUTS
# =====================================================================================================================

system = (
    steel_type = 304, # 304 or 310 (310S). Sets every steel property, the wall temperature limits and the price, see STEELS below

    # The three concentric pipes. Give standard pipes from STANDARD_PIPES, for example:
    #     pipes = (syngas_return = "2 10S", reformer = "2-1/2 10S", sleeve = "3-1/2 10S")
    # or nothing, to let the three mass fluxes set any diameter. With standard pipes the mass fluxes are results, so those design variables are ignored
    pipes = nothing,

    n_stations = 100, # straight section: the bed, syngas return and flue gas share these
    n_endcap_stations = 2, # end region beside the grate
    n_cone_passage_stations = 10,
    catalyst_shape = :irregular, # :spherical, :cylindrical or :irregular
    air_supply = :blower, # :natural_draft or :blower (adds the blower's pressure, hardware cost and electricity)
    # true: the hydrogen has to be delivered at desired_outlet_pressure, so the cost includes a compressor (hardware and electricity) from the syngas outlet pressure up to it
    # false: hydrogen is worth the same at any pressure
    reward_higher_pressure_hydrogen = false,
    # true: a water-gas shift reactor comes after the reformer, so the CO in the syngas counts as the hydrogen it will turn into
    # false: only the hydrogen that leaves the reformer counts, which makes the optimizer pay for doing the shift inside the reformer
    has_downstream_wgs_reactor = true,
    # Hardware only, its electricity is always counted. The feed still has to get from household gas pressure to the inlet pressure somehow
    include_methane_compressor_cost = false,
    solver_temperature_tolerance = 1e-4, # [K], largest change of any station temperature between passes
    solver_max_iterations = 300,
);

# low / high are roughly a 90-95% range
# sampling = :linear or :log. Multipliers and anything spanning a wide range use :log, so 0.5x is as likely as 2x
uncertainties = (
    # --- Catalyst and bed ---
    bed_void_fraction = (low = 0.40, nominal = 0.45, high = 0.55, sampling = :linear),
    catalyst_particle_density = (low = 1500.0u"kg/m^3", nominal = 1800.0u"kg/m^3", high = 2300.0u"kg/m^3", sampling = :linear),
    catalyst_sphericity = (low = 0.60, nominal = 0.70, high = 0.75, sampling = :linear), # only used to pick the sieve size
    catalyst_thermal_conductivity = (low = 0.2u"W/(m*K)", nominal = 0.25u"W/(m*K)", high = 1.0u"W/(m*K)", sampling = :log),
    catalyst_emissivity = (low = 0.30, nominal = 0.40, high = 0.85, sampling = :linear),
    fitted_effectiveness_diameter = (low = 0.02u"mm", nominal = 0.2u"mm", high = 2.0u"mm", sampling = :log),
    reforming_kinetics_activity_effectiveness_factor = (low = 0.2, nominal = 1.0, high = 2.0, sampling = :log),
    reforming_mixture_conductivity_uncertainty = (low = 0.9, nominal = 1.0, high = 1.1, sampling = :log),
    bed_pressure_drop_uncertainty = (low = 0.7, nominal = 1.0, high = 1.4, sampling = :log),
    bed_radial_conductivity_uncertainty = (low = 0.6, nominal = 1.0, high = 1.5, sampling = :log),
    bed_wall_coefficient_uncertainty = (low = 0.5, nominal = 1.0, high = 2.0, sampling = :log),

    # --- Grate and syngas return ---
    grate_discharge_coefficient = (low = 0.55, nominal = 0.60, high = 0.65, sampling = :linear),
    grate_effective_open_area_fraction = (low = 0.3, nominal = 0.4, high = 0.5, sampling = :linear), # open area left after the grate material and the pellets
    syngas_return_heat_transfer_uncertainty = (low = 0.8, nominal = 1.0, high = 1.2, sampling = :log),

    # --- Flue gas side ---
    wall_emissivity = (low = 0.80, nominal = 0.90, high = 0.95, sampling = :linear),
    flue_gas_heat_transfer_uncertainty = (low = 0.7, nominal = 1.0, high = 1.4, sampling = :log),
    # Grey gas absorption by steam and CO2: emissivity = 1 - exp(-this * (their partial pressure) * (mean beam length))
    # One value reproduces all of the equations doc's estimates: 0.02 and 0.2 for syngas at 1 and 15 bar in a 10 mm pipe, and 0.02 for a flue gap of a few mm
    gas_absorption_coefficient = (low = 2.0u"1/(bar*m)", nominal = 4.0u"1/(bar*m)", high = 8.0u"1/(bar*m)", sampling = :log),
    flue_gas_friction_uncertainty = (low = 0.6, nominal = 1.0, high = 1.2, sampling = :log),
    heat_loss_uncertainty = (low = 0.7, nominal = 1.0, high = 1.5, sampling = :log),
    combustor_heat_loss_fraction = (low = 0.01, nominal = 0.03, high = 0.08, sampling = :log), # ESTIMATE: fuel heat (LHV) lost through the combustor refractory

    # --- Draft and burner ---
    draft_uncertainty = (low = 0.80, nominal = 0.95, high = 1.05, sampling = :linear), # below 1 because the chimney gas cools
    cone_tip_loss_coefficient = (low = 0.5, nominal = 1.0, high = 1.5, sampling = :linear),
    annulus_turn_loss_coefficient = (low = 0.3, nominal = 0.7, high = 1.2, sampling = :linear),
    mixing_tube_pressure_rise_uncertainty = (low = 0.6, nominal = 1.0, high = 1.2, sampling = :log),

    # --- Economics ---
    equipment_cost_uncertainty = (low = 0.6, nominal = 1.0, high = 2.0, sampling = :log),
    compressor_cost_uncertainty = (low = 0.4, nominal = 1.0, high = 2.5, sampling = :log), # wide, because no real quote was found for a hydrogen compressor this small
    natural_gas_cost_uncertainty = (low = 0.8, nominal = 1.0, high = 1.5, sampling = :log),
)

fixed_properties = (
    # --- Main sizing parameter ---
    reformed_methane_mass_flow = 1.75e-4u"kg/s",
    # Two separate times: this is a research reactor that will run for 200 hours at most, but its economics are worked out as if it were a commercial one
    creep_design_life = 200.0u"hr", # the walls are sized for this
    economic_running_time = 10_000.0u"hr", # the equipment cost is spread over this. It assumes the same reactor lasts that long
    reference_methane_conversion = 0.8, # only scales the fuel flow, the real conversion is a result
    reformer_gap_to_effective_catalyst_diameter_ratio = 6.0,

    # --- Feed ---
    #reformer_steam_inlet_temperature = 773.15u"K",
    reformer_steam_inlet_temperature = 150.0u"°C",
    reformer_methane_inlet_temperature = 293.0u"K",
    boiler_water_inlet_temperature = 288.0u"K",
    reformer_inlet_pressure = 2.0u"bar",

    # --- Downstream water-gas shift reactor (only used when system.has_downstream_wgs_reactor is true). Its own cost isn't in the model ---
    wgs_outlet_temperature = 573.15u"K", # ESTIMATE: 300 °C, for a single reactor with a copper or medium temperature catalyst
    wgs_approach_to_equilibrium = 0.90, # ESTIMATE: how much of the way to equilibrium it gets

    # --- Walls ---
    syngas_return_wall_thickness = 1.0u"mm",
    # A closed cylinder down the middle of the return pipe, 0 for none. It squeezes the syngas into a thin ring against the wall
    # It must be vented or solid: gas sealed inside would build up pressure as it heats
    syngas_return_plug_diameter = 60.3u"mm",
    syngas_return_plug_wall_thickness = 1.65u"mm", # only used for its cost
    sleeve_wall_thickness = 1.5u"mm",
    insulation_wall_thickness = 70.0u"mm",
    corrosion_allowance = 0.5u"mm", # ESTIMATE for oxidation, metal dusting and thickness tolerance over 10 000 h, no long term 900 °C data found
    minimum_reformer_wall_thickness = 1.5u"mm", # ESTIMATE: thinner tube is hard to weld and buy
    rupture_stress_fraction = 0.8, # allowable stress / rupture stress
    wall_poissons_ratio = 0.30,
    # guessed_flue_gas_max_wall_temperature and the other steel properties depend on the alloy, so they're in STEELS

    # K-23 insulating firebrick: 0.16 at 538 °C and 0.20 at 815 °C (Morgan), the high end is used to cover the joints
    insulation_conductivity = 0.20u"W/(m*K)",
    outside_heat_transfer_coefficient = 10.0u"W/(m^2*K)",
    ambient_temperature = 293.0u"K",
    ambient_pressure = 1.0u"atm",

    # --- Combustor ---
    combustor_inlet_temperature = 293.0u"K",
    air_oxygen_mole_fraction = 0.2095,
    primary_smr_heat_of_reaction = 206.0u"kJ/mol",
    methane_combustion_lhv = 802.3u"kJ/mol",
    deflector_cone_half_angle = deg2rad(45.0), # [rad]
    cone_tip_standoff_over_tube_radius = 0.0,
    minimum_combustor_tube_diameter = 10.0u"mm",
    # Fixed instead of optimized: only the build cost and a little draft depend on it here, so the optimizer would always pick the shortest tube
    # and nothing in this model would tell it that the flame no longer fits
    combustor_tube_length_to_diameter_ratio = 2.0,

    # --- Burner and chimney ---
    fuel_supply_gauge_pressure = 1740.0u"Pa", # ESTIMATE: normal household supply, 7 inches of water
    fuel_orifice_discharge_coefficient = 0.90,
    mixing_tube_length_to_diameter_ratio = 10.0,
    mixing_tube_diffuser_recovery = 0.5,
    primary_air_ratio = 1.3, # air premixed with the fuel. Any more makes the flame slow and easy to blow out, so the rest goes in after it
    dilution_port_pressure_drop = 1.0u"Pa", # ESTIMATE: what the draft has to spend to pull the dilution air in through its ports
    flame_holder_hole_diameter = 2.0u"mm", # below the ~2.5 mm limit for natural gas ports
    flame_holder_open_area_fraction = 0.5,
    flame_holder_discharge_coefficient = 0.7,
    maximum_flame_holder_velocity_ratio = 6.0, # ESTIMATE: hole velocity / flame speed, above this the flame risks blowing off
    chimney_height = 0.0u"m", # the blower does not need one (the exhaust still has to be vented outside). Natural draft needs about 3 m
    chimney_inner_diameter = 100.0u"mm",

    # --- Blower (only used when system.air_supply is :blower) ---
    blower_available_pressure = 250.0u"Pa", # ESTIMATE for a small centrifugal blower at about 15 CFM, half of a typical 500 Pa rating so there's room to spare
    blower_efficiency = 0.15, # ESTIMATE, motor included. Fans this small are inefficient
    blower_minimum_power = 10.0u"W", # ESTIMATE: what the motor and its controller draw even when they barely do anything

    # --- Limits: the optimizer keeps the NOMINAL design inside these, Monte Carlo then shows how often they're crossed ---
    minimum_methane_conversion = 0.80,
    # Below this the flow in the return pipe is so slow that buoyancy takes over and the heat transfer correlation no longer applies
    # It's diameter / mass flux^2, which is proportional to buoyancy / flow, at the 90 mm and 0.3 kg/(m^2*s) that the mass flux's lower bound came from
    maximum_return_pipe_buoyancy = 1.0, # [m^5*s^2/kg^2]
    maximum_reactor_length = 2.0u"m", # ESTIMATE: tallest tube that's still practical to build on a bench
    minimum_flue_gas_gap = 10.0u"mm", # chosen to be forgiving: a pipe that sits slightly off centre then only changes the flow a little
    minimum_catalyst_diameter = 0.5u"mm",
    minimum_syngas_outlet_gauge_pressure = 0.1u"bar",
    # ESTIMATE: past this, slightly tighter packing than expected can use up all of the inlet pressure
    maximum_pressure_drop_fraction = 0.30,

    # --- Economics (USD) ---
    fixed_steam_boiler_cost = 500.0,
    steam_boiler_cost_per_watt = 100.0 / 1000.0,
    fixed_combustor_cost = 600.0,
    catalyst_cost_per_kg = 80.0,
    insulation_cost_per_m3 = 4000.0, # ESTIMATE: about 7 USD per standard brick
    # SaskEnergy residential: 0.1113 delivery + 0.1264 commodity = 0.2377 CAD/m^3, at 0.0395 GJ/m^3 and 55.5 MJ/kg, 0.72 USD/CAD (the monthly fee is left out)
    natural_gas_cost_per_kg = 0.240,
    electricity_cost_per_joule = 0.12 / 3.6e6, # about 0.17 CAD/kWh
    water_cost_per_kg = 0.003, # ESTIMATE, including treatment
    steam_boiler_efficiency = 0.80, # the boiler is assumed to burn natural gas

    blower_cost = 250.0, # ESTIMATE: about 100 for the blower, 50 for its power supply and speed control, 100 for an air pressure switch that cuts the gas if it stops
    chimney_cost_per_meter = 60.0, # ESTIMATE for 100 mm stainless vent pipe

    # Compressors: isothermal work / efficiency. Hardware cost = reference cost * (shaft power in kW)^exponent
    desired_outlet_pressure = 20.0u"bar", # only used when system.reward_higher_pressure_hydrogen is true
    hydrogen_compressor_efficiency = 0.50, # ESTIMATE
    methane_compressor_efficiency = 0.50, # ESTIMATE
    compressor_cost_exponent = 0.6, # ESTIMATE: the usual scaling rule for process equipment
    # ESTIMATE from the Phill home CNG refueller: about 4000 USD in 2009 for roughly 1 kg/h, brought up to today
    methane_compressor_cost_at_1kW = 6000.0,
    # ESTIMATE, no quote found: needs hydrogen rated, oil-free parts
    hydrogen_compressor_cost_at_1kW = 20000.0,
)

# The alloys that system.steel_type can pick from
#
# Creep: T * (C + log10(hours)) = a0 + a1 * log10(stress in MPa), T in K
STEELS = Dict(
    310 => (
        # Fit to published AVERAGE 310S rupture strengths, 10 000 h and 100 000 h at 700-900 °C. 200 h is an extrapolation, but to shorter times
        creep_a0 = 21285.0, creep_a1 = -4135.0, creep_C = 9.85,

        guessed_flue_gas_max_wall_temperature = 1173.15u"K", # 900 °C, where the creep data stops
        maximum_sleeve_temperature = 1323.15u"K", # 1050 °C, the rated maximum in air

        # 13 W/(m*K) at 20 °C and 18.7 at 500 °C (supplier datasheets), a straight line through both is used at higher temperatures too
        wall_conductivity_at_293K = 13.0u"W/(m*K)",
        wall_conductivity_slope = 0.0119u"W/(m*K^2)",
        wall_density = 7900.0u"kg/m^3",
        wall_elastic_modulus = 130.0u"GPa", # ESTIMATE at 900 °C (it's 195-200 GPa cold)
        wall_thermal_expansion = 18.3e-6u"1/K", # Aperam, mean from 20 to 1000 °C

        fabricated_steel_cost_per_kg = 57.0, # ESTIMATE: 310S mill pipe costs about 2.5x as much as 304, so 42 for short lengths, plus 15 for cutting and welding
    ),
    304 => (
        # Fit (-3% to +7%) to the MINIMUM 304H rupture strengths tabulated by Idaho National Laboratory, 100-10 000 h at 700-825 °C
        # Plain 304 has no guaranteed high temperature strength. Its minimum for 304H is about the same as the average for low carbon 304L, so it's a safe choice for any 304
        creep_a0 = 28073.9, creep_a1 = -5040.1, creep_C = 16.4548,

        guessed_flue_gas_max_wall_temperature = 1073.15u"K", # 800 °C. Rolled Alloys: used up to 815 °C, slight scaling begins at about 650 °C
        maximum_sleeve_temperature = 1143.15u"K", # 870 °C, the rated maximum in air when it's heated and cooled repeatedly

        # Rolled Alloys: 16.3 W/(m*K) at 100 °C and 21.5 at 538 °C
        wall_conductivity_at_293K = 15.3u"W/(m*K)",
        wall_conductivity_slope = 0.0119u"W/(m*K^2)",
        wall_density = 7890.0u"kg/m^3",
        wall_elastic_modulus = 135.0u"GPa", # ESTIMATE at 800 °C
        wall_thermal_expansion = 20.0e-6u"1/K", # Rolled Alloys, mean from 21 to 816 °C

        fabricated_steel_cost_per_kg = 32.0, # about 17 for short lengths of schedule 10 pipe (listed at 21-42 USD/ft for 2 to 4 inch), plus 15 for cutting and welding (ESTIMATE)
    ),
)

# Stainless pipe, ASME B36.19M: (outer diameter, wall thickness by schedule), all in mm
const STANDARD_PIPE_TABLE = (
    ("1", 33.4, (S5 = 1.65, S10 = 2.77, S40 = 3.38)),
    ("1-1/4", 42.2, (S5 = 1.65, S10 = 2.77, S40 = 3.56)),
    ("1-1/2", 48.3, (S5 = 1.65, S10 = 2.77, S40 = 3.68)),
    ("2", 60.3, (S5 = 1.65, S10 = 2.77, S40 = 3.91)),
    ("2-1/2", 73.0, (S5 = 2.11, S10 = 3.05, S40 = 5.16)),
    ("3", 88.9, (S5 = 2.11, S10 = 3.05, S40 = 5.49)),
    ("3-1/2", 101.6, (S5 = 2.11, S10 = 3.05, S40 = 5.74)),
    ("4", 114.3, (S5 = 2.11, S10 = 3.05, S40 = 6.02)),
    ("5", 141.3, (S5 = 2.77, S10 = 3.40, S40 = 6.55)),
    ("6", 168.3, (S5 = 2.77, S10 = 3.40, S40 = 7.11)),
)

# "2-1/2 10S" => (outer_diameter, wall_thickness) in m
const STANDARD_PIPES = Dict(
    "$(size) $(schedule)S" => (outer_diameter = outer_diameter / 1000, wall_thickness = getfield(walls, Symbol("S", schedule)) / 1000)
    for (size, outer_diameter, walls) in STANDARD_PIPE_TABLE for schedule in (5, 10, 40)
)

# Bounds changed from the logbook script are explained in each comment
optimized_parameters = (
    # Not a limit, just the wall temperature the tube's thickness is sized for. The optimizer has to end up with a peak wall temperature at or below it
    # The creep data stops at 900 °C, so that's as far as it's allowed to go
    # NOTE: in the future if you want to size for higher pressures, enable this again because there's a real trade off here 
    # between thicker walls that allow more heat into the bed but cost more
    # at lower pressures, keep this off
    #guessed_flue_gas_max_wall_temperature = (min = 1023.15u"K", max = 1173.15u"K", guess = 1173.15u"K"),

    # Below 2.5 carbon formation becomes a real risk
    steam_to_carbon_ratio = (min = 2.5, max = 6.0, guess = 3.0),

    # Was 2.0-3.0: opened up on both sides. Burning more gas is cheap next to the steel and compressor cost of a longer or lower conversion reactor
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = (min = 1.3, max = 6.0, guess = 2.5),

    # Was 1.0-2.0. TOTAL air: up to primary_air_ratio is premixed with the fuel and burnt, the rest is dilution air mixed in after the flame
    # It's the main way to keep the bottom of the reformer tube cool enough. Without about 2x air no design stays inside the wall temperature limit
    excess_air_ratio = (min = 1.1, max = 4.0, guess = 2.4),

    combustor_section_inlet_mass_flux = (min = 0.3u"kg/(m^2*s)", max = 6.0u"kg/(m^2*s)", guess = 1.2u"kg/(m^2*s)"), # flue gas annulus. The combustor tube uses the same, unless the flame needs a wider tube

    # Raise the max to 30 bar when system.reward_higher_pressure_hydrogen is true
    # Saskatchewan has a code where any design that's higher than 15 psig (around 2.0 bar absolute) is subject to special pressure vessel codes 
    # However it's excempt if it meets ANY of the following rules:
        # Internal Diameter. 152 mm (6 inches) or less.
        # Internal Volume. 0.0425 m³ (42.5 litres / 1.5 ft³) or less.
    #reformer_inlet_pressure = (min = 1.5u"bar", max = 2.0u"bar", guess = 1.8u"bar"),

    # Was 18-120: crushed catalyst this size only uses a few percent of its activity, so a lot more of it can be worth buying
    catalyst_mass_per_molar_methane_feed = (min = 20.0u"kg/(mol/s)", max = 600.0u"kg/(mol/s)", guess = 145.0u"kg/(mol/s)"),

    # Was 6-20
    #reformer_gap_to_effective_catalyst_diameter_ratio = (min = 6.0, max = 30.0, guess = 6.0),

    # Was 0.1-0.4: at this scale that gives a short, fat bed that can't get its heat in without overheating the tube
    reformer_section_inlet_superficial_mass_flux = (min = 0.2u"kg/(m^2*s)", max = 3.0u"kg/(m^2*s)", guess = 0.75u"kg/(m^2*s)"),

    # Was 2-30: a wide return pipe makes the bed a thin ring, which conducts heat inward much better
    # Below about 0.3 the pipe gets so wide (~90 mm) that buoyancy becomes as strong as the flow, and the heat transfer correlation no longer applies
    syngas_return_section_inlet_mass_flux = (min = 0.3u"kg/(m^2*s)", max = 30.0u"kg/(m^2*s)", guess = 0.35u"kg/(m^2*s)"),
)

# Every result that gets stored in p has to be declared, because a ComponentVector can't gain fields later
const CALCULATED_PROPERTY_NAMES = (
    # Feed and combustion flows
    :reformer_inlet_steam_mass_flow, :reformer_mass_flow, :feed_methane_molar_flow, :reformer_inlet_temperature, :steam_energy_demand,
    :fuel_mass_flow, :air_mass_flow, :combustor_mass_flow, :combustor_outlet_temperature,
    # Reactor geometry
    :syngas_return_section_area, :syngas_return_pipe_inner_radius, :syngas_return_pipe_outer_radius,
    :reformer_section_area, :reformer_pipe_inner_radius, :reformer_pipe_outer_radius, :reformer_flue_gas_wall_thickness, :reformer_gap,
    :flue_gas_section_area, :sleeve_inner_radius, :insulation_inner_radius, :insulation_outer_radius, :flue_gas_annulus_gap,
    :allowable_stress, :end_cap_thickness, :endcap_region_length, :bed_length, :total_reactor_length, :grate_area, :catalyst_mass,
    :effective_catalyst_diameter, :catalyst_sieve_diameter,
    :catalyst_shape_constant_K1, :catalyst_shape_constant_k1, :catalyst_shape_constant_k2,
    # Combustor and burner geometry
    :combustor_tube_radius, :combustor_tube_length, :cone_passage_length, :cone_passage_minimum_area, :overall_combustor_height,
    :primary_air_mass_flow, :fuel_orifice_diameter, :mixing_tube_diameter, :dilution_port_area, :flame_holder_hole_count,
    # Catalyst effectiveness (depends on uncertain inputs, so it's updated when rating)
    :reforming_kinetics_diffusion_effectiveness_factor,
    # Gas properties at the current station, overwritten at every station
    :reformer_density, :reformer_cp, :reformer_viscosity, :reformer_k, :reformer_prandtl,
    :syngas_return_density, :syngas_return_cp, :syngas_return_viscosity, :syngas_return_k, :syngas_return_prandtl, :syngas_return_Re,
    :flue_gas_density, :flue_gas_cp, :flue_gas_viscosity, :flue_gas_k, :flue_gas_prandtl, :flue_gas_Re,
)

# Units are removed here, once, so that nothing inside the solver has to think about them
strip_to_si(x::Number) = Float64(ustrip(upreferred(x)))

"""
Puts the fixed properties, the design variables and the nominal uncertain values into one plain SI ComponentVector.
design is a NamedTuple of design variables, by default every guess in optimized_parameters. steel_type is by default the one in system
"""
function build_properties(fixed_properties, uncertainties, optimized_parameters; design = map(x -> x.guess, optimized_parameters), steel_type = system.steel_type)
    # fixed_properties comes second, so an override of a steel property wins
    fixed_properties = merge(STEELS[steel_type], fixed_properties)

    calculated = NamedTuple{CALCULATED_PROPERTY_NAMES}(ntuple(_ -> NaN, length(CALCULATED_PROPERTY_NAMES)))

    return ComponentVector(merge(map(strip_to_si, fixed_properties), map(strip_to_si, design), map(x -> strip_to_si(x.nominal), uncertainties), calculated))
end

# =====================================================================================================================
# 2. STATIONS
# =====================================================================================================================

const ReformingMassFractions = NamedTuple{REFORMING_SPECIES_NAMES,NTuple{5,Float64}}

# temperature and pressure are at the station's inlet, in that stream's own flow direction
Base.@kwdef mutable struct ReformerStation
    length::Float64 = 0.0
    distance_from_top::Float64 = 0.0 # to the middle of the station
    has_syngas_return::Bool = true

    temperature::Float64 = NaN
    pressure::Float64 = NaN
    mass_fractions::ReformingMassFractions = ReformingMassFractions((0.0, 0.0, 0.0, 0.0, 0.0))

    effective_radial_conductivity::Float64 = NaN
    wall_coefficient_without_radiation::Float64 = NaN

    # Results of the wall heat balance
    tube_inner_wall_temperature::Float64 = NaN
    tube_outer_wall_temperature::Float64 = NaN
    heat_from_flue_gas::Float64 = NaN # [W]
    heat_from_syngas::Float64 = NaN # [W]
end

Base.@kwdef mutable struct SyngasReturnStation
    length::Float64 = 0.0
    distance_from_inlet::Float64 = 0.0 # the inlet is at the bottom

    temperature::Float64 = NaN
    pressure::Float64 = NaN
    heat_transfer_coefficient::Float64 = NaN
    wall_temperature::Float64 = NaN # inner surface of the pipe
end

Base.@kwdef mutable struct FlueGasStation
    length::Float64 = 0.0
    distance_from_inlet::Float64 = 0.0 # the inlet is at the bottom

    temperature::Float64 = NaN
    sleeve_temperature::Float64 = NaN
    heat_transfer_coefficient::Float64 = NaN
    heat_to_reformer::Float64 = NaN # [W]
    heat_loss::Float64 = NaN # [W]
    pressure_drop::Float64 = NaN # [Pa]
end

function create_stations(p, system)
    n_straight = system.n_stations
    n_total = system.n_stations + system.n_endcap_stations

    straight_length = p.bed_length / n_straight
    endcap_length = p.endcap_region_length / system.n_endcap_stations

    lengths = [i <= n_straight ? straight_length : endcap_length for i in 1:n_total]
    total_length = sum(lengths)

    middle_positions = cumsum(lengths) .- lengths ./ 2

    reformer_stations = [ReformerStation(length = lengths[i], distance_from_top = middle_positions[i], has_syngas_return = i <= n_straight) for i in 1:n_total]

    syngas_return_stations = [SyngasReturnStation(length = lengths[i], distance_from_inlet = p.bed_length - middle_positions[i]) for i in 1:n_straight]

    flue_gas_stations = [FlueGasStation(length = lengths[i], distance_from_inlet = total_length - middle_positions[i]) for i in 1:n_total]

    return (reformer = reformer_stations, syngas_return = syngas_return_stations, flue_gas = flue_gas_stations)
end

# =====================================================================================================================
# 3. SIZING (runs once per design, no marching)
# =====================================================================================================================

function size_smr_initial_inputs!(p, system)
    methane_molecular_weight = REFORMING_SPECIES_DATA.methane.molecular_weight
    water_molecular_weight = REFORMING_SPECIES_DATA.water.molecular_weight

    p.feed_methane_molar_flow = p.reformed_methane_mass_flow / methane_molecular_weight

    p.reformer_inlet_steam_mass_flow = p.feed_methane_molar_flow * p.steam_to_carbon_ratio * water_molecular_weight

    p.reformer_mass_flow = p.reformed_methane_mass_flow + p.reformer_inlet_steam_mass_flow

    # Mixing the hot steam with the room temperature methane: the mixture keeps their combined enthalpy
    pure_steam = (methane = 0.0, water = 1.0, carbon_monoxide = 0.0, carbon_dioxide = 0.0, hydrogen = 0.0)
    pure_methane = (methane = 1.0, water = 0.0, carbon_monoxide = 0.0, carbon_dioxide = 0.0, hydrogen = 0.0)

    steam_enthalpy = reforming_gas_enthalpy(pure_steam, p.reformer_steam_inlet_temperature)
    methane_enthalpy = reforming_gas_enthalpy(pure_methane, p.reformer_methane_inlet_temperature)

    mixture_enthalpy = (p.reformer_inlet_steam_mass_flow * steam_enthalpy + p.reformed_methane_mass_flow * methane_enthalpy) / p.reformer_mass_flow

    p.reformer_inlet_temperature = reforming_gas_temperature(reforming_inlet_mass_fractions(p), mixture_enthalpy; temperature_guess = 650.0)

    # Boiler duty, from liquid water to superheated steam. Liquid water's heat of formation is -285.83 kJ/mol at 298.15 K
    # Steam is treated as an ideal gas, which is about 0.5% off at 773 K and 15 bar
    liquid_water_enthalpy = -285.83e3 / water_molecular_weight + 4184.0 * (p.boiler_water_inlet_temperature - 298.15)

    p.steam_energy_demand = (steam_enthalpy - liquid_water_enthalpy) * p.reformer_inlet_steam_mass_flow

    return nothing
end

function size_combustion_initial_inputs!(p, system)
    # The fuel needed if every joule of combustion heat went into the reforming reaction, multiplied by how much extra we choose to burn
    required_smr_reaction_wattage = p.feed_methane_molar_flow * p.reference_methane_conversion * p.primary_smr_heat_of_reaction

    ideal_fuel_molar_flow = required_smr_reaction_wattage / p.methane_combustion_lhv

    fuel_molar_flow = ideal_fuel_molar_flow * p.extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat

    p.fuel_mass_flow = fuel_molar_flow * COMBUSTION_SPECIES_DATA.methane.molecular_weight

    # CH4 + 2 O2 -> CO2 + 2 H2O
    oxygen_molar_flow = 2.0 * fuel_molar_flow * p.excess_air_ratio

    air_nitrogen_mole_fraction = 1.0 - p.air_oxygen_mole_fraction - AIR_ARGON_MOLE_FRACTION
    air_molecular_weight = p.air_oxygen_mole_fraction * COMBUSTION_SPECIES_DATA.oxygen.molecular_weight + air_nitrogen_mole_fraction * COMBUSTION_SPECIES_DATA.nitrogen.molecular_weight + AIR_ARGON_MOLE_FRACTION * COMBUSTION_SPECIES_DATA.argon.molecular_weight

    p.air_mass_flow = oxygen_molar_flow / p.air_oxygen_mole_fraction * air_molecular_weight

    p.combustor_mass_flow = p.fuel_mass_flow + p.air_mass_flow

    p.primary_air_mass_flow = p.air_mass_flow * min(1.0, p.primary_air_ratio / p.excess_air_ratio)

    return nothing
end

# Larson-Miller creep fit, with the constants of system.steel_type
function allowable_creep_stress(p)
    design_life_hours = p.creep_design_life / 3600.0

    rupture_stress = 10^((p.guessed_flue_gas_max_wall_temperature * (p.creep_C + log10(design_life_hours)) - p.creep_a0) / p.creep_a1) * 1e6 # the fit is in MPa

    return p.rupture_stress_fraction * rupture_stress
end

# Time to rupture of the finished tube (average strength for 310S, minimum for 304) at its hottest wall temperature, over the design life
# The corrosion allowance is assumed to be used up. Real tubes scatter around the average by a factor of about 3-4 either way
function creep_life_over_design_life(p, peak_wall_temperature)
    remaining_thickness = p.reformer_flue_gas_wall_thickness - p.corrosion_allowance
    hoop_stress = (p.reformer_inlet_pressure - p.ambient_pressure) * (p.reformer_pipe_inner_radius + remaining_thickness / 2) / remaining_thickness

    life_hours = 10^((p.creep_a0 + p.creep_a1 * log10(hoop_stress * 1e-6)) / peak_wall_temperature - p.creep_C)

    return life_hours * 3600.0 / p.creep_design_life
end

# Returns false when no wall thickness can hold the pressure
function size_reformer_wall_thickness!(p, system)
    pressure_difference = p.reformer_inlet_pressure - p.ambient_pressure

    p.allowable_stress = allowable_creep_stress(p)

    if p.allowable_stress <= pressure_difference
        return false
    end

    # Lamé, from the hoop stress at the inner surface
    pressure_ratio = (p.allowable_stress + pressure_difference) / (p.allowable_stress - pressure_difference)
    creep_thickness = p.reformer_pipe_inner_radius * (sqrt(pressure_ratio) - 1.0)

    p.reformer_flue_gas_wall_thickness = max(creep_thickness + p.corrosion_allowance, p.minimum_reformer_wall_thickness)

    # Flat end cap: 1.24 is for an edge that can turn freely, the safe choice. The cone shields it, so using the tube's allowable stress is conservative
    cap_thickness = p.reformer_pipe_inner_radius * sqrt(1.24 * pressure_difference / p.allowable_stress)

    p.end_cap_thickness = max(cap_thickness + p.corrosion_allowance, p.minimum_reformer_wall_thickness)

    return true
end

function size_catalyst_particles!(p, system)
    p.effective_catalyst_diameter = p.reformer_gap / p.reformer_gap_to_effective_catalyst_diameter_ratio

    # Only for buying the catalyst
    p.catalyst_sieve_diameter = p.effective_catalyst_diameter / p.catalyst_sphericity

    # Eisfeld and Schnitzlein pressure drop constants
    if system.catalyst_shape == :spherical
        p.catalyst_shape_constant_K1 = 154.0
        p.catalyst_shape_constant_k1 = 1.54
        p.catalyst_shape_constant_k2 = 0.87
    elseif system.catalyst_shape == :cylindrical
        p.catalyst_shape_constant_K1 = 190.0
        p.catalyst_shape_constant_k1 = 2.00
        p.catalyst_shape_constant_k2 = 0.77
    elseif system.catalyst_shape == :irregular
        p.catalyst_shape_constant_K1 = 155.0
        p.catalyst_shape_constant_k1 = 1.42
        p.catalyst_shape_constant_k2 = 0.83
    else
        error("unknown catalyst_shape = $(system.catalyst_shape)")
    end

    return nothing
end

function size_bed_length_from_catalyst_mass!(p, system)
    # The return pipe reaches the end cap and the gas leaves sideways through a grate in its wall
    # The grate is as tall as the bed gap, and the catalyst fills the ring beside it too
    p.endcap_region_length = p.reformer_gap
    p.grate_area = 2 * pi * p.syngas_return_pipe_outer_radius * p.endcap_region_length

    p.catalyst_mass = p.catalyst_mass_per_molar_methane_feed * p.feed_methane_molar_flow

    catalyst_bulk_density = p.catalyst_particle_density * (1.0 - p.bed_void_fraction)

    required_catalyst_volume = p.catalyst_mass / catalyst_bulk_density

    endcap_region_volume = p.reformer_section_area * p.endcap_region_length

    p.bed_length = (required_catalyst_volume - endcap_region_volume) / p.reformer_section_area

    p.total_reactor_length = p.bed_length + p.endcap_region_length

    return nothing
end

# Same geometry as size_combustor_geometry! in ../combustor_geometry.jl: a 45° deflector cone under the end cap, the combustor tube below its tip,
# and a straight frustum from the tube's rim to the sleeve's corner. z = 0 is the bottom face of the end cap
function size_combustor_geometry!(p, system)
    # Same flow area as the flue gas annulus, unless that would push the gas through the flame holder too fast for the flame to stay on
    maximum_hole_velocity = p.maximum_flame_holder_velocity_ratio * laminar_flame_speed(p)
    minimum_tube_area = primary_mixture_mass_flow(p) / (cold_mixture_density(p) * p.flame_holder_open_area_fraction * maximum_hole_velocity)

    combustor_tube_flow_area = max(p.flue_gas_section_area, minimum_tube_area)

    p.combustor_tube_radius = sqrt(combustor_tube_flow_area / pi)

    p.combustor_tube_length = p.combustor_tube_length_to_diameter_ratio * 2 * p.combustor_tube_radius

    cone_base_radius = p.reformer_pipe_outer_radius
    cone_tip_z = -cone_base_radius / tan(p.deflector_cone_half_angle)

    tube_exit_z = cone_tip_z - p.cone_tip_standoff_over_tube_radius * p.combustor_tube_radius

    p.overall_combustor_height = p.combustor_tube_length - tube_exit_z

    p.cone_passage_length = hypot(p.sleeve_inner_radius - p.combustor_tube_radius, tube_exit_z)

    # The flow area at a point on the frustum is the smallest ring-shaped doorway between it and any point on the cone: pi * (r_1 + r_2) * distance
    p.cone_passage_minimum_area = combustor_tube_flow_area

    for i in 0:system.n_cone_passage_stations
        fraction = i / system.n_cone_passage_stations
        frustum_radius = p.combustor_tube_radius + fraction * (p.sleeve_inner_radius - p.combustor_tube_radius)
        frustum_z = tube_exit_z * (1.0 - fraction)

        for j in 0:100
            cone_radius = cone_base_radius * j / 100
            cone_z = cone_tip_z * (1.0 - j / 100)
            doorway_area = pi * (frustum_radius + cone_radius) * hypot(frustum_radius - cone_radius, frustum_z - cone_z)

            p.cone_passage_minimum_area = min(p.cone_passage_minimum_area, doorway_area)
        end
    end

    return nothing
end

# Turns the three standard pipes into wall thicknesses and mass fluxes, so the rest of the sizing works the same with or without them
# Returns nothing, or a geometry problem when the pipes don't fit inside each other
function use_standard_pipes!(p, system)
    syngas_return, reformer, sleeve = STANDARD_PIPES[system.pipes.syngas_return], STANDARD_PIPES[system.pipes.reformer], STANDARD_PIPES[system.pipes.sleeve]

    inner_radius(pipe) = pipe.outer_diameter / 2 - pipe.wall_thickness

    bed_area = pi * (inner_radius(reformer)^2 - (syngas_return.outer_diameter / 2)^2)
    flue_gas_area = pi * (inner_radius(sleeve)^2 - (reformer.outer_diameter / 2)^2)

    syngas_return_area = pi * (inner_radius(syngas_return)^2 - (p.syngas_return_plug_diameter / 2)^2)

    if bed_area <= 0 || flue_gas_area <= 0 || syngas_return_area <= 0
        return (violation = 1.0, message = "the pipes $(join(values(system.pipes), ", ")) don't fit inside each other")
    end

    p.syngas_return_wall_thickness = syngas_return.wall_thickness
    p.sleeve_wall_thickness = sleeve.wall_thickness

    p.syngas_return_section_inlet_mass_flux = p.reformer_mass_flow / syngas_return_area
    p.reformer_section_inlet_superficial_mass_flux = p.reformer_mass_flow / bed_area
    p.combustor_section_inlet_mass_flux = p.combustor_mass_flow / flue_gas_area

    return nothing
end

"""
Sizes all of the hardware from the design variables. Returns (stations, geometry).
geometry.violation is 0 for a design that can be built. Otherwise stations is nothing and geometry.message says why
"""
function size_reformer!(p, system)
    size_smr_initial_inputs!(p, system)
    size_combustion_initial_inputs!(p, system)

    if system.pipes !== nothing
        pipe_problem = use_standard_pipes!(p, system)
        pipe_problem === nothing || return nothing, pipe_problem
    end

    # Syngas return pipe
    p.syngas_return_section_area = p.reformer_mass_flow / p.syngas_return_section_inlet_mass_flux
    p.syngas_return_pipe_inner_radius = sqrt(p.syngas_return_section_area / pi + (p.syngas_return_plug_diameter / 2)^2)
    p.syngas_return_pipe_outer_radius = p.syngas_return_pipe_inner_radius + p.syngas_return_wall_thickness

    # Catalyst bed
    p.reformer_section_area = p.reformer_mass_flow / p.reformer_section_inlet_superficial_mass_flux
    p.reformer_pipe_inner_radius = sqrt(p.reformer_section_area / pi + p.syngas_return_pipe_outer_radius^2)
    p.reformer_gap = p.reformer_pipe_inner_radius - p.syngas_return_pipe_outer_radius

    # Reformer tube wall
    if !size_reformer_wall_thickness!(p, system)
        return nothing, (violation = 1.0, message = "the pressure is higher than the tube's allowable creep stress, no wall is thick enough")
    end

    # A standard pipe comes with its wall, so the sizing above only checks that it's thick enough
    if system.pipes !== nothing
        pipe_wall_thickness = STANDARD_PIPES[system.pipes.reformer].wall_thickness

        if p.reformer_flue_gas_wall_thickness > pipe_wall_thickness
            violation = p.reformer_flue_gas_wall_thickness / pipe_wall_thickness - 1.0
            return nothing, (violation = violation, message = "the reformer pipe's wall is too thin for its pressure and temperature, use a heavier schedule")
        end

        p.reformer_flue_gas_wall_thickness = pipe_wall_thickness
    end

    p.reformer_pipe_outer_radius = p.reformer_pipe_inner_radius + p.reformer_flue_gas_wall_thickness

    # Flue gas annulus, sleeve and insulation
    p.flue_gas_section_area = p.combustor_mass_flow / p.combustor_section_inlet_mass_flux
    p.sleeve_inner_radius = sqrt(p.flue_gas_section_area / pi + p.reformer_pipe_outer_radius^2)
    p.flue_gas_annulus_gap = p.sleeve_inner_radius - p.reformer_pipe_outer_radius
    p.insulation_inner_radius = p.sleeve_inner_radius + p.sleeve_wall_thickness
    p.insulation_outer_radius = p.insulation_inner_radius + p.insulation_wall_thickness

    size_catalyst_particles!(p, system)
    size_bed_length_from_catalyst_mass!(p, system)
    size_combustor_geometry!(p, system)

    if p.combustor_tube_radius >= p.reformer_pipe_outer_radius
        violation = p.combustor_tube_radius / p.reformer_pipe_outer_radius - 1.0
        return nothing, (violation = violation, message = "the combustor tube is wider than the deflector cone, raise combustor_section_inlet_mass_flux, burn less fuel or widen the reformer")
    end

    if 2 * p.combustor_tube_radius < p.minimum_combustor_tube_diameter
        violation = 1.0 - 2 * p.combustor_tube_radius / p.minimum_combustor_tube_diameter
        return nothing, (violation = violation, message = "the combustor tube is narrower than minimum_combustor_tube_diameter")
    end

    # Below this the end region already holds (nearly) all of the catalyst
    minimum_bed_length = 2 * p.reformer_gap

    if p.bed_length < minimum_bed_length
        violation = 1.0 - p.bed_length / minimum_bed_length
        return nothing, (violation = violation, message = "the bed is shorter than twice its gap, raise catalyst_mass_per_molar_methane_feed or the bed's mass flux")
    end

    size_burner!(p, system)

    return create_stations(p, system), (violation = 0.0, message = "")
end

# =====================================================================================================================
# 4. GAS PROPERTIES AT A STATION
# =====================================================================================================================

function update_reformer_properties!(p, system, temperature, pressure, mass_fractions)
    p.reformer_density = reforming_gas_density(mass_fractions, temperature, pressure)
    p.reformer_cp = reforming_gas_cp(mass_fractions, temperature)
    p.reformer_viscosity = reforming_gas_viscosity(mass_fractions, temperature)
    p.reformer_k = reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
    p.reformer_prandtl = p.reformer_cp * p.reformer_viscosity / p.reformer_k

    return nothing
end

# The pipe's inner diameter, or twice the gap when there's a plug
syngas_return_hydraulic_diameter(p) = 2 * p.syngas_return_pipe_inner_radius - p.syngas_return_plug_diameter

function update_syngas_return_properties!(p, system, temperature, pressure, mass_fractions)
    p.syngas_return_density = reforming_gas_density(mass_fractions, temperature, pressure)
    p.syngas_return_cp = reforming_gas_cp(mass_fractions, temperature)
    p.syngas_return_viscosity = reforming_gas_viscosity(mass_fractions, temperature)
    p.syngas_return_k = reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
    p.syngas_return_prandtl = p.syngas_return_cp * p.syngas_return_viscosity / p.syngas_return_k

    # Mass flux * diameter / DYNAMIC viscosity
    p.syngas_return_Re = p.syngas_return_section_inlet_mass_flux * syngas_return_hydraulic_diameter(p) / p.syngas_return_viscosity

    return nothing
end

function update_flue_gas_properties!(p, system, temperature, flue_gas_mass_fractions)
    # The flue gas pressure only changes by a few pascals, so the ambient pressure is used everywhere
    p.flue_gas_density = combustion_gas_density(flue_gas_mass_fractions, temperature, p.ambient_pressure)
    p.flue_gas_cp = combustion_gas_cp(flue_gas_mass_fractions, temperature)
    p.flue_gas_viscosity = combustion_gas_viscosity(flue_gas_mass_fractions, temperature)
    p.flue_gas_k = combustion_gas_thermal_conductivity(flue_gas_mass_fractions, temperature)
    p.flue_gas_prandtl = p.flue_gas_cp * p.flue_gas_viscosity / p.flue_gas_k
    p.flue_gas_Re = p.combustor_section_inlet_mass_flux * 2 * p.flue_gas_annulus_gap / p.flue_gas_viscosity

    return nothing
end

# =====================================================================================================================
# 5. CATALYST BED
# =====================================================================================================================

function simple_catalyst_effectiveness!(p, system)
    diffusion_ratio = p.effective_catalyst_diameter / p.fitted_effectiveness_diameter

    p.reforming_kinetics_diffusion_effectiveness_factor = (coth(3 * diffusion_ratio) - 1 / (3 * diffusion_ratio)) / diffusion_ratio

    return nothing
end

# Eisfeld and Schnitzlein: Ergun's equation with a wall correction. Returns the pressure drop over the station [Pa]
function reformer_station_pressure_drop(p, system, reformer_station)
    void_fraction = p.bed_void_fraction
    particle_diameter = p.effective_catalyst_diameter
    hydraulic_diameter = 2 * p.reformer_gap
    mass_flux = p.reformer_section_inlet_superficial_mass_flux

    wall_correction_A = 1 + 2 / (3 * (hydraulic_diameter / particle_diameter) * (1 - void_fraction))
    wall_correction_B = (p.catalyst_shape_constant_k1 * (particle_diameter / hydraulic_diameter)^2 + p.catalyst_shape_constant_k2)^2

    viscous_gradient = p.catalyst_shape_constant_K1 * wall_correction_A^2 * (1 - void_fraction)^2 / void_fraction^3 * p.reformer_viscosity * mass_flux / (p.reformer_density * particle_diameter^2)

    inertial_gradient = wall_correction_A / wall_correction_B * (1 - void_fraction) / void_fraction^3 * mass_flux^2 / (p.reformer_density * particle_diameter)

    return (viscous_gradient + inertial_gradient) * reformer_station.length * p.bed_pressure_drop_uncertainty
end

# Specchia's correlations, with radiation between the pellets added to the conductivity
# The wall coefficient's radiation term depends on the wall temperature, so it's added in bed_side_coefficient
function update_bed_heat_transfer!(p, system, reformer_station, reformer_temperature)
    gas_k = p.reformer_k
    void_fraction = p.bed_void_fraction
    particle_diameter = p.effective_catalyst_diameter
    hydraulic_diameter = 2 * p.reformer_gap
    conductivity_ratio = gas_k / p.catalyst_thermal_conductivity

    particle_reynolds = p.reformer_section_inlet_superficial_mass_flux * particle_diameter / p.reformer_viscosity

    # Effective radial conductivity
    still_conductivity = gas_k * (void_fraction + (1 - void_fraction) / (0.22 * void_fraction^2 + 2 / 3 * conductivity_ratio))

    mixing_conductivity = gas_k * particle_reynolds * p.reformer_prandtl / (8.65 * (1 + 19.4 * (particle_diameter / hydraulic_diameter)^2))

    radiation_conductivity = 4 * STEFAN_BOLTZMANN * particle_diameter * reformer_temperature^3 / (2 / p.catalyst_emissivity - 1)

    reformer_station.effective_radial_conductivity = (still_conductivity + mixing_conductivity + radiation_conductivity) * p.bed_radial_conductivity_uncertainty

    # Wall coefficient
    still_wall_term = 2 * void_fraction + (1 - void_fraction) / (0.0024 * (hydraulic_diameter / particle_diameter)^1.58 + conductivity_ratio / 3)

    mixing_wall_term = 0.0835 * particle_reynolds^0.91

    reformer_station.wall_coefficient_without_radiation = gas_k / particle_diameter * (still_wall_term + mixing_wall_term)

    return nothing
end

# Coefficient from a bed wall to the mean bed temperature: the wall resistance plus the resistance of the bed itself
function bed_side_coefficient(p, system, reformer_station, wall_temperature, wall)
    r_2 = p.syngas_return_pipe_outer_radius
    r_3 = p.reformer_pipe_inner_radius
    squared_radius_difference = r_3^2 - r_2^2

    mean_temperature = (wall_temperature + reformer_station.temperature) / 2
    radiation_coefficient = 4 * STEFAN_BOLTZMANN * mean_temperature^3 / (1 / p.wall_emissivity + 1 / p.catalyst_emissivity - 1)

    wall_coefficient = (reformer_station.wall_coefficient_without_radiation + radiation_coefficient) * p.bed_wall_coefficient_uncertainty

    if wall == :outer
        bed_shape_length = r_3 * (1 / 4 - r_2^2 / (2 * squared_radius_difference) + r_2^4 * log(r_3 / r_2) / squared_radius_difference^2)
    else
        bed_shape_length = r_2 * (-1 / 4 - r_3^2 / (2 * squared_radius_difference) + r_3^4 * log(r_3 / r_2) / squared_radius_difference^2)
    end

    return 1 / (1 / wall_coefficient + bed_shape_length / reformer_station.effective_radial_conductivity)
end

struct ReformerStationTag end

"""
Reacts the gas over one station and adds the wall heat. Returns (new_mass_fractions, new_temperature).

The reaction rate and the outlet temperature are solved together. Reacting at the inlet temperature and correcting the temperature afterwards
overshoots: the gas reacts too far, comes out too cold, reacts backwards in the next station, and the profile zigzags once the catalyst is active enough.
F(T) = enthalpy of the gas reacted at T - enthalpy it has to have. It only ever rises with T, so there's a single answer
"""
function reformer_station_reactions(p, system, reformer_station, outlet_enthalpy)
    mass_fractions = reformer_station.mass_fractions
    pressure = reformer_station.pressure

    function react_at(temperature)
        density = reforming_gas_density(mass_fractions, temperature, pressure)
        delta_t = reforming_gas_residence_time(reformer_station.length, p.reformer_section_area, p.reformer_mass_flow, density, p.bed_void_fraction)
        return reforming_reaction_step(mass_fractions, temperature, pressure, delta_t, p)
    end

    temperature = reformer_station.temperature

    for _ in 1:60
        temperature_dual = ForwardDiff.Dual{ReformerStationTag}(temperature, 1.0)
        enthalpy_dual = reforming_gas_enthalpy(react_at(temperature_dual), temperature_dual)

        enthalpy_error = ForwardDiff.value(enthalpy_dual) - outlet_enthalpy
        temperature_step = clamp(-enthalpy_error / ForwardDiff.partials(enthalpy_dual, 1), -100.0, 100.0)

        temperature += temperature_step

        if abs(temperature_step) < 1e-8
            new_mass_fractions = react_at(temperature)

            # Removes the last bit of error, so enthalpy is conserved exactly
            return new_mass_fractions, reforming_gas_temperature(new_mass_fractions, outlet_enthalpy; temperature_guess = temperature)
        end
    end

    error("the reaction and temperature of a bed station did not converge (inlet at $(reformer_station.temperature) K)")
end

# =====================================================================================================================
# 6. SYNGAS RETURN PIPE AND FLUE GAS ANNULUS
# =====================================================================================================================

# Gnielinski, for the turbulent end
function gnielinski_nusselt_number(reynolds, prandtl)
    friction_factor = (0.79 * log(reynolds) - 1.64)^-2

    return (friction_factor / 8) * (reynolds - 1000) * prandtl / (1 + 12.7 * sqrt(friction_factor / 8) * (prandtl^(2 / 3) - 1))
end

# Laminar below Re = 2300, turbulent above 4000, and a straight line in between so the optimizer sees no jump
function blended_nusselt_number(laminar_nusselt, reynolds, prandtl)
    if reynolds <= 2300
        return laminar_nusselt
    elseif reynolds >= 4000
        return gnielinski_nusselt_number(reynolds, prandtl)
    end

    turbulent_fraction = (reynolds - 2300) / (4000 - 2300)

    return (1 - turbulent_fraction) * laminar_nusselt + turbulent_fraction * gnielinski_nusselt_number(4000.0, prandtl)
end

# Radiation from the steam and CO2 in a gas to a wall, as a heat transfer coefficient
# The mean beam length is 0.9 * hydraulic diameter (1.8 * gap for a thin annulus)
function gas_radiation_coefficient(p, gas_temperature, wall_temperature, radiating_partial_pressure, hydraulic_diameter)
    gas_emissivity = 1 - exp(-p.gas_absorption_coefficient * radiating_partial_pressure * 0.9 * hydraulic_diameter)

    # (T1^4 - T2^4) / (T1 - T2), written so it doesn't divide by zero
    return gas_emissivity * STEFAN_BOLTZMANN * (gas_temperature^2 + wall_temperature^2) * (gas_temperature + wall_temperature)
end

wall_conductivity(p, temperature) = p.wall_conductivity_at_293K + p.wall_conductivity_slope * (temperature - 293.0)

function syngas_return_heat_transfer_coefficient(p, system, syngas_return_station, syngas_temperature, syngas_pressure, syngas_mass_fractions, wall_temperature)
    update_syngas_return_properties!(p, system, syngas_temperature, syngas_pressure, syngas_mass_fractions)

    diameter = syngas_return_hydraulic_diameter(p)
    plug_radius_ratio = p.syngas_return_plug_diameter / (2 * p.syngas_return_pipe_inner_radius)

    # Fit is only valid above x* = 0.0005
    dimensionless_distance = max(syngas_return_station.distance_from_inlet / (diameter * p.syngas_return_Re * p.syngas_return_prandtl), 0.0005)

    laminar_nusselt = 3.657 + 6.874 * (1000 * dimensionless_distance)^-0.488 * exp(-57.2 * dimensionless_distance)

    if plug_radius_ratio > 0
        # A ring instead of a pipe, both walls exchanging heat: the same correlation as the flue gas annulus
        developed_nusselt = 3.66 + (4 - 0.102 / (plug_radius_ratio + 0.02)) * plug_radius_ratio^0.04
        laminar_nusselt = developed_nusselt * (1 + 1.880 * (1000 * dimensionless_distance)^-0.488 * exp(-57.2 * dimensionless_distance))
    end

    convection_coefficient = blended_nusselt_number(laminar_nusselt, p.syngas_return_Re, p.syngas_return_prandtl) * p.syngas_return_k / diameter

    mole_fractions = reforming_gas_mole_fractions(syngas_mass_fractions)
    radiating_partial_pressure = (mole_fractions.water + mole_fractions.carbon_dioxide) * syngas_pressure

    radiation_coefficient = gas_radiation_coefficient(p, syngas_temperature, wall_temperature, radiating_partial_pressure, diameter)

    # The gas also heats the plug, which has nowhere to send that heat except by radiating it to the pipe wall
    # At its own balance: convection_coefficient * (T_syngas - T_plug) = plug_radiation * (T_plug - T_wall)
    plug_coefficient = 0.0

    if plug_radius_ratio > 0
        plug_temperature = (syngas_temperature + wall_temperature) / 2

        for _ in 1:20
            plug_radiation = STEFAN_BOLTZMANN * (plug_temperature^2 + wall_temperature^2) * (plug_temperature + wall_temperature) / (1 / p.wall_emissivity + plug_radius_ratio * (1 / p.wall_emissivity - 1))
            plug_temperature = (convection_coefficient * syngas_temperature + plug_radiation * wall_temperature) / (convection_coefficient + plug_radiation)
            plug_coefficient = plug_radius_ratio / (1 / convection_coefficient + 1 / plug_radiation) # per area of pipe wall
        end
    end

    return (convection_coefficient + radiation_coefficient + plug_coefficient) * p.syngas_return_heat_transfer_uncertainty
end

"""
Heat [W] going from the syngas, through the return pipe's wall, into the bed over one station.
Every resistance adds directly. The bed march and the syngas march both call this, so what leaves one enters the other
"""
function reformer_syngas_return_heat_exchange!(p, system, reformer_station, syngas_return_station, syngas_temperature, syngas_pressure, syngas_mass_fractions)
    r_1 = p.syngas_return_pipe_inner_radius
    r_2 = p.syngas_return_pipe_outer_radius
    reformer_temperature = reformer_station.temperature

    # The wall is somewhere between both gases. It's only needed for the radiation terms, so their mean is close enough
    approximate_wall_temperature = (syngas_temperature + reformer_temperature) / 2

    syngas_coefficient = syngas_return_heat_transfer_coefficient(p, system, syngas_return_station, syngas_temperature, syngas_pressure, syngas_mass_fractions, approximate_wall_temperature)

    bed_coefficient = bed_side_coefficient(p, system, reformer_station, approximate_wall_temperature, :inner)

    syngas_resistance = 1 / (syngas_coefficient * r_1)
    wall_resistance = log(r_2 / r_1) / wall_conductivity(p, approximate_wall_temperature)
    bed_resistance = 1 / (bed_coefficient * r_2)

    heat_per_length = 2 * pi * (syngas_temperature - reformer_temperature) / (syngas_resistance + wall_resistance + bed_resistance)

    syngas_return_station.heat_transfer_coefficient = syngas_coefficient
    syngas_return_station.wall_temperature = syngas_temperature - heat_per_length * syngas_resistance / (2 * pi)

    return heat_per_length * syngas_return_station.length
end

function flue_gas_convection_coefficient(p, system, flue_gas_station)
    radius_ratio = p.reformer_pipe_outer_radius / p.sleeve_inner_radius
    hydraulic_diameter = 2 * p.flue_gas_annulus_gap

    # Far from the inlet, with both walls exchanging heat
    developed_nusselt = 3.66 + (4 - 0.102 / (radius_ratio + 0.02)) * radius_ratio^0.04

    dimensionless_distance = max(flue_gas_station.distance_from_inlet / (hydraulic_diameter * p.flue_gas_Re * p.flue_gas_prandtl), 0.0005)

    laminar_nusselt = developed_nusselt * (1 + 1.880 * (1000 * dimensionless_distance)^-0.488 * exp(-57.2 * dimensionless_distance))

    return blended_nusselt_number(laminar_nusselt, p.flue_gas_Re, p.flue_gas_prandtl) * p.flue_gas_k / hydraulic_diameter * p.flue_gas_heat_transfer_uncertainty
end

"""
Solves the sleeve and reformer tube wall temperatures at one station. Returns (heat into the reformer, heat lost to the room) [W].

    flue gas -> sleeve (convection + gas radiation) -> reformer tube (radiation) and room (insulation)
    flue gas -> reformer tube (convection + gas radiation) -> tube wall -> bed

Radiation is written as coefficient * temperature difference with the coefficient taken from the last iteration. That leaves two linear equations
for the two unknown temperatures, solved exactly and repeated until they stop moving
"""
function reformer_flue_gas_heat_exchange!(p, system, reformer_station, flue_gas_station, flue_gas_temperature, flue_gas_mass_fractions)
    r_3 = p.reformer_pipe_inner_radius
    r_4 = p.reformer_pipe_outer_radius
    r_5 = p.sleeve_inner_radius
    r_6 = p.insulation_outer_radius
    reformer_temperature = reformer_station.temperature

    update_flue_gas_properties!(p, system, flue_gas_temperature, flue_gas_mass_fractions)

    convection_coefficient = flue_gas_convection_coefficient(p, system, flue_gas_station)

    mole_fractions = combustion_gas_mole_fractions(flue_gas_mass_fractions)
    radiating_partial_pressure = (mole_fractions.water + mole_fractions.carbon_dioxide) * p.ambient_pressure

    # Conductance per metre [W/(m*K)] from the sleeve to the room. The thin sleeve metal is ignored
    loss_conductance = p.heat_loss_uncertainty * 2 * pi / (log(r_6 / p.insulation_inner_radius) / p.insulation_conductivity + 1 / (p.outside_heat_transfer_coefficient * r_6))

    # Start halfway between both gases
    sleeve_temperature = (flue_gas_temperature + reformer_temperature) / 2
    outer_wall_temperature = (flue_gas_temperature + reformer_temperature) / 2
    inner_wall_temperature = reformer_temperature

    heat_to_reformer_per_length = 0.0
    converged = false

    for _ in 1:200
        gas_to_sleeve_radiation = gas_radiation_coefficient(p, flue_gas_temperature, sleeve_temperature, radiating_partial_pressure, 2 * p.flue_gas_annulus_gap)
        gas_to_tube_radiation = gas_radiation_coefficient(p, flue_gas_temperature, outer_wall_temperature, radiating_partial_pressure, 2 * p.flue_gas_annulus_gap)

        gas_to_sleeve = 2 * pi * r_5 * (convection_coefficient + gas_to_sleeve_radiation)
        gas_to_tube = 2 * pi * r_4 * (convection_coefficient + gas_to_tube_radiation)

        sleeve_to_tube = 2 * pi * r_4 * STEFAN_BOLTZMANN * (sleeve_temperature^2 + outer_wall_temperature^2) * (sleeve_temperature + outer_wall_temperature) / (1 / p.wall_emissivity + r_4 / r_5 * (1 / p.wall_emissivity - 1))

        tube_wall_resistance = log(r_4 / r_3) / (2 * pi * wall_conductivity(p, (inner_wall_temperature + outer_wall_temperature) / 2))
        bed_resistance = 1 / (2 * pi * r_3 * bed_side_coefficient(p, system, reformer_station, inner_wall_temperature, :outer))
        tube_to_bed = 1 / (tube_wall_resistance + bed_resistance)

        # Sleeve balance:  sleeve_total * T_sleeve - sleeve_to_tube * T_tube = sleeve_source
        # Tube balance:   -sleeve_to_tube * T_sleeve + tube_total * T_tube = tube_source
        sleeve_total = gas_to_sleeve + sleeve_to_tube + loss_conductance
        tube_total = gas_to_tube + sleeve_to_tube + tube_to_bed
        sleeve_source = gas_to_sleeve * flue_gas_temperature + loss_conductance * p.ambient_temperature
        tube_source = gas_to_tube * flue_gas_temperature + tube_to_bed * reformer_temperature

        determinant = sleeve_total * tube_total - sleeve_to_tube^2
        new_sleeve_temperature = (sleeve_source * tube_total + sleeve_to_tube * tube_source) / determinant
        new_outer_wall_temperature = (tube_source * sleeve_total + sleeve_to_tube * sleeve_source) / determinant

        heat_to_reformer_per_length = tube_to_bed * (new_outer_wall_temperature - reformer_temperature)

        largest_change = max(abs(new_sleeve_temperature - sleeve_temperature), abs(new_outer_wall_temperature - outer_wall_temperature))

        sleeve_temperature = new_sleeve_temperature
        outer_wall_temperature = new_outer_wall_temperature
        inner_wall_temperature = outer_wall_temperature - heat_to_reformer_per_length * tube_wall_resistance

        if largest_change < 1e-7
            converged = true
            break
        end
    end

    converged || error("the wall temperatures of a station did not converge (flue gas at $(flue_gas_temperature) K, bed at $(reformer_temperature) K)")

    reformer_station.tube_outer_wall_temperature = outer_wall_temperature
    reformer_station.tube_inner_wall_temperature = inner_wall_temperature

    flue_gas_station.sleeve_temperature = sleeve_temperature
    flue_gas_station.heat_transfer_coefficient = convection_coefficient

    heat_to_reformer = heat_to_reformer_per_length * flue_gas_station.length
    heat_loss = loss_conductance * (sleeve_temperature - p.ambient_temperature) * flue_gas_station.length

    return heat_to_reformer, heat_loss
end

# Standard orifice equation. The open area is what's left after the grate material and the pellets block some of it
function grate_pressure_drop(p, system, temperature, pressure, mass_fractions)
    grate_flow_area = p.grate_area * p.grate_effective_open_area_fraction
    density = reforming_gas_density(mass_fractions, temperature, pressure)

    return (p.reformer_mass_flow / (p.grate_discharge_coefficient * grate_flow_area))^2 / (2 * density)
end

function syngas_return_pressure_drop(p, system, syngas_return_station)
    a = p.syngas_return_plug_diameter / (2 * p.syngas_return_pipe_inner_radius)
    laminar_friction_constant = a > 0 ? 64 * (1 - a)^2 / (1 + a^2 + (1 - a^2) / log(a)) : 64.0 # f * Re of a ring or a pipe

    friction_factor = darcy_friction_factor(p.syngas_return_Re; laminar_friction_constant = laminar_friction_constant) # Churchill: smooth through laminar and turbulent

    return friction_factor * syngas_return_station.length / syngas_return_hydraulic_diameter(p) * p.syngas_return_section_inlet_mass_flux^2 / (2 * p.syngas_return_density)
end

function flue_gas_pressure_drop(p, system, flue_gas_station)
    a = p.reformer_pipe_outer_radius / p.sleeve_inner_radius

    # f * Re of a concentric annulus, close to 96 for a thin gap
    laminar_friction_constant = 64 * (1 - a)^2 / (1 + a^2 + (1 - a^2) / log(a))

    friction_factor = darcy_friction_factor(p.flue_gas_Re; laminar_friction_constant = laminar_friction_constant) * p.flue_gas_friction_uncertainty

    return friction_factor * flue_gas_station.length / (2 * p.flue_gas_annulus_gap) * p.combustor_section_inlet_mass_flux^2 / (2 * p.flue_gas_density)
end

# =====================================================================================================================
# 7. THE THREE MARCHES
# =====================================================================================================================

# Down the bed, from the known inlet. Returns the outlet (temperature, enthalpy, pressure, mass_fractions)
function march_reformer!(p, system, stations, syngas_temperatures, flue_gas_temperatures, syngas_mass_fractions, flue_gas_mass_fractions)
    temperature = p.reformer_inlet_temperature
    pressure = p.reformer_inlet_pressure
    mass_fractions = ReformingMassFractions(values(reforming_inlet_mass_fractions(p)))
    enthalpy = reforming_gas_enthalpy(mass_fractions, temperature)

    for i in eachindex(stations.reformer)
        reformer_station = stations.reformer[i]
        reformer_station.temperature = temperature
        reformer_station.pressure = pressure
        reformer_station.mass_fractions = mass_fractions

        update_reformer_properties!(p, system, temperature, pressure, mass_fractions)
        update_bed_heat_transfer!(p, system, reformer_station, temperature)
        pressure_drop = reformer_station_pressure_drop(p, system, reformer_station)

        reformer_station.heat_from_flue_gas, _ = reformer_flue_gas_heat_exchange!(p, system, reformer_station, stations.flue_gas[i], flue_gas_temperatures[i], flue_gas_mass_fractions)

        if reformer_station.has_syngas_return
            syngas_return_station = stations.syngas_return[i]
            reformer_station.heat_from_syngas = reformer_syngas_return_heat_exchange!(p, system, reformer_station, syngas_return_station, syngas_temperatures[i], syngas_return_station.pressure, syngas_mass_fractions)
        else
            reformer_station.heat_from_syngas = 0.0
        end

        enthalpy += (reformer_station.heat_from_flue_gas + reformer_station.heat_from_syngas) / p.reformer_mass_flow

        mass_fractions, temperature = reformer_station_reactions(p, system, reformer_station, enthalpy)

        pressure -= pressure_drop

        pressure > 0 || error("the bed's pressure drop is larger than its inlet pressure")
    end

    return (temperature = temperature, enthalpy = enthalpy, pressure = pressure, mass_fractions = mass_fractions)
end

# Up the return pipe, from the bed's outlet. There's no catalyst, so the composition stays the same
function march_syngas_return!(p, system, stations, bed_outlet)
    enthalpy = bed_outlet.enthalpy
    temperature = bed_outlet.temperature
    pressure = bed_outlet.pressure - grate_pressure_drop(p, system, bed_outlet.temperature, bed_outlet.pressure, bed_outlet.mass_fractions)

    pressure > 0 || error("the grate's pressure drop is larger than the bed's outlet pressure")

    for i in reverse(eachindex(stations.syngas_return))
        syngas_return_station = stations.syngas_return[i]
        syngas_return_station.temperature = temperature
        syngas_return_station.pressure = pressure

        heat_to_bed = reformer_syngas_return_heat_exchange!(p, system, stations.reformer[i], syngas_return_station, temperature, pressure, bed_outlet.mass_fractions)

        pressure -= syngas_return_pressure_drop(p, system, syngas_return_station)
        pressure > 0 || error("the return pipe's pressure drop is larger than its inlet pressure")

        enthalpy -= heat_to_bed / p.reformer_mass_flow
        temperature = reforming_gas_temperature(bed_outlet.mass_fractions, enthalpy; temperature_guess = temperature)
    end

    return (temperature = temperature, enthalpy = enthalpy, pressure = pressure, mass_fractions = bed_outlet.mass_fractions)
end

# Up the annulus, from the combustor's outlet. It loses heat to the reformer tube and through the insulation
function march_flue_gas!(p, system, stations, flue_gas_mass_fractions)
    temperature = p.combustor_outlet_temperature
    enthalpy = combustion_gas_enthalpy(flue_gas_mass_fractions, temperature)

    for i in reverse(eachindex(stations.flue_gas))
        flue_gas_station = stations.flue_gas[i]
        flue_gas_station.temperature = temperature

        flue_gas_station.heat_to_reformer, flue_gas_station.heat_loss = reformer_flue_gas_heat_exchange!(p, system, stations.reformer[i], flue_gas_station, temperature, flue_gas_mass_fractions)
        flue_gas_station.pressure_drop = flue_gas_pressure_drop(p, system, flue_gas_station)

        enthalpy -= (flue_gas_station.heat_to_reformer + flue_gas_station.heat_loss) / p.combustor_mass_flow
        temperature = combustion_gas_temperature(flue_gas_mass_fractions, enthalpy; temperature_guess = temperature)
    end

    return (temperature = temperature, enthalpy = enthalpy)
end

# =====================================================================================================================
# 8. SOLVING ONE DESIGN
# =====================================================================================================================

"""
Finds x so that march(x) == x, with Anderson acceleration: each guess is the mix of the last few passes that best cancels their errors.
Returns (x, converged, iterations)
"""
function anderson_fixed_point(march, x; memory = 5, tolerance = 1e-4, max_iterations = 300, lower = -Inf, upper = Inf)
    x_history = Vector{Float64}[]
    result_history = Vector{Float64}[]

    for iteration in 1:max_iterations
        result = march(x)

        if maximum(abs, result .- x) < tolerance
            return result, true, iteration
        end

        push!(x_history, x)
        push!(result_history, result)

        if length(x_history) > memory + 1
            popfirst!(x_history)
            popfirst!(result_history)
        end

        n_differences = length(x_history) - 1

        if n_differences == 0
            x = result
            continue
        end

        error_history = [result_history[k] .- x_history[k] for k in eachindex(x_history)]
        error_differences = reduce(hcat, [error_history[k+1] .- error_history[k] for k in 1:n_differences])
        result_differences = reduce(hcat, [result_history[k+1] .- result_history[k] for k in 1:n_differences])

        # A little regularization, because the last few passes can be nearly identical
        normal_matrix = error_differences' * error_differences
        normal_matrix += 1e-12 * tr(normal_matrix) * I
        weights = normal_matrix \ (error_differences' * error_history[end])

        x = clamp.(result .- result_differences * weights, lower, upper)
    end

    return x, false, max_iterations
end

"""
Finds how already sized hardware performs with the values currently in p.
Unknowns: the syngas and flue gas temperatures at every station. Each pass marches the bed down with both guesses, then the syngas and flue gas up
through the new bed, and returns the new profiles. The wall temperatures are solved locally inside each station
"""
function rate_reformer!(p, stations, system)
    # These depend on uncertain inputs, so they belong here and not in the sizing
    simple_catalyst_effectiveness!(p, system)

    flue_gas_mass_fractions = combustion_product_mass_fractions(p)

    # Adiabatic flame temperature, minus what the combustor loses through its refractory
    reactant_enthalpy = combustion_gas_enthalpy(combustion_reactant_mass_fractions(p), p.combustor_inlet_temperature)
    combustor_heat_loss = p.combustor_heat_loss_fraction * p.fuel_mass_flow / COMBUSTION_SPECIES_DATA.methane.molecular_weight * p.methane_combustion_lhv

    p.combustor_outlet_temperature = combustion_gas_temperature(flue_gas_mass_fractions, reactant_enthalpy - combustor_heat_loss / p.combustor_mass_flow; temperature_guess = 2000.0)

    n_syngas = length(stations.syngas_return)
    n_flue_gas = length(stations.flue_gas)

    # First guesses: straight lines for the temperatures, and the feed brought to equilibrium at 1000 K for the syngas composition
    flue_gas_guess = collect(range(p.reformer_inlet_temperature + 300.0, p.combustor_outlet_temperature, length = n_flue_gas))
    syngas_guess = collect(range(850.0, 1000.0, length = n_syngas))

    syngas_mass_fractions = Ref(ReformingMassFractions(values(reforming_reaction_step(reforming_inlet_mass_fractions(p), 1000.0, p.reformer_inlet_pressure, 1e3, p))))

    for syngas_return_station in stations.syngas_return
        syngas_return_station.pressure = p.reformer_inlet_pressure
    end

    bed_outlet = Ref{Any}(nothing)
    syngas_outlet = Ref{Any}(nothing)
    flue_gas_outlet = Ref{Any}(nothing)

    function march(temperatures)
        syngas_temperatures = @view temperatures[1:n_syngas]
        flue_gas_temperatures = @view temperatures[n_syngas+1:end]

        new_bed_outlet = march_reformer!(p, system, stations, syngas_temperatures, flue_gas_temperatures, syngas_mass_fractions[], flue_gas_mass_fractions)
        syngas_outlet[] = march_syngas_return!(p, system, stations, new_bed_outlet)
        flue_gas_outlet[] = march_flue_gas!(p, system, stations, flue_gas_mass_fractions)

        # The next pass needs the syngas composition for the return pipe's properties
        bed_outlet[] = new_bed_outlet
        syngas_mass_fractions[] = new_bed_outlet.mass_fractions

        return vcat([station.temperature for station in stations.syngas_return], [station.temperature for station in stations.flue_gas])
    end

    _, converged, iterations = anderson_fixed_point(march, vcat(syngas_guess, flue_gas_guess); tolerance = system.solver_temperature_tolerance, max_iterations = system.solver_max_iterations, lower = 280.0, upper = p.combustor_outlet_temperature + 1.0)

    converged || error("the reformer solve did not converge in $(iterations) passes")

    return (bed_outlet = bed_outlet[], syngas_outlet = syngas_outlet[], flue_gas_outlet = flue_gas_outlet[], combustor_heat_loss = combustor_heat_loss, iterations = iterations)
end

# =====================================================================================================================
# 9. BURNER, DRAFT, CARBON AND STRESS
# =====================================================================================================================

primary_mixture_mass_flow(p) = p.fuel_mass_flow + p.primary_air_mass_flow

const DRY_AIR = (methane = 0.0, oxygen = 0.2314, nitrogen = 0.7557, carbon_dioxide = 0.0, water = 0.0, argon = 0.0129) # by mass

cold_air_density(p) = combustion_gas_density(DRY_AIR, p.combustor_inlet_temperature, p.ambient_pressure)

# Unburnt fuel + primary air. Volumes add up, so its density is total mass / total volume
function cold_mixture_density(p)
    methane = (methane = 1.0, oxygen = 0.0, nitrogen = 0.0, carbon_dioxide = 0.0, water = 0.0, argon = 0.0)
    methane_density = combustion_gas_density(methane, p.combustor_inlet_temperature, p.ambient_pressure)

    return primary_mixture_mass_flow(p) / (p.fuel_mass_flow / methane_density + p.primary_air_mass_flow / cold_air_density(p))
end

# Cold laminar flame speed of methane and air at 1 atm [m/s] (Gülder's fit)
function laminar_flame_speed(p)
    equivalence_ratio = 1 / min(p.primary_air_ratio, p.excess_air_ratio)

    return 0.422 * equivalence_ratio^0.15 * exp(-5.18 * (equivalence_ratio - 1.075)^2)
end

function fuel_jet(p)
    methane = (methane = 1.0, oxygen = 0.0, nitrogen = 0.0, carbon_dioxide = 0.0, water = 0.0, argon = 0.0)
    fuel_density = combustion_gas_density(methane, p.combustor_inlet_temperature, p.ambient_pressure + p.fuel_supply_gauge_pressure)

    return fuel_density, sqrt(2 * p.fuel_supply_gauge_pressure / fuel_density)
end

"""
Pressure rise of a mixing tube with area A [Pa]: jet_momentum / A - losses / A^2
The jet only has to pull in the primary air. The momentum balance from the equations doc with every term collected by its power of A
"""
function mixing_tube_terms(p)
    _, jet_velocity = fuel_jet(p)

    air_density = cold_air_density(p)
    mixture_density = cold_mixture_density(p)

    friction_factor = 0.035 # smooth tube at Re of 5000-10 000

    mixture_loss = primary_mixture_mass_flow(p)^2 / mixture_density * (1 + friction_factor * p.mixing_tube_length_to_diameter_ratio / 2 - p.mixing_tube_diffuser_recovery / 2)
    air_term = p.primary_air_mass_flow^2 / air_density / 2

    return p.fuel_mass_flow * jet_velocity, mixture_loss - air_term
end

function size_burner!(p, system)
    fuel_density, jet_velocity = fuel_jet(p)

    orifice_area = p.fuel_mass_flow / (p.fuel_orifice_discharge_coefficient * fuel_density * jet_velocity)
    p.fuel_orifice_diameter = sqrt(4 * orifice_area / pi)

    # jet_momentum / A - losses / A^2 is largest at A = 2 * losses / jet_momentum
    jet_momentum, losses = mixing_tube_terms(p)
    p.mixing_tube_diameter = sqrt(4 * (2 * losses / jet_momentum) / pi)

    # With natural draft the ports get a small, fixed drop. With a blower they sit in parallel with the flame holder, so they need the same drop
    port_pressure_drop = p.dilution_port_pressure_drop

    if system.air_supply == :blower
        mixture_density = cold_mixture_density(p)
        hole_velocity = primary_mixture_mass_flow(p) / (pi * p.combustor_tube_radius^2 * p.flame_holder_open_area_fraction * mixture_density)
        port_pressure_drop = max(port_pressure_drop, mixture_density * (hole_velocity / p.flame_holder_discharge_coefficient)^2 / 2)
    end

    dilution_air_mass_flow = p.air_mass_flow - p.primary_air_mass_flow
    p.dilution_port_area = dilution_air_mass_flow / (0.6 * sqrt(2 * cold_air_density(p) * port_pressure_drop))

    flame_holder_open_area = p.flame_holder_open_area_fraction * pi * p.combustor_tube_radius^2
    p.flame_holder_hole_count = floor(flame_holder_open_area / (pi * p.flame_holder_hole_diameter^2 / 4))

    return nothing
end

# What pushes the flue gas through the reactor and what holds it back. Everything in Pa
# The draft alone has to cover the shared path (combustor to chimney top). Whatever it has left pulls air in through two parallel branches:
#     primary air:  leftover draft + mixing tube rise has to cover the flame holder
#     dilution air: leftover draft has to cover the dilution ports, the fuel jet doesn't help here
# The margin is that of the worse branch
# With a blower, the blower pushes all of the air and the draft helps it. The fuel jet no longer has to pull in air, so its pressure rise isn't counted
function get_draft_budget(p, stations, solution, system)
    flue_gas_mass_fractions = combustion_product_mass_fractions(p)
    ambient_density = 1.2041 * 293.15 / p.ambient_temperature
    mass_flux = p.combustor_section_inlet_mass_flux

    flame_density = combustion_gas_density(flue_gas_mass_fractions, p.combustor_outlet_temperature, p.ambient_pressure)
    exhaust_density = combustion_gas_density(flue_gas_mass_fractions, solution.flue_gas_outlet.temperature, p.ambient_pressure)
    cold_density = cold_mixture_density(p)

    # Available: hot gas rising in the combustor, the annulus and the chimney, plus the burner's mixing tube
    combustor_draft = GRAVITY * (ambient_density - flame_density) * p.overall_combustor_height
    annulus_draft = sum(GRAVITY * (ambient_density - combustion_gas_density(flue_gas_mass_fractions, station.temperature, p.ambient_pressure)) * station.length for station in stations.flue_gas)
    chimney_draft = GRAVITY * (ambient_density - exhaust_density) * p.chimney_height

    draft = (combustor_draft + annulus_draft + chimney_draft) * p.draft_uncertainty

    jet_momentum, losses = mixing_tube_terms(p)
    mixing_tube_area = pi * p.mixing_tube_diameter^2 / 4
    mixing_tube_rise = (jet_momentum / mixing_tube_area - losses / mixing_tube_area^2) * p.mixing_tube_pressure_rise_uncertainty

    # Required
    annulus_friction = sum(station.pressure_drop for station in stations.flue_gas)

    primary_mass_flux = primary_mixture_mass_flow(p) / (pi * p.combustor_tube_radius^2)
    hole_velocity = primary_mass_flux / (cold_density * p.flame_holder_open_area_fraction)
    flame_holder_drop = cold_density * (hole_velocity / p.flame_holder_discharge_coefficient)^2 / 2

    # The gas speeds up as it burns. What it gives back while cooling in the annulus is left out, to be safe
    tube_mass_flux = p.combustor_mass_flow / (pi * p.combustor_tube_radius^2)
    flame_acceleration = tube_mass_flux^2 * (1 / flame_density - 1 / cold_density)

    cone_mass_flux = p.combustor_mass_flow / p.cone_passage_minimum_area
    turning_losses = p.cone_tip_loss_coefficient * cone_mass_flux^2 / (2 * flame_density) + p.annulus_turn_loss_coefficient * mass_flux^2 / (2 * flame_density)

    chimney_mass_flux = p.combustor_mass_flow / (pi * p.chimney_inner_diameter^2 / 4)
    chimney_reynolds = chimney_mass_flux * p.chimney_inner_diameter / combustion_gas_viscosity(flue_gas_mass_fractions, solution.flue_gas_outlet.temperature)
    chimney_friction = darcy_friction_factor(chimney_reynolds) * p.chimney_height / p.chimney_inner_diameter
    chimney_losses = (chimney_friction + 1.0) * chimney_mass_flux^2 / (2 * exhaust_density) # 1.0 is the exit

    shared_losses = annulus_friction + flame_acceleration + turning_losses + chimney_losses

    dilution_port_drop = p.dilution_port_area > 0 ? p.dilution_port_pressure_drop : 0.0

    if system.air_supply == :blower
        # The dilution ports are made as small as needed to match the flame holder's drop
        branch_drop = max(flame_holder_drop, dilution_port_drop)
        required = shared_losses + branch_drop

        blower_pressure_needed = max(0.0, required - draft)
        available = draft + p.blower_available_pressure

        air_volume_flow = p.air_mass_flow / cold_air_density(p)
        blower_power = max(air_volume_flow * blower_pressure_needed / p.blower_efficiency, p.blower_minimum_power)
    else
        branch_drop = max(flame_holder_drop - mixing_tube_rise, dilution_port_drop)
        required = shared_losses + branch_drop

        blower_pressure_needed = 0.0
        available = draft
        blower_power = 0.0
    end

    return (
        available = available, required = required, margin = available - required, branch_drop = branch_drop,
        blower_pressure_needed = blower_pressure_needed, blower_power = blower_power,
        draft = draft, mixing_tube_rise = mixing_tube_rise,
        annulus_friction = annulus_friction, flame_holder_drop = flame_holder_drop, flame_acceleration = flame_acceleration,
        turning_losses = turning_losses, chimney_losses = chimney_losses,
        hole_velocity_over_flame_speed = hole_velocity / laminar_flame_speed(p),
        combustor_residence_time = p.combustor_tube_length * flame_density / tube_mass_flux,
    )
end

# Highest carbon activity (from CO splitting and from CO reduction, partial pressures in bar). Above 1 carbon can form
function carbon_activity(mass_fractions, pressure, temperature)
    mole_fractions = reforming_gas_mole_fractions(mass_fractions)
    P_CO, P_CO2, P_H2, P_H2O = map(x -> x * pressure * 1e-5, (mole_fractions.carbon_monoxide, mole_fractions.carbon_dioxide, mole_fractions.hydrogen, mole_fractions.water))

    boudouard_activity = exp(-21.034 + 20544.0 / temperature) * P_CO^2 / P_CO2
    co_reduction_activity = exp(-17.169 + 16297.0 / temperature) * P_CO * P_H2 / P_H2O

    return max(boudouard_activity, co_reduction_activity)
end

# =====================================================================================================================
# 10. ECONOMICS
# =====================================================================================================================

"""
CO converted to hydrogen in the downstream WGS reactor [mol/s]: CO + H2O -> CO2 + H2
Equilibrium at its outlet temperature, times the approach. With little steam left in the syngas the equilibrium itself is poor, so steam still has a value
"""
function downstream_wgs_extent(p, mass_fractions, system)
    system.has_downstream_wgs_reactor || return 0.0

    moles(species) = p.reformer_mass_flow * mass_fractions[species] / REFORMING_SPECIES_DATA[species].molecular_weight
    CO, H2O, CO2, H2 = moles(:carbon_monoxide), moles(:water), moles(:carbon_dioxide), moles(:hydrogen)

    K = wgs_equilibrium_constant(p.wgs_outlet_temperature)

    # (CO2 + x) * (H2 + x) = K * (CO - x) * (H2O - x), as a quadratic a*x^2 + b*x + c = 0. The smaller root is the physical one
    a = K - 1
    b = -(K * (CO + H2O) + CO2 + H2)
    c = K * CO * H2O - CO2 * H2

    equilibrium_extent = 2 * c / (-b + sqrt(b^2 - 4 * a * c))

    return max(0.0, equilibrium_extent) * p.wgs_approach_to_equilibrium
end

function reformer_economics(p, stations, solution, system)
    hydrogen_mass_flow = p.reformer_mass_flow * solution.syngas_outlet.mass_fractions.hydrogen + downstream_wgs_extent(p, solution.syngas_outlet.mass_fractions, system) * REFORMING_SPECIES_DATA.hydrogen.molecular_weight

    hydrogen_produced = hydrogen_mass_flow * p.economic_running_time

    # --- Equipment ---
    ring_volume(inner_radius, thickness, length) = pi * ((inner_radius + thickness)^2 - inner_radius^2) * length

    boiler_cost = p.fixed_steam_boiler_cost + p.steam_energy_demand * p.steam_boiler_cost_per_watt

    catalyst_cost = p.catalyst_mass * p.catalyst_cost_per_kg

    return_pipe_volume = ring_volume(p.syngas_return_pipe_inner_radius, p.syngas_return_wall_thickness, p.total_reactor_length)
    reformer_tube_volume = ring_volume(p.reformer_pipe_inner_radius, p.reformer_flue_gas_wall_thickness, p.total_reactor_length)
    end_plates_volume = 2 * pi * p.reformer_pipe_outer_radius^2 * p.end_cap_thickness # bottom cap and top flange
    sleeve_volume = ring_volume(p.sleeve_inner_radius, p.sleeve_wall_thickness, p.total_reactor_length)

    plug_volume = p.syngas_return_plug_diameter > 0 ? ring_volume(p.syngas_return_plug_diameter / 2 - p.syngas_return_plug_wall_thickness, p.syngas_return_plug_wall_thickness, p.total_reactor_length) : 0.0

    steel_mass = p.wall_density * (plug_volume + return_pipe_volume + reformer_tube_volume + end_plates_volume + sleeve_volume)
    steel_cost = steel_mass * p.fabricated_steel_cost_per_kg

    insulation_volume = ring_volume(p.insulation_inner_radius, p.insulation_wall_thickness, p.total_reactor_length)
    insulation_cost = insulation_volume * p.insulation_cost_per_m3

    chimney_cost = p.chimney_height * p.chimney_cost_per_meter
    blower_cost = system.air_supply == :blower ? p.blower_cost : 0.0

    # Household gas is nearly at ambient pressure, so the feed always has to be compressed to the bed's inlet pressure
    methane_gas_constant = UNIVERSAL_GAS_CONSTANT / REFORMING_SPECIES_DATA.methane.molecular_weight
    methane_compression_work = methane_gas_constant * p.ambient_temperature * log(p.reformer_inlet_pressure / p.ambient_pressure) / p.methane_compressor_efficiency # [J/kg]
    methane_compressor_power = p.reformed_methane_mass_flow * methane_compression_work

    # Hydrogen from the syngas outlet pressure to desired_outlet_pressure: 0.34 kWh/kg * ln(desired / outlet) / efficiency
    # Counts pure hydrogen only: separating it from the syngas, and any pressure lost doing that, isn't in the model
    hydrogen_compression_work = 0.0

    if system.reward_higher_pressure_hydrogen && solution.syngas_outlet.pressure < p.desired_outlet_pressure
        hydrogen_compression_work = 0.34 * 3.6e6 * log(p.desired_outlet_pressure / solution.syngas_outlet.pressure) / p.hydrogen_compressor_efficiency # [J/kg]
    end

    hydrogen_compressor_power = hydrogen_mass_flow * hydrogen_compression_work

    methane_compressor_cost = !system.include_methane_compressor_cost ? 0.0 : p.methane_compressor_cost_at_1kW * (methane_compressor_power / 1000.0)^p.compressor_cost_exponent * p.compressor_cost_uncertainty
    hydrogen_compressor_cost = p.hydrogen_compressor_cost_at_1kW * (hydrogen_compressor_power / 1000.0)^p.compressor_cost_exponent * p.compressor_cost_uncertainty

    equipment_cost = (boiler_cost + p.fixed_combustor_cost + catalyst_cost + steel_cost + insulation_cost + chimney_cost + blower_cost) * p.equipment_cost_uncertainty + methane_compressor_cost + hydrogen_compressor_cost

    # --- Running costs over economic_running_time ---
    natural_gas_cost_per_kg = p.natural_gas_cost_per_kg * p.natural_gas_cost_uncertainty

    feed_cost = p.reformed_methane_mass_flow * p.economic_running_time * natural_gas_cost_per_kg

    fuel_cost = p.fuel_mass_flow * p.economic_running_time * natural_gas_cost_per_kg

    methane_lhv_per_kg = p.methane_combustion_lhv / COMBUSTION_SPECIES_DATA.methane.molecular_weight
    boiler_gas_mass_flow = p.steam_energy_demand / (p.steam_boiler_efficiency * methane_lhv_per_kg)
    steam_cost = boiler_gas_mass_flow * p.economic_running_time * natural_gas_cost_per_kg

    water_cost = p.reformer_inlet_steam_mass_flow * p.economic_running_time * p.water_cost_per_kg

    methane_compression_cost = methane_compressor_power * p.economic_running_time * p.electricity_cost_per_joule
    hydrogen_compression_cost = hydrogen_compressor_power * p.economic_running_time * p.electricity_cost_per_joule

    blower_electricity_cost = get_draft_budget(p, stations, solution, system).blower_power * p.economic_running_time * p.electricity_cost_per_joule

    total_cost = equipment_cost + blower_electricity_cost + feed_cost + fuel_cost + steam_cost + water_cost + methane_compression_cost + hydrogen_compression_cost

    return (
        cost_per_kg_hydrogen = total_cost / hydrogen_produced, hydrogen_produced = hydrogen_produced,
        equipment_cost = equipment_cost, combustor_cost = p.fixed_combustor_cost, boiler_cost = boiler_cost, catalyst_cost = catalyst_cost, steel_mass = steel_mass, steel_cost = steel_cost, insulation_cost = insulation_cost,
        feed_cost = feed_cost, fuel_cost = fuel_cost, steam_cost = steam_cost, water_cost = water_cost,
        chimney_cost = chimney_cost, blower_cost = blower_cost, blower_electricity_cost = blower_electricity_cost,
        methane_compressor_cost = methane_compressor_cost, hydrogen_compressor_cost = hydrogen_compressor_cost,
        methane_compression_cost = methane_compression_cost, hydrogen_compression_cost = hydrogen_compression_cost,
        methane_compressor_power = methane_compressor_power, hydrogen_compressor_power = hydrogen_compressor_power,
        boiler_heat = p.steam_energy_demand,
    )
end

# =====================================================================================================================
# 11. RESULTS
# =====================================================================================================================

"""
Everything worth knowing about one solved design, as a flat NamedTuple of numbers (SI)
"""
function get_results(p, stations, solution, system)
    economics = reformer_economics(p, stations, solution, system)
    draft = get_draft_budget(p, stations, solution, system)

    outlet_methane_mass_flow = p.reformer_mass_flow * solution.syngas_outlet.mass_fractions.methane
    methane_conversion = 1 - outlet_methane_mass_flow / p.reformed_methane_mass_flow

    peak_tube_wall_temperature = maximum(station.tube_outer_wall_temperature for station in stations.reformer)
    peak_sleeve_temperature = maximum(station.sleeve_temperature for station in stations.flue_gas)

    # Thermal stress across the tube wall, elastic and thin walled
    peak_heat_flux = maximum(station.heat_from_flue_gas / (2 * pi * p.reformer_pipe_outer_radius * station.length) for station in stations.reformer)
    peak_thermal_stress = p.wall_elastic_modulus * p.wall_thermal_expansion * peak_heat_flux * p.reformer_flue_gas_wall_thickness / (2 * (1 - p.wall_poissons_ratio) * wall_conductivity(p, peak_tube_wall_temperature))

    # Metal dusting needs a wall above roughly 400 °C. The activity is even higher on colder walls, but the reactions are too slow there to matter
    return_pipe_carbon_activity = maximum(station.wall_temperature > 673.15 ? carbon_activity(solution.bed_outlet.mass_fractions, station.pressure, station.wall_temperature) : 0.0 for station in stations.syngas_return)

    # Energy check: what goes in, minus what comes out, over the heat the bed receives
    heat_to_reformer = sum(station.heat_to_reformer for station in stations.flue_gas)
    heat_loss = sum(station.heat_loss for station in stations.flue_gas)

    energy_in = p.reformer_mass_flow * reforming_gas_enthalpy(reforming_inlet_mass_fractions(p), p.reformer_inlet_temperature) + p.combustor_mass_flow * combustion_gas_enthalpy(combustion_reactant_mass_fractions(p), p.combustor_inlet_temperature)
    energy_out = p.reformer_mass_flow * solution.syngas_outlet.enthalpy + p.combustor_mass_flow * solution.flue_gas_outlet.enthalpy + heat_loss + solution.combustor_heat_loss

    fuel_heat = p.fuel_mass_flow / COMBUSTION_SPECIES_DATA.methane.molecular_weight * p.methane_combustion_lhv

    flue_gas_mass_fractions = combustion_product_mass_fractions(p)
    exhaust_heat = p.combustor_mass_flow * (solution.flue_gas_outlet.enthalpy - combustion_gas_enthalpy(flue_gas_mass_fractions, 423.15)) # cooled to 150 °C, so no water condenses

    return (
        cost_per_kg_hydrogen = economics.cost_per_kg_hydrogen,
        methane_conversion = methane_conversion,
        hydrogen_kg_per_day = economics.hydrogen_produced / p.economic_running_time * 86400,
        hydrogen_leaving_reformer_kg_per_day = p.reformer_mass_flow * solution.syngas_outlet.mass_fractions.hydrogen * 86400,
        syngas_steam_to_carbon_monoxide = let x = reforming_gas_mole_fractions(solution.syngas_outlet.mass_fractions); x.water / x.carbon_monoxide end,
        peak_tube_wall_temperature = peak_tube_wall_temperature,
        creep_life_over_design_life = creep_life_over_design_life(p, peak_tube_wall_temperature),
        peak_sleeve_temperature = peak_sleeve_temperature,
        bed_outlet_temperature = solution.bed_outlet.temperature,
        syngas_outlet_temperature = solution.syngas_outlet.temperature,
        syngas_outlet_pressure = solution.syngas_outlet.pressure,
        reformer_pressure_drop = p.reformer_inlet_pressure - solution.syngas_outlet.pressure,
        flame_temperature = p.combustor_outlet_temperature,
        exhaust_temperature = solution.flue_gas_outlet.temperature,
        exhaust_heat_above_150C = exhaust_heat,
        boiler_heat = economics.boiler_heat,
        heat_to_reformer = heat_to_reformer,
        heat_loss = heat_loss,
        fuel_heat_reaching_reformer = heat_to_reformer / fuel_heat,
        draft_available = draft.available,
        draft_required = draft.required,
        draft_margin = draft.margin,
        flame_holder_velocity_over_flame_speed = draft.hole_velocity_over_flame_speed,
        combustor_residence_time = draft.combustor_residence_time,
        return_pipe_carbon_activity = return_pipe_carbon_activity,
        peak_thermal_stress = peak_thermal_stress,
        catalyst_effectiveness = p.reforming_kinetics_diffusion_effectiveness_factor,
        energy_imbalance = (energy_in - energy_out) / heat_to_reformer,
    )
end

"""
How far a design is past each limit. 0 means it's met, and the sizes are normalized so that 0.1 is a clear miss for all of them
"""
function get_limit_violations(p, results, system)
    over(value, limit, scale) = max(0.0, (value - limit) / scale)

    return (
        methane_conversion = over(p.minimum_methane_conversion, results.methane_conversion, 1.0),
        tube_wall_temperature = over(results.peak_tube_wall_temperature, p.guessed_flue_gas_max_wall_temperature, 500.0),
        sleeve_temperature = over(results.peak_sleeve_temperature, p.maximum_sleeve_temperature, 500.0),
        reactor_length = over(p.total_reactor_length, p.maximum_reactor_length, p.maximum_reactor_length),
        flue_gas_gap = over(p.minimum_flue_gas_gap, p.flue_gas_annulus_gap, p.minimum_flue_gas_gap),
        return_pipe_buoyancy = over(syngas_return_hydraulic_diameter(p) / p.syngas_return_section_inlet_mass_flux^2, p.maximum_return_pipe_buoyancy, p.maximum_return_pipe_buoyancy),
        catalyst_diameter = over(p.minimum_catalyst_diameter, p.effective_catalyst_diameter, p.minimum_catalyst_diameter),
        pressure_drop = over(results.reformer_pressure_drop, p.maximum_pressure_drop_fraction * p.reformer_inlet_pressure, p.reformer_inlet_pressure),
        syngas_outlet_pressure = over(p.ambient_pressure + p.minimum_syngas_outlet_gauge_pressure, results.syngas_outlet_pressure, 1e5),
        draft = over(results.draft_required, results.draft_available, 20.0),
    )
end

"""
Sizes and rates one design. Never throws: results is nothing when the design can't be built or solved, and message says why
"""
function run_design(p, system)
    stations, geometry = size_reformer!(p, system)

    if stations === nothing
        return (p = p, stations = nothing, solution = nothing, results = nothing, geometry_violation = geometry.violation, message = geometry.message)
    end

    try
        solution = rate_reformer!(p, stations, system)
        return (p = p, stations = stations, solution = solution, results = get_results(p, stations, solution, system), geometry_violation = 0.0, message = "")
    catch e
        e isa InterruptException && rethrow()
        return (p = p, stations = stations, solution = nothing, results = nothing, geometry_violation = 0.0, message = first(sprint(showerror, e), 200))
    end
end

# =====================================================================================================================
# 12. MONTE CARLO
# =====================================================================================================================

# Triangular between low and high with the peak at nominal, either in the value itself or in its logarithm
function sample_uncertainty(uncertainty, rng)
    low, nominal, high = strip_to_si(uncertainty.low), strip_to_si(uncertainty.nominal), strip_to_si(uncertainty.high)

    uses_log = uncertainty.sampling == :log
    a, c, b = uses_log ? (log(low), log(nominal), log(high)) : (low, nominal, high)

    u = rand(rng)
    peak_position = (c - a) / (b - a)
    x = u < peak_position ? a + sqrt(u * (b - a) * (c - a)) : b - sqrt((1 - u) * (b - a) * (b - c))

    return uses_log ? exp(x) : x
end

"""
Rates one design's FROZEN hardware with n_samples random draws of every uncertain input (one draw per run, shared by every station).
Runs on every Julia thread. Returns (inputs, results, messages, nominal), where results[k] is nothing if run k couldn't be solved
"""
function run_monte_carlo(design, system, uncertainties; n_samples = 300, seed = 1234)
    names = keys(uncertainties)
    inputs = Vector{Any}(undef, n_samples)
    results = Vector{Any}(nothing, n_samples)
    messages = fill("", n_samples)

    Threads.@threads for k in 1:n_samples
        rng = Xoshiro(seed + k)
        p = copy(design.p)
        stations = deepcopy(design.stations)

        inputs[k] = NamedTuple{names}(map(name -> sample_uncertainty(uncertainties[name], rng), names))

        for name in names
            setproperty!(p, name, inputs[k][name])
        end

        # The amount of catalyst that fits in the finished tube follows from how it packs
        p.catalyst_mass = p.reformer_section_area * p.total_reactor_length * p.catalyst_particle_density * (1 - p.bed_void_fraction)

        try
            solution = rate_reformer!(p, stations, system)
            results[k] = get_results(p, stations, solution, system)
        catch e
            e isa InterruptException && rethrow()
            messages[k] = first(sprint(showerror, e), 200)
        end
    end

    return (inputs = inputs, results = results, messages = messages, nominal = design.results)
end

function rank_correlation(x, y)
    ranks(v) = invperm(sortperm(v))
    (std(x) == 0 || std(y) == 0) && return NaN

    return cor(Float64.(ranks(x)), Float64.(ranks(y)))
end

# =====================================================================================================================
# 13. REPORTS (shared by both scripts)
# =====================================================================================================================

# (label, multiplier, offset) to show each SI result in a readable unit
const RESULT_LABELS = (
    cost_per_kg_hydrogen = ("Cost (USD/kg H2)", 1.0, 0.0),
    methane_conversion = ("Methane conversion (%)", 100.0, 0.0),
    hydrogen_kg_per_day = ("Hydrogen, after the WGS reactor if there is one (kg/day)", 1.0, 0.0),
    hydrogen_leaving_reformer_kg_per_day = ("Hydrogen leaving the reformer (kg/day)", 1.0, 0.0),
    syngas_steam_to_carbon_monoxide = ("Steam to CO ratio in the syngas", 1.0, 0.0),
    peak_tube_wall_temperature = ("Peak tube wall temperature (°C)", 1.0, -273.15),
    creep_life_over_design_life = ("Creep life / creep design life", 1.0, 0.0),
    peak_sleeve_temperature = ("Peak sleeve temperature (°C)", 1.0, -273.15),
    bed_outlet_temperature = ("Bed outlet temperature (°C)", 1.0, -273.15),
    syngas_outlet_temperature = ("Syngas outlet temperature (°C)", 1.0, -273.15),
    syngas_outlet_pressure = ("Syngas outlet pressure (bar)", 1e-5, 0.0),
    reformer_pressure_drop = ("Process gas pressure drop (bar)", 1e-5, 0.0),
    flame_temperature = ("Combustor outlet temperature (°C)", 1.0, -273.15),
    exhaust_temperature = ("Flue gas exhaust temperature (°C)", 1.0, -273.15),
    exhaust_heat_above_150C = ("Exhaust heat above 150 °C (kW)", 1e-3, 0.0),
    boiler_heat = ("Boiler heat needed (kW)", 1e-3, 0.0),
    heat_to_reformer = ("Heat into the reformer tube (kW)", 1e-3, 0.0),
    heat_loss = ("Heat lost through the insulation (kW)", 1e-3, 0.0),
    fuel_heat_reaching_reformer = ("Fuel heat reaching the reformer (%)", 100.0, 0.0),
    draft_available = ("Draft (+ blower) available (Pa)", 1.0, 0.0),
    draft_required = ("Flue gas pressure drop (Pa)", 1.0, 0.0),
    draft_margin = ("Draft margin (Pa)", 1.0, 0.0),
    flame_holder_velocity_over_flame_speed = ("Flame holder hole velocity / flame speed", 1.0, 0.0),
    combustor_residence_time = ("Combustor tube residence time (ms)", 1000.0, 0.0),
    return_pipe_carbon_activity = ("Peak carbon activity on the return pipe", 1.0, 0.0),
    peak_thermal_stress = ("Peak tube thermal stress (MPa)", 1e-6, 0.0),
    catalyst_effectiveness = ("Catalyst effectiveness (%)", 100.0, 0.0),
    energy_imbalance = ("Energy imbalance (%)", 100.0, 0.0),
)

show_result(name, value) = @sprintf("%.4g", value * RESULT_LABELS[name][2] + RESULT_LABELS[name][3])

function design_report(design, system)
    io = IOBuffer()
    p = design.p

    if design.results === nothing
        println(io, "This design has no result: $(design.message)")
        return String(take!(io))
    end

    economics = reformer_economics(p, design.stations, design.solution, system)
    draft = get_draft_budget(p, design.stations, design.solution, system)

    pipe_text = system.pipes === nothing ? "any diameter" : "return $(system.pipes.syngas_return), reformer $(system.pipes.reformer), sleeve $(system.pipes.sleeve)"
    println(io, "Steel: $(system.steel_type). Pipes: $(pipe_text).\n")

    println(io, "### Hardware\n\n| Part | Size |\n|---|---|")
    for (label, value) in (
        ("Return pipe inner / outer diameter", @sprintf("%.1f / %.1f mm", 2e3 * p.syngas_return_pipe_inner_radius, 2e3 * p.syngas_return_pipe_outer_radius)),
        ("Return pipe plug diameter", p.syngas_return_plug_diameter > 0 ? @sprintf("%.1f mm, leaves a %.1f mm gap", 1e3 * p.syngas_return_plug_diameter, 1e3 * syngas_return_hydraulic_diameter(p) / 2) : "no plug"),
        ("Reformer tube inner / outer diameter", @sprintf("%.1f / %.1f mm (%.2f mm wall)", 2e3 * p.reformer_pipe_inner_radius, 2e3 * p.reformer_pipe_outer_radius, 1e3 * p.reformer_flue_gas_wall_thickness)),
        ("End cap thickness", @sprintf("%.1f mm", 1e3 * p.end_cap_thickness)),
        ("Bed gap", @sprintf("%.1f mm", 1e3 * p.reformer_gap)),
        ("Reactor length", @sprintf("%.0f mm", 1e3 * p.total_reactor_length)),
        ("Methane / hydrogen compressor power", @sprintf("%.0f / %.0f W", economics.methane_compressor_power, economics.hydrogen_compressor_power)),
        ("Flue gas gap / sleeve inner diameter", @sprintf("%.1f / %.1f mm", 1e3 * p.flue_gas_annulus_gap, 2e3 * p.sleeve_inner_radius)),
        ("Insulation outer diameter", @sprintf("%.0f mm", 2e3 * p.insulation_outer_radius)),
        ("Catalyst mass", @sprintf("%.2f kg", p.catalyst_mass)),
        ("Catalyst effective / sieve diameter", @sprintf("%.2f / %.2f mm", 1e3 * p.effective_catalyst_diameter, 1e3 * p.catalyst_sieve_diameter)),
        ("Combustor tube diameter × length", @sprintf("%.0f × %.0f mm", 2e3 * p.combustor_tube_radius, 1e3 * p.combustor_tube_length)),
        ("Combustor and cone height", @sprintf("%.0f mm", 1e3 * p.overall_combustor_height)),
        ("Fuel orifice diameter", @sprintf("%.2f mm", 1e3 * p.fuel_orifice_diameter)),
        ("Mixing tube diameter", system.air_supply == :blower ? "not needed, the blower supplies the primary air" : @sprintf("%.1f mm", 1e3 * p.mixing_tube_diameter)),
        ("Flame holder", @sprintf("%.0f holes of %.1f mm", p.flame_holder_hole_count, 1e3 * p.flame_holder_hole_diameter)),
        ("Dilution air port area", @sprintf("%.0f mm²", 1e6 * p.dilution_port_area)),
        ("Steam / fuel flow", @sprintf("%.3f / %.3f g/s", 1e3 * p.reformer_inlet_steam_mass_flow, 1e3 * p.fuel_mass_flow)),
        ("Primary / dilution air flow", @sprintf("%.3f / %.3f g/s", 1e3 * p.primary_air_mass_flow, 1e3 * (p.air_mass_flow - p.primary_air_mass_flow))),
    )
        println(io, "| $label | $value |")
    end

    # Size of the pressurized space, for the pressure vessel rules. The return pipe is inside it, so it isn't subtracted
    gauge_pressure = p.reformer_inlet_pressure - p.ambient_pressure
    println(io, @sprintf("| Inlet gauge pressure | %.2f bar (%.1f psig) |", gauge_pressure * 1e-5, gauge_pressure / 6894.76))
    println(io, @sprintf("| Pressurized internal diameter / volume | %.0f mm / %.1f L |", 2e3 * p.reformer_pipe_inner_radius, 1e3 * pi * p.reformer_pipe_inner_radius^2 * p.total_reactor_length))

    println(io, "\n### Performance\n\n| Result | Value |\n|---|---|")
    for name in keys(design.results)
        println(io, "| $(RESULT_LABELS[name][1]) | $(show_result(name, design.results[name])) |")
    end

    # Equipment items are given before equipment_cost_uncertainty, which is 1 in a nominal design
    println(io, "\n### Cost over $(round(Int, p.economic_running_time / 3600)) h\n")
    println(io, "Shares of the main rows are of the total cost. Shares of the \"of which\" rows are of the equipment cost.\n")
    println(io, "| Item | USD | USD/kg H2 | Share | Fixed or varies with |\n|---|---|---|---|---|")

    total_cost = economics.cost_per_kg_hydrogen * economics.hydrogen_produced

    equipment_items = (
        ("combustor and burner", p.fixed_combustor_cost, "Fixed"),
        ("boiler, base price", p.fixed_steam_boiler_cost, "Fixed"),
        ("boiler, size dependent part", economics.boiler_cost - p.fixed_steam_boiler_cost, "Steam heat (kW)"),
        ("$(system.steel_type) steel, fabricated", economics.steel_cost, "Steel mass"),
        ("catalyst", economics.catalyst_cost, "Catalyst mass"),
        ("insulation", economics.insulation_cost, "Insulation volume"),
        ("chimney", economics.chimney_cost, "Chimney height, not reactor size"),
        ("blower", economics.blower_cost, "Fixed"),
        ("methane compressor", economics.methane_compressor_cost, "Shaft power^$(p.compressor_cost_exponent)"),
        ("hydrogen compressor", economics.hydrogen_compressor_cost, "Shaft power^$(p.compressor_cost_exponent)"),
    )
    running_items = (
        ("Feed gas", economics.feed_cost, "Methane feed"),
        ("Fuel gas", economics.fuel_cost, "Fuel flow"),
        ("Boiler gas", economics.steam_cost, "Steam flow"),
        ("Water", economics.water_cost, "Steam flow"),
        ("Blower electricity", economics.blower_electricity_cost, "Air flow and pressure drop, but never below the minimum power"),
        ("Methane compression electricity", economics.methane_compression_cost, "Methane feed and inlet pressure"),
        ("Hydrogen compression electricity", economics.hydrogen_compression_cost, "Hydrogen flow and outlet pressure"),
    )

    cost_row(label, cost, whole, varies_with) = println(io, @sprintf("| %s | %.0f | %.3f | %.1f%% | %s |", label, cost, cost / economics.hydrogen_produced, 100 * cost / whole, varies_with))

    cost_row("**Equipment**", economics.equipment_cost, total_cost, "")
    for (label, cost, varies_with) in equipment_items
        cost > 0 && cost_row("  of which " * label, cost, economics.equipment_cost, varies_with)
    end
    for (label, cost, varies_with) in running_items
        cost > 0 && cost_row(label, cost, total_cost, varies_with)
    end
    cost_row("**Total**", total_cost, total_cost, "")

    println(io, "\n### Flue gas pressure budget\n\n| Item | Pa |\n|---|---|")
    for (label, value) in (("Draft", draft.draft), ("Blower, available", draft.available - draft.draft), ("Annulus friction", -draft.annulus_friction), ("Worse air branch (flame holder, or dilution ports)", -draft.branch_drop), ("Acceleration through the flame", -draft.flame_acceleration), ("Turns around the cone", -draft.turning_losses), ("Chimney", -draft.chimney_losses), ("**Margin**", draft.margin))
        println(io, @sprintf("| %s | %.1f |", label, value))
    end

    violations = get_limit_violations(p, design.results, system)
    crossed = [string(name) for name in keys(violations) if violations[name] > 1e-6]
    system.air_supply == :blower && println(io, @sprintf("\nThe blower runs at %.0f Pa and draws %.0f W.", draft.blower_pressure_needed, draft.blower_power))

    println(io, "\nLimits crossed by the nominal design: ", isempty(crossed) ? "none" : join(crossed, ", "))

    return String(take!(io))
end

# What a machine shop needs. Lengths are the working length only: whatever the top connections need has to be added
function cut_list(design, system)
    p = design.p
    io = IOBuffer()
    name(part) = system.pipes === nothing ? "–" : "NPS " * getfield(system.pipes, part)

    pipe_row(label, size, inner_radius, wall_thickness, length) = println(io, @sprintf("| %s | %s | %.1f | %.2f | %.1f | %.0f |", label, size, 2e3 * (inner_radius + wall_thickness), 1e3 * wall_thickness, 2e3 * inner_radius, 1e3 * length))

    println(io, "| Part ($(system.steel_type) stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |\n|---|---|---|---|---|---|")
    pipe_row("Return pipe", name(:syngas_return), p.syngas_return_pipe_inner_radius, p.syngas_return_wall_thickness, p.total_reactor_length)
    pipe_row("Reformer tube", name(:reformer), p.reformer_pipe_inner_radius, p.reformer_flue_gas_wall_thickness, p.total_reactor_length)
    pipe_row("Sleeve", name(:sleeve), p.sleeve_inner_radius, p.sleeve_wall_thickness, p.total_reactor_length)
    println(io, @sprintf("| Bottom end cap, flat disc | – | %.1f | %.1f thick | – | – |", 2e3 * p.reformer_pipe_outer_radius, 1e3 * p.end_cap_thickness))

    println(io, @sprintf("\nGrate: the bottom %.0f mm of the return pipe is perforated, with holes smaller than the catalyst (%.1f mm sieve size).", 1e3 * p.endcap_region_length, 1e3 * p.catalyst_sieve_diameter))

    return String(take!(io))
end

function monte_carlo_report(monte_carlo, p, system)
    io = IOBuffer()
    solved = findall(!isnothing, monte_carlo.results)
    n = length(solved)

    println(io, "$(length(monte_carlo.results)) runs, $(length(monte_carlo.results) - n) could not be solved (left out of the table below).\n")
    n < 3 && return String(take!(io))

    column(name) = [monte_carlo.results[k][name] for k in solved]

    println(io, "| Result | Nominal | P05 | P50 | P95 |\n|---|---|---|---|---|")
    for name in (:cost_per_kg_hydrogen, :methane_conversion, :hydrogen_kg_per_day, :peak_tube_wall_temperature, :creep_life_over_design_life, :peak_sleeve_temperature, :bed_outlet_temperature, :syngas_outlet_temperature, :reformer_pressure_drop, :exhaust_temperature, :draft_margin, :return_pipe_carbon_activity)
        v = column(name)
        println(io, "| $(RESULT_LABELS[name][1]) | ", join([show_result(name, x) for x in (monte_carlo.nominal[name], quantile(v, 0.05), quantile(v, 0.5), quantile(v, 0.95))], " | "), " |")
    end

    println(io, "\n| Limit | Runs that cross it |\n|---|---|")
    percent(v) = @sprintf("%.0f%%", 100 * count(v) / n)
    println(io, "| Conversion below $(round(Int, 100 * p.minimum_methane_conversion))% | $(percent(column(:methane_conversion) .< p.minimum_methane_conversion)) |")
    println(io, "| Tube wall above its sizing temperature, $(round(Int, p.guessed_flue_gas_max_wall_temperature - 273.15)) °C | $(percent(column(:peak_tube_wall_temperature) .> p.guessed_flue_gas_max_wall_temperature)) |")
    println(io, "| Creep life shorter than the creep design life | $(percent(column(:creep_life_over_design_life) .< 1)) |")
    println(io, "| Sleeve above $(round(Int, p.maximum_sleeve_temperature - 273.15)) °C | $(percent(column(:peak_sleeve_temperature) .> p.maximum_sleeve_temperature)) |")
    println(io, "| Not enough draft | $(percent(column(:draft_margin) .< 0)) |")

    println(io, "\nInputs that matter most (rank correlation, +1 rises with the input, -1 falls):\n")
    targets = (:cost_per_kg_hydrogen, :methane_conversion, :peak_tube_wall_temperature, :draft_margin)
    names = collect(keys(monte_carlo.inputs[1]))
    correlations = Dict((name, target) => rank_correlation([monte_carlo.inputs[k][name] for k in solved], column(target)) for name in names, target in targets)

    println(io, "| Input | ", join([RESULT_LABELS[target][1] for target in targets], " | "), " |\n|---|", repeat("---|", length(targets)))
    for name in first(sort(names, by = name -> -maximum(abs(correlations[(name, target)]) for target in targets)), 10)
        println(io, "| `$name` | ", join([@sprintf("%+.2f", correlations[(name, target)]) for target in targets], " | "), " |")
    end

    return String(take!(io))
end

function write_station_csv(path, design)
    open(path, "w") do io
        println(io, "station,distance_from_top_mm,bed_temperature_C,syngas_temperature_C,flue_gas_temperature_C,tube_inner_wall_C,tube_outer_wall_C,sleeve_C,bed_pressure_bar,conversion_percent,hydrogen_mass_fraction,heat_from_flue_gas_W,heat_from_syngas_W,bed_radial_conductivity_W_mK")

        inlet_methane = design.stations.reformer[1].mass_fractions.methane

        for (i, station) in enumerate(design.stations.reformer)
            flue_gas_station = design.stations.flue_gas[i]
            syngas_temperature = i <= length(design.stations.syngas_return) ? design.stations.syngas_return[i].temperature - 273.15 : NaN

            println(io, join(round.((i, 1e3 * station.distance_from_top, station.temperature - 273.15, syngas_temperature, flue_gas_station.temperature - 273.15,
                station.tube_inner_wall_temperature - 273.15, station.tube_outer_wall_temperature - 273.15, flue_gas_station.sleeve_temperature - 273.15,
                station.pressure * 1e-5, 100 * (1 - station.mass_fractions.methane / inlet_methane), station.mass_fractions.hydrogen,
                station.heat_from_flue_gas, station.heat_from_syngas, station.effective_radial_conductivity), digits = 4), ","))
        end
    end

    return path
end

function write_monte_carlo_csv(path, monte_carlo)
    open(path, "w") do io
        result_names = keys(monte_carlo.nominal)
        println(io, "run,message,", join(["in_$(name)" for name in keys(monte_carlo.inputs[1])], ","), ",", join(result_names, ","))

        for k in eachindex(monte_carlo.results)
            result = monte_carlo.results[k]
            result_values = result === nothing ? fill("", length(result_names)) : string.(values(result))
            println(io, k, ",", replace(monte_carlo.messages[k], r"[\r\n,]+" => " "), ",", join(values(monte_carlo.inputs[k]), ","), ",", join(result_values, ","))
        end
    end

    return path
end
