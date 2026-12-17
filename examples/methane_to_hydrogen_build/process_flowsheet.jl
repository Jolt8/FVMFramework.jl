using Revise
using FVMFramework
using Unitful
using UnitfulAssets
using OrderedCollections
using ComponentArrays
using CoolProp

system = (
    main_gas_coolprop_fluid = "methane",
    use_tariff_pollutant_mass_fractions = true,
    size_activated_carbon_for_desired_research_saturation_time = false, # false sizes for plant_turnaround_interval
);

uncertainties = (
    # Example:
    #=
    bartz_heat_flux_correlation_uncertainty = (
        low = 0.6,
        high = 1.3,
        nominal = 1.0,
        type = (:model, :parameter, or :parameter_modifier),
        worst_case = (:high or :low)
    ),
    =#
)

properties = ComponentVector(
    main_stream = (
        mass_flow = 0.0u"kg/s", #updated in update_system_level_properties
        temperature = 21.0u"°C",
        pressure = 1.14u"bar",
        dynamic_viscosity = 0.0u"Pa*s",
        density = 0.0u"kg/m^3",
        mass_fractions = (
            methane = 0.8901,
            ethane = 0.0530,
            propane = 0.0155,
            nitrogen = 0.0164,
            carbon_dioxide = 0.0181,
            butane = 0.0068,      # surrogate for C4+
            hydrogen_sulfide = 0.0,
            tbm = 0.0
        ),
        operating_pollutant_mass_fractions = (
            hydrogen_sulfide = 1.5e-6,
            tbm = 1.7e-5, #TBM is usually used as a surrogate for other mercaptans, so we're going to use it here as well
        ),
        tariff_pollutant_mass_fractions = (
            hydrogen_sulfide = 8.3e-6,
            tbm = 6.8e-5
        ),
    ),


    # MAIN ECONOMIC OPTIMIZATION VARIABLE
    # time between plant shutdowns to service all the components
    # usually, you want to constrain all unit operations so that they can run continuously at least longer than this turnaround interval
    plant_turnaround_interval = 1.0u"yr",

    # Other Economic Variables:
    plant_revenue_per_s = 0.0u"USD/s",
)

Revise.includet(joinpath(@__DIR__, "variable_methods/uncertainties/uncertainty_helper_functions.jl"))
properties = add_uncertainties_to_properties(properties, uncertainties)

optimized_parameters = (
    # Example: 
    #=
    channel_width_along_hot_wall = (
        min = 0.5u"mm",
        max = 3.0u"mm",
        guess = 1.0u"mm"
    ),
    =#
    main_stream_inlet_mass_flow = (
        min = 1.0e-5u"kg/s",
        max = 3.0e-4u"kg/s",
        guess = 3.0e-5u"kg/s"
    ),

)

Revise.includet(joinpath(@__DIR__, "variable_methods/optimized_parameters/optimized_parameter_helper_functions.jl"))
properties = add_optimized_parameters_to_properties(properties, optimized_parameters)

margins = (
    # Example:
    #=
    wall_thermal_stress_margin = (
        desired = 1.5,
        type = :rated_against, #I think we're always going to be using rated aganst since we're doing Monte-Carlo anyways
    ),
    =#
)

Revise.includet(joinpath(@__DIR__, "variable_methods/margins/margin_helper_functions.jl"))
properties = add_margins_to_properties(properties, margins)

function update_main_stream_properties(p, system)
    # pure methane is used as a surrogate for the natural gas mixture
    # p is already unitless base SI here (K, Pa absolute), which is what CoolProp expects
    temperature = p.main_stream.temperature
    pressure = p.main_stream.pressure

    p.main_stream.dynamic_viscosity = PropsSI("viscosity", "T", temperature, "P", pressure, system.main_gas_coolprop_fluid)
    p.main_stream.density = PropsSI("D", "T", temperature, "P", pressure, system.main_gas_coolprop_fluid)
end

function update_inlet_pollutant_mass_fractions(p, system)
    pollutant_mass_fractions = if system.use_tariff_pollutant_mass_fractions
        p.main_stream.tariff_pollutant_mass_fractions
    else
        p.main_stream.operating_pollutant_mass_fractions
    end

    p.main_stream.mass_fractions.hydrogen_sulfide = pollutant_mass_fractions.hydrogen_sulfide
    p.main_stream.mass_fractions.tbm = pollutant_mass_fractions.tbm
end

function update_properties!(p, system)
    p.main_stream.mass_flow = p.main_stream_inlet_mass_flow
    update_inlet_pollutant_mass_fractions(p, system)
    update_main_stream_properties(p, system)
end


#properties that are going to be required in future models but I want to lay them out right now:
#=
reformer_uncertainties = ComponentVector(
    #=
    reformer_catalyst_poison_capacity = (
        low = 0.6,
        high = 1.3,
        nominal = 1.0,
        type = (:model, :parameter, or :parameter_modifier),
        worst_case = (:high or :low)
    ),
    =#
    reformer_catalyst_poison_capacity = (
        low = 0.6,
        high = 1.3,
        nominal = 1.0,
        type = (:model, :parameter, or :parameter_modifier),
        worst_case = (:high or :low)
    ),
)
=#





#=
# Example of the service part of the plant economics
function plant_economics!(p, units)
    turnarounds_per_year = 1 / p.turnaround_interval

    service_duration = maximum(u.service_duration for u in units)
    labour_hours_per_turnaround = sum(u.labour_hours_per_service for u in units)
    materials_cost_per_turnaround = sum(u.materials_cost_per_service for u in units)

    lost_margin_per_turnaround = service_duration * p.margin_per_hour + p.startup_shutdown_cost

    p.maintenance_opex = turnarounds_per_year * (
        lost_margin_per_turnaround +
        labour_hours_per_turnaround * p.labour_cost_per_hour +
        materials_cost_per_turnaround
    )
end
=#

Revise.includet(joinpath(@__DIR__, "activated_carbon_filter/activated_carbon_filter.jl"))
properties = merge_properties(properties, activated_carbon_filter_properties)
properties = add_uncertainties_to_properties(properties, activated_carbon_filter_uncertainties)
properties = add_optimized_parameters_to_properties(properties, activated_carbon_filter_optimized_parameters)
properties = add_margins_to_properties(properties, activated_carbon_filter_margins)

p = ustrip.(upreferred.(properties)) # unitless base SI

update_process_properties(p, system)
activated_carbon_filter!(p, system)
