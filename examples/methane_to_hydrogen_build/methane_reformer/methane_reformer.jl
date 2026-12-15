using UnitfulAssets

system = (
    main_gas_coolprop_fluid = "methane"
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
    surface_atoms_of_nickel_per_g_of_catalyst = (
        low = 1.0e19u"1/g",
        high = 1.0e20u"1/g",
        nominal = 5.0e19u"1/g",
        type = :parameter,
        worst_case = :low
    )
)

#= Architectural Decision:
    All unit ops will have these three parameters:
        - max_run_time
        - cost_per_service (based on materials used and labour hours per service)
        - service_duration
=#
    

properties = ComponentVector(
    # Catalyst Properties:
    catalyst_mass_required = 0.0u"kg", #sized
    avogadros_number = 6.022e23u"1/mol",
    surface_moles_of_nickel_per_g_of_catalyst = 0.0u"mol/g",
    sulfur_atoms_deactivation_per_atom_of_nickel = 0.5u"1/1", #could be an uncertainty, but it's not that significant

    active_site_fraction_at_replacement = 0.5, #THIS PARAMETER IS VERY IMPORTANT!!!

    # Catalyst Cost:
    catalyst_material_cost_per_kg = 0.0u"USD/kg",
    catalyst_creation_work_per_kg = 3.0u"hr/kg",
    catalyst_service_duration = 3.0u"hr",
    catalyst_labour_hours_per_service = 2.0u"hr",
    catalyst_creation_cost = 0.0u"USD",

    # Overall Unit Properties:
    methane_reformer_capex = 0.0u"USD",
    methane_reformer_opex = 0.0u"USD/s",
)

optimized_parameters = (
    # Example: 
    #=
    channel_width_along_hot_wall = (
        min = 0.5u"mm",
        max = 3.0u"mm",
        guess = 1.0u"mm"
    ),
    =#

)

margins = (
    # Example:
    #=
    wall_thermal_stress_margin = (
        desired = 1.5,
        type = :rated_against, #I think we're always going to be using rated aganst since we're doing Monte-Carlo anyways
    ),
    =#
    methane_reformer_service_time_margin = (
        desired = 1.5,
        type = :rated_against
    )
)

function methane_reformer_update_properties!(p, system)

    p.surface_moles_of_nickel_per_g_of_catalyst = p.surface_atoms_of_nickel_per_g_of_catalyst / p.avogadros_number #convert atoms of nickel active sites to moles of nickel active sites
end

function catalyst_material_cost_per_kg!(p, system)
    p.catalyst_material_cost_per_kg = 1.0 #probably based on an external excell sheet
end

function methane_reformer_catalyst_creation_cost(p, system)
    catalyst_labour_costs_per_kg = p.labour_cost_per_hour * (p.catalyst_creation_work_per_kg)

    p.catalyst_creation_cost = p.catalyst_mass_required * (p.catalyst_material_cost_per_kg + catalyst_labour_costs_per_kg)
end

function methane_reformer_capex!(p, system)
    p.methane_reformer_capex += p.catalyst_creation_cost
end

function methane_reformer_catalyst_deactivation_costs!(p, system)
    # Catalyst Deactivation Logic START
    # this funciton should be called after the required kg of catalyst is determined
    total_sulfur_molar_flow = p.main_stream.molar_flows.hydrogen_sulfide + p.main_stream.molar_flows.tbm

    moles_of_active_surface_nickel_avaliable = p.catalyst_mass_required * p.surface_moles_of_nickel_per_g_of_catalyst
    moles_of_deactivation_per_s = p.active_site_fraction_at_replacement / total_sulfur_molar_flow

    deactivation_time = (1 - p.catalyst_active_to_inactive_sites_fraction_at_replacement) * moles_of_active_surface_nickel_avaliable / moles_of_deactivation_per_s

    p.methane_reformer_max_run_time = deactivation_time
    p.methane_reformer_service_time_margin = p.methane_reformer_max_run_time / p.plant_turnaround_interval

    # Notice that this does not take into account plant downtime since we're taking that into account later
    service_labour_costs = p.labour_cost_per_hour * p.catalyst_labour_hours_per_service
    service_material_costs = p.catalyst_creation_cost

    p.methane_reformer_cost_per_service = service_labour_costs + service_material_costs
end

function methane_reformer_economics!(p, system)
    # Economics functions are called once the entire flowsheet is done solving
    catalyst_material_cost_per_kg!(p, system)
    catalyst_creation_cost!(p, system)
    methane_reformer_catalyst_deactivation_costs!(p, system)
end