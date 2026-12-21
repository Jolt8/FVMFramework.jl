using Unitful
using ComponentArrays

include("create_blank_stations.jl")
include("combustor_geometry.jl")
include("combustion_gas_properties.jl")
include("reforming_gas_properties.jl")

system = (
    main_gas_coolprop_fluid = "methane",
    use_pure_methane = false,
    n_stations = 100, # reformer, syngas return and flue gas stations have to be the same or else conducting heat between them would be quite challenging
    n_combustor_tube_stations = 5,
    n_cone_passage_stations = 10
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
    bed_void_fraction = (
        low = 0.36,
        high = 0.42,
        nominal = 0.39,
        type = :parameter,
        worst_case = :low
    ),
    catalyst_particle_density = (
        low = 1500.0u"kg/m^3",
        high = 2300.0u"kg/m^3",
        nominal = 1800.0u"kg/m^3"
    ),
    reforming_mixture_conductivity_uncertainty = (
        low = 0.9,
        high = 1.1,
        nominal = 1.0,
        type = :parameter_modifier,
        worst_case = :high #kinda ambiguous whether this is low or high
    )
)

syngas_return_stations, reformer_stations, reformer_endcap_stations, flue_gas_stations, combustor_stations = create_stations(system)

properties = ComponentVector(
    reformed_methane_mass_flow = 3.6e-5u"kg/s", # Main sizing parameter

    molecular_weights = (
        methane = 16.04u"g/mol",
        water = 18.01u"g/mol",
        carbon_monoxide = 28.01u"g/mol",
        carbon_dioxide = 44.01u"g/mol",
        hydrogen = 2.02u"g/mol",
        air = 28.965u"g/mol"
    ),
    primary_smr_heat_of_reaction = 206.0u"kJ/mol",
    methane_combustion_lhv = -802.3u"kJ/mol",
    air_oxygen_mass_fraction = 0.2314,
    air_oxygen_mole_fraction = 0.2095,
    combustor_inlet_temperature = 293.0u"K", # Temperature of combustor reactants before they combust
    
    # To avoid a root find that would require marching the entire solver again with a wall thickness, we instead just use this 
    guessed_reformer_flue_gas_wall_thickness = 5.0u"mm",
    # The deflector cone covers the reformer's end cap so no heat passes through it, measured from the vertical axis
    # Fixed rather than optimized: with a straight frustum outer wall, 45 deg with zero standoff gave the most even flow area along the passage
    deflector_cone_half_angle = 45.0u"°",
    # Height of the cone tip above the combustor tube's exit plane, in tube radii (see size_combustor_geometry!)
    cone_tip_standoff_over_tube_radius = 0.0,
    minimum_combustor_tube_diameter = 10.0u"mm", # PLACEHOLDER: below this, flame quenching is a risk
    combustor_inlet_pressure = 1.0u"atm",

    syngas_return_stations = syngas_return_stations,
    reformer_stations = reformer_stations,
    reformer_endcap_stations = reformer_endcap_stations,
    flue_gas_stations = flue_gas_stations,
    combustor_stations = combustor_stations,


    # Cached Properties:
    combustor_outlet_temperature = 0.0u"K",
)

optimized_parameters = (
    steam_to_carbon_ratio = (
        min = 2.5,
        max = 3.5,
        guess = 3.0
    ),

    reformer_syngas_wall_thickness = (
        min = 1.0u"mm",
        max = 10.0u"mm",
        guess = 5.0u"mm",
    ),
    
    # I was going to size other things around this variable, but I don't think that's actually the right approach
    # Since both reactor length and reactor cross sectional area are both the variables that primarily control this and due to the fact that you cannot easily create a variable that is the 
    # ratio between the reactor length and the reactor's cross sectional area. This would be my usual approach to size to a desired conversion, but it doesn't work here because the system is 
    # highly coupled and you can't have a single infinitely variable parameter that will always result in the same methane conversion
    #=desired_methane_conversion = (
        min = 0.70,
        max = 0.95,
        guess = 0.80
    ),=#

    
    #=
    # I actually have a feeling that making other parameters sized to this input is going to be impossible, so we're not going to use this
    # Actually, I guess we could use this if we *just* adjust fuel mass flow, but I don't like that that much
    desired_combustion_lhv_utilization = (
        min = 0.5,
        max = 0.9,
        guess = 0.7
    ),
    =#

    # Instead, let's use our desired methane conversion to get the ideal amount of methane and air required, and then use a parameter that sets how much extra fuel mass flow we use
    # This is assuming that all of the fuel + air combustion's heat of reaction is used to drive the same amount of SMR reactions
    # This does not take into account sensible heating or steam vaporization, it's just the SMR heat of reaction required
    # So we just take our methane flow, convert it to moles of SMR reaction happening per second, multiply by SMR heat of reaction, and use methane + oxygen combustion to determine methane mass flow
    # then we use the excess_air_ratio to get the actual mass flow of the combustion gases required
    extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = (
        min = 1.0,
        max = 3.0,
        guess = 1.3
    ),

    # 1 is stoichiometric, > 1 is lean
    excess_air_ratio = (
        min = 1.0,
        max = 2.0,
        guess = 1.3,
    ),

    # To reduce parameters, the combustor tube, the cone passage and the flue gas annulus all use this one mass flux, so they all have the same flow area
    # TODO: check if this is optimal enough or if having a higher or lower mass flux in the tube relative to the flue gas flow tube would be optimal
    combustor_section_inlet_mass_flux = (
        min = 0.2u"kg/(m^2*s)",
        max = 3.0u"kg/(m^2*s)",
        guess = 0.5u"kg/(m^2*s)"
    ),

    # Kept for later, when the combustor tube gets its own mass flux (see combustor_tube_flow_area in size_combustor_geometry!)
    #=burner_port_mass_flux = (
        min = 0.2u"kg/(m^2*s)",
        max = 3.0u"kg/(m^2*s)",
        guess = 0.5u"kg/(m^2*s)"
    ),=#

    # Main flame residence time knob
    combustor_tube_length_to_diameter_ratio = (
        min = 1.0,
        max = 6.0,
        guess = 2.0
    ),

    reformer_inlet_pressure = (
        min = 1.0u"bar",
        max = 20.0u"bar",
        guess = 15.0u"bar", #cheap espresso pumps run at this pressure, so 15 bar seems ideal unless the final model tells us that a lower or higher pressure is really worth it
    ),

    # Oh, I just realized something, the geometry for when the reacting gas curves around and goes to the syngas return pipe is actually kinda important
    # We have to decide where the catalyst will go up to around that bend
    # My vote is to have it so that the catalyst goes all the way around the bed, but stop right at the boundary between the syngas return pipe inlet
        # In hindsight, this is kinda obvious
    # My reasoning is that if we had the catalyst go so that it didn't even go around the bend even slightly, then the syngas would be heated up more unnecessarily.
    # On second thought, I think just sizing based on length to diameter ratio is much more intuitive
    # Update: instead of using reformer_section_length_to_diameter_ratio, we're instead going to use 
    catalyst_mass_per_molar_methane_feed = (
        min = 18.0u"kg/(mol/s)",
        max = 120.0u"kg/(mol/s)",
        guess = 50.0u"kg/(mol/s)"
    ),

    catalyst_particle_diameter = (
        min = 0.5u"mm",
        max = 3.0u"mm",
        guess = 2.0u"mm"
    ),
    
    # We will convert this residence time to face velocity later
    # I don't like this because the varying inlet temperature and pressure make this slightly ambiguous, so we're using mass flux instead
    #=reformer_section_inlet_face_velocity = (
        min = 0.01u"m/s",
        max = 10.0u"m/s",
        guess = 0.1u"m/s",
    ),=#

    # REMEMBER: Since it's superficial mass flux, it doesn't take into account packing media porosity (assumes the pipe is empty)
    reformer_section_inlet_superficial_mass_flux = (
        min = 0.1u"kg/(m^2*s)",
        max = 0.4u"kg/(m^2*s)",
        guess = 0.25u"kg/(m^2*s)"
    ),

    # I'm not entirely sure if it would be possible to pick a desired syngas outlet temperature 
    # the only way we could realistically achieve that is by also having the syngas outlet temperature affect the reformer_section_length
    # that would be quite tricky because then the combustion source outlet temperature would have to be close to the desired syngas outlet temperature
    # tricky tricky...
    # Oh shit, we can't even use this, we need to know the volumetric flow and that requires getting density, but we don't know the density of the gases as they're about to reach the syngas return section
    # the only way this could be solved would be with a root solve
    #=syngas_return_section_inlet_face_velocity = (
        min = 0.01u"m/s",
        max = 10.0u"m/s",
        guess = 0.1u"m/s"
    ),=#

    syngas_return_section_inlet_mass_flux = (
        min = 2.0u"kg/(m^2*s)",
        max = 30.0u"kg/(m^2*s)",
        guess = 10.0u"kg/(m^2*s)"
    ),
)

margins = (
    # Example:
    #=
    wall_thermal_stress_margin = (
        desired = 1.5,
        type = :rated_against, #I think we're always going to be using rated aganst since we're doing Monte-Carlo anyways
    ),
    =#
    
)


#= 
The Plan:
    - Size methane reformer first with an assumed steam inlet temperature (we'll design the boiler later based on the required steam flow)
    - Then we have to evaluate the trade offs between these factors:
        - burning more methane to raise temperatures along the catalyst bed
        - making the catalyst bed longer
        - reducing the face velocity of the methane through the tubes
    - Use 1D marching flow with probably 2 root finds (1 for enforcing physics and 1 for sizing):
        Outer root solve:
            - Converges temperature of gas traveling from the reformer to syngas heat exchange specifications
        Inner root solve:
            - Converges either:
                - length of reformer section (very slightly longer than the syngas return section) (this would then have to be the outer loop)
                - amount of methane and air delivered 
                    - this could probably also be loosely sized through the expected heat demand and then we use cross sectional area to exactly reach the desired_combustion_lhv_utilization
                    - If we do this, this would be the first time I've used a loose sizing rule in an exact model
                - cross sectional area of burner section / face velocity of burner


Notes:
    - We can control the speed of the syngas in the central syngas heat exchange pipe by changing the area between the reformer section and the syngas heat exchanger section
    - We should probably use a steady-state equilibrium relaxation model using NASA CEA for the flame temperature gradient
        - This might be a little tricky to use since the system will be steady-state
    - Perhaps we should resolve the above sizing issues by setting a desired percent LHV extracted from combustion parameter
=#




function size_smr_initial_inputs!(p, system)
    # Determining the steam, methane and total mass flow required for SMR
    p.reformer_inlet_steam_mass_flow = ((p.reformed_methane_mass_flow / p.molecular_weights.methane) * p.steam_to_carbon_ratio) * p.molecular_weights.water

    p.reformer_inlet_mass_flow = p.reformed_methane_mass_flow + p.reformer_inlet_steam_mass_flow

    p.reformer_inlet_mass_fractions.methane = p.reformed_methane_mass_flow / p.reformer_inlet_mass_flow
    p.reformer_inlet_mass_fractions.water = p.reformer_inlet_steam_mass_flow / p.reformer_inlet_mass_flow
end

function size_combustion_initial_inputs!(p, system)
    # Determining the methane and air mass flow required for the combustor section
    smr_reactions_per_second_by_mole = ((p.reformer_inlet_mass_flow * p.reformer_inlet_mass_fractions.methane) / p.molecular_weights.methane) * p.desired_methane_conversion

    required_smr_reaction_wattage = smr_reactions_per_second_by_mole * p.primary_smr_heat_of_reaction

    ideal_methane_molar_flow = required_smr_reaction_wattage / abs(p.methane_combustion_lhv)

    p.fuel_mass_flow = (ideal_methane_molar_flow * p.molecular_weights.methane) * p.extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat

    actual_combustion_reactions_per_second = p.fuel_mass_flow / p.molecular_weights.methane

    required_oxygen_molar_flow = 2.0 * actual_combustion_reactions_per_second * p.excess_air_ratio

    p.air_mass_flow = (required_oxygen_molar_flow / p.air_oxygen_mole_fraction) * p.molecular_weights.air

    p.combustor_mass_flow = p.fuel_mass_flow + p.air_mass_flow
end

function size_reformer_endcap_geometry!(p, system)
    # Since the reforming gas loops around to the syngas return, we have to account for this in the length 
    # We're going to have it so that the distance between the bottom of the syngas return pipe and the bottom of the reformer pipe is the same distance as the 
    # distance between the syngas return wall and the reformer section's outer wall
    # hmmm, I just realized that if the reformer tube forms a sharp 90deg turn, the velocity there would slightly drop
    # I don't want to manufacture a hemispherical bottom cap, so we should probably account for this
    # I think we should divide this up into four sections (each a right triangle) that do not interact with the syngas tube
    distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom = p.reformer_section_outer_wall_radius - p.reformer_section_inner_wall_radius

    flow_path_vertical_length = 2 * distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom
    flow_path_horizontal_length = (p.reformer_section_outer_wall_radius + p.reformer_section_inner_wall_radius) / 2
    flow_path_length = flow_path_vertical_length + flow_path_horizontal_length

    straight_annulus_area = pi * (p.reformer_section_outer_wall_radius^2 - p.reformer_section_inner_wall_radius^2)
    #diagonal_annulus_area = 
    #SCREW IT, I'm just going to use the annulus area even though this is less accurate

    # Station 1: under the annulus, flowing down
    p.reformer_endcap_stations[1].length = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom / 2
    p.reformer_endcap_stations[1].cross_sectional_area = straight_annulus_area
    p.reformer_endcap_stations[1].syngas_return_shared_wall_area = 0.0u"m^2"
    p.reformer_endcap_stations[1].flue_gas_shared_wall_area = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom * 2 * pi * p.reformer_section_outer_wall_radius

    # Station 2: under the annulus, turning inward
    p.reformer_endcap_stations[2].length = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom / 2
    p.reformer_endcap_stations[2].cross_sectional_area = straight_annulus_area
    p.reformer_endcap_stations[2].syngas_return_shared_wall_area = 0.0u"m^2"
    p.reformer_endcap_stations[2].flue_gas_shared_wall_area = straight_annulus_area

    # We're not actually going to have stations 3 and 4, we're instead going to place a grate inline with the syngas return pipe's wall
    p.total_endcap_length = sum(station.length for station in p.reformer_endcap_stations)
    p.total_endcap_volume = sum(station.length * station.cross_sectional_area for station in p.reformer_endcap_stations)
end

function size_bed_length_from_catalyst_mass!(p, system)
    p.catalyst_bulk_density = p.catalyst_particle_density * (1 - p.bed_void_fraction)

    feed_methane_molar_flow = (p.reformer_inlet_mass_flow * p.reformer_inlet_mass_fractions.methane) / p.molecular_weights.methane

    required_catalyst_volume = (p.catalyst_mass_per_molar_methane_feed * feed_methane_molar_flow) / p.catalyst_bulk_density

    straight_bed_required_catalyst_volume = required_catalyst_volume - p.total_endcap_volume

    p.bed_length = straight_bed_required_catalyst_volume / p.reformer_section_area
end

function _march_catalyst_bed!(du, u, p, system)
    combustor_mass_fractions = combustion_product_mass_fractions(p)

    # We can retrive the combustor's outlet temperature from p since it was previously updated with:
    # p.combustor_outlet_temperature = combustion_adiabatic_flame_temperature(p, combustor_mass_fractions)

    reformer_mass_fractions = reforming_inlet_mass_fractions(p)

    # Syngas return and flue gas flow opposite to the reformer, so their stations are walked in reverse
    for (syngas_return_station, reformer_station, flue_gas_station) in zip(reverse(p.syngas_return_stations), p.reformer_stations, reverse(p.flue_gas_stations))
        
        
        # Don't forget to include the reformer_endcap_stations as well!
    end
end

function size_methane_reformer!(p, system)
    p.syngas_return_section_area = p.reformer_inlet_mass_flow / p.syngas_return_section_inlet_mass_flux

    p.syngas_return_section_radius = sqrt(p.syngas_return_section_area / pi)

    p.reformer_section_inner_wall_radius = p.syngas_return_section_radius + p.reformer_syngas_wall_thickness
    
    p.reformer_section_area = p.reformer_inlet_mass_flow / p.reformer_section_inlet_superficial_mass_flux

    p.reformer_section_outer_wall_radius = sqrt(p.reformer_section_area / pi + p.reformer_section_inner_wall_radius^2)

    # We can't determine the geometry of the flue gas section because we're going to be sizing the wall thickness between the reformer section and flue gas section
    # This is slightly tricky because we'd need to march the combustor section and flue gas section before we've determined its wall area and the jacket area
    # We may honestly just want to add an assumed wall thickness here so we don't need another root solve here
    # Claude ran some rough numbers, and the wall thickness doesn't affect heat transfer that much, so we'll just use an assumed wall thickness

    p.flue_gas_section_inner_wall_radius = p.reformer_section_outer_wall_radius + p.guessed_reformer_flue_gas_wall_thickness

    p.flue_gas_section_area = p.combustor_mass_flow / p.combustor_section_inlet_mass_flux

    # Sizes the combustor tube, the cone passage and the flue gas annulus (including flue_gas_section_outer_wall_radius)
    combustor_profile_points = size_combustor_geometry!(p, system)

    size_reformer_endcap_geometry!(p, system)
    size_bed_length_from_catalyst_mass!(p, system)

    for reformer_station in p.reformer_stations
        reformer_station.length = p.bed_length / system.n_stations
        reformer_station.cross_sectional_area = p.reformer_section_area
        reformer_station.syngas_return_shared_wall_area = 2 * pi * p.reformer_section_inner_wall_radius * reformer_station.length
        reformer_station.flue_gas_shared_wall_area = 2 * pi * p.reformer_section_outer_wall_radius * reformer_station.length
    end

    for syngas_return_station in p.syngas_return_stations
        syngas_return_station.length = p.bed_length / system.n_stations
        syngas_return_station.cross_sectional_area = p.syngas_return_section_area
        syngas_return_station.reformer_shared_wall_area = 2 * pi * p.syngas_return_section_radius * syngas_return_station.length
    end

    for flue_gas_station in p.flue_gas_stations
        flue_gas_station.length = p.bed_length / system.n_stations
        flue_gas_station.cross_sectional_area = p.flue_gas_section_area
        flue_gas_station.reformer_shared_wall_area = 2 * pi * p.flue_gas_section_inner_wall_radius * flue_gas_station.length
        flue_gas_station.sleeve_wall_area = 2 * pi * p.flue_gas_section_outer_wall_radius * flue_gas_station.length
    end

    p.combustor_outlet_temperature = combustion_adiabatic_flame_temperature(p, combustor_mass_fractions)

    # 4 variable non-linear solve goes here
end