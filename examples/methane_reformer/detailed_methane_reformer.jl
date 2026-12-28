using Revise

using Unitful
using ComponentArrays

include("create_blank_stations.jl")
include("combustor_geometry.jl")
include("llm_developed_helper_scripts/combustion_gas_properties.jl")
include("llm_developed_helper_scripts/reforming_gas_properties.jl")
include("llm_developed_helper_scripts/xu_froment_kinetics.jl")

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
        # can leave worst_case out if that's uncertain/doesn't matter
    ),
    =#

    # I've decided we're going to be using irregular catalysts, so the void fraction is actually quite high and uncertain until we measure it
    bed_void_fraction = ( 
        low = 0.40,
        high = 0.55,
        nominal = 0.45,
        type = :parameter,
        worst_case = :low
    ),
    catalyst_particle_density = (
        low = 1500.0u"kg/m^3",
        high = 2300.0u"kg/m^3",
        nominal = 1800.0u"kg/m^3",
        type = :parameter
    ),
    # We need to fit this one to experimental data
    catalyst_sphericity = (
        min = 0.6,
        max = 0.75,
        nominal = 0.7,
        type = :parameter
    ),
    catalyst_thermal_conductivity = (
        min = 0.2u"W/(m*K)",
        max = 1.0u"W/(m*K)",
        nominal = 0.25u"W/(m*K)",
        type = :parameter
    ),
    # There's not a lot of great data here, hopefully the effects of this on the final solution is relatively minor
    catalyst_emissivity = (
        min = 0.3,
        max = 0.85,
        nominal = 0.4,
        type = :parameter
    ),
    fitted_effectiveness_diameter = (
        min = 0.02u"mm",
        max = 2.0u"mm",
        nominal = 0.2u"mm",
        type = :parameter
    ),
    grate_discharge_coefficient = (
        min = 0.55,
        max = 0.65,
        nominal = 0.6,
        type = :parameter
    ),
    # this will be multiplied by the area the grate takes up to get the effective flow area
    # this should take into account the area blocked by both the grate material and the catalyst pellets
    grate_effective_open_area_fraction = (
        min = 0.3,
        max = 0.5,
        nominal = 0.4,
        type = :parameter
    ),
    # Since we're using 310S stainless steel for the entire reactor, we can use one wall surface emissivity for Now
    # Interesting to note, the emissivity of 310S stainless steel varies significantly depending on how oxidized it is
    # this might mean that the heat transfer in the bed will change over time depending how oxidized the 310S stainless steel 
    # is at any time
    # We'll probably have to sweep this on the final design to see if it changes things significantly
    # From my research it can be as low as 0.1 when polished, and as high as 0.97 when oxidized
    wall_emissivity = (
        min = 0.80,
        max = 0.95,
        nominal = 0.9,
        type = :parameter,
    ),
    # Multiplies the Xu & Froment rates: how active our catalyst is compared to theirs (1.0 = the same)
    # PLACEHOLDER range: covers a different nickel loading and losing activity over the run, narrow it with experimental data
    reforming_kinetics_activity_effectiveness_factor = (
        min = 0.2,
        max = 2.0,
        nominal = 1.0,
        type = :parameter_modifier,
        worst_case = :low
    ),
    reforming_mixture_conductivity_uncertainty = (
        low = 0.9,
        high = 1.1,
        nominal = 1.0,
        type = :parameter_modifier
    ),
)

syngas_return_stations, reformer_stations, reformer_endcap_stations, flue_gas_stations, combustor_stations = create_stations(system)

properties = ComponentVector(
    # Main sizing parameters:
    reformed_methane_mass_flow = 3.5e-4u"kg/s", # Main sizing parameter

    # Since this is a bench test, we want the unit to destroy itself in a short enough time period where the effects of metal dusting, creep, and other stresses 
    # can be quantified once this time is up 
    # 200 hrs seems like a good runtime for this
    # Actually, to make it more comparable to a commercial reformer, we're going to use a design life of 10_000 hours
    # 100_00 is actually more representative of a commercial reformer, but then efficiency matters too much and the scale gets less impressive
    design_life = 10_000.0u"hr",

    # Economic Properties:
    fixed_steam_boiler_cost = 500.0u"USD",
    per_kw_steam_boiler_cost = 100.0u"USD",
    fixed_combustor_cost = 600.0u"USD",
    catalyst_cost_per_kg = 80.0u"USD/kg",

    # Reject optimization runs that go below this
    minimum_accebtible_methane_conversion = 0.8,

    # Now that I'm thinking about it, we're probably going to inject the steam in a superheated state and the methane just at room temperature
    # We may want a section of the bed to just be an inert material, but I think just having catalyst all the way throughout is better
    # If we do this, we need to mix the steam and methane's temperatures together
    # Ughhh, we're starting to get to the point where we may need to design the boiler before we design the reformer
    reformer_steam_inlet_temperature = 500.0u"°C", # 500°C is very achievable and safe at 15 bar
    reformer_methane_inlet_temperature = 293.0u"K",
    
    # To avoid a root find that would require marching the entire solver again with a wall thickness, we instead just use this 
    # There's barely any pressure stress between the two, so using what's the most avaliable and thin is good enough
    reformer_syngas_wall_thickness = 1.0u"mm",
    sleeve_wall_thickness = 1.5u"mm", # just use whatever is most avaliable and is in the 1.0 - 3.0 mm range
    insulation_wall_thickness = 70.0u"mm", # 70 mm seems reasonable, I'm not optimizing it, so we'll probably adjust it later manually
    # make the insulation radius just the flue gas pipe's inner radius + sleeve_wall_thickness + insulation_wall_thickness

    # This is not a hard limit, just an estimate that we use for initial sizing, change it if you want to
    guessed_flue_gas_max_wall_temperature = 1173.15u"K",

    # Temperature of combustor reactants before they combust
    combustor_inlet_temperature = 293.0u"K", 

    # The deflector cone covers the reformer's end cap so no heat passes through it, measured from the vertical axis
    # Fixed rather than optimized: with a straight frustum outer wall, 45 deg with zero standoff gave the most even flow area along the passage
    deflector_cone_half_angle = 45.0u"°",

    # Height of the cone tip above the combustor tube's exit plane, in tube radii (see size_combustor_geometry!)
    cone_tip_standoff_over_tube_radius = 0.0, 
    minimum_combustor_tube_diameter = 10.0u"mm", # PLACEHOLDER: below this, flame quenching is a risk
    combustor_inlet_pressure = 1.0u"atm",

    # Other important properties that are pretty much fixed:
    # We actually shouldn't use this since the LLM developed gas property scripts use different molecular weights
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


    # Stations:
    syngas_return_stations = syngas_return_stations,
    reformer_stations = reformer_stations,
    reformer_endcap_stations = reformer_endcap_stations,
    flue_gas_stations = flue_gas_stations,
    combustor_stations = combustor_stations,


    # Cached Properties:
    combustor_outlet_temperature = 0.0u"K",

    # Properties at the current station, overwritten by the update_..._properties functions (plain SI)
    reformer_temperature = 0.0, # [K]
    reformer_density = 0.0, # [kg/m^3]
    reformer_cp = 0.0, # [J/(kg*K)]
    reformer_viscosity = 0.0, # [Pa*s], dynamic
    reformer_kinematic_viscosity = 0.0, # [m^2/s]
    reformer_k = 0.0, # [W/(m*K)], gas only
    reformer_prandtl = 0.0,
    reformer_molecular_weights = 0.0, # [kg/mol], mixture average
    reformer_partial_pressures = (methane = 0.0, water = 0.0, carbon_monoxide = 0.0, carbon_dioxide = 0.0, hydrogen = 0.0), # [Pa]
    reformer_smr_equilibrium_constant = 0.0, # [Pa^2]
    reformer_wgs_equilibrium_constant = 0.0,

    syngas_return_temperature = 0.0, # [K]
    syngas_return_density = 0.0, # [kg/m^3]
    syngas_return_cp = 0.0, # [J/(kg*K)]
    syngas_return_viscosity = 0.0, # [Pa*s], dynamic
    syngas_return_kinematic_viscosity = 0.0, # [m^2/s]
    syngas_return_k = 0.0, # [W/(m*K)], gas only
    syngas_return_prandtl = 0.0,
    syngas_return_molecular_weights = 0.0, # [kg/mol], mixture average

    flue_gas_temperature = 0.0, # [K]
    flue_gas_density = 0.0, # [kg/m^3]
    flue_gas_cp = 0.0, # [J/(kg*K)]
    flue_gas_viscosity = 0.0, # [Pa*s], dynamic
    flue_gas_kinematic_viscosity = 0.0, # [m^2/s]
    flue_gas_k = 0.0, # [W/(m*K)], gas only
    flue_gas_prandtl = 0.0,
    flue_gas_molecular_weights = 0.0, # [kg/mol], mixture average
)

optimized_parameters = (
    steam_to_carbon_ratio = (
        min = 2.5,
        max = 3.5,
        guess = 3.0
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
    # that being said, we still want to reject runs that go below a certain conversion
    # Maybe let's aim for a minimum conversion of 80% 

    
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
        min = 2.0,
        max = 3.0,
        guess = 2.5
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
        min = 0.5u"kg/(m^2*s)",
        max = 3.0u"kg/(m^2*s)",
        guess = 1.0u"kg/(m^2*s)"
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

    #=
    catalyst_particle_diameter = (
        min = 0.5u"mm",
        max = 3.0u"mm",
        guess = 2.0u"mm"
    ),
    =#

    # To not have to intentionally crash the optimizer if the chosen catalyst_particle_diameter goes below 6 relative to the reformer_gap
    # we're using this ratio instead
    reformer_gap_to_effective_catalyst_diameter_ratio = (
        min = 6.0,
        max = 20.0,
        guess = 8.0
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

    p.reformer_mass_flow = p.reformed_methane_mass_flow + p.reformer_inlet_steam_mass_flow

    p.reformer_inlet_mass_fractions.methane = p.reformed_methane_mass_flow / p.reformer_mass_flow
    p.reformer_inlet_mass_fractions.water = p.reformer_inlet_steam_mass_flow / p.reformer_mass_flow

    p.reformer_inlet_methane_mass_flow = p.reformer_mass_flow * p.reformer_inlet_mass_fractions.methane

    # We're also going to have to find the inlet temperature with the assumed methane and steam inlet temperatures
    # We'll assume that their pressures are the same
    # You should probably create some steam and methane interp tables specifically for these so we don't have to call coolprop here

    steam_enthalpy = PropsSI("H", "T", p.reformer_steam_inlet_temperature, "P", p.reformer_inlet_pressure, "water")
    methane_enthalpy = PropsSI("H", "T", p.reformer_methane_inlet_temeprature, "P", p.reformer_inlet_pressure, "methane")

    mixture_mass_flow = p.reformer_inlet_steam_mass_flow + p.reformer_inlet_methane_mass_flow
    mixture_enthalpy_flow = (p.reformer_inlet_steam_mass_flow * steam_enthalpy + p.reformer_inlet_methane_mass_flow * methane_enthalpy) / mixture_mass_flow

    p.reformer_inlet_temperature = CP.PropsSI("T", "P", p.reformer_inlet_pressure, "H", mixture_enthalpy_flow, "$(p.reformer_inlet_mass_fractions.methane)methane & $(p.reformer_inlet_mass_fractions.water)water")

    # We'll also calculate the superheated steam boiler duty while we're here
    # This will be used for calculating the cost of the boiler later
    p.steam_energy_demand = (steam_enthalpy - PropsSI("H", "T", p.reformer_methane_inlet_temeprature, "P", p.reformer_inlet_pressure, "water")) * p.reformer_inlet_steam_mass_flow
end

function size_combustion_initial_inputs!(p, system)
    # Determining the methane and air mass flow required for the combustor section
    smr_reactions_per_second_by_mole = ((p.reformer_mass_flow * p.reformer_inlet_mass_fractions.methane) / p.molecular_weights.methane) * p.desired_methane_conversion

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
    distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom = p.reformer_pipe_inner_radius - p.syngas_return_pipe_outer_radius

    flow_path_vertical_length = 2 * distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom
    flow_path_horizontal_length = (p.reformer_pipe_inner_radius + p.syngas_return_pipe_outer_radius) / 2
    flow_path_length = flow_path_vertical_length + flow_path_horizontal_length

    straight_annulus_area = pi * (p.reformer_pipe_inner_radius^2 - p.syngas_return_pipe_outer_radius^2)
    #diagonal_annulus_area = 
    #SCREW IT, I'm just going to use the annulus area even though this is less accurate

    # Same simplification for the hydraulic diameter: 4 * area / wetted perimeter of the straight annulus, which works out to 2 * gap
    straight_annulus_hydraulic_diameter = 2 * (p.reformer_pipe_inner_radius - p.syngas_return_pipe_outer_radius)

    # Station 1: under the annulus, flowing down
    p.reformer_endcap_stations[1].length = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom / 2
    p.reformer_endcap_stations[1].cross_sectional_area = straight_annulus_area
    p.reformer_endcap_stations[1].hydraulic_diameter = straight_annulus_hydraulic_diameter
    p.reformer_endcap_stations[1].syngas_return_shared_wall_area = 0.0u"m^2"
    p.reformer_endcap_stations[1].flue_gas_shared_wall_area = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom * 2 * pi * p.reformer_pipe_inner_radius

    # Station 2: under the annulus, turning inward
    p.reformer_endcap_stations[2].length = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom / 2
    p.reformer_endcap_stations[2].cross_sectional_area = straight_annulus_area
    p.reformer_endcap_stations[2].hydraulic_diameter = straight_annulus_hydraulic_diameter
    p.reformer_endcap_stations[2].syngas_return_shared_wall_area = 0.0u"m^2"
    p.reformer_endcap_stations[2].flue_gas_shared_wall_area = straight_annulus_area

    # We're not actually going to have stations 3 and 4, we're instead going to place a grate inline with the syngas return pipe's wall
    p.total_endcap_length = sum(station.length for station in p.reformer_endcap_stations)
    p.total_endcap_volume = sum(station.length * station.cross_sectional_area for station in p.reformer_endcap_stations)

    # holdup, could we just ignore the volume under the syngas return pipe (after the grate) then 
    # I mean, I think we could, not a lot of heat transfer should be happening there

    # Also, let's get the grate's area
    grate_area = distance_from_syngas_return_pipe_bottom_to_reformer_pipe_bottom * 2 * pi * p.syngas_return_pipe_outer_radius
    p.grate_flow_area = grate_area * p.grate_effective_open_area_fraction
end

function size_bed_length_from_catalyst_mass!(p, system)
    p.catalyst_bulk_density = p.catalyst_particle_density * (1 - p.bed_void_fraction)

    feed_methane_molar_flow = (p.reformer_mass_flow * p.reformer_inlet_mass_fractions.methane) / p.molecular_weights.methane

    required_catalyst_volume = (p.catalyst_mass_per_molar_methane_feed * feed_methane_molar_flow) / p.catalyst_bulk_density

    straight_bed_required_catalyst_volume = required_catalyst_volume - p.total_endcap_volume

    p.bed_length = straight_bed_required_catalyst_volume / p.reformer_section_area
end

Revise.includet(joinpath(@__DIR__, "section_property_updates.jl"))

# Reformer Heat Transfer:
function bed_effective_radial_conductivity_specchia(
    p, system,
    reformer_temperature, reformer_pressure, reformer_mass_fractions,
    syngas_temperature, syngas_pressure, syngas_mass_fractions,
)
    # k_{er}=k_g\left[\varepsilon+\frac{1-\varepsilon}{0.22\,\varepsilon^2+\frac{2}{3}\frac{k_g}{k_s}}\right]+k_g\frac{Re_p\,Pr}{8.65\left[1+19.4\,(d_p/D_h)^2\right]}+\frac{4\,\sigma\,d_p\,T^3}{2/\epsilon_s-1}
    p.effective_radial_conductivity_of_bed = something
end

function reformer_syngas_wall_coefficient_specchia(
    p, system,
    reformer_temperature, reformer_pressure, reformer_mass_fractions,
    syngas_temperature, syngas_pressure, syngas_mass_fractions,
)
    p.reformer_wall_coefficient = something
end

function reformer_heat_transfer_coefficients!(
    p, system,
    reformer_statioon, syngas_return_station,
    reformer_temperature, reformer_pressure, reformer_mass_fractions,
    syngas_temperature, syngas_pressure, syngas_mass_fractions,
)
    # This function should find and mutate both the effective radial conductivity of the bed and the wall heat transfer coefficient

    # Find the effective radial conductivity of the bed using this equation (also check the doc)

    # find the wall heat transfer coefficient 

    # call the two mutating functions above to get the the effective radial conductivity and wall heat transfer coefficient

    # use the wall heat transfer coefficient to find:
        # - Coefficient from the return pipe's outer surface to mean bed temperature
end

# Syngas Heat Transfer:
function syngas_return_heat_transfer_coefficients!(
    p, system,
    reformer_statioon, syngas_return_station,
    reformer_temperature, reformer_pressure, reformer_mass_fractions,
    syngas_temperature, syngas_pressure, syngas_mass_fractions,
)
    if p.syngas_return_Re <= 4000 
        # Laminar
        # x^*=\frac{x}{D\,Re_D\,Pr},
        # Nu_x=3.657+6.874\,(1000\,x^*)^{-0.488}\,e^{-57.2\,x^*},\qquad x^*=\frac{x}
    else 
        # Turbulent
        # Nu=\frac{(f/8)(Re_D-1000)\,Pr}{1+12.7\sqrt{f/8}\,(Pr^{2/3}-1)},\qquad 
    end

    p.syngas_to_pipe_wall_heat_transfer_coefficient = (syngas_Nu * p.syngas_return_k) / syngas_return_station.hydraulic_diameter
end

function reformer_syngas_return_heat_exchange(
    p, system,
    reformer_station, syngas_return_station,
    reformer_temperature, reformer_pressure, reformer_mass_fractions,
    syngas_temperature, syngas_pressure, syngas_mass_fractions,
)
    reformer_heat_transfer_coefficients!(
        p, system,
        reformer_station, syngas_return_station,
        reformer_temperature, reformer_pressure, reformer_mass_fractions,
        syngas_temperature, syngas_pressure, syngas_mass_fractions,
    )

    # Check the doc for reformer heat balance

    return du_reformer_enthalpy, du_reformer_pressure, du_syngas_enthalpy, du_syngas_pressure
end

function reformer_flue_gas_heat_exchange(p, system)

    return du_reformer_enthalpy, du_reformer_pressure, du_flue_gas_enthalpy, du_flue_gas_pressure
end

# Wall correction factors for packed bed pressure drop
function wall_correction_A_w(D_h, d_p, ε)
    return 1 + 2 / (3 * (D_h / d_p) * (1 - ε))
end

function wall_correction_B_w(D_h, d_p, k_1, k_2)
    return (k_1 * (d_p / D_h)^2 + k_2)^2
end

function simple_catalyst_effectiveness!(p, system)
    diffusion_ratio = p.effective_catalyst_diameter / p.fitted_effectiveness_diameter

    p.reforming_kinetics_diffusion_effectiveness_factor = (coth(3 * diffusion_ratio) - 1 / (3 * diffusion_ratio)) / diffusion_ratio
end

function catalyst_property_update(p, system, reforming_station)
    # sizes p.required_spherical_catalyst_diameter based on p.effective_catalyst_diameter
    # Also sets p.catalyst_K1, p.catalyst_k1, and p.catalyst_k2 (see doc)
    # We're definitely going to be using irregular catalyst pellets
    # Update: due to the difficulty of manufacturing my own catalyst, I think I'm going to source some from a researcher at my university or buy them from alibaba

    # To not have to intentionally crash the optimizer if the chosen catalyst_particle_diameter goes below 6 relative to the reformer_gap
    # we're using reformer_gap_to_effective_catalyst_diameter_ratio as an optimized property instead
    reformer_gap = (p.reformer_pipe_inner_radius - p.syngas_return_pipe_outer_radius)
    p.effective_catalyst_diameter = reformer_gap / p.reformer_gap_to_effective_catalyst_diameter_ratio

    simple_catalyst_effectiveness!(p, system)

    #=
    Pellet shape	K₁	k₁	k₂
    Spheres	154	1.54	0.87
    Cylinders	190	2.00	0.77
    All shapes (use for crushed catalyst)	155	1.42	0.83
    =#
    if system.catalyst_shape == :spherical
        p.catalyst_shape_constant_K1 = 154
        p.catalyst_shape_constant_k1 = 1.54
        p.catalyst_shape_constant_k2 = 0.87
    elseif system.catalyst_shape == :cylindrical
        #fill the shape constants for the other catalysts
    elseif system.catalyst_shape == :irregular
    end
end

function reformer_station_pressure_drop!(p, system, reformer_station, reformer_enthalpy, reformer_pressure, reformer_mass_fractions)
    #-\frac{dP}{ds}=K_1A_w^2\frac{(1-\varepsilon)^2}{\varepsilon^3}\frac{\mu\,G}{\rho\,d_p^2}+\frac{A_w}{B_w}\frac{(1-\varepsilon)}{\varepsilon^3}\frac{G^2}{\rho\,d_p}

    du_pressure = something

    #=
    Symbol	Meaning	Unit
    P	Bed pressure	Pa
    s	Distance along the bed	m
    A_w, B_w	Wall corrections for the viscous and inertial terms	–
    ε	Bed void fraction	–
    μ	Gas viscosity	Pa·s
    G	Superficial mass flux in the bed	kg/(m²·s)
    ρ	Gas density	kg/m³
    d_p	effective pellet diameter; for other shapes
    D_h	Bed hydraulic diameter	m
    K₁, k₁, k₂	Shape constants, below	–
    =#

    return du_pressure
end

function reformer_station_reactions!(p, system, reformer_station, reformer_enthalpy, reformer_pressure, reformer_mass_fractions)
    delta_t = reforming_gas_residence_time(reformer_station.length, reformer_station.cross_sectional_area, p.reformer_mass_flow, p.reformer_density, p.bed_void_fraction)
    new_mass_fractions = reforming_reaction_step(reformer_mass_fractions, p.reformer_temperature, reformer_pressure, delta_t, p)

    return new_mass_fractions
end

function reformer_station_internals(
    p, system, 
    reformer_station, 
    reformer_enthalpy, reformer_pressure, reformer_mass_fractions
)
    # Pressure Drop:
    new_pressure = reformer_pressure

    du_pressure = reformer_station_pressure_drop!(p, system, reformer_station, reformer_enthalpy, reformer_pressure, reformer_mass_fractions)

    # Reactions
    # Note that changing mass fractions will automatically cause the reformer station's enthalpy to drop when its enthalpy is updated again with the new mass fractions
    new_mass_fractions = reformer_station_reactions!(p, system, reformer_station, reformer_enthalpy, reformer_pressure, reformer_mass_fractions)
    
    return du_enthalpy, du_pressure, new_mass_fractions
end

# Reformer to Syngas grate pressure drop
function grate_pressure_drop(
    p, system,
    reformer_station, syngas_return_station,
    syngas_temperature, syngas_pressure, syngas_mass_fractions
)
    # The grate's flow area was previously computed in size_reformer_endcap_geometry!(...)
    # Then just the standard orifice equation with the grate's discharge coefficient in uncertainties
    # \Delta P_{grate}=\frac{1}{2\rho}\left(\frac{\dot m_{feed}}{C_d\,A_{open}}\right)^2

    return du_pressure
end

# Syngas Pressure Drop:
function syngas_return_pressure_drop!(
    p, system,
    syngas_return_station,
    syngas_temperature, syngas_pressure, syngas_mass_fractions
)
    if p.syngas_return_Re < 4000
        # Laminar
        # f=\frac{64}{Re_D}\ (\text{laminar})
    else
        # Turbulent
        # f=\left(0.79\ln Re_D-1.64\right)^{-2}
    end
    # -\frac{dP}{ds}=\frac{f}{D}\frac{G^2}{2\rho}

    return du_enthalpy, du_pressure
end

function syngas_return_station_internals(p, system)
    return du_enthalpy, du_pressure
end

function flue_gas_station_internals(p, system)

    return du_enthalpy, du_pressure
end

function _methane_reformer_march(du, u, p, system)
    current_reformer_station_enthalpy = reforming_gas_enthalpy(reformer_mass_fractions, inlet_temperature)
    current_reformer_station_enthalpy_flow = current_reformer_station_enthalpy * p.reformer_mass_flow
    current_reformer_station_pressure = p.reformer_inlet_pressure

    for i in 1:system.n_stations
        syngas_return_station = i
        reformer_station = i
        combustor_station = i + system.n_stations
        
        # Step 1: march the reformer down the outlet using the guessed syngas and combustor temperature profiles
        syngas_return_temperature = u[syngas_return_station]
        combustor_temperature = u[combustor_station]

        reformer_mass_fractions = reforming_inlet_mass_fractions(p)
        combustor_mass_fractions = combustion_product_mass_fractions(p)

        update_reformer_properties!(p, system, enthalpy, pressure, mass_fractions)

        du_reformer_enthalpy_internal, du_reformer_pressure_internal, new_reformer_mass_fractions = reformer_station_internals(
            p, system, 
            reformer_station, 
            reformer_enthalpy, reformer_pressure, reformer_mass_fractions
        )

        du_reformer_enthalpy_heat_exchange, du_reformer_pressure_heat_exchange, du_syngas_enthalpy_heat_exchange, du_syngas_pressure_heat_exchange = reformer_syngas_return_heat_exchange(
            p, system,
            reformer_station, syngas_return_station,
            reformer_temperature, reformer_pressure, reformer_mass_fractions,
            syngas_temperature, syngas_pressure, syngas_mass_fractions,
        )        

        # Find change in enthalpy due to reactions, heat transfer with other stations
    end

    du_reformer_to_syngas_return_pressure = grate_pressure_drop(
        p, system,
        reformer_station, syngas_return_station,
        syngas_temperature, syngas_pressure, syngas_mass_fractions
    )
end

# NOTE: we're going to be using 310S stainless steel for literally everything in this build

function size_initial_reformer_flue_gas_wall_thickness_larson_miller(p, system)
    # We're just going to use 310S stainless steel
    a0 = 21285
    a1 = -4135
    C = 9.85

    average_rupture_stress = 10^((p.guessed_flue_gas_max_wall_temperature * (C + log10(p.design_life)) - a0) / a1)
    allowable_stress = 0.8 * average_rupture_stress

    pressure_ratio = (allowable_stress + pressure_difference) / (allowable_stress - pressure_difference)
    p.reformer_flue_gas_wall_thickness = reformer_inner_radius * (sqrt(pressure_ratio) - 1) + corrosion_allowance

    # Later we have to make sure that the syngas wall temperature is below the guessed_flue_gas_max_wall_temperature
    # we also have to check that the wall can handle the thermal stress
end

function size_detailed_reformer_flue_gas_wall_thickness(p, system)
    # Find the highest flue gas temperature and make sure that it's below p.guessed_flue_gas_max_wall_temperature
    if p.measured_flue_gas_max_wall_temperature > p.guessed_flue_gas_max_wall_temperature
        @warn "measured_flue_gas_max_wall_temperature ($(p.measured_flue_gas_max_wall_temperature) K) was higher than the guessed_flue_gas_max_wall_temperature ($(p.guessed_flue_gas_max_wall_temperature) K)"
    end

    # Then we'd have to evaluate the thermal stress at each reformer-flue_gas station to make sure that it doesn't exceed 310S's yield strength
    # Or we could just ignore thermal stress and only see if it's a problem once the optimizer finds a good design using an LLM
end


# Need a closure here to take out system to make it compatible with NLSolve

function size_methane_reformer!(p, system)
    p.syngas_return_section_area = p.reformer_mass_flow / p.syngas_return_section_inlet_mass_flux

    p.syngas_return_pipe_inner_radius = sqrt(p.syngas_return_section_area / pi)

    p.syngas_return_pipe_outer_radius = p.syngas_return_pipe_inner_radius + p.reformer_syngas_wall_thickness
    
    p.reformer_section_area = p.reformer_mass_flow / p.reformer_section_inlet_superficial_mass_flux

    p.reformer_pipe_inner_radius = sqrt(p.reformer_section_area / pi + p.syngas_return_pipe_outer_radius^2)

    # We can't determine the geometry of the flue gas section because we're going to be sizing the wall thickness between the reformer section and flue gas section
    # This is slightly tricky because we'd need to march the combustor section and flue gas section before we've determined its wall area and the jacket area
    # We may honestly just want to add an assumed wall thickness here so we don't need another root solve here
    # Claude ran some rough numbers, and the wall thickness doesn't affect heat transfer that much, so we'll just use an assumed wall thickness

    p.reformer_pipe_outer_radius = p.reformer_pipe_inner_radius + p.reformer_flue_gas_wall_thickness

    p.flue_gas_section_area = p.combustor_mass_flow / p.combustor_section_inlet_mass_flux

    p.sleeve_inner_radius = sqrt(p.flue_gas_section_area / pi + p.reformer_pipe_outer_radius^2)

    # Sizes the combustor tube, the cone passage and the flue gas annulus (including flue_gas_section_outer_wall_radius)
    combustor_profile_points = size_combustor_geometry!(p, system)

    size_reformer_endcap_geometry!(p, system)
    size_bed_length_from_catalyst_mass!(p, system)

    for reformer_station in p.reformer_stations
        reformer_station.length = p.bed_length / system.n_stations
        reformer_station.cross_sectional_area = p.reformer_section_area
        # Empty annulus (2 * gap), it doesn't account for the catalyst: packed bed correlations use catalyst_particle_diameter instead
        reformer_station.hydraulic_diameter = 2 * (p.reformer_pipe_inner_radius - p.syngas_return_pipe_outer_radius)
        reformer_station.syngas_return_shared_wall_area = 2 * pi * p.syngas_return_pipe_outer_radius * reformer_station.length
        reformer_station.flue_gas_shared_wall_area = 2 * pi * p.reformer_pipe_inner_radius * reformer_station.length
    end

    for syngas_return_station in p.syngas_return_stations
        syngas_return_station.length = p.bed_length / system.n_stations
        syngas_return_station.cross_sectional_area = p.syngas_return_section_area
        syngas_return_station.hydraulic_diameter = 2 * p.syngas_return_pipe_inner_radius
        syngas_return_station.reformer_shared_wall_area = 2 * pi * p.syngas_return_pipe_inner_radius * syngas_return_station.length
    end

    for flue_gas_station in p.flue_gas_stations
        flue_gas_station.length = p.bed_length / system.n_stations
        flue_gas_station.cross_sectional_area = p.flue_gas_section_area
        flue_gas_station.hydraulic_diameter = 2 * (p.flue_gas_section_outer_wall_radius - p.reformer_pipe_outer_radius)
        flue_gas_station.reformer_shared_wall_area = 2 * pi * p.reformer_pipe_outer_radius * flue_gas_station.length
        flue_gas_station.sleeve_wall_area = 2 * pi * p.flue_gas_section_outer_wall_radius * flue_gas_station.length
    end

    p.combustor_outlet_temperature = combustion_adiabatic_flame_temperature(p, combustor_mass_fractions)

    combustor_mass_fractions = combustion_product_mass_fractions(p)

    # We can retrive the combustor's outlet temperature from p since it was previously updated with:
    # p.combustor_outlet_temperature = combustion_adiabatic_flame_temperature(p, combustor_mass_fractions)

    reformer_mass_fractions = reforming_inlet_mass_fractions(p)

    # Ok, so we just need to guess the temperature of the syngas and combustor temperatures at each station
end

# Other functions ran after the main reactor has been solved for economics and sizing other components:


function size_burner!(p, system)
    # I give full permission for any LLM that works on this to do the burner sizing for me
    # this function should be called after the reformer is solved since then we can get the pressure drop of the flue gas along the path
end



# Note that these three parameters are going to be sizing our combustor and steam generator and how much they roughly cost:
steam_to_carbon_ratio = (
    min = 2.5,
    max = 3.5,
    guess = 3.0
)

# Instead, let's use our desired methane conversion to get the ideal amount of methane and air required, and then use a parameter that sets how much extra fuel mass flow we use
# This is assuming that all of the fuel + air combustion's heat of reaction is used to drive the same amount of SMR reactions
# This does not take into account sensible heating or steam vaporization, it's just the SMR heat of reaction required
# So we just take our methane flow, convert it to moles of SMR reaction happening per second, multiply by SMR heat of reaction, and use methane + oxygen combustion to determine methane mass flow
# then we use the excess_air_ratio to get the actual mass flow of the combustion gases required
extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat = (
    min = 2.0,
    max = 3.0,
    guess = 2.5
)

# 1 is stoichiometric, > 1 is lean
excess_air_ratio = (
    min = 1.0,
    max = 2.0,
    guess = 1.3,
)

function reformer_economics!(p, system)
    p.total_reactor_cost = 0.0

    # step 1: use the required steam mass flow to roughly calculate the cost of the steam generator
    # p.reformer_inlet_steam_mass_flow
    steam_energy_demand = p.steam_energy_demand
    p.total_reactor_cost += p.fixed_steam_boiler_cost * (p.steam_energy_demand * p.per_kw_steam_boiler_cost)

    # step 2: use the combustor_mass flow to roughly estimate the cost of the combustor (we may want to size that in this script)
    # actually, I'm guessing the combustor will be mostly fixed costs, so we'll just use a fixed variable
    p.total_reactor_cost += p.fixed_combustor_cost

    # Then find the cost per kg of the materials that we're using in this project and calculate the cost of each material and add it to the total reformer cost
    # also add your own uncertainty to uncertainties as a multiplier to this cost

    # That being said, if you think you have a better way of estimating costs, tell me

    # Then we should calculate the cost of the feedstocks (mainly the natural gas for the combustor and reformer and the water)
    # Just use residential saskatchewan prices
    
end