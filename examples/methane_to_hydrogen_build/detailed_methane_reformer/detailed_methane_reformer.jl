using UnitfulAssets

system = (
    main_gas_coolprop_fluid = "methane",
    use_pure_methane = false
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
    reformed_methane_mass_flow = 3.6e-5u"kg/s", # Main sizing parameter

    molecular_weights = (
        methane = 16.04u"g/mol",
        water = 18.01u"g/mol",
    )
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
    desired_combustion_lhv_utilization = (
        min = 0.5,
        max = 0.9,
        guess = 0.7
    ),
    reactor_inlet_pressure = (
        min = 1.0u"bar",
        max = 20.0u"bar",
        guess = 15.0u"bar", #cheap espresso pumps run at this pressure, so 15 bar seems ideal unless the final model tells us that a lower or higher pressure is really worth it
    ),

    # Oh, I just realized something, the geometry for when the reacting gas curves around and goes to the syngas return pipe is actually kinda important
    # We have to decide where the catalyst will go up to around that bend
    # My vote is to have it so that the catalyst goes all the way around the bed, but stop right at the boundary between the syngas return pipe inlet
        # In hindsight, this is kinda obvious
    # My reasoning is that if we had the catalyst go so that it didn't even go around the bend even slightly, then the syngas would be heated up more unnecessarily.
    # On second thought, I think just sizing based on length to diameter raio is much more intuitive
    reformer_zone_length_to_diameter_ratio = (
        min = 5.0u"cm",
        max = 100.0u"cm",
        guess = 20.0u"cm"
    ),
    
    # We will convert this residence time to face velocity later
    reformer_zone_inlet_face_velocity = (
        min = 0.01u"m/s",
        max = 10.0u"m/s",
        guess = 0.1u"m/s",
    ),

    # I'm not entirely sure if it would be possible to pick a desired syngas outlet temperature 
    # the only way we could realistically achieve that is by also having the syngas outlet temperature affect the reformer_zone_length
    # that would be quite tricky because then the combustion source outlet temperature would have to be close to the desired syngas outlet temperature
    # tricky tricky...
    # I think we'll just do 
    syngas_return_zone_inlet_face_velocity = (
        min = 0.01u"m/s",
        max = 10.0u"m/s",
        guess = 0.1u"m/s"
    )
    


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

function size_initial_inputs!(p, system)
    p.inlet_steam_mass_flow = ((p.reformed_methane_mass_flow / p.molecular_weights.methane) * p.steam_to_carbon_ratio) * p.molecular_weights.water
end