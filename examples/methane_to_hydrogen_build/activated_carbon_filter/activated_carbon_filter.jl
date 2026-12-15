activated_carbon_filter_uncertainties = (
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

activated_carbon_filter_properties = ComponentVector(
    cylindrical_media_diameter = 7.0u"mm",
    cylindrical_media_height_to_diameter_ratio = 3.0,
    bed_void_fraction = 0.40, # assumed typical value for randomly packed pellets, measure this for the real bed
    media_particle_density = 500.0u"kg/m^3", #includes pores, pure activated carbon would be denser

    # Sized / Cached Properties:
    tube_diameter_required = 0.0u"m",
    tube_length_required = 0.0u"m",
    media_mass_required = 0.0u"kg",
    activated_carbon_filter_pressure_drop = 0.0u"Pa",
)

activated_carbon_filter_optimized_parameters = (
    # Example: 
    #=
    channel_width_along_hot_wall = (
        min = 0.5u"mm",
        max = 3.0u"mm",
        guess = 1.0u"mm"
    ),
    =#

    #Once we have actual test data, we're going to swap this out with the LUB method described below
    #For now, we're just doing 20 because we really don't know
    target_length_to_diameter_ratio = (
        min = 10,
        max = 20,
        guess = 20
    ),
    target_superficial_gas_velocity = (
        min = 0.3u"m/s",
        max = 0.45u"m/s",
        guess = 0.3u"m/s"
    )
)

activated_carbon_filter_margins = (
    # Example:
    #=
    wall_thermal_stress_margin = (
        desired = 1.5,
        type = :rated_against, #I think we're always going to be using rated aganst since we're doing Monte-Carlo anyways
    ),
    =#
)

#=
Component Plan:
    - Buy activated carbon in small pellet form
    - chemically impregnate the activated carbon with a copper (II) nitrate solution
    - Use a pvc pipe with two PVC endcaps 

=#

#=
You don't need a fitted PDE to get those. The standard practical method is the length of unused bed (LUB) method, which works straight from a lab breakthrough curve:

Run a lab column and record outlet concentration against time.
Get t_s, the stoichiometric time. It's the time the bed would last if the front were perfectly sharp, calculated from the area above the breakthrough curve. It gives you the true capacity.
Get t_b, the time when the outlet hits your spec (0.1 ppmv).
Calculate LUB = L_lab × (1 − t_b / t_s).
Size the real bed as L = (length needed for capacity over your run time) + LUB.

This works because the MTZ length stays roughly constant when you scale up, as long as some conditions hold:

Keep superficial velocity and particle size the same, not just space velocity. Matching GHSV gives the same residence time, but if velocity changes, the MTZ changes. To scale, make the bed wider, not faster.
Keep D/d_p above about 10–20 in the lab column so gas sneaking along the wall doesn't make the front look worse than it is.
Use the same temperature, pressure and gas composition. Your real-gas tests already handle that.
=#

#= 
New Plan:
    - Build activated carbon bed (no impregnated chemicals)
        - Just use a D/d_p ratio of 20 no questions asked
    - test with real natural gas and GC-MS its outputs
    - find stoichiometirc_time, actual_limit_time, length_of_unused_bed
    - size the bed to the desired plant_turnaround_interval and keep the superficial velocity the same (column needs to be wider to achive the same gas velocity)
    - check if an activated carbon bed alone is good enough, if not, try chemical impregnation or ZnO
    - done!
=#

function activated_carbon_filter_pressure_drop!(p, system)
    # Ergun equation, valid for roughly Re / (1 - void_fraction) < 2500 and bed diameter / particle diameter > 10
    media_diameter = p.cylindrical_media_diameter
    media_height = media_diameter * p.cylindrical_media_height_to_diameter_ratio

    media_volume = pi / 4 * media_diameter^2 * media_height
    media_surface_area = pi * media_diameter * media_height + pi / 2 * media_diameter^2

    volume_equivalent_sphere_diameter = cbrt(6 * media_volume / pi)

    # surface area of a sphere with the same volume / actual surface area
    media_sphericity = pi * volume_equivalent_sphere_diameter^2 / media_surface_area

    effective_media_diameter = media_sphericity * volume_equivalent_sphere_diameter

    density = p.main_stream.density
    dynamic_viscosity = p.main_stream.dynamic_viscosity
    superficial_velocity = p.target_superficial_gas_velocity
    void_fraction = p.bed_void_fraction

    bed_cross_sectional_area = p.main_stream.mass_flow / (density * superficial_velocity)
    bed_diameter = sqrt(4 * bed_cross_sectional_area / pi)
    bed_length = p.target_length_to_diameter_ratio * bed_diameter

    viscous_pressure_gradient = 150 * dynamic_viscosity * (1 - void_fraction)^2 * superficial_velocity / (void_fraction^3 * effective_media_diameter^2)
    inertial_pressure_gradient = 1.75 * density * (1 - void_fraction) * superficial_velocity^2 / (void_fraction^3 * effective_media_diameter)

    p.activated_carbon_filter_pressure_drop = (viscous_pressure_gradient + inertial_pressure_gradient) * bed_length # Pa
    
    p.main_stream.pressure -= p.activated_carbon_filter_pressure_drop
end

function activated_carbon_filter(p, system)
    # This is very simple to size
    feed_volumetric_flow = p.main_stream.mass_flow / p.main_stream.density

    target_cross_sectional_area = feed_volumetric_flow / p.target_superficial_gas_velocity

    p.tube_diameter_required = 2 * sqrt(target_cross_sectional_area / pi)

    p.tube_length_required = p.target_length_to_diameter_ratio * p.tube_diameter_required

    required_volume = target_cross_sectional_area * p.tube_length_required
    p.media_mass_required = ((1 - p.bed_void_fraction) * p.media_particle_density) * required_volume

    activated_carbon_filter_pressure_drop!(p, system)
end