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

    # g of sulfur compound captured / g of activated carbon
    activated_carbon_hydrogen_sulfide_capacity = (
        low = 0.01,
        high = 0.05,
        nominal = 0.03,
        type = :parameter,
        worst_case = :low
    ),
    activated_carbon_mercaptan_hydrogen_sulfide_capacity = ( # applied to tbm, the surrogate for all mercaptans
        low = 0.10,
        high = 0.40,
        nominal = 0.20,
        type = :parameter,
        worst_case = :low
    ),
)

activated_carbon_filter_properties = ComponentVector(
    target_tube_diameter_to_pellet_diameter_fraction = 10.0, # keeps gas from slipping along the tube wall
    cylindrical_media_height_to_diameter_ratio = 3.0,
    bed_void_fraction = 0.40, # assumed typical value for randomly packed pellets, measure this for the real bed
    media_particle_density = 500.0u"kg/m^3", #includes pores, pure activated carbon would be denser

    desired_research_saturation_time = 1.0u"hr", # only used when system.size_activated_carbon_for_desired_research_saturation_time is true

    # Sized / Cached Properties:
    tube_diameter_required = 0.0u"m",
    cylindrical_media_diameter = 0.0u"m",
    tube_length_required = 0.0u"m",
    media_mass_required_for_hydrogen_sulfide = 0.0u"kg",
    media_mass_required_for_tbm = 0.0u"kg",
    media_mass_required = 0.0u"kg", # sum of the two above
    gas_space_velocity = 0.0u"1/s", # volumetric gas flow / bed volume, multiply by 3600 for GHSV in 1/hr
    superficial_gas_velocity = 0.0u"m/s",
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

    tube_target_length_to_diameter_ratio = (
        min = 3.0,
        max = 5.0,
        guess = 4.0
    ),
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
        - Aim for a tube L/D ratio of 3:1 to 5:1
        - Use a tube diameter / pellet diameter (D/d_p) ratio of 10
    - test with real natural gas and GC-MS its outputs
    - find stoichiometirc_time, actual_limit_time, length_of_unused_bed
    - size the bed to the desired plant_turnaround_interval and keep the superficial velocity the same (column needs to be wider to achive the same gas velocity)
    - check if an activated carbon bed alone is good enough, if not, try chemical impregnation or ZnO
    - done!
=#


#= Conclusions:
The turnaround time now sets the gas space velocity in activated_carbon_filter.jl. The sizing runs in this order:

Turnaround time and sulfur capacity give the carbon mass and bed volume.
Gas flow divided by bed volume gives gas_space_velocity, stored in 1/s (multiply by 3600 for the usual 1/hr).
Bed volume and target L/D give the tube diameter and length.
Space velocity times tube length gives superficial_gas_velocity.
Tube diameter / 10 gives the pellet diameter.
This swaps L/D and velocity again. Turnaround time only fixes the bed volume, so one of them has to be an input. tube_target_length_to_diameter_ratio is now the optimized parameter (3 to 5, guess 4), and target_superficial_gas_velocity is gone.

Results for 1 year at 3e-5 kg/s and L/D of 4:

Case	Carbon	Space velocity	Diameter × length	Superficial velocity	Pellet diameter
Tariff, nominal	584 g	74 1/hr	85 mm × 0.34 m	0.0070 m/s	8.5 mm
Tariff, worst case	1.43 kg	30 1/hr	115 mm × 0.46 m	0.0039 m/s	11.5 mm
Operating, nominal	128 g	338 1/hr	51 mm × 0.21 m	0.019 m/s	5.1 mm
Operating, worst case	303 g	143 1/hr	69 mm × 0.27 m	0.011 m/s	6.9 mm
Pressure drop is 1 Pa or less in all four.

Space velocity doesn't depend on plant flow. It depends only on turnaround time, sulfur levels, capacity, bed density and gas density. Halving the turnaround doubles it to 148 1/hr.
Your 7 mm pellets are small enough for the tariff cases and nearly so for the operating worst case (6.9 mm). They're too big for the operating nominal case.
The 1 hour research case isn't buildable. It gives a 4 mm × 17 mm tube with 0.4 mm pellets and gas at 3 m/s. The switch needs a much longer time or gas spiked with extra sulfur.
The lab test needs to match this velocity. Your notes rely on keeping superficial velocity the same when scaling up, but the research switch sizes its own, so the two won't match automatically.
The flowsheet still stops at line 182. Change update_process_properties to update_properties! and it should finish.
=#

#=
I'd still change four things, most important first:

Zero sulfur at the outlet. This hides the main tradeoff in your plant. 
With no sulfur reaching the reformer, its catalyst never gets poisoned. 
Even at your 0.1 ppmv spec, I get about 5.6 mmol of sulfur a year, enough to use up roughly 270 g of catalyst at your nominal nickel value and 50% cutoff. 
That's more than the roughly 100 g I estimated the reaction needs. Make outlet sulfur an uncertain parameter instead.

Pellet size as a result. Tube diameter / 10 is the largest pellet you should use, not the one to aim for. 
It gives 8.5 mm pellets that are 25 mm long in a 34 cm bed. Diffusion time grows with diameter squared, so big pellets smear out the breakthrough front. 
Pressure drop is tiny, so pick 1-3 mm media and just check that the ratio is above 10.

The capacities. 
They set the size of everything, but they're still the ranges I thought looked optimistic for plain carbon. 
The LLM warned you about the H2S minimum too.

The bed resizes with every uncertainty. 
Each capacity value gives you a different tube, but you'll only build one. 
Size it once, then fix it and let run time be the uncertain result. 
That fits your :rated_against margins, and it's the right setup for the lab test too: choose a tube and flow, then predict when it breaks through.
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
    superficial_velocity = p.superficial_gas_velocity
    void_fraction = p.bed_void_fraction

    viscous_pressure_gradient = 150 * dynamic_viscosity * (1 - void_fraction)^2 * superficial_velocity / (void_fraction^3 * effective_media_diameter^2)
    inertial_pressure_gradient = 1.75 * density * (1 - void_fraction) * superficial_velocity^2 / (void_fraction^3 * effective_media_diameter)

    p.activated_carbon_filter_pressure_drop = (viscous_pressure_gradient + inertial_pressure_gradient) * p.tube_length_required # Pa
    
    p.main_stream.pressure -= p.activated_carbon_filter_pressure_drop
end

function activated_carbon_media_mass_required!(p, system)
    saturation_time = if system.size_activated_carbon_for_desired_research_saturation_time
        p.desired_research_saturation_time
    else
        p.plant_turnaround_interval
    end

    # total gas treated before the bed is saturated
    gas_mass_treated = p.main_stream.mass_flow * saturation_time
    mass_fractions = p.main_stream.mass_fractions

    p.media_mass_required_for_hydrogen_sulfide = gas_mass_treated * mass_fractions.hydrogen_sulfide / p.activated_carbon_hydrogen_sulfide_capacity
    p.media_mass_required_for_tbm = gas_mass_treated * mass_fractions.tbm / p.activated_carbon_mercaptan_hydrogen_sulfide_capacity

    # H2S and tbm compete for the same adsorption sites, so each one needs its own share of the carbon
    p.media_mass_required = p.media_mass_required_for_hydrogen_sulfide + p.media_mass_required_for_tbm
end

function activated_carbon_filter!(p, system)
    activated_carbon_media_mass_required!(p, system)

    # saturation time and sulfur capacity set the bed volume, and therefore the space velocity
    bed_bulk_density = (1 - p.bed_void_fraction) * p.media_particle_density
    required_volume = p.media_mass_required / bed_bulk_density

    feed_volumetric_flow = p.main_stream.mass_flow / p.main_stream.density
    p.gas_space_velocity = feed_volumetric_flow / required_volume

    # volume = pi / 4 * diameter^2 * (length_to_diameter_ratio * diameter)
    p.tube_diameter_required = cbrt(4 * required_volume / (pi * p.tube_target_length_to_diameter_ratio))
    p.tube_length_required = p.tube_target_length_to_diameter_ratio * p.tube_diameter_required

    # superficial velocity = space velocity * bed length
    p.superficial_gas_velocity = p.gas_space_velocity * p.tube_length_required

    # tube diameter sets the pellet diameter
    p.cylindrical_media_diameter = p.tube_diameter_required / p.target_tube_diameter_to_pellet_diameter_fraction

    activated_carbon_filter_pressure_drop!(p, system)

    # assume complete sulfur removal, update_properties! resets these to the inlet values
    p.main_stream.mass_fractions.hydrogen_sulfide = 0.0
    p.main_stream.mass_fractions.tbm = 0.0
end
