using Revise

using FVMFramework

using Logging
using Unitful
using NonlinearSolve
using ComponentArrays
using LinearAlgebra
using OrderedCollections

using CoolProp

using Optim #for shroud relative velocity minimization

using Roots

system = (
    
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
    inducer_blockage = (
        low = 0.01,
        high = 0.05,
        nominal = 0.03,
        type = :parameter,
        worst_case = :high
    ),
    exit_blockage = (
        low = 0.05,
        high = 0.25,
        nominal = 0.15,
        type = :parameter,
        worst_case = :high
    ),
    wall_equivalent_sand_grain_roughness = (
        low = 1.0u"μm",
        high = 50.0u"μm",
        nominal = 20.0u"μm",
        type = :parameter,
        worst_case = :high,
    ),

    #Internal Losses: 
    incidence_loss_coefficient = (
        0.5,
        0.7,
        0.6,
        type = :parameter,
        worst_case = :high
    ),
    incidence_loss_conrad_galvas_uncertainty = (
        low = 0.5,
        high = 1.5,
        nominal = 1.0,
        type = :model,
        worst_case = :high
    )
)

properties = ComponentVector(
    # main design parameters:
    mass_flow = 1.0u"kg/s",
    pressure_ratio = 1.3,

    inlet_pressure = 1.0u"atm",
    inlet_temperature = 21.3u"°C",
    inlet_density = 0.0u"kg/m^3", #cached
    inlet_enthalpy = 0.0u"J/kg", #cached
    inlet_entropy = 0.0u"J/(kg*K)", #cached

    #CACHED PROPERTIES (including cached properties tracked for output reasons):
    n_splitter_blades = 0,
    n_blades_total = 0,
    shaft_angular_speed = 0.0u"rad/s", #updated based on shaft_rpm
    inducer_shroud_radius = 0.0u"mm",
    effective_blade_number = 0.0,
    slip_factor = 0.0,
    wiesner_limiting_radius_ratio = 0.0,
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
    shaft_rpm = (
        min = 50_000u"rpm",
        max = 100_000u"rpm",
        guess = 60_000u"rpm",
    ),
    blade_backsweep_from_radial = (
        min = 35.0u"°",
        max = 35.0u"°",
        guess = 35.0u"°"
    ),
    n_full_blades = (
        min = 3, 
        max = 10,
        guess = 7
    ),

    # represents the point at which the leading edge of the splitters is located (along the meridional path)
    split_point_along_meridional_path = (
        min = 0.25,
        max = 0.45,
        guess = 0.35
    ), 

    inducer_hub_radius = (
        min = 5.0u"mm",
        max = 50.0u"mm",
        guess = 10.0u"mm"
    ),
    #= 
    # NOTE: inducer shroud radius is root-finded to get the minimum shroud relative velocity
    # So this parameter is sized
    inducer_shroud_radius = (
        min = 5.0u"mm",
        max = 50.0u"mm",
        guess = 10.0u"mm"
    )
    =#

    # this parameter is quite strange, you will probably have to do some reading up on it
    exit_flow_coefficient = (
        min = 0.25,
        max = 0.45,
        guess = 0.25
    ),


    # Parameters that describe the thickness along the blade streamwise and spanwise

    # NOTE: we linearly interpolate the thickness from hub to root because that geometry is *much* easier to machine

    # percentage length along the meridional line where the blade thickness is at its maximum 
    # most centrifugal compressors make the hub and shroud thickness peak at the same location
    thickness_peak_location = (
        min = 0.3,
        max = 0.5,
        guess = 0.4
    ),

    # thickness at the point closest to the hub and closest to the inlet
    hub_leading_edge_thickness = (
        min = 1.0u"mm",
        max = 10.0u"mm",
        guess = 2.0u"mm",
    ),

    # thickness at the point furthest from the hub and closest to the inlet
    shroud_leading_edge_thickness = (
        min = 0.5u"mm",
        max = 2.0u"mm",
        guess = 1.0u"mm",
    ), 

    # thickness cloest to the hub where the blade is x% through the meridional path length
    hub_thickness_at_peak_location = (
        min = 1.0u"mm",
        max = 10.0u"mm",
        guess = 2.0u"mm",
    ),

    # thickness furthest from the hub where the blade is x% through the meridional path length
    shroud_max_thickness = (
        min = 0.5u"mm",
        max = 2.0u"mm",
        guess = 1.0u"mm",
    ),

    # thickness closest to the hub closest to the exit (trailing edge)
    hub_trailing_edge_thickness = (
        min = 1.0u"mm",
        max = 10.0u"mm",
        guess = 2.0u"mm",
    ),

    # thickness furthest to the hub closest to the exit (trailing edge)
    shroud_trailing_edge_thickness = (
        min = 0.5u"mm",
        max = 2.0u"mm",
        guess = 1.0u"mm",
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


# Desired performance inputs: pressure ratio and mass flow

#=
1.  Inputs: N, motor curve, inlet p01 and T01, humidity, β2b, Z, r3/r2, material.
2.  Sweep U2. For each value get D2, then ṁ from the power budget, then φ and Ns.
3.  Size the inducer for minimum relative tip Mach (Inducer).
4.  Size b2 from continuity with an assumed exit blockage; get σ and cθ2 (Impeller exit).
5.  Losses → η → PR (Impeller loss model, Diffuser).
6.  Iterate steps 2–5 until ṁ, η and ψ are consistent.
7.  Check the resin stress and temperature limits (Mechanical) and flag any violation.
=#

function update_properties!(p, system)
    p.n_splitter_blades = p.n_blades #having just as many splitter blades as inlet blades is industry standard

    p.shaft_angular_speed = 2 * pi * p.shaft_rpm / 60

    p.n_blades_total = p.n_full_blades + p.n_splitter_blades
end

function get_shroud_relative_velocity(inducer_shroud_radius, p, system)
    # ↑ inducer_shroud_radius : inducer_hub_radius = ↓ inducer_axial_velocity

    inlet_density_guess = p.inlet_density

    inlet_density_change = 10000

    while inlet_density_change > 1e-3
        p.inducer_axial_velocity = p.mass_flow / (
            inlet_density_guess * pi * (inducer_shroud_radius^2 - p.inducer_hub_radius^2) * (1 - p.inducer_blockage)
        )

        old_density_guess = inlet_density_guess

        new_enthalpy = p.inlet_enthalpy + (p.inducer_axial_velocity^2 / 2)
        inlet_density_guess = PropsSI("D", "H", new_enthalpy, "S", p.inlet_entropy)

        inlet_density_change = abs(inlet_density_guess - old_density_guess)
    end

    #blade_tip_speed is p.shaft_angular_speed * p.inducer_shroud_radius
    shroud_relative_velocity = sqrt(p.inducer_axial_velocity^2 + (p.shaft_angular_speed * p.inducer_shroud_radius)^2)

    #shroud_relative_velocity represents the magnitude of the incoming fluid velocity as seen from the rotating reference frame of the impeller tip (shroud) at the inducer inlet.

    return shroud_relative_velocity #we're trying to minimize this by changing inducer_shroud_radius
end

function get_inducer_blade_metal_blockage(p, system, inducer_passage_axial_velocity; n_points = 21)
    radii = range(p.inducer_hub_radius, p.inducer_shroud_radius, length = n_points)
    span = p.inducer_shroud_radius - p.inducer_hub_radius

    blocked_tangential_width = map(radii) do r
        thickness = p.hub_leading_edge_thickness +
            (p.shroud_leading_edge_thickness - p.hub_leading_edge_thickness) * (r - p.inducer_hub_radius) / span
        blade_angle = atan(p.shaft_angular_speed * r, passage_axial_velocity) # zero incidence at each radius
        thickness / cos(blade_angle)
    end

    blocked_area = p.n_full_blades * step(radii) *
        (sum(blocked_tangential_width) - (first(blocked_tangential_width) + last(blocked_tangential_width)) / 2)
    annulus_area = pi * (p.inducer_shroud_radius^2 - p.inducer_hub_radius^2)

    return blocked_area / annulus_area
end 

function update_rms_blade_variables!(p, system; n_iterations = 3)
    p.inducer_rms_radius = sqrt((p.inducer_shroud_radius^2 + p.inducer_hub_radius^2) / 2)
    p.inducer_rms_blade_speed = p.shaft_angular_speed * p.inducer_rms_radius

    # upstream of the blades: what the flow arrives with (assumes no inlet swirl)
    p.inducer_rms_relative_flow_angle = atan(p.inducer_rms_blade_speed, p.inducer_axial_velocity)
    p.inducer_rms_relative_velocity = sqrt(p.inducer_axial_velocity^2 + p.inducer_rms_blade_speed^2)

    # inside the blade row: blockage and passage velocity depend on each other, so iterate
    p.inducer_passage_axial_velocity = p.inducer_axial_velocity
    for _ in 1:n_iterations
        p.inducer_blade_metal_blockage = get_inducer_blade_metal_blockage(p, system, p.inducer_passage_axial_velocity)
        p.inducer_passage_axial_velocity = p.inducer_axial_velocity / (1 - p.inducer_blade_metal_blockage)
    end

    # design choice: cut the blade to match the passage flow
    #TODO: look more into the implications of making the rms_blade_angle equal to the relative flow angle
    p.inducer_rms_blade_angle = atan(p.inducer_rms_blade_speed, p.inducer_passage_axial_velocity)

    # the reference angle for the Galvas incidence loss
    p.inducer_rms_optimum_flow_angle = atan(tan(p.inducer_rms_blade_angle) / (1 - p.inducer_blade_metal_blockage))
end

uncertainties = merge(uncertainties, (
    incidence_loss_coefficient = (
        0.5,
        0.7,
        0.6,
        type = :parameter,
        worst_case = :high
    ),
    incidence_loss_conrad_galvas_uncertainty = (
        low = 0.5,
        high = 1.5,
        nominal = 1.0,
        type = :model,
        worst_case = :high
    )
))

function incidence_loss_conrad_galvas(p, system)
    incidence_loss = p.incidence_loss_coefficient * (
        (p.inducer_rms_relative_velocity * sin(p.inducer_rms_relative_flow_angle - p.inducer_rms_optimum_flow_angle))^2 / 2
    )

    incidence_loss *= p.incidence_loss_conrad_galvas_uncertainty

    return incidence_loss
end

uncertainties = merge(uncertainties, (
    blade_loading_loss_coppage_uncertainty = (
        low = (1 - 0.4),
        high = (1 + 0.4),
        nominal = 1.0,
        type = :model,
        worst_case = :high
    ),
))

function blade_loading_loss_coppage(p, system)
    coppage_diffusion_factor = (
        1 - (p.exit_relative_velocity - p.shroud_relative_velocity) +
        (
            (0.75 * (p.euler_work / p.tip_speed)) /
            ((p.shroud_relative_velocity - p.exit_relative_velocity) * (
                ((p.n_total_blades / pi) * (1 - (p.inducer_shroud_radius / p.impeller_tip_radius)) + 2 * (p.inducer_shroud_radius / p.impeller_tip_radius))
            ))
        )
    )

    coppage_diffusion_factor *= blade_loading_loss_coppage_uncertainty

    return coppage_diffusion_factor
end

function update_hydraulic_diameters(p, system)
    # blade angles at hub and shroud (measured from axial), zero incidence against the passage axial velocity
    # same convention as get_inducer_blade_metal_blockage
    hub_blade_angle = atan(p.shaft_angular_speed * p.inducer_hub_radius, p.inducer_passage_axial_velocity)
    shroud_blade_angle = atan(p.shaft_angular_speed * p.inducer_shroud_radius, p.inducer_passage_axial_velocity)

    # throat opening normal to the blades at hub and shroud: o = (2π r / Z_FB) cos β1b - t1
    hub_throat_opening = (2 * pi * p.inducer_hub_radius / p.n_full_blades) * cos(hub_blade_angle) - p.hub_leading_edge_thickness
    shroud_throat_opening = (2 * pi * p.inducer_shroud_radius / p.n_full_blades) * cos(shroud_blade_angle) - p.shroud_leading_edge_thickness

    inducer_blade_height = p.inducer_shroud_radius - p.inducer_hub_radius

    # trapezoidal passage between two adjacent full blades
    inducer_passage_area = 0.5 * (hub_throat_opening + shroud_throat_opening) * inducer_blade_height
    inducer_passage_wetted_perimeter = hub_throat_opening + shroud_throat_opening + 2 * inducer_blade_height

    p.inducer_hydraulic_diameter = 4 * inducer_passage_area / inducer_passage_wetted_perimeter

    passage_width_between_adjacent_blades = (2 * pi * p.impeller_tip_radius / p.n_total_blades) * cos(p.blade_backsweep_from_radial) - p.blade_trailing_edge_thickness
    exit_passage_area = (2 * pi * p.impeller_tip_radius - p.n_total_blades * p.blade_trailing_edge_thickness / cos(p.blade_backsweep_from_radial)) * p.impeller_exit_width

    exit_passage_wetted_perimeter = 2 * (passage_width_between_adjacent_blades + p.impeller_exit_width)

    p.exit_hydraulic_diameter = 4 * exit_passage_area / exit_passage_wetted_perimeter

    p.mean_passage_hydraulic_diameter = 0.5 * (p.inducer_hydraulic_diameter + p.exit_hydraulic_diameter)
end

function friction_factor_haaland(p, system)
    p.wall_equivalent_sand_grain_roughness
    p.inducer_hydraulic_diameter
    p.passage_reynolds_number
    friction_factor = 1 / (

    )


function skin_friction_loss(p, system)
    
end




function get_internal_loses(p, system)
    incidence_loss = incidence_loss_conrad_galvas(p, system)
end

function get_parasitic_losses(p, system)
end

function _exit_static_density(exit_static_density_guess, p, system)
    p.exit_static_density = exit_static_density_guess

    p.impeller_exit_width = p.mass_flow / (
        p.exit_static_density * p.exit_radial_velocity * (1 - p.exit_blockage) * (
            2 * pi * p.impeller_tip_radius - (
                ((p.n_total_blades) * p.blade_trailing_edge_thickness) /
                (cosd(p.blade_backsweep_from_radial))
            )
        )
    )

    guess_exit_enthalpy = p.inlet_enthalpy + p.euler_work
    p.exit_static_temperature = PropsSI("T", "H", guess_exit_enthalpy, "S", p.inlet_entropy) #just a guess for now

    # internal_losses raise entropy without raising work input: lower pressure ratio at fixed power
    internal_losses = get_internal_losses(p, system)

    # parasitic_losses add to the work input as heat: they raise power draw and exit temperature without raising pressure 
    parasitic_losses = get_parasitic_losses(p, system)

    guess_exit_enthalpy_with_parasitic_losses = p.inlet_enthalpy + p.euler_work + parasitic_losses
    p.exit_static_temperature = PropsSI("T", "H", guess_exit_enthalpy_with_parasitic_losses, "S", p.inlet_entropy)
    
    guess_exit_enthalpy_with_internal_losses = p.inlet_enthalpy + p.euler_work - internal_losses
    p.exit_static_pressure = PropsSI("T", "H", guess_exit_enthalpy_with_internal_losses, "S", p.inlet_entropy)

    p.exit_static_density = PropsSI("D", "T", p.exit_static_temperature, "P", p.exit_static_pressure)

    return exit_static_density_guess - p.exit_static_density
end

function overall_compressor_update(
    tip_speed, p, system
)
    p.tip_speed = tip_speed

    update_properties(p, system)

    p.inlet_density = PropsSI("D", "T", p.inlet_temperature, "P", p.inlet_pressure)
    p.inlet_enthalpy = PropsSI("H", "T", p.inlet_temperature, "P", p.inlet_pressure)
    p.inlet_entropy = PropsSI("S", "T", p.inlet_temperature, "P", p.inlet_pressure)

    p.impeller_tip_radius = p.tip_speed / p.shaft_angular_speed
    p.impeller_tip_diameter = p.impeller_tip_radius * 2

    shroud_relative_velocity_res = get_shroud_relative_velocity(
        inducer_shroud_radius -> get_shroud_relative_velocity(inducer_shroud_radius, p, system), 
        0, 1000
    )

    p.inducer_shroud_radius = Optim.minimizer(shroud_relative_velocity_res)
    p.shroud_relative_velocity = get_shroud_relative_velocity(p.inducer_shroud_radius, p, system)

    p.effective_blade_number = p.n_full_blades + (p.splitter_length_fraction) * p.n_splitter_blades

    p.slip_factor - 1 - (sqrt(cosd(p.blade_backsweep_from_radial))) / p.effective_blade_number^0.7

    p.wiesner_limiting_radius_ratio = exp(-1 * ((8.16 * cosd(p.blade_backsweep_from_radial)) / p.effective_blade_number))

    # velocity of the fluid compressor to the main axis after leaving the blades
    #this is also the exit meridional velocity
    p.exit_radial_velocity = p.exit_flow_coefficient * p.tip_speed

    # velocity of the fluid tangential/circumferential to the compressor after leaving the blades
    p.exit_absolute_swirl_velocity = p.slip_factor * tand(p.blade_backsweep_from_radial)

    p.exit_absolute_velocity = sqrt(p.exit_radial_velocity^2 + p.exit_absolute_swirl_velocity^2)
    exit_relative_tangential_velocity = p.exit_absolute_swirl_velocity - p.tip_speed
    p.exit_relative_velocity = sqrt(p.exit_radial_velocity^2 + exit_relative_tangential_velocity^2)

    p.euler_work = p.tip_speed * p.exit_absolute_swirl_velocity

    inducer_passage_hydraulic_diameter = p.

    update_rms_blade_variables(p, system)

    p.exit_static_density = find_zero(
        exit_static_density_guess -> get_station_area_to_throat_area_based_on_mach_number(exit_static_density_guess, p, system), 
        (0.000, 10.0),
        #xatol = 0.0001
    )
end


#Just an idea:
function fluid_absolute_velocity_at_radial_meridional_position(radial_position, meridional_position, p, system)
    #radial position varies from 0 (surface of hub) to 1.0 (tip of blades)
    #meridional_position varies from 0 (inlet) to 1.0 (exit)
end

function fluid_radial_velocity_at_radial_meridonial_position(radial_position, meridional_position, p, system)
end








