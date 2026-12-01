#These were starting to take up too much space, so I decided to move them

function _colebrook_rough_straight_friction_factor(
    friction_factor,
    p, system, nozzle_station, helical_station
)
    rhs_friction_factor = (
        -2.0 * log10(
            ((p.wall_equivalent_sand_grain_roughness / helical_station.hydraulic_diameter) / 3.7) + 
            (2.51 / (helical_station.coolant_reynolds_number * sqrt(friction_factor)))
        )
    )

    lhs_friction_factor = (1 / sqrt(friction_factor))

    return lhs_friction_factor - rhs_friction_factor
end

function get_colebrook_implicit_rough_straight_friction_factor(
    p, system, nozzle_station, helical_station
)
    return find_zero(friction_factor -> _colebrook_rough_straight_friction_factor(
        friction_factor, p, system, nozzle_station, helical_station
    ),
        (0.001, 100_000)
    )
end

function get_haaland_explicit_rough_straight_friction_factor(
    p, system, nozzle_station, helical_station
)
    relative_roughness = uconvert(NoUnits, p.wall_equivalent_sand_grain_roughness / helical_station.hydraulic_diameter)
    
    return (1 / 
        (-1.8 * log10((relative_roughness / 3.7)^1.11 + 6.9 / helical_station.coolant_reynolds_number))
    )^2
end

function get_smooth_straight_friction_factor(
    p, system, nozzle_station, helical_station
)
    smooth_straight_friction_factor = (0.790 * log(helical_station.coolant_reynolds_number) - 1.64)^(-2)

    return smooth_straight_friction_factor
end

function get_smooth_curved_friction_factor(
    p, system, nozzle_station, helical_station
)
    curvature_ratio = (helical_station.hydraulic_diameter / 2) / helical_station.helix_curvature_radius

    smooth_curved_friction_factor = 0.304 * ustrip(NoUnits, helical_station.coolant_reynolds_number)^(-0.25) + 0.029 * ustrip(NoUnits, curvature_ratio)^(0.5)

    return smooth_curved_friction_factor
end

function get_rough_curved_friction_factor(
    p, system, nozzle_station, helical_station
)
    if system.use_implicit_colebrook == true
        rough_friction_factor = get_colebrook_implicit_rough_straight_friction_factor(
            p, system, nozzle_station, helical_station
        )
    else
        rough_friction_factor = get_haaland_explicit_rough_straight_friction_factor(
            p, system, nozzle_station, helical_station
        )
    end


    smooth_straight_friction_factor = get_smooth_straight_friction_factor(
        p, system, nozzle_station, helical_station
    )

    smooth_curved_friction_factor = get_smooth_curved_friction_factor(
        p, system, nozzle_station, helical_station
    )

    return rough_friction_factor * (smooth_curved_friction_factor / smooth_straight_friction_factor)
end

# Pressure drop equation:
function get_helix_frictional_pressure_drop(
    p, system, nozzle_station, helical_station,
    coolant_temperature, coolant_pressure
)
    mass_flux = p.coolant_mass_flow / (p.number_of_channels * helical_station.single_channel_flow_area)

    coolant_velocity = mass_flux / p.coolant_density

    coolant_pressure_drop = p.rough_friction_factor * (helical_station.channel_length_along_nozzle_station / helical_station.hydraulic_diameter) * ((p.coolant_density * coolant_velocity^2) / 2)

    return coolant_pressure_drop
end