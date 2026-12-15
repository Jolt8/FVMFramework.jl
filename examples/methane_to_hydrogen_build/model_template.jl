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
)

properties = ComponentVector(
    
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
)