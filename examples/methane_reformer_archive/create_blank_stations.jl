# 
# Inlet is at the bottom, outlet is at the top
struct SyngasReturnStation
    inlet_position::Float64
    mid_position::Float64
    outlet_position::Float64
    cross_sectional_area::Float64
    reformer_shared_wall_area::Float64
end

# Inlet is at the top, outlet is at the bottom
struct ReformerStation
    inlet_position::Float64
    mid_position::Float64
    outlet_position::Float64
    cross_sectional_area::Float64
    syngas_return_shared_wall_area::Float64
    flue_gas_shared_wall_area::Float64
end

# Inlet is at the bottom, outlet is at the top
struct FlueGasStation
    inlet_position::Float64
    mid_position::Float64
    outlet_position::Float64
    cross_sectional_area::Float64
    reformer_shared_wall_area::Float64
    sleeve_wall_area::Float64
end

# <neighbour>_shared_wall_area is the wall area facing that neighbour, measured on this station's own side of the wall
function create_stations(system)
    syngas_return_station_blank = ComponentVector(
        length = 0.0u"m",
        cross_sectional_area = 0.0u"m^2",
        hydraulic_diameter = 0.0u"m",
        reformer_shared_wall_area = 0.0u"m^2",
    )

    syngas_return_stations = [copy(syngas_return_station_blank) for _ in 1:system.n_stations]

    reformer_station_blank = ComponentVector(
        length = 0.0u"m",
        cross_sectional_area = 0.0u"m^2",
        hydraulic_diameter = 0.0u"m",
        syngas_return_shared_wall_area = 0.0u"m^2",
        flue_gas_shared_wall_area = 0.0u"m^2"
    )

    reformer_stations = [copy(reformer_station_blank) for _ in 1:system.n_stations]

    reformer_endcap_station_blank = ComponentVector(
        length = 0.0u"m",
        cross_sectional_area = 0.0u"m^2",
        hydraulic_diameter = 0.0u"m",
        syngas_return_shared_wall_area = 0.0u"m^2",
        flue_gas_shared_wall_area = 0.0u"m^2"
    )

    reformer_endcap_stations = [copy(reformer_endcap_station_blank) for _ in 1:2]

    flue_gas_station_blank = ComponentVector(
        length = 0.0u"m",
        cross_sectional_area = 0.0u"m^2",
        hydraulic_diameter = 0.0u"m",
        reformer_shared_wall_area = 0.0u"m^2",
        sleeve_wall_area = 0.0u"m^2"
    )

    flue_gas_stations = [copy(flue_gas_station_blank) for _ in 1:system.n_stations]

    combustor_station_blank = ComponentVector(
        length = 0.0u"m",
        cross_sectional_area = 0.0u"m^2",
        hydraulic_diameter = 0.0u"m",
        inner_refractory_wall_area = 0.0u"m^2",
        outer_refractory_wall_area = 0.0u"m^2",
        reformer_shared_wall_area = 0.0u"m^2"
    )

    combustor_stations = [copy(combustor_station_blank) for _ in 1:(system.n_combustor_tube_stations + system.n_cone_passage_stations)]

    return syngas_return_stations, reformer_stations, reformer_endcap_stations, flue_gas_stations, combustor_stations
end