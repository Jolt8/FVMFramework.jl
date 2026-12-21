function size_combustor_geometry!(p, system)
    # For now the combustor tube and the flue gas annulus run at the same mass flux, so they share one flow area
    # The frustum passage between them doesn't hold this area exactly: each of its stations gets its own flow area (see below)
    flue_gas_section_area = p.flue_gas_section_area

    # Kept as its own variable (equal to flue_gas_section_area for now) so the tube can later be given its own mass flux
    combustor_tube_flow_area = flue_gas_section_area

    # Flue gas annulus: flue gas flows upward between the reformer tube's outer wall and the sleeve, starting at z = 0 (the bottom face of the end cap)
    annulus_inner_radius = p.flue_gas_section_inner_wall_radius

    annulus_outer_radius = sqrt(flue_gas_section_area / pi + annulus_inner_radius^2)

    annulus_gap = annulus_outer_radius - annulus_inner_radius

    if annulus_gap <= 0.0u"m"
        @warn "Flue gas annulus gap is not positive" annulus_gap
    end

    # Combustor tube: vertical refractory tube on the centreline, flame holder at the bottom, fully burnt gas leaves the top
    combustor_tube_radius = sqrt(combustor_tube_flow_area / pi)

    combustor_tube_diameter = 2 * combustor_tube_radius

    combustor_tube_length = p.combustor_tube_length_to_diameter_ratio * combustor_tube_diameter

    # Check: with equal areas, pi*r_t^2 = pi*(r_o^2 - r_i^2) = 2*pi*r_mean*gap, so r_t = sqrt(2*r_mean*gap)
    mean_annulus_radius = (annulus_inner_radius + annulus_outer_radius) / 2

    combustor_tube_radius_check = sqrt(2 * mean_annulus_radius * annulus_gap)

    if combustor_tube_flow_area == flue_gas_section_area && !isapprox(combustor_tube_radius, combustor_tube_radius_check; rtol = 1e-9)
        @warn "Combustor tube radius does not match the equal-area check" combustor_tube_radius combustor_tube_radius_check
    end

    # Below this diameter the flame risks quenching on the tube wall
    if combustor_tube_diameter < p.minimum_combustor_tube_diameter
        @warn "Combustor tube diameter is below the minimum for a stable flame" combustor_tube_diameter p.minimum_combustor_tube_diameter
    end

    # The frustum runs from the tube rim out to the cone base, so the tube has to be narrower than the cone
    if combustor_tube_radius >= annulus_inner_radius
        error("The combustor tube (radius $(combustor_tube_radius)) is at least as wide as the deflector cone base (radius $(annulus_inner_radius)), so the frustum passage can't be built. Lower the tube's mass flux or widen the reformer.")
    end

    # Deflector cone: base flush against the end cap at z = 0, apex pointing down at the combustor tube
    # The cone insulates the end cap, so no heat passes through the cap
    cone_half_angle = p.deflector_cone_half_angle

    cone_height = annulus_inner_radius / tan(cone_half_angle)

    cone_tip_z = -cone_height

    # Tube exit: the standoff is the height of the cone tip above the tube exit plane
    # For a straight frustum at 45 deg, a standoff of about zero gave the most even flow area along the passage (roughly 0.84-1.29x the target at 0.5 kg/(m^2*s))
    # Larger standoffs make the middle of the frustum bulge wider
    cone_tip_standoff = p.cone_tip_standoff_over_tube_radius * combustor_tube_radius

    combustor_tube_exit_z = cone_tip_z - cone_tip_standoff

    flame_holder_z = combustor_tube_exit_z - combustor_tube_length

    overall_combustor_height = 0.0u"m" - flame_holder_z

    # Frustum outer wall: one straight line (in r, z) from the tube rim to the sleeve corner, so the mould only needs a handful of dimensions
    # The sleeve then continues straight up from the corner, which is the existing annulus
    point_tube_rim = (combustor_tube_radius, combustor_tube_exit_z)

    point_sleeve_corner = (annulus_outer_radius, 0.0u"m")

    cone_apex_point = (0.0u"m", cone_tip_z)

    cone_base_corner_point = (annulus_inner_radius, 0.0u"m")

    outer_wall_points = [point_tube_rim, point_sleeve_corner]

    cone_surface_points = [cone_apex_point, cone_base_corner_point]

    # The frustum has to stay below the cone surface (on the flow side), or it would close off the passage
    # Both are straight lines, so checking points along the frustum is enough
    for i in 0:100
        frustum_check_radius = point_tube_rim[1] + (point_sleeve_corner[1] - point_tube_rim[1]) * i / 100
        frustum_check_z = point_tube_rim[2] + (point_sleeve_corner[2] - point_tube_rim[2]) * i / 100
        cone_limit_z = frustum_check_radius < annulus_inner_radius ? cone_tip_z + frustum_check_radius / tan(cone_half_angle) : 0.0u"m"

        if frustum_check_z > cone_limit_z
            @warn "Combustor frustum crosses the deflector cone" frustum_check_radius frustum_check_z cone_limit_z
        end
    end

    # Flow area through the frustum passage
    # At a point P on the frustum, the gas has to pass through a ring-shaped "doorway" stretched between P and some point Q on the cone
    # Revolving the straight segment QP around the axis sweeps a frustum surface of area pi*(r_Q + r_P)*|QP|
    # The flow area at P is the smallest such doorway over all Q on the cone, which is the narrowest gap the gas squeezes through there
    # A straight frustum can't hold this area constant, so each station gets its own flow area and mass flux varies along the passage
    cone_search_points = [(annulus_inner_radius * i / 400, cone_tip_z + (annulus_inner_radius * i / 400) / tan(cone_half_angle)) for i in 0:400]

    n_cone_passage_stations = system.n_cone_passage_stations

    # Frustum points at the station boundaries (0 to n) and station midpoints (1 to n), evenly spaced along the frustum
    frustum_boundary_points = [(point_tube_rim[1] + (point_sleeve_corner[1] - point_tube_rim[1]) * i / n_cone_passage_stations, point_tube_rim[2] + (point_sleeve_corner[2] - point_tube_rim[2]) * i / n_cone_passage_stations) for i in 0:n_cone_passage_stations]

    frustum_midpoints = [(point_tube_rim[1] + (point_sleeve_corner[1] - point_tube_rim[1]) * (i - 0.5) / n_cone_passage_stations, point_tube_rim[2] + (point_sleeve_corner[2] - point_tube_rim[2]) * (i - 0.5) / n_cone_passage_stations) for i in 1:n_cone_passage_stations]

    # For each frustum point, the cone point Q that gives the narrowest doorway
    boundary_doorway_cone_points = [argmin(q -> pi * (q[1] + w[1]) * hypot(w[1] - q[1], w[2] - q[2]), cone_search_points) for w in frustum_boundary_points]

    midpoint_doorway_cone_points = [argmin(q -> pi * (q[1] + w[1]) * hypot(w[1] - q[1], w[2] - q[2]), cone_search_points) for w in frustum_midpoints]

    # The inner wall areas should cover the whole cone, so the first and last stations run from the apex and to the base corner
    boundary_doorway_cone_points[1] = cone_apex_point
    boundary_doorway_cone_points[end] = cone_base_corner_point

    # Midpoint of each boundary doorway: the flow path runs through these, so the distance between successive ones is the station length
    boundary_doorway_midpoints = [((q[1] + w[1]) / 2, (q[2] + w[2]) / 2) for (q, w) in zip(boundary_doorway_cone_points, frustum_boundary_points)]

    # Stations, in flow order: the combustor tube, then the frustum passage
    # The cone insulates the end cap, so none of these stations pass heat to the reformer: reformer_shared_wall_area is zero throughout
    # Hydraulic diameter: a doorway from Q to P has area pi*(r_Q + r_P)*|QP| and wetted perimeter 2*pi*(r_Q + r_P), so D_h = 2*|QP|
    n_combustor_tube_stations = system.n_combustor_tube_stations

    combustor_tube_station_length = combustor_tube_length / n_combustor_tube_stations

    for station_index in 1:n_combustor_tube_stations
        station = p.combustor_stations[station_index]

        station.length = combustor_tube_station_length
        station.cross_sectional_area = combustor_tube_flow_area
        station.hydraulic_diameter = combustor_tube_diameter
        station.inner_refractory_wall_area = 0.0u"m^2"
        station.outer_refractory_wall_area = 2 * pi * combustor_tube_radius * combustor_tube_station_length
        station.reformer_shared_wall_area = 0.0u"m^2"
    end

    for k in 1:n_cone_passage_stations
        station = p.combustor_stations[n_combustor_tube_stations + k]

        frustum_start, frustum_end = frustum_boundary_points[k], frustum_boundary_points[k+1]
        cone_start, cone_end = boundary_doorway_cone_points[k], boundary_doorway_cone_points[k+1]
        doorway_start, doorway_end = boundary_doorway_midpoints[k], boundary_doorway_midpoints[k+1]
        frustum_mid, cone_mid = frustum_midpoints[k], midpoint_doorway_cone_points[k]

        station.length = hypot(doorway_end[1] - doorway_start[1], doorway_end[2] - doorway_start[2])
        station.cross_sectional_area = pi * (cone_mid[1] + frustum_mid[1]) * hypot(frustum_mid[1] - cone_mid[1], frustum_mid[2] - cone_mid[2])
        station.hydraulic_diameter = 2 * hypot(frustum_mid[1] - cone_mid[1], frustum_mid[2] - cone_mid[2])
        station.inner_refractory_wall_area = pi * (cone_start[1] + cone_end[1]) * hypot(cone_end[1] - cone_start[1], cone_end[2] - cone_start[2])
        station.outer_refractory_wall_area = pi * (frustum_start[1] + frustum_end[1]) * hypot(frustum_end[1] - frustum_start[1], frustum_end[2] - frustum_start[2])
        station.reformer_shared_wall_area = 0.0u"m^2"
    end

    # Reporting only: how far the frustum's flow area strays from the target, which is how much the mass flux varies along the passage
    frustum_flow_area_ratios = [p.combustor_stations[n_combustor_tube_stations + k].cross_sectional_area / flue_gas_section_area for k in 1:n_cone_passage_stations]

    @info "Frustum passage flow area / target flow area" maximum(frustum_flow_area_ratios) minimum(frustum_flow_area_ratios)

    # Passage volume, exact: revolve the closed (r, z) outline apex -> tube rim -> sleeve corner -> cone base corner -> apex
    # Each edge contributes pi*(z2 - z1)*(r1^2 + r1*r2 + r2^2)/3 (a frustum), and the signed sum around the outline is the volume
    passage_outline_points = [cone_apex_point, point_tube_rim, point_sleeve_corner, cone_base_corner_point, cone_apex_point]

    cone_passage_volume = abs(sum(pi * (b[2] - a[2]) * (a[1]^2 + a[1] * b[1] + b[1]^2) / 3 for (a, b) in zip(passage_outline_points[1:end-1], passage_outline_points[2:end])))

    combustor_tube_volume = combustor_tube_flow_area * combustor_tube_length

    total_combustor_refractory_area = sum(station.inner_refractory_wall_area + station.outer_refractory_wall_area for station in p.combustor_stations)

    p.combustor_tube_flow_area = combustor_tube_flow_area
    p.flue_gas_section_outer_wall_radius = annulus_outer_radius
    p.flue_gas_annulus_gap = annulus_gap
    p.combustor_tube_radius = combustor_tube_radius
    p.combustor_tube_diameter = combustor_tube_diameter
    p.combustor_tube_length = combustor_tube_length
    p.deflector_cone_height = cone_height
    p.deflector_cone_tip_z = cone_tip_z
    p.combustor_tube_exit_z = combustor_tube_exit_z
    p.flame_holder_z = flame_holder_z
    p.overall_combustor_height = overall_combustor_height
    p.combustor_tube_volume = combustor_tube_volume
    p.cone_passage_volume = cone_passage_volume
    p.total_combustor_refractory_area = total_combustor_refractory_area

    # The (r, z) point lists can't live in the ComponentVector, so they're returned for plotting
    return (outer_wall_points = outer_wall_points, cone_surface_points = cone_surface_points)
end
