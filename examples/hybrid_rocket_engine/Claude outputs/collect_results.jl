# Runs the user's nozzle_thermals.jl unchanged, then repeats the same march while recording
# per-station values. Only reads/calls the user's functions; nothing in their files is modified.
const SCRIPT = raw"c:\Users\wille\Desktop\FVMFramework\examples\hybrid_rocket_engine\nozzle_thermals\nozzle_thermals.jl"
const OUTDIR = raw"c:\Users\wille\Desktop\FVMFramework\examples\hybrid_rocket_engine\Claude outputs"

redirect_stdout(devnull) do
    include(SCRIPT)
end

using Printf, Dates

f(x, u, d = 3) = round(ustrip(uconvert(u, x)), digits = d)

# Mirrors march_nozzle_length: counter-current, the coolant enters at the nozzle exit and flows toward the chamber
# (`reverse(nozzle_stations)`). Rows are stored by geometric station index (1 = chamber end, N = nozzle exit),
# with `flow_order` giving the order the coolant reaches them.
function record_march(p, system, nozzle_stations)
    rows = Vector{NamedTuple}(undef, length(nozzle_stations))
    p.coolant_temperature = p.coolant_inlet_temperature
    p.coolant_pressure = p.coolant_inlet_pressure

    for (i, station_index) in enumerate(reverse(eachindex(nozzle_stations)))
        nozzle_station = nozzle_stations[station_index]
        update_properties!(p, system, p.coolant_temperature, p.coolant_pressure)
        if i == 1
            p.wall_thickness = p.min_wall_thickness
        end
        provisional_helical_station = get_helical_station(p, system, nozzle_station, p.coolant_temperature, p.coolant_pressure)
        p.nucleate_boiling_onset_wall_temperature = find_nucleate_boiling_onset_wall_temperature(
            p, system, nozzle_station, provisional_helical_station, p.coolant_temperature, p.coolant_pressure)

        T_gw = find_zero(T -> _converge_wall_surface_temperatures(T, p, system, nozzle_station, p.coolant_temperature, p.coolant_pressure),
            (p.coolant_temperature + 0.02u"K", 750.0u"K"), Roots.A42(), xatol = 0.01u"K")

        p.critical_heat_flux_margin.found = 0.0   # reset so non-boiling stations don't inherit a stale value
        _converge_wall_surface_temperatures(T_gw, p, system, nozzle_station, p.coolant_temperature, p.coolant_pressure)

        # gas side at the converged wall temperature (also refreshes system.nozzle_heat_transfer_values)
        Q_gas = get_overall_gas_side_heat_transfer(p, system, nozzle_station, T_gw)
        hv = system.nozzle_heat_transfer_values
        t_min_pressure = get_min_wall_thickness_due_to_hot_wall_pressure_stress(p, system, T_gw, p.coolant_pressure)
        t_max_thermal = get_max_wall_thickness_due_to_hot_wall_thermal_stress(p, system, T_gw)
        yield_at_T_gw = system.wall_yield_strength_at_temp_interp(ustrip(u"K", T_gw)) * u"Pa"

        helical_station = get_helical_station(p, system, nozzle_station, p.coolant_temperature, p.coolant_pressure)
        Q_cool = get_overall_coolant_side_heat_transfer(p, system, nozzle_station, helical_station, p.coolant_temperature, p.coolant_pressure)
        dP = get_helix_frictional_pressure_drop(p, system, nozzle_station, helical_station, p.coolant_temperature, p.coolant_pressure)

        boiling = p.coolant_side_wall_surface_temperature >= p.nucleate_boiling_onset_wall_temperature
        chf_margin = boiling ? ustrip(NoUnits, p.critical_heat_flux_margin.found) : NaN

        rows[station_index] = (
            station = station_index,
            flow_order = i,
            position_mm = f(nozzle_station.middle_position, u"mm"),
            diameter_mm = f(nozzle_station.middle_diameter, u"mm"),
            section = nozzle_station.is_converging ? "converging" : "diverging",
            mach = round(hv.mach_number, digits = 3),
            T_adiabatic_wall_K = f(hv.adiabatic_gas_at_wall_temperature, u"K", 1),
            h_gas_W_m2K = f(hv.gas_side_convective_heat_transfer_coefficient, u"W/(m^2*K)", 1),
            q_gas_convective_MW_m2 = f(hv.heat_flux_into_nozzle_walls, u"MW/m^2", 4),
            Q_station_gas_W = f(Q_gas, u"W", 2),
            Q_station_coolant_W = f(Q_cool, u"W", 2),
            T_gas_wall_C = f(T_gw, u"°C", 2),
            T_coolant_wall_C = f(p.coolant_side_wall_surface_temperature, u"°C", 2),
            T_coolant_bulk_C = f(p.coolant_temperature, u"°C", 3),
            T_sat_C = f(p.coolant_saturation_temperature, u"°C", 2),
            subcooling_K = f(p.coolant_saturation_temperature - p.coolant_temperature, u"K", 2),
            T_onb_C = f(p.nucleate_boiling_onset_wall_temperature, u"°C", 2),
            boiling = boiling,
            chf_margin = isnan(chf_margin) ? NaN : round(chf_margin, digits = 3),
            coolant_pressure_bar = f(p.coolant_pressure, u"bar", 4),
            pressure_drop_bar = f(dP, u"bar", 5),
            wall_thickness_mm = f(p.wall_thickness, u"mm", 4),
            t_min_pressure_mm = f(t_min_pressure, u"mm", 4),
            t_max_thermal_mm = f(t_max_thermal, u"mm", 4),
            yield_at_T_gas_wall_MPa = f(yield_at_T_gw, u"MPa", 1),
            reynolds = round(ustrip(NoUnits, helical_station.coolant_reynolds_number), digits = 0),
            coolant_velocity_m_s = f(helical_station.coolant_velocity, u"m/s", 3),
            helix_angle_deg = round(rad2deg(ustrip(NoUnits, helical_station.channel_helix_angle_relative_to_circumference)), digits = 2),
            channel_length_mm = f(helical_station.channel_length_along_nozzle_station, u"mm", 3),
        )

        h_new = p.coolant_enthalpy + Q_cool / p.coolant_mass_flow
        p.coolant_temperature = PropsSI("T", "H", ustrip(u"J/kg", h_new), "P", ustrip(u"Pa", p.coolant_pressure), system.coolprop_fluid) * u"K"
        p.coolant_pressure -= dP
        if p.coolant_pressure <= 3.0u"bar"
            error("coolant pressure $(uconvert(u"bar", p.coolant_pressure)) fell below 3 bar after station $(station_index)")
        end
    end
    return rows
end

p_run = get_nominal_p(properties, uncertainties)
inlet_T = p_run.coolant_inlet_temperature
inlet_P = p_run.coolant_inlet_pressure
rows = record_march(p_run, system, nozzle_stations)
outlet_T = p_run.coolant_temperature
outlet_P = p_run.coolant_pressure
orifice_area = p_run.coolant_mass_flow / (p_run.outlet_orifice_discharge_coefficient * sqrt(2 * p_run.coolant_density * (p_run.coolant_pressure - p_run.ambient_pressure)))

# cross-check against the user's own solver
p_check = get_nominal_p(properties, uncertainties)
redirect_stdout(devnull) do
    solve_overall_system!(p_check, system, nozzle_stations)
end

mkpath(OUTDIR)
csv_path = joinpath(OUTDIR, "nozzle_thermals_nominal_stations.csv")
open(csv_path, "w") do io
    ks = keys(rows[1])
    println(io, join(string.(ks), ","))
    for r in rows
        println(io, join([string(getfield(r, k)) for k in ks], ","))
    end
end

col(k) = [getfield(r, k) for r in rows]
imax(v) = argmax(v)
Tgw = col(:T_gas_wall_C); Tcw = col(:T_coolant_wall_C); q = col(:q_gas_convective_MW_m2)
sub = col(:subcooling_K); tw = col(:wall_thickness_mm); tmaxth = col(:t_max_thermal_mm)
boil = col(:boiling); chf = col(:chf_margin)
Qtot = sum(col(:Q_station_coolant_W)); Qgas_tot = sum(col(:Q_station_gas_W))
thermal_violations = count(tw .> tmaxth)

summary = IOBuffer()
println(summary, "# Nozzle thermals: nominal case results\n")
println(summary, "Generated $(Dates.format(now(), "yyyy-mm-dd HH:MM")) from the unmodified nozzle_thermals.jl (nominal uncertainties, counter-current: coolant enters at the nozzle exit and leaves at the chamber end, mode = $(system.outlet_orifice_area_or_inlet_pressure_adjusted)).\n")
println(summary, "## Inputs that set this run\n")
println(summary, "| Input | Value |\n|---|---|")
for (lab, v) in [
        ("Chamber pressure", "$(f(p_run.chamber_pressure, u"bar", 2)) bar"), ("O/F", "$(p_run.oxidizer_to_fuel_ratio)"),
        ("Combustion efficiency", "$(p_run.combustion_efficiency)"), ("Coolant mass flow", "$(f(p_run.coolant_mass_flow, u"kg/s", 4)) kg/s"),
        ("Coolant inlet pressure", "$(f(inlet_P, u"bar", 2)) bar"), ("Coolant inlet temperature", "$(f(inlet_T, u"°C", 2)) °C"),
        ("Number of channels", "$(p_run.number_of_channels)"), ("Channel width × height", "$(f(p_run.channel_width_along_hot_wall, u"mm", 3)) × $(f(p_run.channel_height_perpendicular_to_nozzle, u"mm", 3)) mm"),
        ("Rib height / width", "$(f(p_run.rib_height, u"mm", 3)) / $(f(p_run.rib_width, u"mm", 3)) mm"), ("Land width", "$(f(p_run.parallel_width_between_channel_walls, u"mm", 3)) mm"),
        ("Stations", "$(length(rows)) ($(count(==("converging"), col(:section))) converging, $(count(==("diverging"), col(:section))) diverging)")]
    println(summary, "| $lab | $v |")
end
println(summary, "\n## Headline results\n")
println(summary, "| Result | Value | Where |\n|---|---|---|")
i1 = imax(Tgw); i2 = imax(q); i3 = argmin(sub); i4 = imax(Tcw)
for (lab, v, w) in [
        ("Coolant outlet temperature", "$(f(outlet_T, u"°C", 2)) °C (rise $(round(f(outlet_T, u"°C", 3) - f(inlet_T, u"°C", 3), digits = 2)) K)", "chamber end (station 1)"),
        ("Coolant outlet pressure", "$(f(outlet_P, u"bar", 3)) bar (drop $(round(f(inlet_P - outlet_P, u"bar", 4), digits = 3)) bar)", "chamber end (station 1)"),
        ("Outlet orifice area (sized)", "$(round(ustrip(u"mm^2", orifice_area), digits = 4)) mm² (≈ $(round(2*sqrt(ustrip(u"mm^2", orifice_area)/pi), digits = 3)) mm dia)", "outlet"),
        ("Total heat into coolant", "$(round(Qtot / 1000, digits = 3)) kW (gas side total $(round(Qgas_tot / 1000, digits = 3)) kW)", "all stations"),
        ("Peak gas-side wall temperature", "$(Tgw[i1]) °C", "station $(i1), x = $(rows[i1].position_mm) mm, M = $(rows[i1].mach)"),
        ("Peak coolant-side wall temperature", "$(Tcw[i4]) °C", "station $(i4), x = $(rows[i4].position_mm) mm"),
        ("Peak convective heat flux", "$(q[i2]) MW/m²", "station $(i2), x = $(rows[i2].position_mm) mm, M = $(rows[i2].mach)"),
        ("Minimum bulk subcooling", "$(sub[i3]) K", "station $(i3), x = $(rows[i3].position_mm) mm"),
        ("Stations with nucleate boiling", "$(count(boil)) of $(length(rows))", count(boil) > 0 ? "first at station $(findfirst(boil))" : "—"),
        ("Minimum CHF margin (boiling stations)", count(boil) > 0 ? "$(minimum(filter(!isnan, chf)))" : "n/a (no boiling)", count(boil) > 0 ? "station $(findall(boil)[argmin(filter(!isnan, chf))])" : "—"),
        ("Wall thickness range", "$(minimum(tw)) – $(maximum(tw)) mm", "manufacturing min = $(f(p_run.min_wall_thickness, u"mm", 3)) mm"),
        ("Stations where wall > thermal-stress max", "$(thermal_violations) of $(length(rows))", thermal_violations > 0 ? "worst: t/t_max = $(round(maximum(tw ./ tmaxth), digits = 3)) at station $(argmax(tw ./ tmaxth))" : "—"),
        ("Lowest yield strength at gas-side wall", "$(minimum(col(:yield_at_T_gas_wall_MPa))) MPa", "station $(argmin(col(:yield_at_T_gas_wall_MPa)))"),
        ("Coolant Reynolds number range", "$(Int(minimum(col(:reynolds)))) – $(Int(maximum(col(:reynolds))))", ""),
        ("Helix angle range", "$(minimum(col(:helix_angle_deg))) – $(maximum(col(:helix_angle_deg)))°", "relative to circumference")]
    println(summary, "| $lab | $v | $w |")
end
println(summary, "\nCross-check: your own `solve_overall_system!` gives outlet $(f(p_check.coolant_temperature, u"°C", 3)) °C, $(f(p_check.coolant_pressure, u"bar", 4)) bar, orifice $(round(ustrip(u"mm^2", p_check.outlet_orifice_area), digits = 5)) mm²; this recording run gives $(f(outlet_T, u"°C", 3)) °C, $(f(outlet_P, u"bar", 4)) bar, $(round(ustrip(u"mm^2", orifice_area), digits = 5)) mm².\n")

println(summary, "## Selected stations\n")
sel = unique(sort([1, 25, 50, 75, 90, 95, i2, i1, 101, 105, 110, 125, 150, 175, length(rows)]))
println(summary, "Station numbers run from the chamber end (1) to the nozzle exit ($(length(rows))); the coolant flows from the exit toward the chamber.\n")
println(summary, "| # | x (mm) | D (mm) | M | q conv (MW/m²) | T gas wall (°C) | T cool wall (°C) | T bulk (°C) | Subcool (K) | T ONB (°C) | Boil | t wall (mm) | t max thermal (mm) | P (bar) |")
println(summary, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for k in sel
    r = rows[k]
    println(summary, "| $(r.station) | $(r.position_mm) | $(r.diameter_mm) | $(r.mach) | $(r.q_gas_convective_MW_m2) | $(r.T_gas_wall_C) | $(r.T_coolant_wall_C) | $(r.T_coolant_bulk_C) | $(r.subcooling_K) | $(r.T_onb_C) | $(r.boiling ? "yes" : "no") | $(r.wall_thickness_mm) | $(r.t_max_thermal_mm) | $(r.coolant_pressure_bar) |")
end
println(summary, "\nAll $(length(rows)) stations and more columns: `nozzle_thermals_nominal_stations.csv` (same folder).")

md_path = joinpath(OUTDIR, "nozzle_thermals_nominal_summary.md")
write(md_path, String(take!(summary)))
println(read(md_path, String))
println("CSV: ", csv_path)
