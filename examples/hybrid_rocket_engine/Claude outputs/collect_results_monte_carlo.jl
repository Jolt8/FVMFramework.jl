#=
Monte Carlo version of collect_results.jl.

Runs the user's nozzle_thermals.jl for ONE design point (the geometry / flow / inlet values currently set in that
script), then repeats the same counter-current march N times. Each run samples every entry of the `uncertainties`
NamedTuple from a distribution built from its (low, nominal, high) values. The per-station values that
collect_results.jl reports are recorded for every run and summarised as percentile bands.

Nothing in the user's files is modified. The march below mirrors `march_nozzle_length` in nozzle_thermals.jl
(counter-current, `reverse(nozzle_stations)`), so if that function changes, update `record_march` to match.

Usage (from the repo root):
    julia --project=. "examples/hybrid_rocket_engine/Claude outputs/collect_results_monte_carlo.jl"
Optional environment variables:
    MC_SAMPLES=300        number of Monte Carlo runs (default 300)
    MC_SEED=1234          random seed (default 1234)
    MC_DISTRIBUTION=triangular | uniform   (default triangular, mode at the nominal value)

Outputs (same folder as this script):
    nozzle_thermals_mc_samples.csv        one row per run: sampled inputs + scalar results (+ failure message)
    nozzle_thermals_mc_station_stats.csv  one row per station: nominal, mean, std, P05, P50, P95 of every quantity
    nozzle_thermals_mc_summary.md         readable summary: distributions, exceedance probabilities, sensitivities
=#

const SCRIPT = raw"c:\Users\wille\Desktop\FVMFramework\examples\hybrid_rocket_engine\nozzle_thermals\nozzle_thermals.jl"
const OUTDIR = @__DIR__

const N_SAMPLES = parse(Int, get(ENV, "MC_SAMPLES", "300"))
const MC_SEED = parse(Int, get(ENV, "MC_SEED", "1234"))
const DISTRIBUTION = Symbol(get(ENV, "MC_DISTRIBUTION", "triangular"))

using Random, Statistics, Printf, Dates

# ----------------------------------------------------------------------------------------------------------------
# 1. Load the user's script. Its last line runs a solve; if that errors we still keep every definition.
# ----------------------------------------------------------------------------------------------------------------
script_load_error = nothing
redirect_stdout(devnull) do
    try
        include(SCRIPT)
    catch e
        global script_load_error = e
    end
end
if script_load_error !== nothing
    println("NOTE: the top-level solve at the end of nozzle_thermals.jl errored: ", first(sprint(showerror, script_load_error), 200))
end

# ----------------------------------------------------------------------------------------------------------------
# 2. Session-only workaround for a known typo, applied ONLY if the typo is still present.
#    get_max_wall_thickness_due_to_hot_wall_thermal_stress uses `wall_thickness` instead of `p.wall_thickness`.
#    Once that line is fixed in nozzle_thermals.jl this block does nothing.
# ----------------------------------------------------------------------------------------------------------------
workaround_applied = false
let
    p_test = get_nominal_p(properties, uncertainties)
    p_test.wall_thickness = p_test.min_wall_thickness
    try
        redirect_stdout(devnull) do
            update_properties!(p_test, system, p_test.coolant_inlet_temperature, p_test.coolant_inlet_pressure)
            get_overall_gas_side_heat_transfer(p_test, system, nozzle_stations[end], 400.0u"K")
            get_max_wall_thickness_due_to_hot_wall_thermal_stress(p_test, system, 400.0u"K")
        end
    catch e
        if e isa UndefVarError && e.var == :wall_thickness
            @eval Main function get_max_wall_thickness_due_to_hot_wall_thermal_stress(p, system, gas_side_wall_surface_temperature)
                surface_heat_flux = system.nozzle_heat_transfer_values.heat_flux_into_nozzle_walls
                wall_yield_strength = system.wall_yield_strength_at_temp_interp(ustrip(u"K", gas_side_wall_surface_temperature)) * u"Pa"
                max_wall_thickness_due_to_thermal_stress = (
                    (2 * (2 * wall_yield_strength) * p.wall_thermal_conductivity * (1 - p.wall_poissons_ratio)) /
                    (p.wall_elastic_modulus * p.wall_coefficient_of_thermal_expansion * surface_heat_flux * p.hot_wall_thermal_stress_uncertainty)
                )
                actual_thermal_stress_margin = (
                    (4 * wall_yield_strength * p.wall_thermal_conductivity * (1 - p.wall_poissons_ratio)) /
                    (p.wall_thickness * p.wall_elastic_modulus * p.wall_coefficient_of_thermal_expansion * surface_heat_flux * p.hot_wall_thermal_stress_uncertainty)
                )
                p.wall_thermal_stress_margin.found = actual_thermal_stress_margin
                return max_wall_thickness_due_to_thermal_stress
            end
            global workaround_applied = true
            println("NOTE: applied session-only workaround: `wall_thickness` -> `p.wall_thickness` in get_max_wall_thickness_due_to_hot_wall_thermal_stress (nozzle_thermals.jl ~L735).")
        else
            rethrow(e)
        end
    end
end

f(x, u, d = 4) = round(ustrip(uconvert(u, x)), digits = d)

# ----------------------------------------------------------------------------------------------------------------
# 3. One recorded march (mirrors march_nozzle_length: counter-current, same call order)
#    `station` is the geometric index (1 = chamber end, N = nozzle exit) so results line up with collect_results.jl.
# ----------------------------------------------------------------------------------------------------------------
function record_march(p, system, nozzle_stations)
    n = length(nozzle_stations)
    rows = Vector{NamedTuple}(undef, n)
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

        p.critical_heat_flux_margin.found = 0.0 # reset so non-boiling stations don't inherit a stale value
        _converge_wall_surface_temperatures(T_gw, p, system, nozzle_station, p.coolant_temperature, p.coolant_pressure)

        # gas side + stress quantities at the converged wall temperature
        Q_gas = get_overall_gas_side_heat_transfer(p, system, nozzle_station, T_gw)
        hv = system.nozzle_heat_transfer_values
        t_min_pressure = get_min_wall_thickness_due_to_hot_wall_pressure_stress(p, system, T_gw, p.coolant_pressure)
        t_max_thermal = get_max_wall_thickness_due_to_hot_wall_thermal_stress(p, system, T_gw) # also sets wall_thermal_stress_margin.found
        thermal_stress_margin = ustrip(NoUnits, p.wall_thermal_stress_margin.found)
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
            mach = Float64(ustrip(NoUnits, hv.mach_number)),
            T_adiabatic_wall_K = f(hv.adiabatic_gas_at_wall_temperature, u"K"),
            h_gas_W_m2K = f(hv.gas_side_convective_heat_transfer_coefficient, u"W/(m^2*K)"),
            q_gas_convective_MW_m2 = f(hv.heat_flux_into_nozzle_walls, u"MW/m^2", 5),
            Q_station_gas_W = f(Q_gas, u"W"),
            Q_station_coolant_W = f(Q_cool, u"W"),
            T_gas_wall_C = f(T_gw, u"°C"),
            T_coolant_wall_C = f(p.coolant_side_wall_surface_temperature, u"°C"),
            T_coolant_bulk_C = f(p.coolant_temperature, u"°C"),
            T_sat_C = f(p.coolant_saturation_temperature, u"°C"),
            subcooling_K = f(p.coolant_saturation_temperature - p.coolant_temperature, u"K"),
            T_onb_C = f(p.nucleate_boiling_onset_wall_temperature, u"°C"),
            boiling = boiling ? 1.0 : 0.0,
            chf_margin = chf_margin,
            coolant_pressure_bar = f(p.coolant_pressure, u"bar", 5),
            pressure_drop_bar = f(dP, u"bar", 6),
            wall_thickness_mm = f(p.wall_thickness, u"mm"),
            t_min_pressure_mm = f(t_min_pressure, u"mm"),
            t_max_thermal_mm = f(t_max_thermal, u"mm"),
            thermal_stress_margin = thermal_stress_margin,
            yield_at_T_gas_wall_MPa = f(yield_at_T_gw, u"MPa", 2),
            reynolds = ustrip(NoUnits, helical_station.coolant_reynolds_number),
            coolant_velocity_m_s = f(helical_station.coolant_velocity, u"m/s"),
        )

        # same update order as march_nozzle_length
        h_new = p.coolant_enthalpy + Q_cool / p.coolant_mass_flow
        p.coolant_temperature = PropsSI("T", "H", ustrip(u"J/kg", h_new), "P", ustrip(u"Pa", p.coolant_pressure), system.coolprop_fluid) * u"K"
        p.coolant_pressure -= dP
        if p.coolant_pressure <= 3.0u"bar"
            error("coolant pressure $(uconvert(u"bar", p.coolant_pressure)) fell below 3 bar after station $(station_index)")
        end
    end

    orifice_area = p.coolant_mass_flow / (p.outlet_orifice_discharge_coefficient * sqrt(2 * p.coolant_density * (p.coolant_pressure - p.ambient_pressure)))
    return rows, (outlet_T = p.coolant_temperature, outlet_P = p.coolant_pressure, orifice_area = orifice_area)
end

# Per-station quantities that get percentile bands
const STATION_QUANTITIES = [
    :mach, :T_adiabatic_wall_K, :h_gas_W_m2K, :q_gas_convective_MW_m2, :Q_station_gas_W, :Q_station_coolant_W,
    :T_gas_wall_C, :T_coolant_wall_C, :T_coolant_bulk_C, :T_sat_C, :subcooling_K, :T_onb_C, :boiling, :chf_margin,
    :coolant_pressure_bar, :pressure_drop_bar, :wall_thickness_mm, :t_min_pressure_mm, :t_max_thermal_mm,
    :thermal_stress_margin, :yield_at_T_gas_wall_MPa, :reynolds, :coolant_velocity_m_s,
]

nanmin(v) = (w = filter(!isnan, v); isempty(w) ? NaN : minimum(w))

# Scalar (whole-nozzle) results of one run
function scalar_results(rows, ends, p)
    col(k) = [getfield(r, k) for r in rows]
    Tgw = col(:T_gas_wall_C); q = col(:q_gas_convective_MW_m2); margin = col(:thermal_stress_margin)
    i_Tgw = argmax(Tgw); i_margin = argmin(margin)
    return (
        outlet_T_C = f(ends.outlet_T, u"°C"),
        outlet_P_bar = f(ends.outlet_P, u"bar"),
        total_pressure_drop_bar = f(p.coolant_inlet_pressure - ends.outlet_P, u"bar"),
        orifice_area_mm2 = f(ends.orifice_area, u"mm^2", 5),
        Q_total_kW = sum(col(:Q_station_coolant_W)) / 1000,
        peak_T_gas_wall_C = Tgw[i_Tgw],
        peak_T_gas_wall_station = i_Tgw,
        peak_T_coolant_wall_C = maximum(col(:T_coolant_wall_C)),
        peak_q_MW_m2 = maximum(q),
        min_subcooling_K = minimum(col(:subcooling_K)),
        n_boiling_stations = Int(sum(col(:boiling))),
        min_chf_margin = nanmin(col(:chf_margin)),
        min_thermal_stress_margin = margin[i_margin],
        min_thermal_stress_margin_station = i_margin,
        min_yield_MPa = minimum(col(:yield_at_T_gas_wall_MPa)),
        max_t_over_t_max_thermal = maximum(col(:wall_thickness_mm) ./ col(:t_max_thermal_mm)),
        min_reynolds = minimum(col(:reynolds)),
    )
end

# ----------------------------------------------------------------------------------------------------------------
# 4. Sampling. Triangular(low, nominal, high) by default: most likely at the nominal value, bounded by low/high.
#    Inputs are sampled independently (no correlations between them).
# ----------------------------------------------------------------------------------------------------------------
function sample_uncertainty(u, rng)
    un = unit(u.nominal)
    a = ustrip(un, u.low); b = ustrip(un, u.high); c = ustrip(un, u.nominal)
    a > b && ((a, b) = (b, a))
    a == b && return u.nominal
    c = clamp(c, a, b)
    U = rand(rng)
    x = if DISTRIBUTION == :uniform
        a + U * (b - a)
    elseif DISTRIBUTION == :triangular
        Fc = (c - a) / (b - a)
        U < Fc ? a + sqrt(U * (b - a) * (c - a)) : b - sqrt((1 - U) * (b - a) * (b - c))
    else
        error("unknown MC_DISTRIBUTION = $(DISTRIBUTION)")
    end
    return x * un
end

const UNCERTAIN_NAMES = collect(propertynames(uncertainties))
input_unit(name) = unit(getproperty(uncertainties, name).nominal)

# names of uncertainties that nothing in the model reads (sampling them cannot change any result)
model_source = read(SCRIPT, String) * read(joinpath(dirname(SCRIPT), "friction_factors.jl"), String)
const UNUSED_UNCERTAINTIES = [n for n in UNCERTAIN_NAMES if !occursin("p.$(n)", model_source)]

# ----------------------------------------------------------------------------------------------------------------
# 5. Nominal reference run + cross-check against the user's own solver
# ----------------------------------------------------------------------------------------------------------------
p_nom = get_nominal_p(properties, uncertainties)
nominal_rows, nominal_ends = redirect_stdout(devnull) do
    record_march(p_nom, system, nozzle_stations)
end
nominal_scalars = scalar_results(nominal_rows, nominal_ends, p_nom)

p_check = get_nominal_p(properties, uncertainties)
cross_check = try
    redirect_stdout(devnull) do
        solve_overall_system!(p_check, system, nozzle_stations)
    end
    @sprintf("your `solve_overall_system!` gives outlet %.3f °C, %.4f bar, orifice %.5f mm²; the recorded nominal run gives %.3f °C, %.4f bar, %.5f mm².",
        f(p_check.coolant_temperature, u"°C"), f(p_check.coolant_pressure, u"bar"), f(p_check.outlet_orifice_area, u"mm^2", 6),
        nominal_scalars.outlet_T_C, nominal_scalars.outlet_P_bar, nominal_scalars.orifice_area_mm2)
catch e
    "your `solve_overall_system!` errored: " * first(sprint(showerror, e), 200)
end

# ----------------------------------------------------------------------------------------------------------------
# 6. Monte Carlo loop
# ----------------------------------------------------------------------------------------------------------------
rng = Xoshiro(MC_SEED)
n_stations = length(nozzle_stations)
station_data = Dict(q => fill(NaN, n_stations, N_SAMPLES) for q in STATION_QUANTITIES)
sample_inputs = Vector{Any}(undef, N_SAMPLES)
sample_scalars = Vector{Any}(undef, N_SAMPLES)
sample_status = fill("", N_SAMPLES)

println("Running $(N_SAMPLES) Monte Carlo samples ($(DISTRIBUTION), seed $(MC_SEED)) over $(length(UNCERTAIN_NAMES)) uncertain inputs...")
t_start = time()
for k in 1:N_SAMPLES
    p = get_nominal_p(properties, uncertainties)
    inputs = Dict{Symbol,Any}()
    for name in UNCERTAIN_NAMES
        v = sample_uncertainty(getproperty(uncertainties, name), rng)
        setproperty!(p, name, v)
        inputs[name] = v
    end
    sample_inputs[k] = inputs
    try
        rows, ends = redirect_stdout(devnull) do
            record_march(p, system, nozzle_stations)
        end
        for q in STATION_QUANTITIES, r in rows
            station_data[q][r.station, k] = Float64(getfield(r, q))
        end
        sample_scalars[k] = scalar_results(rows, ends, p)
        sample_status[k] = "ok"
    catch e
        sample_scalars[k] = nothing
        sample_status[k] = "failed: " * replace(first(sprint(showerror, e), 160), r"[\r\n,]+" => " ")
    end
    if k % max(1, N_SAMPLES ÷ 10) == 0
        @printf("  %4d / %d  (%.0f s elapsed, %d failed so far)\n", k, N_SAMPLES, time() - t_start, count(s -> s != "ok", sample_status[1:k]))
    end
end
elapsed = time() - t_start
ok = findall(==("ok"), sample_status)
n_ok = length(ok)
n_ok == 0 && error("every Monte Carlo sample failed; first failure: $(sample_status[1])")

# ----------------------------------------------------------------------------------------------------------------
# 7. Statistics helpers
# ----------------------------------------------------------------------------------------------------------------
function stats(v)
    w = filter(!isnan, collect(Float64, v))
    isempty(w) && return (n = 0, mean = NaN, std = NaN, p05 = NaN, p50 = NaN, p95 = NaN, min = NaN, max = NaN)
    return (n = length(w), mean = mean(w), std = length(w) > 1 ? std(w) : 0.0, p05 = quantile(w, 0.05), p50 = quantile(w, 0.5),
        p95 = quantile(w, 0.95), min = minimum(w), max = maximum(w))
end

function ranks(v)
    p = sortperm(v); r = similar(v, Float64); i = 1
    while i <= length(v) # average ranks for ties
        j = i
        while j < length(v) && v[p[j+1]] == v[p[i]]; j += 1; end
        r[p[i:j]] .= (i + j) / 2; i = j + 1
    end
    return r
end
function spearman(x, y)
    keep = .!(isnan.(x) .| isnan.(y))
    sum(keep) < 3 && return NaN
    xs, ys = x[keep], y[keep]
    (std(xs) == 0 || std(ys) == 0) && return NaN
    return cor(ranks(xs), ranks(ys))
end

g(x) = isnan(x) ? "—" : (abs(x) >= 1000 ? @sprintf("%.0f", x) : abs(x) >= 100 ? @sprintf("%.1f", x) : abs(x) >= 1 ? @sprintf("%.3f", x) :
    (x == 0 || abs(x) >= 1e-3) ? @sprintf("%.4f", x) : @sprintf("%.3g", x))
input_value(k, name) = ustrip(input_unit(name), sample_inputs[k][name])
scalar(k, s) = Float64(getfield(sample_scalars[k], s))

# ----------------------------------------------------------------------------------------------------------------
# 8. Write CSVs
# ----------------------------------------------------------------------------------------------------------------
scalar_names = collect(keys(nominal_scalars))

samples_csv = joinpath(OUTDIR, "nozzle_thermals_mc_samples.csv")
open(samples_csv, "w") do io
    header = vcat(["run", "status"], ["in_$(n)" * (input_unit(n) == NoUnits ? "" : "[$(input_unit(n))]") for n in UNCERTAIN_NAMES], string.(scalar_names))
    println(io, join(header, ","))
    for k in 1:N_SAMPLES
        vals = vcat([string(k), sample_status[k]], [string(input_value(k, n)) for n in UNCERTAIN_NAMES],
            sample_scalars[k] === nothing ? fill("", length(scalar_names)) : [string(getfield(sample_scalars[k], s)) for s in scalar_names])
        println(io, join(vals, ","))
    end
end

station_csv = joinpath(OUTDIR, "nozzle_thermals_mc_station_stats.csv")
open(station_csv, "w") do io
    header = ["station", "position_mm", "diameter_mm"]
    for q in STATION_QUANTITIES, s in ("nominal", "mean", "std", "p05", "p50", "p95")
        push!(header, "$(q)_$(s)")
    end
    println(io, join(header, ","))
    for i in 1:n_stations
        vals = Any[i, nominal_rows[i].position_mm, nominal_rows[i].diameter_mm]
        for q in STATION_QUANTITIES
            st = stats(station_data[q][i, ok])
            append!(vals, [Float64(getfield(nominal_rows[i], q)), st.mean, st.std, st.p05, st.p50, st.p95])
        end
        println(io, join(string.(vals), ","))
    end
end

# ----------------------------------------------------------------------------------------------------------------
# 9. Readable summary
# ----------------------------------------------------------------------------------------------------------------
io = IOBuffer()
println(io, "# Nozzle thermals: Monte Carlo uncertainty results\n")
println(io, "Generated $(Dates.format(now(), "yyyy-mm-dd HH:MM")) from the unmodified nozzle_thermals.jl ",
    "(counter-current march, mode = $(system.outlet_orifice_area_or_inlet_pressure_adjusted)).\n")
println(io, "- Samples: **$(N_SAMPLES)** ($(n_ok) succeeded, $(N_SAMPLES - n_ok) failed), seed $(MC_SEED), $(round(elapsed, digits = 1)) s total.")
println(io, "- Distribution: **$(DISTRIBUTION)** on each uncertainty's (low, nominal, high); all inputs sampled independently.")
workaround_applied && println(io, "- A session-only workaround was applied for the `wall_thickness` typo in `get_max_wall_thickness_due_to_hot_wall_thermal_stress` (uses `p.wall_thickness`). Your file was not changed.")
isempty(UNUSED_UNCERTAINTIES) || println(io, "- Sampled but not used anywhere in the model (no effect on results): ", join("`" .* string.(UNUSED_UNCERTAINTIES) .* "`", ", "), ".")
println(io, "- Cross-check: ", cross_check, "\n")

println(io, "## Design point (fixed in every run)\n")
println(io, "| Input | Value |\n|---|---|")
for (lab, v) in [
        ("Coolant mass flow", "$(f(p_nom.coolant_mass_flow, u"kg/s")) kg/s"),
        ("Coolant inlet pressure / temperature", "$(f(p_nom.coolant_inlet_pressure, u"bar", 2)) bar / $(f(p_nom.coolant_inlet_temperature, u"°C", 2)) °C"),
        ("Number of channels", "$(p_nom.number_of_channels)"),
        ("Channel width × height", "$(f(p_nom.channel_width_along_hot_wall, u"mm", 3)) × $(f(p_nom.channel_height_perpendicular_to_nozzle, u"mm", 3)) mm"),
        ("Land width", "$(f(p_nom.parallel_width_between_channel_walls, u"mm", 3)) mm"),
        ("Number of ribs", "$(p_nom.number_of_ribs)"),
        ("Minimum wall thickness", "$(f(p_nom.min_wall_thickness, u"mm", 3)) mm"),
        ("Stations", "$(n_stations)")]
    println(io, "| $lab | $v |")
end

println(io, "\n## Sampled inputs\n")
println(io, "| Input | Low | Nominal | High | Unit |\n|---|---|---|---|---|")
for n in UNCERTAIN_NAMES
    u = getproperty(uncertainties, n); un = input_unit(n)
    println(io, "| `$(n)` | $(g(ustrip(un, u.low))) | $(g(ustrip(un, u.nominal))) | $(g(ustrip(un, u.high))) | $(un == NoUnits ? "–" : string(un)) |")
end

println(io, "\n## Whole-nozzle results\n")
println(io, "Nominal = all inputs at their nominal values. P05/P50/P95 = 5th/50th/95th percentile over the successful runs.\n")
println(io, "| Result | Nominal | Mean | Std | P05 | P50 | P95 | Min | Max |\n|---|---|---|---|---|---|---|---|---|")
scalar_labels = Dict(
    :outlet_T_C => "Coolant outlet temperature (°C)", :outlet_P_bar => "Coolant outlet pressure (bar)",
    :total_pressure_drop_bar => "Total coolant pressure drop (bar)", :orifice_area_mm2 => "Outlet orifice area (mm²)",
    :Q_total_kW => "Total heat into coolant (kW)", :peak_T_gas_wall_C => "Peak gas-side wall temperature (°C)",
    :peak_T_gas_wall_station => "…station of that peak", :peak_T_coolant_wall_C => "Peak coolant-side wall temperature (°C)",
    :peak_q_MW_m2 => "Peak convective heat flux (MW/m²)", :min_subcooling_K => "Minimum bulk subcooling (K)",
    :n_boiling_stations => "Stations with nucleate boiling", :min_chf_margin => "Minimum CHF margin (boiling runs only)",
    :min_thermal_stress_margin => "Minimum thermal-stress margin (found)", :min_thermal_stress_margin_station => "…station of that minimum",
    :min_yield_MPa => "Lowest yield strength at gas-side wall (MPa)", :max_t_over_t_max_thermal => "Max wall / thermal-stress max thickness",
    :min_reynolds => "Minimum coolant Reynolds number")
for s in scalar_names
    st = stats([scalar(k, s) for k in ok])
    println(io, "| $(scalar_labels[s]) | $(g(Float64(getfield(nominal_scalars, s)))) | $(g(st.mean)) | $(g(st.std)) | $(g(st.p05)) | $(g(st.p50)) | $(g(st.p95)) | $(g(st.min)) | $(g(st.max)) |")
end

println(io, "\n## How often limits are crossed\n")
println(io, "Fraction of successful runs (out of $(n_ok)). With N runs, a probability near 0 or 1 is only resolved to about ±1/N.\n")
desired_thermal = Float64(ustrip(NoUnits, p_nom.wall_thermal_stress_margin.desired))
frac(pred) = count(k -> pred(k), ok) / n_ok
println(io, "| Event | Probability |\n|---|---|")
for (lab, pr) in [
        ("Thermal-stress margin below desired ($(desired_thermal)) anywhere", frac(k -> scalar(k, :min_thermal_stress_margin) < desired_thermal)),
        ("Thermal-stress margin below 1.0 anywhere", frac(k -> scalar(k, :min_thermal_stress_margin) < 1.0)),
        ("Wall thicker than thermal-stress max anywhere", frac(k -> scalar(k, :max_t_over_t_max_thermal) > 1.0)),
        ("Nucleate boiling at any station", frac(k -> scalar(k, :n_boiling_stations) > 0)),
        ("Peak gas-side wall above 250 °C", frac(k -> scalar(k, :peak_T_gas_wall_C) > 250)),
        ("Peak gas-side wall above 300 °C", frac(k -> scalar(k, :peak_T_gas_wall_C) > 300)),
        ("Minimum coolant Reynolds number below 3000 (outside Gnielinski range)", frac(k -> scalar(k, :min_reynolds) < 3000))]
    println(io, "| $lab | $(round(pr, digits = 3)) |")
end
println(io, "| Runs that failed to solve (see samples CSV) | $(round((N_SAMPLES - n_ok) / N_SAMPLES, digits = 3)) of all runs |")

println(io, "\n## Which inputs drive the results (Spearman rank correlation)\n")
println(io, "+1 / −1 = the result rises / falls monotonically with that input; near 0 = little effect. ",
    "With $(n_ok) runs, |ρ| below about $(round(2 / sqrt(max(n_ok, 1)), digits = 2)) is indistinguishable from noise.\n")
key_scalars = [:peak_T_gas_wall_C, :min_thermal_stress_margin, :peak_q_MW_m2, :total_pressure_drop_bar, :outlet_T_C, :min_subcooling_K]
println(io, "| Input | " * join([scalar_labels[s] for s in key_scalars], " | ") * " |")
println(io, "|---|" * repeat("---|", length(key_scalars)))
rho = Dict((n, s) => spearman([input_value(k, n) for k in ok], [scalar(k, s) for k in ok]) for n in UNCERTAIN_NAMES, s in key_scalars)
order = sort(UNCERTAIN_NAMES, by = n -> -maximum(abs(isnan(rho[(n, s)]) ? 0.0 : rho[(n, s)]) for s in key_scalars))
for n in order
    println(io, "| `$(n)` | " * join([isnan(rho[(n, s)]) ? "—" : @sprintf("%+.2f", rho[(n, s)]) for s in key_scalars], " | ") * " |")
end

println(io, "\n## Convergence check\n")
println(io, "Percentiles from the first half of the runs vs. all runs. Large differences mean more samples are needed.\n")
println(io, "| Result | P05 (first half) | P05 (all) | P95 (first half) | P95 (all) |\n|---|---|---|---|---|")
half = ok[1:max(2, n_ok ÷ 2)]
for s in key_scalars
    a = stats([scalar(k, s) for k in half]); b = stats([scalar(k, s) for k in ok])
    println(io, "| $(scalar_labels[s]) | $(g(a.p05)) | $(g(b.p05)) | $(g(a.p95)) | $(g(b.p95)) |")
end

println(io, "\n## Selected stations (P05 / P50 / P95)\n")
i_peak = nominal_scalars.peak_T_gas_wall_station
sel = unique(sort(filter(i -> 1 <= i <= n_stations, [1, n_stations ÷ 4, n_stations ÷ 2 - 10, n_stations ÷ 2 - 5, i_peak, n_stations ÷ 2 + 1, n_stations ÷ 2 + 5, n_stations ÷ 2 + 10, 3n_stations ÷ 4, n_stations])))
band(q, i) = (st = stats(station_data[q][i, ok]); "$(g(st.p05)) / $(g(st.p50)) / $(g(st.p95))")
println(io, "| # | x (mm) | M | q conv (MW/m²) | T gas wall (°C) | T cool wall (°C) | T bulk (°C) | Thermal-stress margin | P (bar) |")
println(io, "|---|---|---|---|---|---|---|---|---|")
for i in sel
    println(io, "| $(i) | $(nominal_rows[i].position_mm) | $(round(nominal_rows[i].mach, digits = 3)) | $(band(:q_gas_convective_MW_m2, i)) | $(band(:T_gas_wall_C, i)) | ",
        "$(band(:T_coolant_wall_C, i)) | $(band(:T_coolant_bulk_C, i)) | $(band(:thermal_stress_margin, i)) | $(band(:coolant_pressure_bar, i)) |")
end
println(io, "\nAll stations and quantities (nominal, mean, std, P05, P50, P95): `nozzle_thermals_mc_station_stats.csv`. ",
    "Every run's sampled inputs and results: `nozzle_thermals_mc_samples.csv`.")

if N_SAMPLES - n_ok > 0
    println(io, "\n## Failed runs\n")
    for k in findall(!=("ok"), sample_status)[1:min(end, 10)]
        println(io, "- run $(k): $(sample_status[k][9:end])")
    end
end

md_path = joinpath(OUTDIR, "nozzle_thermals_mc_summary.md")
write(md_path, String(take!(io)))
println(read(md_path, String))
println("Wrote:\n  ", md_path, "\n  ", station_csv, "\n  ", samples_csv)
