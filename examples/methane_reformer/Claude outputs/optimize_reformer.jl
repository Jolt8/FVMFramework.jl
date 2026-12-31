#=
Searches the design variables for the lowest cost per kg of hydrogen, then runs Monte Carlo on the best design.

Usage (from the repo root, more threads = more independent searches at once):
    julia --project=. --threads=auto "examples/methane_reformer/Claude outputs/optimize_reformer.jl"

Every search starts from a different random population. If they all end up at about the same cost, that's good evidence it's the real optimum.
Outputs, in this folder: <name>_summary.md, _designs.csv, _stations.csv and _monte_carlo.csv
where <name> is for example optimized_304_blower: the steel and the air supply

The pipe sizes are fixed in system.pipes, in the model file
=#

include(joinpath(@__DIR__, "methane_reformer_model.jl"))

using Optimization
using OptimizationBBO

# ---------------------------------------------------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------------------------------------------------
n_searches = 8
evaluations_per_search = parse(Int, get(ENV, "OPT_EVALUATIONS", "3000"))
refined_evaluations_per_search = evaluations_per_search ÷ 2
n_monte_carlo_samples = 500
refined_n_stations = 200
final_n_stations = 400 # the first search uses system.n_stations, the reported results use this finer grid

# Overrides system.reward_higher_pressure_hydrogen without editing the model file: set OPT_REWARD_PRESSURE to true or false
system = merge(system, (reward_higher_pressure_hydrogen = parse(Bool, get(ENV, "OPT_REWARD_PRESSURE", string(system.reward_higher_pressure_hydrogen))),))
# Same for system.air_supply: set OPT_AIR_SUPPLY to natural_draft or blower
system = merge(system, (air_supply = Symbol(get(ENV, "OPT_AIR_SUPPLY", string(system.air_supply))),))
# Same for system.steel_type: set OPT_STEEL to 304 or 310
#system = merge(system, (steel_type = parse(Int, get(ENV, "OPT_STEEL", string(system.steel_type))),))
system = merge(system, (steel_type = parse(Int, get(ENV, "OPT_STEEL", "304")),)) # change the 304 here when running it without OPT_STEEL

output_name = (system.reward_higher_pressure_hydrogen ? "optimized_pressurized_" : "optimized_") * "$(system.steel_type)_$(system.air_supply)"

# Anything put here replaces a fixed property for the optimization, for example: overrides = (chimney_height = 3.0u"m",)
overrides = (;)

# Multiplies the methane feed, to see how the cost changes with size: set OPT_FLOW_SCALE, for example to 0.5
flow_scale = parse(Float64, get(ENV, "OPT_FLOW_SCALE", "1.0"))
overrides = merge(overrides, (reformed_methane_mass_flow = flow_scale * fixed_properties.reformed_methane_mass_flow,))
flow_scale == 1.0 || (output_name *= "_flow_x$(flow_scale)")

# Fix a design variable by giving it a value here, for example: fixed_design_variables = (reformer_inlet_pressure = 15.0u"bar",)
fixed_design_variables = (;)

# ---------------------------------------------------------------------------------------------------------------------
# Search
# ---------------------------------------------------------------------------------------------------------------------
searched_parameters = NamedTuple(name => optimized_parameters[name] for name in keys(optimized_parameters) if !haskey(fixed_design_variables, name))

base_properties = build_properties(merge(fixed_properties, overrides), uncertainties, optimized_parameters; design = merge(map(x -> x.guess, optimized_parameters), fixed_design_variables), steel_type = system.steel_type)

# The search works on logarithms, because most variables span a factor of 5 to 100
lower_bounds = [log(strip_to_si(parameter.min)) for parameter in searched_parameters]
upper_bounds = [log(strip_to_si(parameter.max)) for parameter in searched_parameters]

function properties_from_search_variables(x)
    p = copy(base_properties)

    for (name, value) in zip(keys(searched_parameters), x)
        setproperty!(p, name, exp(value))
    end

    return p
end

# Cost, plus a penalty that grows with how far each limit is missed. The penalties are steep enough that breaking a limit never pays off
function objective(x, search_system)
    design = run_design(properties_from_search_variables(x), search_system)

    if design.geometry_violation > 0
        return 1000.0 * (1.0 + design.geometry_violation)
    elseif design.results === nothing
        return 500.0
    end

    # A design that barely makes hydrogen has a meaninglessly huge cost
    return min(design.results.cost_per_kg_hydrogen, 50.0) + 100.0 * sum(get_limit_violations(design.p, design.results, search_system))
end

function run_search(seed, lower_bounds, upper_bounds, search_system, evaluations)
    Random.seed!(seed)
    x0 = lower_bounds .+ rand(length(lower_bounds)) .* (upper_bounds .- lower_bounds)

    problem = OptimizationProblem(OptimizationFunction(objective), x0, search_system; lb = lower_bounds, ub = upper_bounds)

    return solve(problem, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = evaluations)
end

println("Running $(n_searches) searches of $(evaluations_per_search) designs on $(Threads.nthreads()) threads...")

refined_system = merge(system, (n_stations = refined_n_stations,))

search_time = @elapsed begin
    # First: independent searches over everything
    first_solutions = Vector{Any}(undef, n_searches)
    Threads.@threads :greedy for k in 1:n_searches
        first_solutions[k] = run_search(k, lower_bounds, upper_bounds, system, evaluations_per_search)
    end
    sort!(first_solutions, by = solution -> solution.objective)

    # Then: a finer grid, and only 20% of each range to either side of the best design so far
    search_widths = 0.2 .* (upper_bounds .- lower_bounds)
    refined_lower_bounds = max.(lower_bounds, first_solutions[1].u .- search_widths)
    refined_upper_bounds = min.(upper_bounds, first_solutions[1].u .+ search_widths)

    solutions = Vector{Any}(undef, n_searches)
    Threads.@threads :greedy for k in 1:n_searches
        solutions[k] = run_search(100 + k, refined_lower_bounds, refined_upper_bounds, refined_system, refined_evaluations_per_search)
    end
end
println("Done in $(round(search_time, digits = 1)) s")

sort!(solutions, by = solution -> solution.objective)

final_system = merge(system, (n_stations = final_n_stations,))
final_designs = [run_design(properties_from_search_variables(solution.u), final_system) for solution in solutions]

# ---------------------------------------------------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------------------------------------------------
display_units = (bed_length = "m",)

report = IOBuffer()
println(report, "# Optimized reformer ($(system.steel_type) stainless, $(system.reward_higher_pressure_hydrogen ? "hydrogen delivered at $(base_properties.desired_outlet_pressure / 1e5) bar" : "hydrogen at any pressure"), $(system.air_supply), $(@sprintf("%.3g", 1000 * base_properties.reformed_methane_mass_flow)) g/s of methane)\n")
println(report, "$(n_searches) searches of $(evaluations_per_search) designs over the full ranges, then $(n_searches) of $(refined_evaluations_per_search) around the best one, $(round(Int, search_time)) s. Results use $(final_n_stations) stations.\n")
println(report, "Objectives of the independent searches: ", join([@sprintf("%.3f", solution.objective) for solution in first_solutions], ", "), ".\n")

println(report, "## Refined searches\n\n| Search | Length (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |\n|---|---|---|---|---|---|")
for (k, design) in enumerate(final_designs)
    if design.results === nothing
        println(report, "| $k | | $(@sprintf("%.4f", solutions[k].objective)) | $(design.message) | | |")
    else
        println(report, @sprintf("| %d | %.0f | %.4f | %.4f | %.1f | %.0f |", k, 1e3 * design.p.total_reactor_length, solutions[k].objective, design.results.cost_per_kg_hydrogen, 100 * design.results.methane_conversion, design.results.peak_tube_wall_temperature - 273.15))
    end
end

println(report, "\nObjective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.\n")

println(report, "## Best design variables\n\n| Variable | Min | Best | Max | Unit | |\n|---|---|---|---|---|---|")
for (i, name) in enumerate(keys(searched_parameters))
    low, best, high = exp(lower_bounds[i]), exp(solutions[1].u[i]), exp(upper_bounds[i])
    at_bound = best < 1.02 * low || best > 0.98 * high ? "**at its bound**" : ""
    println(report, "| `$name` | ", join([@sprintf("%.4g", x) for x in (low, best, high)], " | "), " | $(get(display_units, name, "–")) | $at_bound |")
end

println(report, "\n## Best design\n")
if final_designs[1].results !== nothing
    println(report, "### Cut list\n")
    println(report, cut_list(final_designs[1], final_system))
end
println(report, design_report(final_designs[1], final_system))

if final_designs[1].results !== nothing
    # The coarser grid is accurate enough for spreads and 4x faster
    monte_carlo = run_monte_carlo(run_design(properties_from_search_variables(solutions[1].u), system), system, uncertainties; n_samples = n_monte_carlo_samples)

    println(report, "\n## Monte Carlo, best design\n")
    println(report, monte_carlo_report(monte_carlo, final_designs[1].p, system))

    write_monte_carlo_csv(joinpath(@__DIR__, output_name * "_monte_carlo.csv"), monte_carlo)
end

open(joinpath(@__DIR__, output_name * "_designs.csv"), "w") do io
    println(io, "search,objective,", join(keys(searched_parameters), ","))
    for (k, solution) in enumerate(solutions)
        println(io, k, ",", solution.objective, ",", join(exp.(solution.u), ","))
    end
end

final_designs[1].results === nothing || write_station_csv(joinpath(@__DIR__, output_name * "_stations.csv"), final_designs[1])

report_text = String(take!(report))
write(joinpath(@__DIR__, output_name * "_summary.md"), report_text)
println(report_text)
