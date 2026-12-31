#=
The checks from the project context doc ("Checks the model must pass"), plus its reference values. Rerun this after changing any physics:
    julia --project=. "examples/methane_reformer/Claude outputs/check_reformer_model.jl"
=#

include(joinpath(@__DIR__, "methane_reformer_model.jl"))

using Test

# A fixed methane flow and steam temperature, so the checks keep working when the ones in the model file change
# Same for the steel and the pipes
system = merge(system, (steel_type = 310, pipes = (syngas_return = "3 10S", reformer = "4 10S", sleeve = "5 10S"), has_downstream_wgs_reactor = false))
nominal_properties(; steel_type = 310) = build_properties(merge(fixed_properties, (reformed_methane_mass_flow = 3.5e-4u"kg/s", reformer_steam_inlet_temperature = 773.15u"K")), uncertainties, optimized_parameters; steel_type = steel_type)

function atoms(mass_fractions) # mol per kg of gas
    n = NamedTuple(name => mass_fractions[name] / REFORMING_SPECIES_DATA[name].molecular_weight for name in REFORMING_SPECIES_NAMES)
    carbon = n.methane + n.carbon_monoxide + n.carbon_dioxide
    hydrogen = 4 * n.methane + 2 * n.water + 2 * n.hydrogen
    oxygen = n.water + n.carbon_monoxide + 2 * n.carbon_dioxide
    return [carbon, hydrogen, oxygen]
end

# Reaction quotient / equilibrium constant, for SMR and WGS. Both are 1 at equilibrium
function distance_from_equilibrium(mass_fractions, temperature, pressure)
    x = reforming_gas_mole_fractions(mass_fractions)
    smr = x.carbon_monoxide * x.hydrogen^3 / (x.methane * x.water) * pressure^2 / smr_equilibrium_constant(temperature)
    wgs = x.carbon_dioxide * x.hydrogen / (x.carbon_monoxide * x.water) / wgs_equilibrium_constant(temperature)
    return smr, wgs
end

design = run_design(nominal_properties(), system)
design.results === nothing && error("the starting design does not solve: $(design.message)")

@testset "Methane reformer model" begin
    @testset "1. Energy in = energy out" begin
        @test abs(design.results.energy_imbalance) < 1e-4
    end

    @testset "2. Atoms are conserved at every bed station" begin
        inlet_atoms = atoms(design.stations.reformer[1].mass_fractions)
        @test all(isapprox(atoms(station.mass_fractions), inlet_atoms; rtol = 1e-9) for station in design.stations.reformer)
        @test atoms(design.solution.syngas_outlet.mass_fractions) ≈ inlet_atoms rtol = 1e-9
    end

    # The rates blow up as hydrogen goes to zero, so a tiny activity still reacts a little (conversion ~ activity^0.4). 1e-20 makes that negligible
    @testset "3. No catalyst activity: the composition doesn't change" begin
        p = nominal_properties()
        p.reforming_kinetics_activity_effectiveness_factor = 1e-20
        result = run_design(p, system)
        @test abs(result.results.methane_conversion) < 1e-6
    end

    @testset "4. Huge catalyst activity: the outlet is at equilibrium" begin
        p = nominal_properties()
        p.reforming_kinetics_activity_effectiveness_factor = 1e5
        result = run_design(p, system)
        outlet = result.solution.bed_outlet
        smr, wgs = distance_from_equilibrium(outlet.mass_fractions, outlet.temperature, result.stations.reformer[end].pressure)
        @test smr ≈ 1 rtol = 1e-2
        @test wgs ≈ 1 rtol = 1e-2
        # The bed temperature must not zigzag
        temperatures = [station.temperature for station in result.stations.reformer]
        @test all(diff(temperatures[5:end]) .> -1e-6)
    end

    @testset "5. Nothing to drive it: every profile stays flat" begin
        p = nominal_properties()
        stations, _ = size_reformer!(p, system)
        simple_catalyst_effectiveness!(p, system)
        p.reforming_kinetics_activity_effectiveness_factor = 1e-20
        p.heat_loss_uncertainty = 0.0
        T = 900.0
        p.reformer_inlet_temperature = T
        p.combustor_outlet_temperature = T
        inlet = ReformingMassFractions(values(reforming_inlet_mass_fractions(p)))
        flue_gas = combustion_product_mass_fractions(p)
        foreach(station -> station.pressure = p.reformer_inlet_pressure, stations.syngas_return)

        bed_outlet = march_reformer!(p, system, stations, fill(T, length(stations.syngas_return)), fill(T, length(stations.flue_gas)), inlet, flue_gas)
        syngas_outlet = march_syngas_return!(p, system, stations, bed_outlet)
        flue_gas_outlet = march_flue_gas!(p, system, stations, flue_gas)
        @test bed_outlet.temperature ≈ T atol = 1e-3
        @test syngas_outlet.temperature ≈ T atol = 1e-3
        @test flue_gas_outlet.temperature ≈ T atol = 1e-3
    end

    @testset "6. One station's wall balance, from the original (not linearized) equations" begin
        p, i = design.p, 60
        bed, flue = design.stations.reformer[i], design.stations.flue_gas[i]
        r3, r4, r5, r6 = p.reformer_pipe_inner_radius, p.reformer_pipe_outer_radius, p.sleeve_inner_radius, p.insulation_outer_radius
        Tf, Ts, Tw4, Tw3, Tb = flue.temperature, flue.sleeve_temperature, bed.tube_outer_wall_temperature, bed.tube_inner_wall_temperature, bed.temperature
        x = combustion_gas_mole_fractions(combustion_product_mass_fractions(p))
        gas_emissivity = 1 - exp(-p.gas_absorption_coefficient * (x.water + x.carbon_dioxide) * p.ambient_pressure * 1.8 * (r5 - r4))

        radiation = 2pi * r4 * 5.670374e-8 * (Ts^4 - Tw4^4) / (1 / p.wall_emissivity + r4 / r5 * (1 / p.wall_emissivity - 1))
        into_sleeve = 2pi * r5 * (flue.heat_transfer_coefficient * (Tf - Ts) + gas_emissivity * 5.670374e-8 * (Tf^4 - Ts^4))
        loss = 2pi * (Ts - p.ambient_temperature) / (log(r6 / p.insulation_inner_radius) / p.insulation_conductivity + 1 / (p.outside_heat_transfer_coefficient * r6))
        into_tube = 2pi * r4 * (flue.heat_transfer_coefficient * (Tf - Tw4) + gas_emissivity * 5.670374e-8 * (Tf^4 - Tw4^4)) + radiation
        through_tube = 2pi * wall_conductivity(p, (Tw3 + Tw4) / 2) * (Tw4 - Tw3) / log(r4 / r3)
        into_bed = 2pi * r3 * bed_side_coefficient(p, system, bed, Tw3, :outer) * (Tw3 - Tb)

        @test into_sleeve ≈ radiation + loss rtol = 1e-5
        @test into_tube ≈ through_tube rtol = 1e-5
        @test through_tube ≈ into_bed rtol = 1e-5
        @test into_bed * bed.length ≈ flue.heat_to_reformer rtol = 1e-5
    end

    @testset "7. Doubling the stations barely changes anything" begin
        finer = run_design(nominal_properties(), merge(system, (n_stations = 2 * system.n_stations,)))
        @test finer.results.methane_conversion ≈ design.results.methane_conversion atol = 0.005
        @test finer.results.peak_tube_wall_temperature ≈ design.results.peak_tube_wall_temperature atol = 3.0
        @test finer.results.syngas_outlet_temperature ≈ design.results.syngas_outlet_temperature atol = 3.0
    end

    @testset "Reference: equilibrium conversion at 850 °C and a steam to carbon ratio of 3" begin
        p = nominal_properties()
        p.steam_to_carbon_ratio = 3.0
        p.reforming_kinetics_diffusion_effectiveness_factor = 1.0
        inlet = reforming_inlet_mass_fractions(p)
        for (pressure_bar, expected) in ((1, 0.999), (5, 0.98), (10, 0.94), (15, 0.89), (20, 0.84))
            outlet = reforming_reaction_step(inlet, 1123.15, pressure_bar * 1e5, 1e6, p)
            @test 1 - outlet.methane / inlet.methane ≈ expected atol = 0.007
        end
    end

    @testset "Reference: 310S wall at 900 °C, 10 000 h, 15 mm inner radius" begin
        for (pressure_difference_bar, expected_mm) in ((5, 0.58), (15, 1.81))
            p = nominal_properties()
            p.reformer_pipe_inner_radius = 0.015
            p.corrosion_allowance = 0.0
            p.creep_design_life = 10_000 * 3600.0
            p.minimum_reformer_wall_thickness = 0.0
            p.reformer_inlet_pressure = p.ambient_pressure + pressure_difference_bar * 1e5
            size_reformer_wall_thickness!(p, system)
            @test 1000 * p.reformer_flue_gas_wall_thickness ≈ expected_mm atol = 0.01
        end
    end

    @testset "Reference: 304 minimum rupture strengths (Idaho National Laboratory)" begin
        p = nominal_properties(; steel_type = 304)
        p.rupture_stress_fraction = 1.0
        for (temperature_C, hours, expected_MPa) in ((750, 100, 65.95), (800, 100, 44.17), (800, 300, 35.16), (800, 1000, 27.12), (825, 300, 28.14))
            p.guessed_flue_gas_max_wall_temperature = temperature_C + 273.15
            p.creep_design_life = hours * 3600.0
            @test allowable_creep_stress(p) / 1e6 ≈ expected_MPa rtol = 0.08
        end
    end

    @testset "Standard pipes end up with exactly their own dimensions" begin
        p = nominal_properties()
        stations, geometry = size_reformer!(p, system)
        @test stations !== nothing
        @test 2000 * p.syngas_return_pipe_outer_radius ≈ 88.9
        @test 2000 * p.reformer_pipe_inner_radius ≈ 114.3 - 2 * 3.05
        @test 2000 * p.reformer_pipe_outer_radius ≈ 114.3
        @test 2000 * p.sleeve_inner_radius ≈ 141.3 - 2 * 3.40

        # The mass fluxes have to carry the whole flow, and the catalyst has to fill the whole ring
        @test p.reformer_section_inlet_superficial_mass_flux * p.reformer_section_area ≈ p.reformer_mass_flow
        @test p.total_reactor_length ≈ p.bed_length + p.reformer_gap
        @test p.catalyst_mass ≈ pi * (p.reformer_pipe_inner_radius^2 - p.syngas_return_pipe_outer_radius^2) * p.total_reactor_length * 1800 * 0.55

        # Pipes that can't go inside each other are rejected instead of crashing
        stations, geometry = size_reformer!(nominal_properties(), merge(system, (pipes = (syngas_return = "4 10S", reformer = "4 10S", sleeve = "5 10S"),)))
        @test stations === nothing
        @test geometry.violation > 0
    end

    @testset "The creep life only affects the walls, the running time only affects the cost" begin
        p = nominal_properties()
        p.economic_running_time /= 2
        halved = run_design(p, system)
        @test halved.results.methane_conversion ≈ design.results.methane_conversion
        @test halved.results.cost_per_kg_hydrogen > design.results.cost_per_kg_hydrogen
        @test halved.p.end_cap_thickness == design.p.end_cap_thickness
    end

    @testset "Plug in the return pipe" begin
        p = nominal_properties()
        p.syngas_return_plug_diameter = 0.06
        plugged = run_design(p, system)
        @test abs(plugged.results.energy_imbalance) < 1e-4
        @test pi * (p.syngas_return_pipe_inner_radius^2 - 0.03^2) ≈ p.syngas_return_section_area

        # Same pipes with and without: a plug can only bring more heat back
        without_plug, with_plug = nominal_properties(), nominal_properties()
        without_plug.syngas_return_plug_diameter = 0.0
        with_plug.syngas_return_plug_diameter = 0.07
        heat_back(d) = sum(station.heat_from_syngas for station in d.stations.reformer)
        @test heat_back(run_design(with_plug, system)) > heat_back(run_design(without_plug, system))
    end

    @testset "Downstream WGS reactor ends up at equilibrium" begin
        wgs_system = merge(system, (has_downstream_wgs_reactor = true,))
        p = copy(design.p)
        p.wgs_approach_to_equilibrium = 1.0
        Y = design.solution.syngas_outlet.mass_fractions
        x = downstream_wgs_extent(p, Y, wgs_system)
        n = NamedTuple(name => p.reformer_mass_flow * Y[name] / REFORMING_SPECIES_DATA[name].molecular_weight for name in REFORMING_SPECIES_NAMES)
        @test 0 < x < min(n.carbon_monoxide, n.water)
        @test (n.carbon_dioxide + x) * (n.hydrogen + x) / ((n.carbon_monoxide - x) * (n.water - x)) ≈ wgs_equilibrium_constant(p.wgs_outlet_temperature) rtol = 1e-9
        @test downstream_wgs_extent(p, Y, system) == 0
    end

    @testset "Compression: 0.34 kWh/kg * ln(P2 / P1) / efficiency, and only when it's switched on" begin
        rewarded = reformer_economics(design.p, design.stations, design.solution, merge(system, (reward_higher_pressure_hydrogen = true,)))
        ignored = reformer_economics(design.p, design.stations, design.solution, merge(system, (reward_higher_pressure_hydrogen = false,)))
        expected = 0.34 * log(20e5 / design.results.syngas_outlet_pressure) / 0.5 * 0.12
        @test rewarded.hydrogen_compression_cost / rewarded.hydrogen_produced ≈ expected rtol = 1e-6
        @test ignored.hydrogen_compression_cost == 0
        @test ignored.hydrogen_compressor_cost == 0
    end

    @testset "Blower: the budget balances and its cost shows up" begin
        blower_system = merge(system, (air_supply = :blower,))
        natural_system = merge(system, (air_supply = :natural_draft,))
        budget = get_draft_budget(design.p, design.stations, design.solution, blower_system)
        losses = budget.annulus_friction + budget.flame_acceleration + budget.turning_losses + budget.chimney_losses + budget.branch_drop
        @test budget.required ≈ losses
        @test budget.available - budget.draft ≈ 250.0

        natural = reformer_economics(design.p, design.stations, design.solution, natural_system)
        blower = reformer_economics(design.p, design.stations, design.solution, blower_system)
        expected_extra = 250.0 + budget.blower_power * 36e6 * 0.12 / 3.6e6
        @test (blower.cost_per_kg_hydrogen - natural.cost_per_kg_hydrogen) * natural.hydrogen_produced ≈ expected_extra rtol = 1e-6
        @test natural.methane_compressor_cost == 0
    end

    @testset "The listed equipment items add up to the equipment cost" begin
        e = reformer_economics(design.p, design.stations, design.solution, system)
        listed = e.combustor_cost + e.boiler_cost + e.steel_cost + e.catalyst_cost + e.insulation_cost + e.chimney_cost + e.blower_cost + e.methane_compressor_cost + e.hydrogen_compressor_cost
        @test listed ≈ e.equipment_cost
        running = e.feed_cost + e.fuel_cost + e.steam_cost + e.water_cost + e.blower_electricity_cost + e.methane_compression_cost + e.hydrogen_compression_cost
        @test e.equipment_cost + running ≈ e.cost_per_kg_hydrogen * e.hydrogen_produced
    end

    @testset "Reference: 773 K steam mixed with 293 K methane is about 365 °C" begin
        p = nominal_properties()
        p.steam_to_carbon_ratio = 3.0
        size_smr_initial_inputs!(p, system)
        @test p.reformer_inlet_temperature - 273.15 ≈ 365 atol = 5
    end
end
