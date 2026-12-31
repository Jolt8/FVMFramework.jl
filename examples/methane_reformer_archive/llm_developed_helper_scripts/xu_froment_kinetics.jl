using ForwardDiff
using Unitful

# Xu & Froment (1989) steam methane reforming kinetics on a nickel catalyst, for one station of the catalyst bed
#
# Include this after combustion_gas_properties.jl and reforming_gas_properties.jl: it uses their species data, enthalpies and
# equilibrium constants. It's for the reformer only: the combustor has no catalyst and its gas is already fully burnt
#
#   1) CH4 +   H2O <-> CO  + 3 H2   (SMR)
#   2) CO  +   H2O <-> CO2 +   H2   (WGS)
#   3) CH4 + 2 H2O <-> CO2 + 4 H2   (= 1 + 2, so two extents are enough to track the composition)
#
# Units: plain SI (K, Pa, s, J/kg), like the gas property scripts. The values read from p can also carry units
# ForwardDiff: gives exact first derivatives (not second derivatives)
#
# Uses from p:
#   catalyst_particle_density, bed_void_fraction: how much catalyst the gas is exposed to
#   reforming_kinetics_diffusion_effectiveness_factor: pellet diffusion, set by simple_catalyst_effectiveness!
#   reforming_kinetics_activity_effectiveness_factor: how active our catalyst is compared to Xu & Froment's
#
# Accuracy: the SMR rates were measured at roughly 770-850 K, so the hot end of the bed is an extrapolation

plain_si(x) = ustrip(upreferred(x))

strip_duals(x) = x
strip_duals(x::ForwardDiff.Dual) = strip_duals(ForwardDiff.value(x))

"""
Time the gas spends in a station [s]: the empty space between the pellets divided by the actual volumetric flow
gas_density has to be at the same temperature, pressure and composition that are passed to reforming_reaction_step
"""
function reforming_gas_residence_time(station_length, cross_sectional_area, mass_flow, gas_density, bed_void_fraction)
    volumetric_flow = mass_flow / gas_density
    return station_length * cross_sectional_area * bed_void_fraction / volumetric_flow
end

# Everything in the rate equations that only depends on temperature
function xu_froment_constants(temperature)
    RT = UNIVERSAL_GAS_CONSTANT * temperature

    return (
        # Rate constants, for pressures in bar and rates in kmol/(kg_cat*hr)
        k1 = 4.225e15 * exp(-240.1e3 / RT),
        k2 = 1.955e6 * exp(-67.13e3 / RT),
        k3 = 1.020e15 * exp(-243.9e3 / RT),

        # Adsorption constants [1/bar], except water's, which is dimensionless
        K_CO = 8.23e-5 * exp(70.65e3 / RT),
        K_CH4 = 6.65e-4 * exp(38.28e3 / RT),
        K_H2O = 1.77e5 * exp(-88.68e3 / RT),
        K_H2 = 6.12e-9 * exp(82.90e3 / RT),

        # Equilibrium constants, from the same thermodynamic data as the enthalpies
        K_smr = smr_equilibrium_constant(temperature) * 1e-10, # Pa^2 to bar^2
        K_wgs = wgs_equilibrium_constant(temperature),
    )
end

# Net SMR (1 + 3) and WGS (2 + 3) rates [mol/(kg_cat*s)], each as a numerator over a shared denominator
# The published equations divide by powers of the hydrogen pressure, which blows up at the inlet where there's no hydrogen
# Multiplying the top and bottom by P_H2^3.5 gives the same rates, but the numerators and denominator stay finite
# n: moles of each species per kg of gas, in REFORMING_SPECIES_DATA order. pressure in Pa
function xu_froment_rate_fractions(n, pressure, c)
    bar_per_mole = pressure * 1e-5 / sum(n)
    P_CH4, P_H2O, P_CO, P_CO2, P_H2 = map(x -> x * bar_per_mole, n)

    r1 = c.k1 * P_H2 * (P_CH4 * P_H2O - P_H2^3 * P_CO / c.K_smr)
    r2 = c.k2 * P_H2^2 * sqrt(P_H2) * (P_CO * P_H2O - P_H2 * P_CO2 / c.K_wgs)
    r3 = c.k3 * (P_CH4 * P_H2O^2 - P_H2^4 * P_CO2 / (c.K_smr * c.K_wgs))

    adsorption = P_H2 * (1 + c.K_CO * P_CO + c.K_H2 * P_H2 + c.K_CH4 * P_CH4) + c.K_H2O * P_H2O
    denominator = P_H2 * sqrt(P_H2) * adsorption^2

    per_second = 1000 / 3600 # kmol/hr to mol/s

    return per_second * (r1 + r3), per_second * (r2 + r3), denominator
end

# Moles per kg of gas after x_smr and x_wgs [mol/kg] of net reaction
function moles_after_reaction(n, x_smr, x_wgs)
    return (n[1] - x_smr, n[2] - x_smr - x_wgs, n[3] + x_smr - x_wgs, n[4] + x_wgs, n[5] + 3 * x_smr + x_wgs)
end

# Zero when the change in composition equals the outlet rate times the catalyst exposure (backward Euler)
function reaction_step_residuals(x_smr, x_wgs, n, pressure, constants, exposure, scale)
    smr, wgs, denominator = xu_froment_rate_fractions(moles_after_reaction(n, x_smr, x_wgs), pressure, constants)
    return scale * (denominator * x_smr - exposure * smr), scale * (denominator * x_wgs - exposure * wgs)
end

struct ReactionStepTag end

# Newton correction for (x_smr, x_wgs), with the residuals taken from residual_inputs and the Jacobian from plain numbers
function reaction_step_correction(x_smr, x_wgs, jacobian_inputs, residual_inputs)
    smr_dual = ForwardDiff.Dual{ReactionStepTag}(x_smr, 1.0, 0.0)
    wgs_dual = ForwardDiff.Dual{ReactionStepTag}(x_wgs, 0.0, 1.0)

    F1, F2 = reaction_step_residuals(smr_dual, wgs_dual, jacobian_inputs...)
    a, b = ForwardDiff.partials(F1)
    c, d = ForwardDiff.partials(F2)
    determinant = a * d - b * c

    R1, R2 = reaction_step_residuals(x_smr, x_wgs, residual_inputs...)

    return -(d * R1 - b * R2) / determinant, -(a * R2 - c * R1) / determinant
end

# Damped Newton on plain numbers. Returns (x_smr, x_wgs, converged)
function newton_reaction_step(x_smr, x_wgs, n, pressure, constants, exposure)
    tolerance = 1e-11 * sum(n)

    for _ in 1:60
        _, _, denominator = xu_froment_rate_fractions(moles_after_reaction(n, x_smr, x_wgs), pressure, constants)
        inputs = (n, pressure, constants, exposure, 1 / denominator)

        dx_smr, dx_wgs = reaction_step_correction(x_smr, x_wgs, inputs, inputs)
        (isfinite(dx_smr) && isfinite(dx_wgs)) || return x_smr, x_wgs, false

        old_error = hypot(reaction_step_residuals(x_smr, x_wgs, inputs...)...)
        fraction = 1.0

        # Shorten the step until every species stays positive and the error falls
        while true
            new_smr, new_wgs = x_smr + fraction * dx_smr, x_wgs + fraction * dx_wgs

            if all(>(0), moles_after_reaction(n, new_smr, new_wgs))
                new_error = hypot(reaction_step_residuals(new_smr, new_wgs, inputs...)...)
                (new_error < old_error || max(abs(dx_smr), abs(dx_wgs)) < 100 * tolerance) && break
            end

            fraction /= 2
            fraction < 1e-7 && return x_smr, x_wgs, false
        end

        x_smr += fraction * dx_smr
        x_wgs += fraction * dx_wgs

        if fraction == 1.0 && max(abs(dx_smr), abs(dx_wgs)) < tolerance
            return x_smr, x_wgs, true
        end
    end

    return x_smr, x_wgs, false
end

# Returns (x_smr, x_wgs, converged)
function solve_reaction_step(n, pressure, constants, exposure)
    # Newton needs every species present, so if some are missing (no products at the inlet) start from a little reaction
    x_smr = x_wgs = 0.0

    if minimum(n) < 1e-9 * sum(n)
        x_smr = 0.005 * min(n[1], n[2])
        x_wgs = 0.9 * x_smr
    end

    all(>(0), moles_after_reaction(n, x_smr, x_wgs)) || error("reforming_reaction_step needs both methane and water in the gas, got $(n) mol/kg (methane, water, CO, CO2, H2).")

    new_smr, new_wgs, converged = newton_reaction_step(x_smr, x_wgs, n, pressure, constants, exposure)
    converged && return new_smr, new_wgs, true

    # Fallback: ramp the catalyst exposure up from almost nothing, using each solution as the next guess
    # The first step is sized from the rates so that it only uses up a small part of the scarcest species
    start = moles_after_reaction(n, x_smr, x_wgs)
    smr, wgs, denominator = xu_froment_rate_fractions(start, pressure, constants)
    ramp = min(0.01, 0.01 * minimum(start) * denominator / (exposure * max(abs(smr), abs(wgs))))
    growth = 4.0

    while ramp < 1.0
        next_ramp = min(1.0, ramp * growth)
        new_smr, new_wgs, converged = newton_reaction_step(x_smr, x_wgs, n, pressure, constants, exposure * next_ramp)

        if converged
            x_smr, x_wgs, ramp = new_smr, new_wgs, next_ramp
            growth = min(2 * growth, 100.0)
        else
            growth = sqrt(growth)
            growth < 1.001 && return x_smr, x_wgs, false
        end
    end

    return x_smr, x_wgs, true
end

# Splits the exposure into equal implicit steps. Returns (moles per kg after the last one, converged)
function react_in_substeps(n, pressure, constants, total_exposure, n_substeps)
    # One type for everything, so n doesn't change type when only the temperature or pressure carries ForwardDiff duals
    exposure = total_exposure / n_substeps
    n = map(x -> x + zero(exposure) + zero(pressure) + zero(constants.k1), n)

    # Solve on plain numbers, then one Newton correction with the original inputs brings any ForwardDiff derivatives in exactly
    plain_pressure, plain_constants, plain_exposure = strip_duals(pressure), map(strip_duals, constants), strip_duals(exposure)

    for _ in 1:n_substeps
        plain_n = map(strip_duals, n)

        x_smr, x_wgs, converged = solve_reaction_step(plain_n, plain_pressure, plain_constants, plain_exposure)
        converged || return n, false

        _, _, denominator = xu_froment_rate_fractions(moles_after_reaction(plain_n, x_smr, x_wgs), plain_pressure, plain_constants)
        scale = 1 / denominator

        dx_smr, dx_wgs = reaction_step_correction(x_smr, x_wgs, (plain_n, plain_pressure, plain_constants, plain_exposure, scale), (n, pressure, constants, exposure, scale))

        n = moles_after_reaction(n, x_smr + dx_smr, x_wgs + dx_wgs)
    end

    return n, true
end

"""
Reacts the gas over the catalyst for delta_t seconds at constant temperature [K] and pressure [Pa]
Returns (new_mass_fractions, heat_absorbed). heat_absorbed is in J per kg of gas, positive when the reactions absorb heat
    - multiply by the mass flow [kg/s] to get the station's watts, or divide by delta_t to get W/kg
    - don't subtract it from reforming_gas_enthalpy: that already includes the enthalpy of formation, so the reactions change the
      temperature at a given enthalpy, not the enthalpy itself

delta_t is the residence time in the space between the pellets (see reforming_gas_residence_time)
The step is implicit, so it can't overshoot equilibrium however long delta_t is. Raise n_substeps for accuracy with few, long stations
"""
function reforming_reaction_step(mass_fractions, temperature, pressure, delta_t, p; n_substeps = 1)
    Y = reforming_mass_fraction_tuple(mass_fractions)

    particle_density = plain_si(p.catalyst_particle_density)
    void_fraction = plain_si(p.bed_void_fraction)
    effectiveness = plain_si(p.reforming_kinetics_diffusion_effectiveness_factor) * plain_si(p.reforming_kinetics_activity_effectiveness_factor)

    # The rates are per kg of catalyst, so turn time into catalyst exposure [kg_cat*s / kg_gas]
    gas_density = reforming_gas_density(mass_fractions, temperature, pressure)
    catalyst_per_gas_mass = particle_density * (1 - void_fraction) / (void_fraction * gas_density)
    total_exposure = delta_t * catalyst_per_gas_mass * effectiveness

    constants = xu_froment_constants(temperature)
    inlet_moles = map((y, species) -> y / species.molecular_weight, Y, REFORMING_SPECIES_VALUES)

    n, converged = react_in_substeps(inlet_moles, pressure, constants, total_exposure, n_substeps)

    # Only needed for unusual gas, like CO-rich gas suddenly cooled to ~700 K: the reactions run backwards and speed up as CO
    # clears off the catalyst, which one long implicit step can't follow
    for _ in 1:4
        converged && break
        n_substeps *= 8
        n, converged = react_in_substeps(inlet_moles, pressure, constants, total_exposure, n_substeps)
    end

    converged || error("reforming_reaction_step did not converge at T = $(temperature) K, P = $(pressure) Pa, delta_t = $(delta_t) s, mass fractions = $(mass_fractions).")

    new_mass_fractions = NamedTuple{REFORMING_SPECIES_NAMES}(map((moles, species) -> moles * species.molecular_weight, n, REFORMING_SPECIES_VALUES))

    #heat_absorbed = reforming_gas_enthalpy(new_mass_fractions, temperature) - reforming_gas_enthalpy(mass_fractions, temperature)

    return new_mass_fractions
end
