include("reforming_species_data.jl")

# Reforming gas properties for the catalyst bed and the syngas return tube
#
# Include this after combustion_gas_properties.jl: it uses UNIVERSAL_GAS_CONSTANT and the single species functions
# (species_cp_over_r, species_h_over_r, species_viscosity, species_thermal_conductivity) from there
#
# Energy: specific enthalpies include the enthalpy of formation, so the heat absorbed by the reactions is already in them
# No heat of reaction term is needed: march h with only the wall heat flows, then get T from h and the local mass fractions
#
# Units: everything is plain SI (K, Pa, J/kg). All functions also work with ForwardDiff duals
#
# Mass fractions: a NamedTuple with the fields of REFORMING_SPECIES_DATA (methane, water, carbon_monoxide, carbon_dioxide, hydrogen)
# Unlike the combustor, these change at every station in the bed
#
# Uncertainty: p.reforming_mixture_conductivity_uncertainty multiplies the mixture conductivity, so the functions that depend on
# conductivity (reforming_gas_thermal_conductivity and reforming_gas_prandtl) also take p
#
# Accuracy: the ideal gas cp of steam reads low near saturation (at 15 bar: 22% at 500 K, 8% at 600 K, 4% at 700 K, <1% above 1000 K)
# so don't use these for the boiler or superheater
#
# Species data comes from Cantera's GRI-Mech 3.0, except steam's conductivity (see cantera_scripts/generate_reforming_species_data.py)

const NASA_REFERENCE_PRESSURE = 101325.0 # [Pa], the standard pressure of the GRI-Mech 3.0 entropies

const REFORMING_SPECIES_NAMES = keys(REFORMING_SPECIES_DATA)
const REFORMING_SPECIES_VALUES = values(REFORMING_SPECIES_DATA)

# Mass fractions as a plain tuple in REFORMING_SPECIES_DATA order (picks fields by name, so a NamedTuple in another order still works)
reforming_mass_fraction_tuple(mass_fractions) = values(NamedTuple{REFORMING_SPECIES_NAMES}(mass_fractions))

# ---------------------------------------------------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------------------------------------------------

"""
Mixture molecular weight [kg/mol]
"""
function reforming_gas_molecular_weight(mass_fractions)
    Y = reforming_mass_fraction_tuple(mass_fractions)
    return 1.0 / sum(map((y, species) -> y / species.molecular_weight, Y, REFORMING_SPECIES_VALUES))
end

"""
Mole fractions, as a NamedTuple with the same fields as the mass fractions (multiply by pressure for partial pressures)
"""
function reforming_gas_mole_fractions(mass_fractions)
    Y = reforming_mass_fraction_tuple(mass_fractions)
    molecular_weight = reforming_gas_molecular_weight(mass_fractions)
    X = map((y, species) -> y * molecular_weight / species.molecular_weight, Y, REFORMING_SPECIES_VALUES)
    return NamedTuple{REFORMING_SPECIES_NAMES}(X)
end

function reforming_inlet_mass_fractions(p)
    data = REFORMING_SPECIES_DATA

    # Per mole of methane fed
    methane_mass = data.methane.molecular_weight
    water_mass = p.steam_to_carbon_ratio * data.water.molecular_weight
    total_mass = methane_mass + water_mass

    return (
        methane = methane_mass / total_mass,
        water = water_mass / total_mass,
        carbon_monoxide = zero(total_mass),
        carbon_dioxide = zero(total_mass),
        hydrogen = zero(total_mass),
    )
end

# ---------------------------------------------------------------------------------------------------------------------
# Thermodynamic properties
# ---------------------------------------------------------------------------------------------------------------------

"""
Specific enthalpy [J/kg], including the enthalpy of formation
"""
function reforming_gas_enthalpy(mass_fractions, temperature)
    Y = reforming_mass_fraction_tuple(mass_fractions)
    return sum(map((y, species) -> y * UNIVERSAL_GAS_CONSTANT / species.molecular_weight * species_h_over_r(species, temperature), Y, REFORMING_SPECIES_VALUES))
end

"""
Specific heat at constant pressure [J/(kg*K)] (frozen composition)
"""
function reforming_gas_cp(mass_fractions, temperature)
    Y = reforming_mass_fraction_tuple(mass_fractions)
    return sum(map((y, species) -> y * UNIVERSAL_GAS_CONSTANT / species.molecular_weight * species_cp_over_r(species, temperature), Y, REFORMING_SPECIES_VALUES))
end

"""
Temperature [K] from specific enthalpy [J/kg], by Newton's method
Pass the previous station's temperature as temperature_guess
"""
function reforming_gas_temperature(mass_fractions, enthalpy; temperature_guess = 900.0, tolerance = 1e-6, max_iterations = 50)
    # The number type has to cover both inputs, since the composition can carry ForwardDiff duals too
    T = temperature_guess * one(enthalpy) * one(reforming_gas_molecular_weight(mass_fractions))

    # Outside this range the NASA polynomials are being extrapolated
    T_min, T_max = 200.0, 3500.0

    for _ in 1:max_iterations
        dT = (reforming_gas_enthalpy(mass_fractions, T) - enthalpy) / reforming_gas_cp(mass_fractions, T)
        T = clamp(T - dT, T_min, T_max)

        if abs(dT) < tolerance
            return T
        end
    end

    error("reforming_gas_temperature did not converge for h = $(enthalpy) J/kg (last T = $(T) K). Check the enthalpy is within the 200-3500 K range of the NASA polynomials.")
end

"""
Density [kg/m^3] (ideal gas)
"""
function reforming_gas_density(mass_fractions, temperature, pressure)
    return pressure * reforming_gas_molecular_weight(mass_fractions) / (UNIVERSAL_GAS_CONSTANT * temperature)
end

"""
Ratio of specific heats cp/cv (ideal gas, frozen composition)
"""
function reforming_gas_gamma(mass_fractions, temperature)
    cp = reforming_gas_cp(mass_fractions, temperature)
    cv = cp - UNIVERSAL_GAS_CONSTANT / reforming_gas_molecular_weight(mass_fractions)

    return cp / cv
end

# ---------------------------------------------------------------------------------------------------------------------
# Equilibrium constants
# ---------------------------------------------------------------------------------------------------------------------

function species_s_over_r(species, T) # standard entropy / R, at NASA_REFERENCE_PRESSURE
    a = nasa_coefficients(species, T)
    return a[1] * log(T) + T * (a[2] + T * (a[3] / 2 + T * (a[4] / 3 + T * a[5] / 4))) + a[7]
end

species_g_over_rt(species, T) = species_h_over_r(species, T) / T - species_s_over_r(species, T)

"""
Steam methane reforming equilibrium constant [Pa^2]: CH4 + H2O <-> CO + 3 H2
At equilibrium P_CO * P_H2^3 / (P_CH4 * P_H2O) equals this. Multiply by 1e-10 for bar^2, which most published kinetics use
"""
function smr_equilibrium_constant(temperature)
    data = REFORMING_SPECIES_DATA
    T = temperature

    delta_g_over_rt = species_g_over_rt(data.carbon_monoxide, T) + 3 * species_g_over_rt(data.hydrogen, T) - species_g_over_rt(data.methane, T) - species_g_over_rt(data.water, T)

    return exp(-delta_g_over_rt) * NASA_REFERENCE_PRESSURE^2
end

"""
Water-gas shift equilibrium constant (dimensionless): CO + H2O <-> CO2 + H2
At equilibrium P_CO2 * P_H2 / (P_CO * P_H2O) equals this
"""
function wgs_equilibrium_constant(temperature)
    data = REFORMING_SPECIES_DATA
    T = temperature

    delta_g_over_rt = species_g_over_rt(data.carbon_dioxide, T) + species_g_over_rt(data.hydrogen, T) - species_g_over_rt(data.carbon_monoxide, T) - species_g_over_rt(data.water, T)

    return exp(-delta_g_over_rt)
end

# ---------------------------------------------------------------------------------------------------------------------
# Transport properties (Cantera's mixture-averaged rules)
# ---------------------------------------------------------------------------------------------------------------------

"""
Dynamic viscosity [Pa*s], Wilke mixing rule
"""
function reforming_gas_viscosity(mass_fractions, temperature)
    X = values(reforming_gas_mole_fractions(mass_fractions))

    species_viscosities = map(species -> species_viscosity(species, temperature), REFORMING_SPECIES_VALUES)
    molecular_weights = map(species -> species.molecular_weight, REFORMING_SPECIES_VALUES)

    n = length(X)
    viscosity = zero(temperature) * zero(eltype(X))

    for k in 1:n
        wilke_denominator = zero(viscosity)

        for j in 1:n
            phi_kj = (1 + sqrt(species_viscosities[k] / species_viscosities[j]) * (molecular_weights[j] / molecular_weights[k])^0.25)^2 / sqrt(8 * (1 + molecular_weights[k] / molecular_weights[j]))
            wilke_denominator += X[j] * phi_kj
        end

        viscosity += X[k] * species_viscosities[k] / wilke_denominator
    end

    return viscosity
end

"""
Thermal conductivity [W/(m*K)], Mathur-Saxena average of the series and parallel bounds,
multiplied by p.reforming_mixture_conductivity_uncertainty
This is the gas alone, not the effective conductivity of the packed bed
"""
function reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
    X = values(reforming_gas_mole_fractions(mass_fractions))

    species_conductivities = map(species -> species_thermal_conductivity(species, temperature), REFORMING_SPECIES_VALUES)

    parallel = sum(map(*, X, species_conductivities))
    series = sum(map(/, X, species_conductivities))

    return 0.5 * (parallel + 1.0 / series) * p.reforming_mixture_conductivity_uncertainty
end

"""
Prandtl number (includes p.reforming_mixture_conductivity_uncertainty, through the conductivity)
"""
function reforming_gas_prandtl(mass_fractions, temperature, p)
    return reforming_gas_cp(mass_fractions, temperature) * reforming_gas_viscosity(mass_fractions, temperature) / reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
end
