include("combustion_species_data.jl")

# Combustion gas properties for the combustor (flame tube, cone passage and annulus)
#
# Chemistry model: the fuel burns completely at the flame holder and the products are frozen after that (no dissociation, no CO)
# At excess_air_ratio >= 1 and 15 bar, CEA puts less than ~1% (excess air 1.3) to ~3% (stoichiometric) of the heat release in dissociated species, so this is close
#
# Energy: specific enthalpies include the enthalpy of formation, so the reactants at the inlet temperature and the products at the
# adiabatic flame temperature have the same specific enthalpy. No heat of reaction term is needed: march h, then get T from h
#
# Units: everything is plain SI (K, Pa, J/kg, kg/s, m, m^2). All functions also work with ForwardDiff duals
#
# Mass fractions: a NamedTuple with the fields of COMBUSTION_SPECIES_DATA (methane, oxygen, nitrogen, carbon_dioxide, water, argon),
# as returned by combustion_product_mass_fractions(p) or combustion_reactant_mass_fractions(p). Get the products once per design
# point and pass them to every station
#
# Species data comes from Cantera's GRI-Mech 3.0 (see cantera_scripts/generate_combustion_species_data.py)

const UNIVERSAL_GAS_CONSTANT = 8.314462618 # [J/(mol*K)]

# Dry air by mole: the oxygen mole fraction comes from p.air_oxygen_mole_fraction, argon is fixed here, nitrogen takes the rest
# The ~400 ppm of CO2 in real air is lumped into the nitrogen
const AIR_ARGON_MOLE_FRACTION = 0.00934

const COMBUSTION_SPECIES_NAMES = keys(COMBUSTION_SPECIES_DATA)
const COMBUSTION_SPECIES_VALUES = values(COMBUSTION_SPECIES_DATA)

# Mass fractions as a plain tuple in COMBUSTION_SPECIES_DATA order (picks fields by name, so a NamedTuple in another order still works)
combustion_mass_fraction_tuple(mass_fractions) = values(NamedTuple{COMBUSTION_SPECIES_NAMES}(mass_fractions))

# ---------------------------------------------------------------------------------------------------------------------
# Single species (T in K)
# ---------------------------------------------------------------------------------------------------------------------

nasa_coefficients(species, T) = T < species.nasa_t_mid ? species.nasa_low : species.nasa_high

function species_cp_over_r(species, T)
    a = nasa_coefficients(species, T)
    return a[1] + T * (a[2] + T * (a[3] + T * (a[4] + T * a[5])))
end

function species_h_over_r(species, T) # [K], so h = R * this
    a = nasa_coefficients(species, T)
    return T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * (a[4] / 4 + T * a[5] / 5)))) + a[6]
end

function species_viscosity(species, T) # [Pa*s]
    log_t = log(T)
    c = species.viscosity_fit
    sqrt_viscosity = T^0.25 * (c[1] + log_t * (c[2] + log_t * (c[3] + log_t * (c[4] + log_t * c[5]))))
    return sqrt_viscosity^2
end

function species_thermal_conductivity(species, T) # [W/(m*K)]
    log_t = log(T)
    c = species.conductivity_fit
    return sqrt(T) * (c[1] + log_t * (c[2] + log_t * (c[3] + log_t * (c[4] + log_t * c[5]))))
end

# ---------------------------------------------------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------------------------------------------------

"""
Mixture molecular weight [kg/mol]
"""
function combustion_gas_molecular_weight(mass_fractions)
    Y = combustion_mass_fraction_tuple(mass_fractions)
    return 1.0 / sum(map((y, species) -> y / species.molecular_weight, Y, COMBUSTION_SPECIES_VALUES))
end

"""
Mole fractions, as a NamedTuple with the same fields as the mass fractions
"""
function combustion_gas_mole_fractions(mass_fractions)
    Y = combustion_mass_fraction_tuple(mass_fractions)
    molecular_weight = combustion_gas_molecular_weight(mass_fractions)
    X = map((y, species) -> y * molecular_weight / species.molecular_weight, Y, COMBUSTION_SPECIES_VALUES)
    return NamedTuple{COMBUSTION_SPECIES_NAMES}(X)
end

"""
Mass fractions of the unburnt fuel + air mixture, from p.fuel_mass_flow and p.air_mass_flow [kg/s]
"""
function combustion_reactant_mass_fractions(p)
    data = COMBUSTION_SPECIES_DATA

    fuel_mass_flow = p.fuel_mass_flow
    air_mass_flow = p.air_mass_flow
    total_mass_flow = fuel_mass_flow + air_mass_flow

    # Air composition by mass, from its composition by mole
    air_oxygen_mole_fraction = p.air_oxygen_mole_fraction
    air_nitrogen_mole_fraction = 1.0 - air_oxygen_mole_fraction - AIR_ARGON_MOLE_FRACTION

    air_molecular_weight = air_oxygen_mole_fraction * data.oxygen.molecular_weight + air_nitrogen_mole_fraction * data.nitrogen.molecular_weight + AIR_ARGON_MOLE_FRACTION * data.argon.molecular_weight

    air_oxygen_mass_fraction = air_oxygen_mole_fraction * data.oxygen.molecular_weight / air_molecular_weight
    air_nitrogen_mass_fraction = air_nitrogen_mole_fraction * data.nitrogen.molecular_weight / air_molecular_weight
    air_argon_mass_fraction = AIR_ARGON_MOLE_FRACTION * data.argon.molecular_weight / air_molecular_weight

    return (
        methane = fuel_mass_flow / total_mass_flow,
        oxygen = air_mass_flow * air_oxygen_mass_fraction / total_mass_flow,
        nitrogen = air_mass_flow * air_nitrogen_mass_fraction / total_mass_flow,
        carbon_dioxide = zero(total_mass_flow),
        water = zero(total_mass_flow),
        argon = air_mass_flow * air_argon_mass_fraction / total_mass_flow,
    )
end

"""
Mass fractions of the complete combustion products (CH4 + 2 O2 -> CO2 + 2 H2O), from p.fuel_mass_flow and p.air_mass_flow
These only change with the design point, so call this once and pass the result to every station
"""
function combustion_product_mass_fractions(p)
    data = COMBUSTION_SPECIES_DATA
    reactants = combustion_reactant_mass_fractions(p)

    # Per kg of mixture
    methane_moles = reactants.methane / data.methane.molecular_weight
    oxygen_moles = reactants.oxygen / data.oxygen.molecular_weight

    if oxygen_moles < 2.0 * methane_moles
        error("The combustor mixture is rich (oxygen/methane mole ratio $(oxygen_moles / methane_moles) < 2), so complete combustion to CO2 and H2O isn't possible. Raise excess_air_ratio to at least 1.")
    end

    return (
        methane = zero(methane_moles),
        oxygen = (oxygen_moles - 2.0 * methane_moles) * data.oxygen.molecular_weight,
        nitrogen = reactants.nitrogen,
        carbon_dioxide = methane_moles * data.carbon_dioxide.molecular_weight,
        water = 2.0 * methane_moles * data.water.molecular_weight,
        argon = reactants.argon,
    )
end

# ---------------------------------------------------------------------------------------------------------------------
# Thermodynamic properties
# ---------------------------------------------------------------------------------------------------------------------

"""
Specific enthalpy [J/kg], including the enthalpy of formation (so it is negative for the products near room temperature)
"""
function combustion_gas_enthalpy(mass_fractions, temperature)
    Y = combustion_mass_fraction_tuple(mass_fractions)
    return sum(map((y, species) -> y * UNIVERSAL_GAS_CONSTANT / species.molecular_weight * species_h_over_r(species, temperature), Y, COMBUSTION_SPECIES_VALUES))
end

"""
Specific heat at constant pressure [J/(kg*K)] (frozen composition)
"""
function combustion_gas_cp(mass_fractions, temperature)
    Y = combustion_mass_fraction_tuple(mass_fractions)
    return sum(map((y, species) -> y * UNIVERSAL_GAS_CONSTANT / species.molecular_weight * species_cp_over_r(species, temperature), Y, COMBUSTION_SPECIES_VALUES))
end

"""
Temperature [K] from specific enthalpy [J/kg], by Newton's method
Pass the previous station's temperature as temperature_guess: then it converges in about 2 iterations
"""
function combustion_gas_temperature(mass_fractions, enthalpy; temperature_guess = 1500.0, tolerance = 1e-6, max_iterations = 50)
    T = temperature_guess * one(enthalpy)

    # Outside this range the NASA polynomials are being extrapolated
    T_min, T_max = 200.0, 3500.0

    for _ in 1:max_iterations
        dT = (combustion_gas_enthalpy(mass_fractions, T) - enthalpy) / combustion_gas_cp(mass_fractions, T)
        T = clamp(T - dT, T_min, T_max)

        if abs(dT) < tolerance
            return T
        end
    end

    error("combustion_gas_temperature did not converge for h = $(enthalpy) J/kg (last T = $(T) K). Check the enthalpy is within the 200-3500 K range of the NASA polynomials.")
end

"""
Density [kg/m^3] (ideal gas)
"""
function combustion_gas_density(mass_fractions, temperature, pressure)
    return pressure * combustion_gas_molecular_weight(mass_fractions) / (UNIVERSAL_GAS_CONSTANT * temperature)
end

"""
Ratio of specific heats cp/cv (ideal gas, frozen composition)
"""
function combustion_gas_gamma(mass_fractions, temperature)
    cp = combustion_gas_cp(mass_fractions, temperature)
    cv = cp - UNIVERSAL_GAS_CONSTANT / combustion_gas_molecular_weight(mass_fractions)

    return cp / cv
end

"""
Frozen adiabatic flame temperature [K]: the products' temperature with the same enthalpy as the reactants at reactant_temperature [K]
This is also the inlet condition for the combustor march: start at h = combustion_gas_enthalpy(reactants, reactant_temperature)
"""
function combustion_adiabatic_flame_temperature(p, reactant_temperature)
    h_reactants = combustion_gas_enthalpy(combustion_reactant_mass_fractions(p), reactant_temperature)

    return combustion_gas_temperature(combustion_product_mass_fractions(p), h_reactants; temperature_guess = 2000.0)
end

# ---------------------------------------------------------------------------------------------------------------------
# Transport properties (Cantera's mixture-averaged rules, so these match Cantera's "mixture-averaged" transport)
# ---------------------------------------------------------------------------------------------------------------------

"""
Dynamic viscosity [Pa*s], Wilke mixing rule
"""
function combustion_gas_viscosity(mass_fractions, temperature)
    X = values(combustion_gas_mole_fractions(mass_fractions))

    species_viscosities = map(species -> species_viscosity(species, temperature), COMBUSTION_SPECIES_VALUES)
    molecular_weights = map(species -> species.molecular_weight, COMBUSTION_SPECIES_VALUES)

    n = length(X)
    viscosity = zero(temperature) * zero(eltype(X))

    for k in 1:n
        X[k] == 0 && continue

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
Thermal conductivity [W/(m*K)], Mathur-Saxena average of the series and parallel bounds
"""
function combustion_gas_thermal_conductivity(mass_fractions, temperature)
    X = values(combustion_gas_mole_fractions(mass_fractions))

    species_conductivities = map(species -> species_thermal_conductivity(species, temperature), COMBUSTION_SPECIES_VALUES)

    parallel = sum(map(*, X, species_conductivities))
    series = sum(map(/, X, species_conductivities))

    return 0.5 * (parallel + 1.0 / series)
end

"""
Prandtl number
"""
function combustion_gas_prandtl(mass_fractions, temperature)
    return combustion_gas_cp(mass_fractions, temperature) * combustion_gas_viscosity(mass_fractions, temperature) / combustion_gas_thermal_conductivity(mass_fractions, temperature)
end

# ---------------------------------------------------------------------------------------------------------------------
# Pressure
# ---------------------------------------------------------------------------------------------------------------------

"""
Darcy friction factor from Churchill's (1977) correlation: one smooth curve through laminar, transition and turbulent flow
laminar_friction_constant is f*Re in laminar flow: 64 for a round tube, about 96 for a thin annulus or parallel plates
"""
function darcy_friction_factor(reynolds_number; relative_roughness = 0.0, laminar_friction_constant = 64.0)
    Re = reynolds_number

    A = (2.457 * log(1 / ((7 / Re)^0.9 + 0.27 * relative_roughness)))^16
    B = (37530 / Re)^16

    return 8 * (((laminar_friction_constant / 8) / Re)^12 + (A + B)^(-1.5))^(1 / 12)
end

"""
Pressure drop [Pa] across one combustor station (positive means pressure falls), from:
    - wall friction, using the properties at the mean of the inlet and outlet temperatures
    - acceleration: m_dot^2/2 * (1/(rho_out * A_out^2) - 1/(rho_in * A_in^2)), which covers both the gas expanding as it heats
      (or contracting as it cools) and changes in flow area between stations
Both densities use inlet_pressure. The drop is tiny compared to the pressure, so this doesn't need iterating
"""
function combustion_gas_station_pressure_drop(mass_fractions, inlet_temperature, outlet_temperature, inlet_pressure, mass_flow, inlet_area, outlet_area, hydraulic_diameter, station_length; laminar_friction_constant = 64.0)
    mean_temperature = (inlet_temperature + outlet_temperature) / 2
    mean_area = (inlet_area + outlet_area) / 2

    inlet_density = combustion_gas_density(mass_fractions, inlet_temperature, inlet_pressure)
    outlet_density = combustion_gas_density(mass_fractions, outlet_temperature, inlet_pressure)
    mean_density = combustion_gas_density(mass_fractions, mean_temperature, inlet_pressure)

    mass_flux = mass_flow / mean_area
    reynolds_number = mass_flux * hydraulic_diameter / combustion_gas_viscosity(mass_fractions, mean_temperature)

    friction_factor = darcy_friction_factor(reynolds_number; laminar_friction_constant = laminar_friction_constant)

    friction_drop = friction_factor * (station_length / hydraulic_diameter) * mass_flux^2 / (2 * mean_density)
    acceleration_drop = mass_flow^2 / 2 * (1 / (outlet_density * outlet_area^2) - 1 / (inlet_density * inlet_area^2))

    return friction_drop + acceleration_drop
end
