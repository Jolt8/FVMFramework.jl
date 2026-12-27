
# These property update functions are based on enthalpy and pressure
# Everything in and out is plain SI (J/kg, Pa, K). The results are written into p (p.reformer_cp, p.flue_gas_k...) and overwritten at every station
# The enthalpies have to come from reforming_gas_enthalpy / combustion_gas_enthalpy (they include the enthalpy of formation), CoolProp's use a different zero point
# Pass the neighbouring station's temperature as temperature_guess to speed up the temperature solve

# The reforming gas composition changes along the bed, so enthalpy and pressure aren't enough to get temperature: the local mass fractions are needed too
function update_reformer_properties!(p, system, enthalpy, pressure, mass_fractions; temperature_guess = 900.0)
    temperature = reforming_gas_temperature(mass_fractions, enthalpy; temperature_guess = temperature_guess)

    p.reformer_temperature = temperature
    #p.reformer_pressure = pressure
    #p.reformer_enthalpy = enthalpy
    p.reformer_density = reforming_gas_density(mass_fractions, temperature, pressure)
    p.reformer_cp = reforming_gas_cp(mass_fractions, temperature)
    p.reformer_viscosity = reforming_gas_viscosity(mass_fractions, temperature)
    p.reformer_kinematic_viscosity = p.reformer_viscosity / p.reformer_density
    p.reformer_k = reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
    p.reformer_prandtl = p.reformer_cp * p.reformer_viscosity / p.reformer_k
    p.reformer_molecular_weights = reforming_gas_molecular_weight(mass_fractions)

    # For the reaction kinetics
    mole_fractions = reforming_gas_mole_fractions(mass_fractions)

    for species in keys(mole_fractions)
        setproperty!(p.reformer_partial_pressures, species, mole_fractions[species] * pressure)
    end

    p.reformer_smr_equilibrium_constant = smr_equilibrium_constant(temperature)
    p.reformer_wgs_equilibrium_constant = wgs_equilibrium_constant(temperature)

    return nothing
end

# There's no catalyst in the return pipe, so mass_fractions is the reformer's outlet composition at every station
function update_syngas_return_properties!(p, system, enthalpy, pressure, mass_fractions; temperature_guess = 900.0)
    temperature = reforming_gas_temperature(mass_fractions, enthalpy; temperature_guess = temperature_guess)

    p.syngas_return_temperature = temperature
    #p.syngas_return_pressure = pressure
    #p.syngas_return_enthalpy = enthalpy
    p.syngas_return_density = reforming_gas_density(mass_fractions, temperature, pressure)
    p.syngas_return_cp = reforming_gas_cp(mass_fractions, temperature)
    p.syngas_return_viscosity = reforming_gas_viscosity(mass_fractions, temperature)
    p.syngas_return_kinematic_viscosity = p.syngas_return_viscosity / p.syngas_return_density
    p.syngas_return_k = reforming_gas_thermal_conductivity(mass_fractions, temperature, p)
    p.syngas_return_prandtl = p.syngas_return_cp * p.syngas_return_viscosity / p.syngas_return_k
    p.syngas_return_Re = p.syngas_return_section_inlet_mass_flux * syngas_return_station.hydraulic_diameter / p.syngas_return_kinematic_viscosity
    p.syngas_return_molecular_weights = reforming_gas_molecular_weight(mass_fractions)

    return nothing
end

# The flue gas is fully burnt, so its composition is fixed by p.fuel_mass_flow and p.air_mass_flow
function update_flue_gas_properties!(p, system, enthalpy, pressure; temperature_guess = 1500.0)
    mass_fractions = combustion_product_mass_fractions(p)

    temperature = combustion_gas_temperature(mass_fractions, enthalpy; temperature_guess = temperature_guess)

    p.flue_gas_temperature = temperature
    #p.flue_gas_pressure = pressure
    #p.flue_gas_enthalpy = enthalpy
    p.flue_gas_density = combustion_gas_density(mass_fractions, temperature, pressure)
    p.flue_gas_cp = combustion_gas_cp(mass_fractions, temperature)
    p.flue_gas_viscosity = combustion_gas_viscosity(mass_fractions, temperature)
    p.flue_gas_kinematic_viscosity = p.flue_gas_viscosity / p.flue_gas_density
    p.flue_gas_k = combustion_gas_thermal_conductivity(mass_fractions, temperature)
    p.flue_gas_prandtl = p.flue_gas_cp * p.flue_gas_viscosity / p.flue_gas_k
    p.flue_gas_molecular_weights = combustion_gas_molecular_weight(mass_fractions)

    return nothing
end