using Unitful
using UnitfulAssets
using Plots

molecular_weights = (
    methane = 16.04u"g/mol",
    water = 18.02u"g/mol",
    carbon_dioxide = 44.01u"g/mol",
    hydrogen = 2.02u"g/mol"
)

#main reaction (CH4 + 2H_2_O => CO2 + 4H2)
SMR_heat_of_reaction = 165u"kJ/mol"

#methane combustion (CH₄ + 2O₂ → CO₂ + 2H₂O)
methane_combustion_heat_of_reaction = 891.0u"kJ/mol"

methane_cost_per_kg = 0.13u"USD/kg"

carbon_tax_per_kg_of_CO2 = 400.0u"USD/1000kg"

methane_input_for_reforming = 1.0u"kg/s"

hydrogen_production = 4 * (methane_input_for_reforming / molecular_weights.methane) * molecular_weights.hydrogen
heating_required = (methane_input_for_reforming / molecular_weights.methane) * SMR_heat_of_reaction |> u"MW"

opex = 0.0u"USD/s"

methane_combustion_reactions = (heating_required / methane_combustion_heat_of_reaction)

methane_to_be_combusted_per_s = methane_combustion_reactions * molecular_weights.methane |> u"kg/s"
opex += methane_cost_per_kg * methane_to_be_combusted_per_s

carbon_dioxide_produced_per_s = methane_combustion_reactions * molecular_weights.carbon_dioxide |> u"kg/s"
opex += carbon_tax_per_kg_of_CO2 * carbon_dioxide_produced_per_s 

function burning_methane_economics(heating_required, carbon_tax_per_kg_of_CO2)
    opex = 0.0u"USD/s"

    methane_combustion_reactions = (heating_required / methane_combustion_heat_of_reaction)

    methane_to_be_combusted_per_s = methane_combustion_reactions * molecular_weights.methane |> u"kg/s"
    opex += methane_cost_per_kg * methane_to_be_combusted_per_s

    carbon_dioxide_produced_per_s = methane_combustion_reactions * molecular_weights.carbon_dioxide |> u"kg/s"
    opex += carbon_tax_per_kg_of_CO2 * carbon_dioxide_produced_per_s 

    return opex
end

function electric_heating_methane_economics(heating_required)
    solar_cost_per_mw = 1_500_000u"USD/MW" #we're assuming we're using batteries to keep the process going 24/7
    solar_lifetime = 30.0u"yr"
    solar_cost_per_mj = solar_cost_per_mw / solar_lifetime |> u"USD/MJ"

    opex = heating_required * solar_cost_per_mj |> u"USD/s"

    return opex
end

burning_methane_economics(heating_required, carbon_tax_per_kg_of_CO2)
electric_heating_methane_economics(heating_required)

carbon_taxes_to_evaluate_at = collect(range(0, 400, 100)) .* u"USD/1000kg"
resultant_burning_methane_economics = burning_methane_economics.(heating_required, carbon_taxes_to_evaluate_at)
resultant_electric_heating_methane_economics = ones(length(carbon_taxes_to_evaluate_at)) .* electric_heating_methane_economics(heating_required)

plot(carbon_taxes_to_evaluate_at, resultant_burning_methane_economics, label = "burning methane")
plot!(carbon_taxes_to_evaluate_at, resultant_electric_heating_methane_economics, label = "electric heating")