# Optimized reformer (hydrogen at any pressure, natural_draft)

8 searches of 6000 designs over the full ranges, then 8 of 3000 around the best one, 109 s. Results use 400 stations.

Objectives of the independent full range searches: 1.753, 1.762, 1.769, 1.769, 1.789, 1.798, 1.801, 1.812.

## Refined searches

| Search | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|
| 1 | 1.7620 | 1.7637 | 92.6 | 898 |
| 2 | 1.7647 | 1.7667 | 90.3 | 894 |
| 3 | 1.7694 | 1.7713 | 93.1 | 890 |
| 4 | 1.7741 | 1.7761 | 92.6 | 895 |
| 5 | 1.7752 | 1.7769 | 93.7 | 888 |
| 6 | 1.7786 | 1.7802 | 95.3 | 887 |
| 7 | 1.7870 | 1.7890 | 93.3 | 887 |
| 8 | 1.7911 | 1.7932 | 93.2 | 895 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `guessed_flue_gas_max_wall_temperature` | 1023 | 1172 | 1173 | K | **at its bound** |
| `steam_to_carbon_ratio` | 2.5 | 4.152 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.351 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.041 | 3 | – |  |
| `combustor_section_inlet_mass_flux` | 0.3 | 1.3 | 6 | kg/(m²·s) |  |
| `reformer_inlet_pressure` | 1.5e+05 | 1.625e+05 | 3e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 119.8 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.198 | 30 | – |  |
| `reformer_section_inlet_superficial_mass_flux` | 0.2 | 0.8029 | 3 | kg/(m²·s) |  |
| `syngas_return_section_inlet_mass_flux` | 0.3 | 0.3069 | 30 | kg/(m²·s) |  |

## Best design

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 90.7 / 92.7 mm |
| Reformer tube inner / outer diameter | 108.3 / 111.3 mm (1.50 mm wall) |
| End cap thickness | 4.6 mm |
| Bed gap | 7.8 mm |
| Reactor length | 1069 mm |
| Methane / hydrogen compressor power | 50 / 0 W |
| Flue gas gap / sleeve inner diameter | 16.7 / 144.6 mm |
| Insulation outer diameter | 288 mm |
| Catalyst mass | 2.61 kg |
| Catalyst effective / sieve diameter | 1.26 / 1.80 mm |
| Combustor tube diameter × length | 92 × 185 mm |
| Combustor and cone height | 240 mm |
| Fuel orifice / mixing tube diameter | 2.65 / 44.1 mm |
| Flame holder | 1066 holes of 2.0 mm |
| Dilution air port area | 3302 mm² |
| Steam / fuel flow | 1.632 / 0.241 g/s |
| Primary / dilution air flow | 5.397 / 3.075 g/s |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.764 |
| Methane conversion (%) | 92.63 |
| Hydrogen (kg/day) | 12.71 |
| Peak tube wall temperature (°C) | 897.6 |
| Average creep life / design life | 302.3 |
| Peak sleeve temperature (°C) | 954.4 |
| Bed outlet temperature (°C) | 664.3 |
| Syngas outlet temperature (°C) | 519.1 |
| Syngas outlet pressure (bar) | 1.191 |
| Process gas pressure drop (bar) | 0.4333 |
| Combustor outlet temperature (°C) | 1153 |
| Flue gas exhaust temperature (°C) | 639.6 |
| Exhaust heat above 150 °C (kW) | 4.853 |
| Boiler heat needed (kW) | 5.592 |
| Heat into the reformer tube (kW) | 4.635 |
| Heat lost through the insulation (kW) | 0.9941 |
| Fuel heat reaching the reformer (%) | 38.48 |
| Draft (+ blower) available (Pa) | 26.42 |
| Flue gas pressure drop (Pa) | 25.11 |
| Draft margin (Pa) | 1.306 |
| Flame holder hole velocity / flame speed | 5.781 |
| Combustor tube residence time (ms) | 34.4 |
| Peak carbon activity on the return pipe | 499.5 |
| Peak tube thermal stress (MPa) | 4.453 |
| Catalyst effectiveness (%) | 15.02 |
| Energy imbalance (%) | 1.181e-05 |

### Cost over 10000 h

| Item | USD | USD/kg H2 |
|---|---|---|
| Equipment | 2793 | 0.527 |
|   of which steel | 600 | 0.113 |
|   of which catalyst | 209 | 0.039 |
|   of which boiler | 1059 | 0.200 |
|   of which insulation | 205 | 0.039 |
|   of which chimney | 120 | 0.023 |
|   of which blower | 0 | 0.000 |
|   of which methane compressor | 0 | 0.000 |
|   of which hydrogen compressor | 0 | 0.000 |
| Feed gas | 3024 | 0.571 |
| Fuel gas | 2081 | 0.393 |
| Boiler gas | 1208 | 0.228 |
| Water | 176 | 0.033 |
| Blower electricity | 0 | 0.000 |
| Methane compression electricity | 60 | 0.011 |
| Hydrogen compression electricity | 0 | 0.000 |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 26.4 |
| Blower, available | 0.0 |
| Annulus friction | -8.7 |
| Worse air branch (flame holder, or dilution ports) | -1.0 |
| Acceleration through the flame | -5.5 |
| Turns around the cone | -6.9 |
| Chimney | -3.0 |
| **Margin** | 1.3 |

Limits crossed by the nominal design: none


## Monte Carlo, design 1

500 runs, 1 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.759 | 1.586 | 1.919 | 2.384 |
| Methane conversion (%) | 92.99 | 81.23 | 91.41 | 99.01 |
| Hydrogen (kg/day) | 12.75 | 11.24 | 12.52 | 13.26 |
| Peak tube wall temperature (°C) | 898.6 | 835.4 | 894 | 951 |
| Average creep life / design life | 292.5 | 58.65 | 339 | 2492 |
| Peak sleeve temperature (°C) | 955.1 | 903.6 | 953.4 | 1000 |
| Bed outlet temperature (°C) | 666.7 | 633.4 | 681.5 | 757.1 |
| Syngas outlet temperature (°C) | 518.8 | 499.3 | 522.1 | 551.1 |
| Process gas pressure drop (bar) | 0.4315 | 0.2028 | 0.3658 | 0.6222 |
| Flue gas exhaust temperature (°C) | 638 | 604.8 | 637.6 | 674.1 |
| Draft margin (Pa) | 1.291 | -2.078 | 1.609 | 5.358 |
| Peak carbon activity on the return pipe | 511.8 | 269.6 | 466.5 | 879.4 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 899 °C | 46% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 25% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.15 | +0.54 | +0.70 | -0.01 |
| `draft_uncertainty` | +0.04 | +0.04 | -0.10 | +0.70 |
| `natural_gas_cost_uncertainty` | +0.61 | +0.02 | +0.00 | -0.02 |
| `equipment_cost_uncertainty` | +0.58 | -0.09 | +0.05 | +0.05 |
| `flue_gas_friction_uncertainty` | -0.07 | -0.03 | +0.00 | -0.54 |
| `fitted_effectiveness_diameter` | -0.24 | +0.45 | -0.08 | +0.05 |
| `gas_absorption_coefficient` | -0.20 | +0.42 | +0.29 | +0.02 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.03 | -0.40 |
| `combustor_heat_loss_fraction` | +0.14 | -0.32 | -0.39 | +0.12 |
| `heat_loss_uncertainty` | +0.19 | -0.30 | -0.17 | -0.03 |


## Monte Carlo, design 2

500 runs, 1 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.761 | 1.582 | 1.919 | 2.36 |
| Methane conversion (%) | 90.67 | 79.45 | 89.37 | 97.51 |
| Hydrogen (kg/day) | 12.23 | 10.85 | 12.04 | 12.88 |
| Peak tube wall temperature (°C) | 894.5 | 832.9 | 889.6 | 943.2 |
| Average creep life / design life | 150 | 34.24 | 175.2 | 1173 |
| Peak sleeve temperature (°C) | 955.4 | 904.4 | 953.1 | 998.8 |
| Bed outlet temperature (°C) | 673.9 | 643.2 | 687.5 | 749.1 |
| Syngas outlet temperature (°C) | 520.8 | 501.2 | 523.1 | 551.5 |
| Process gas pressure drop (bar) | 0.4984 | 0.2333 | 0.4223 | 0.7161 |
| Flue gas exhaust temperature (°C) | 657.5 | 622.7 | 656.7 | 693.6 |
| Draft margin (Pa) | 2.284 | -1.081 | 2.529 | 6.101 |
| Peak carbon activity on the return pipe | 855.5 | 519.6 | 901.1 | 1573 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 6% |
| Tube wall above its sizing temperature, 895 °C | 45% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 12% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `draft_uncertainty` | +0.04 | +0.03 | -0.11 | +0.72 |
| `flue_gas_heat_transfer_uncertainty` | -0.17 | +0.57 | +0.68 | -0.02 |
| `natural_gas_cost_uncertainty` | +0.62 | +0.02 | +0.00 | -0.02 |
| `equipment_cost_uncertainty` | +0.56 | -0.09 | +0.05 | +0.05 |
| `flue_gas_friction_uncertainty` | -0.06 | -0.03 | +0.00 | -0.51 |
| `gas_absorption_coefficient` | -0.21 | +0.44 | +0.29 | +0.02 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.03 | -0.40 |
| `fitted_effectiveness_diameter` | -0.22 | +0.39 | -0.11 | +0.05 |
| `combustor_heat_loss_fraction` | +0.15 | -0.33 | -0.38 | +0.12 |
| `heat_loss_uncertainty` | +0.20 | -0.31 | -0.16 | -0.03 |


## Monte Carlo, design 3

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.766 | 1.594 | 1.919 | 2.363 |
| Methane conversion (%) | 93.51 | 82.56 | 92.29 | 99.42 |
| Hydrogen (kg/day) | 12.52 | 11.21 | 12.36 | 12.95 |
| Peak tube wall temperature (°C) | 891.8 | 831.2 | 888.9 | 949.2 |
| Average creep life / design life | 408.5 | 68.72 | 448.6 | 3270 |
| Peak sleeve temperature (°C) | 944.4 | 892.5 | 943 | 993.4 |
| Bed outlet temperature (°C) | 682.2 | 645.5 | 695.8 | 786.5 |
| Syngas outlet temperature (°C) | 512.2 | 492.5 | 514 | 543.1 |
| Process gas pressure drop (bar) | 0.4636 | 0.2157 | 0.3905 | 0.6642 |
| Flue gas exhaust temperature (°C) | 624.8 | 592 | 623.9 | 659.4 |
| Draft margin (Pa) | 4.681 | 1.311 | 4.901 | 8.51 |
| Peak carbon activity on the return pipe | 912.5 | 554.9 | 947.4 | 1750 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 3% |
| Tube wall above its sizing temperature, 894 °C | 43% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 1% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `draft_uncertainty` | +0.05 | +0.03 | -0.11 | +0.75 |
| `flue_gas_heat_transfer_uncertainty` | -0.13 | +0.56 | +0.70 | -0.02 |
| `natural_gas_cost_uncertainty` | +0.62 | +0.02 | +0.00 | -0.02 |
| `equipment_cost_uncertainty` | +0.60 | -0.08 | +0.04 | +0.05 |
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.00 | -0.51 |
| `gas_absorption_coefficient` | -0.20 | +0.45 | +0.35 | +0.02 |
| `combustor_heat_loss_fraction` | +0.14 | -0.34 | -0.41 | +0.11 |
| `fitted_effectiveness_diameter` | -0.19 | +0.38 | -0.05 | +0.05 |
| `cone_tip_loss_coefficient` | +0.06 | -0.03 | +0.03 | -0.36 |
| `heat_loss_uncertainty` | +0.19 | -0.35 | -0.22 | -0.02 |

