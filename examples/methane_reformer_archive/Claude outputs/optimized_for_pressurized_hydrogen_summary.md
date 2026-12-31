# Optimized reformer (hydrogen delivered at 20.0 bar)

8 searches of 6000 designs over the full ranges, then 8 of 3000 around the best one, 100 s. Results use 400 stations.

Objectives of the independent full range searches: 2.888, 2.896, 2.902, 2.905, 2.955, 2.989, 2.991, 3.231.

## Refined searches

| Search | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|
| 1 | 2.8613 | 2.8675 | 86.8 | 884 |
| 2 | 2.8635 | 2.8697 | 85.0 | 891 |
| 3 | 2.8818 | 2.8880 | 85.1 | 886 |
| 4 | 2.8836 | 2.8898 | 88.9 | 898 |
| 5 | 2.9041 | 2.9099 | 85.2 | 872 |
| 6 | 2.9157 | 2.9220 | 83.7 | 885 |
| 7 | 2.9187 | 2.9242 | 86.1 | 893 |
| 8 | 2.9235 | 2.9309 | 84.9 | 865 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `guessed_flue_gas_max_wall_temperature` | 1023 | 1168 | 1173 | K | **at its bound** |
| `steam_to_carbon_ratio` | 2.5 | 5.949 | 6 | – | **at its bound** |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.274 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.121 | 3 | – |  |
| `combustor_section_inlet_mass_flux` | 0.3 | 1.364 | 3 | kg/(m²·s) |  |
| `reformer_inlet_pressure` | 1.5e+05 | 2.098e+06 | 3e+06 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 52.6 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.311 | 30 | – |  |
| `reformer_section_inlet_superficial_mass_flux` | 0.2 | 2.934 | 3 | kg/(m²·s) |  |
| `syngas_return_section_inlet_mass_flux` | 0.3 | 0.5162 | 30 | kg/(m²·s) |  |

## Best design

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 81.4 / 83.4 mm |
| Reformer tube inner / outer diameter | 90.1 / 105.3 mm (7.58 mm wall) |
| End cap thickness | 19.6 mm |
| Bed gap | 3.4 mm |
| Reactor length | 1265 mm |
| Methane / hydrogen compressor power | 322 / 0 W |
| Flue gas gap / sleeve inner diameter | 16.9 / 139.1 mm |
| Insulation outer diameter | 282 mm |
| Catalyst mass | 1.15 kg |
| Catalyst effective / sieve diameter | 0.53 / 0.76 mm |
| Combustor tube diameter × length | 91 × 182 mm |
| Combustor and cone height | 234 mm |
| Fuel orifice / mixing tube diameter | 2.62 / 43.6 mm |
| Flame holder | 1031 holes of 2.0 mm |
| Dilution air port area | 3575 mm² |
| Steam / fuel flow | 2.338 / 0.235 g/s |
| Primary / dilution air flow | 5.273 / 3.330 g/s |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.867 |
| Methane conversion (%) | 86.81 |
| Hydrogen (kg/day) | 11.95 |
| Peak tube wall temperature (°C) | 884.4 |
| Average creep life / design life | 3.003 |
| Peak sleeve temperature (°C) | 935.6 |
| Bed outlet temperature (°C) | 787 |
| Syngas outlet temperature (°C) | 481.2 |
| Syngas outlet pressure (bar) | 20.02 |
| Process gas pressure drop (bar) | 0.9619 |
| Combustor outlet temperature (°C) | 1117 |
| Flue gas exhaust temperature (°C) | 636.5 |
| Exhaust heat above 150 °C (kW) | 4.878 |
| Boiler heat needed (kW) | 8.013 |
| Heat into the reformer tube (kW) | 4.144 |
| Heat lost through the insulation (kW) | 1.177 |
| Fuel heat reaching the reformer (%) | 35.2 |
| Draft available (Pa) | 27.92 |
| Draft required (Pa) | 27.69 |
| Draft margin (Pa) | 0.2291 |
| Flame holder hole velocity / flame speed | 5.84 |
| Combustor tube residence time (ms) | 33.1 |
| Peak carbon activity on the return pipe | 2320 |
| Peak tube thermal stress (MPa) | 19.75 |
| Catalyst effectiveness (%) | 32.86 |
| Energy imbalance (%) | -1.194e-05 |

### Cost over 10000 h

| Item | USD | USD/kg H2 |
|---|---|---|
| Equipment | 6853 | 1.376 |
|   of which steel | 1583 | 0.318 |
|   of which catalyst | 92 | 0.018 |
|   of which boiler | 1301 | 0.261 |
|   of which insulation | 236 | 0.047 |
|   of which methane compressor | 3041 | 0.611 |
|   of which hydrogen compressor | 0 | 0.000 |
| Feed gas | 3024 | 0.607 |
| Fuel gas | 2034 | 0.408 |
| Boiler gas | 1730 | 0.347 |
| Water | 253 | 0.051 |
| Methane compression electricity | 387 | 0.078 |
| Hydrogen compression electricity | 0 | 0.000 |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 27.9 |
| Annulus friction | -10.4 |
| Worse air branch (flame holder minus mixing tube rise, or dilution ports) | -1.0 |
| Acceleration through the flame | -5.9 |
| Turns around the cone | -7.3 |
| Chimney | -3.1 |
| **Margin** | 0.2 |

Limits crossed by the nominal design: none


## Monte Carlo, design 1

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.849 | 2.534 | 3.161 | 3.904 |
| Methane conversion (%) | 87.52 | 76.54 | 85.65 | 93.63 |
| Hydrogen (kg/day) | 12.03 | 10.68 | 11.79 | 12.69 |
| Peak tube wall temperature (°C) | 887.3 | 842.4 | 887.8 | 930.9 |
| Average creep life / design life | 2.765 | 0.8388 | 2.722 | 10.4 |
| Peak sleeve temperature (°C) | 937.5 | 896.5 | 938.4 | 976.3 |
| Bed outlet temperature (°C) | 791.4 | 753.5 | 796.6 | 847.6 |
| Syngas outlet temperature (°C) | 479.5 | 471.1 | 482 | 497.7 |
| Process gas pressure drop (bar) | 0.9596 | 0.4776 | 0.8252 | 1.303 |
| Flue gas exhaust temperature (°C) | 634.4 | 606.2 | 635.1 | 667.6 |
| Draft margin (Pa) | 0.2168 | -3.434 | 0.6179 | 4.697 |
| Peak carbon activity on the return pipe | 2173 | 1065 | 1935 | 3451 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 12% |
| Tube wall above its sizing temperature, 895 °C | 40% |
| Average creep life shorter than the design life | 9% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 40% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.11 | +0.62 | +0.75 | -0.01 |
| `draft_uncertainty` | +0.03 | +0.02 | -0.09 | +0.67 |
| `compressor_cost_uncertainty` | +0.61 | +0.05 | +0.14 | -0.03 |
| `flue_gas_friction_uncertainty` | -0.06 | -0.02 | -0.00 | -0.59 |
| `equipment_cost_uncertainty` | +0.53 | -0.08 | +0.05 | +0.06 |
| `combustor_heat_loss_fraction` | +0.14 | -0.39 | -0.44 | +0.11 |
| `cone_tip_loss_coefficient` | +0.04 | -0.01 | +0.02 | -0.38 |
| `heat_loss_uncertainty` | +0.16 | -0.38 | -0.29 | -0.02 |
| `fitted_effectiveness_diameter` | -0.21 | +0.36 | -0.14 | +0.06 |
| `natural_gas_cost_uncertainty` | +0.34 | +0.01 | -0.00 | -0.01 |


## Monte Carlo, design 2

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.851 | 2.521 | 3.133 | 3.848 |
| Methane conversion (%) | 85.72 | 74.81 | 84.28 | 92.06 |
| Hydrogen (kg/day) | 11.67 | 10.35 | 11.48 | 12.34 |
| Peak tube wall temperature (°C) | 893.2 | 847 | 893.6 | 937.1 |
| Average creep life / design life | 2.342 | 0.7137 | 2.313 | 9.027 |
| Peak sleeve temperature (°C) | 943.1 | 902 | 944 | 982.4 |
| Bed outlet temperature (°C) | 796.2 | 758.5 | 802.4 | 851.9 |
| Syngas outlet temperature (°C) | 483.2 | 474.4 | 485.7 | 501.3 |
| Process gas pressure drop (bar) | 0.8184 | 0.4058 | 0.7043 | 1.11 |
| Flue gas exhaust temperature (°C) | 673.5 | 642 | 672.9 | 708.3 |
| Draft margin (Pa) | 7.805 | 4.392 | 7.872 | 10.91 |
| Peak carbon activity on the return pipe | 3329 | 1644 | 3028 | 5523 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 22% |
| Tube wall above its sizing temperature, 895 °C | 49% |
| Average creep life shorter than the design life | 14% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `draft_uncertainty` | +0.04 | +0.01 | -0.09 | +0.81 |
| `flue_gas_heat_transfer_uncertainty` | -0.12 | +0.61 | +0.72 | -0.04 |
| `compressor_cost_uncertainty` | +0.61 | +0.06 | +0.14 | -0.02 |
| `equipment_cost_uncertainty` | +0.52 | -0.07 | +0.04 | +0.05 |
| `flue_gas_friction_uncertainty` | -0.06 | -0.03 | -0.00 | -0.44 |
| `combustor_heat_loss_fraction` | +0.15 | -0.39 | -0.43 | +0.10 |
| `gas_absorption_coefficient` | -0.18 | +0.43 | +0.39 | +0.01 |
| `heat_loss_uncertainty` | +0.17 | -0.38 | -0.28 | -0.02 |
| `natural_gas_cost_uncertainty` | +0.36 | +0.02 | -0.00 | -0.01 |
| `cone_tip_loss_coefficient` | +0.04 | -0.02 | +0.01 | -0.35 |


## Monte Carlo, design 3

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.869 | 2.507 | 3.144 | 3.87 |
| Methane conversion (%) | 85.78 | 74.62 | 84.12 | 92.09 |
| Hydrogen (kg/day) | 11.83 | 10.43 | 11.61 | 12.52 |
| Peak tube wall temperature (°C) | 888 | 842.1 | 888.4 | 932.1 |
| Average creep life / design life | 2.336 | 0.7047 | 2.305 | 8.971 |
| Peak sleeve temperature (°C) | 939.4 | 898.4 | 940.2 | 977.5 |
| Bed outlet temperature (°C) | 782.3 | 745.2 | 788.2 | 837.6 |
| Syngas outlet temperature (°C) | 487.4 | 478.3 | 489.9 | 506 |
| Process gas pressure drop (bar) | 0.8212 | 0.4087 | 0.7068 | 1.114 |
| Flue gas exhaust temperature (°C) | 658.8 | 628.7 | 658.7 | 692.7 |
| Draft margin (Pa) | 4.469 | 0.9317 | 4.662 | 8.337 |
| Peak carbon activity on the return pipe | 1717 | 825.7 | 1551 | 2873 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 23% |
| Tube wall above its sizing temperature, 889 °C | 49% |
| Average creep life shorter than the design life | 14% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 3% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `draft_uncertainty` | +0.04 | +0.02 | -0.10 | +0.75 |
| `flue_gas_heat_transfer_uncertainty` | -0.12 | +0.60 | +0.72 | -0.03 |
| `compressor_cost_uncertainty` | +0.59 | +0.05 | +0.14 | -0.02 |
| `equipment_cost_uncertainty` | +0.53 | -0.08 | +0.04 | +0.05 |
| `flue_gas_friction_uncertainty` | -0.05 | -0.03 | -0.00 | -0.50 |
| `combustor_heat_loss_fraction` | +0.15 | -0.38 | -0.43 | +0.11 |
| `gas_absorption_coefficient` | -0.17 | +0.40 | +0.35 | +0.02 |
| `heat_loss_uncertainty` | +0.19 | -0.38 | -0.28 | -0.02 |
| `cone_tip_loss_coefficient` | +0.04 | -0.01 | +0.01 | -0.38 |
| `natural_gas_cost_uncertainty` | +0.37 | +0.02 | -0.00 | -0.01 |

