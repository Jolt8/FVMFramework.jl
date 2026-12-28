# Optimized reformer (310 stainless, hydrogen at any pressure, blower, 0.125 g/s of methane)

90 sets of standard pipes with 2000 designs each, then 8 searches of 6000 over the best 4, 172 s. Results use 400 stations.

Objectives of the independent searches: 2.316, 2.317, 2.366, 2.367, 2.403, 2.403, 2.403, 2.405.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2 10S / 2-1/2 10S / 3 10S | 436 | 3.3 | 4.9 | 0.78 | 2.3161 | 2.3180 | 95.0 | 899 |
| 2 | 2 10S / 2-1/2 10S / 3-1/2 10S | 438 | 3.3 | 11.2 | 0.78 | 2.3664 | 2.3684 | 94.2 | 899 |
| 3 | 1-1/2 10S / 2 10S / 3 10S | 494 | 3.2 | 11.3 | 0.77 | 2.4026 | 2.4050 | 92.3 | 898 |
| 4 | 2-1/2 10S / 3 10S / 4 10S | 441 | 4.9 | 9.6 | 1.10 | 2.4028 | 2.4040 | 96.8 | 899 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective well above 3 means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2 10S / 2-1/2 10S / 3 10S | 2.370 |
| 2 10S / 2-1/2 10S / 3-1/2 10S | 2.404 |
| 1-1/2 10S / 2 10S / 3 10S | 2.424 |
| 2-1/2 10S / 3 10S / 4 10S | 2.435 |
| 1-1/4 10S / 2 10S / 3 10S | 2.498 |
| 1-1/2 10S / 2-1/2 10S / 3 10S | 2.509 |
| 1-1/4 10S / 2-1/2 10S / 3 10S | 2.596 |
| 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 2.598 |
| 1 10S / 2 10S / 3 10S | 2.632 |
| 2 10S / 3 10S / 4 10S | 2.657 |
| 1-1/4 10S / 2-1/2 10S / 3-1/2 10S | 2.694 |
| 1 10S / 2-1/2 10S / 3 10S | 2.721 |
| 2-1/2 10S / 3-1/2 10S / 5 10S | 2.733 |
| 1 10S / 2-1/2 10S / 3-1/2 10S | 2.828 |
| 1-1/2 10S / 3 10S / 4 10S | 2.830 |

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 4.051 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.517 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.311 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 2.502e+05 | 3e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 36.5 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.013 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (310 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2 10S | 60.3 | 2.77 | 54.8 | 436 |
| Reformer tube | NPS 2-1/2 10S | 73.0 | 3.05 | 66.9 | 436 |
| Sleeve | NPS 3 10S | 88.9 | 3.05 | 82.8 | 436 |
| Bottom end cap, flat disc | – | 73.0 | 2.8 thick | – | – |

Grate: the bottom 3 mm of the return pipe is perforated, with holes smaller than the catalyst (0.8 mm sieve size).

Steel: 310. Pipes: return 2 10S, reformer 2-1/2 10S, sleeve 3 10S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 54.8 / 60.3 mm |
| Reformer tube inner / outer diameter | 66.9 / 73.0 mm (3.05 mm wall) |
| End cap thickness | 2.8 mm |
| Bed gap | 3.3 mm |
| Reactor length | 436 mm |
| Methane / hydrogen compressor power | 34 / 0 W |
| Flue gas gap / sleeve inner diameter | 4.9 / 82.8 mm |
| Insulation outer diameter | 229 mm |
| Catalyst mass | 0.28 kg |
| Catalyst effective / sieve diameter | 0.55 / 0.78 mm |
| Combustor tube diameter × length | 56 × 111 mm |
| Combustor and cone height | 148 mm |
| Fuel orifice diameter | 1.62 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 385 holes of 2.0 mm |
| Dilution air port area | 1034 mm² |
| Steam / fuel flow | 0.569 / 0.090 g/s |
| Primary / dilution air flow | 2.023 / 1.574 g/s |
| Inlet gauge pressure | 1.49 bar (21.6 psig) |
| Pressurized internal diameter / volume | 67 mm / 1.5 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.318 |
| Methane conversion (%) | 95.01 |
| Hydrogen (kg/day) | 4.582 |
| Peak tube wall temperature (°C) | 899.5 |
| Creep life / creep design life | 8.289e+04 |
| Peak sleeve temperature (°C) | 958.2 |
| Bed outlet temperature (°C) | 713.2 |
| Syngas outlet temperature (°C) | 561.9 |
| Syngas outlet pressure (bar) | 1.755 |
| Process gas pressure drop (bar) | 0.7463 |
| Combustor outlet temperature (°C) | 1041 |
| Flue gas exhaust temperature (°C) | 580.7 |
| Exhaust heat above 150 °C (kW) | 1.782 |
| Boiler heat needed (kW) | 1.949 |
| Heat into the reformer tube (kW) | 1.789 |
| Heat lost through the insulation (kW) | 0.3037 |
| Fuel heat reaching the reformer (%) | 39.62 |
| Draft (+ blower) available (Pa) | 254.8 |
| Flue gas pressure drop (Pa) | 127.5 |
| Draft margin (Pa) | 127.3 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 19.19 |
| Peak carbon activity on the return pipe | 1131 |
| Peak tube thermal stress (MPa) | 12.12 |
| Catalyst effectiveness (%) | 32.02 |
| Energy imbalance (%) | 2.316e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2030 | 1.063 | 45.9% |  |
|   of which combustor and burner | 600 | 0.314 | 29.6% | Fixed |
|   of which boiler, base price | 500 | 0.262 | 24.6% | Fixed |
|   of which boiler, size dependent part | 195 | 0.102 | 9.6% | Steam heat (kW) |
|   of which 310 steel, fabricated | 402 | 0.210 | 19.8% | Steel mass |
|   of which catalyst | 23 | 0.012 | 1.1% | Catalyst mass |
|   of which insulation | 61 | 0.032 | 3.0% | Insulation volume |
|   of which blower | 250 | 0.131 | 12.3% | Fixed |
| Feed gas | 1080 | 0.566 | 24.4% | Methane feed |
| Fuel gas | 780 | 0.409 | 17.6% | Fuel flow |
| Boiler gas | 421 | 0.220 | 9.5% | Steam flow |
| Water | 61 | 0.032 | 1.4% | Steam flow |
| Blower electricity | 12 | 0.006 | 0.3% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 41 | 0.022 | 0.9% | Methane feed and inlet pressure |
| **Total** | 4426 | 2.318 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 4.8 |
| Blower, available | 250.0 |
| Annulus friction | -87.2 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.8 |
| Turns around the cone | -30.5 |
| Chimney | -0.3 |
| **Margin** | 127.3 |

The blower runs at 123 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1: 2 10S / 2-1/2 10S / 3 10S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.312 | 2.061 | 2.517 | 3.216 |
| Methane conversion (%) | 95.37 | 84.23 | 93.54 | 99.38 |
| Hydrogen (kg/day) | 4.594 | 4.097 | 4.52 | 4.695 |
| Peak tube wall temperature (°C) | 900.9 | 851.6 | 897.5 | 941.2 |
| Creep life / creep design life | 7.91e+04 | 2.15e+04 | 8.851e+04 | 4.412e+05 |
| Peak sleeve temperature (°C) | 958.9 | 921.7 | 957.9 | 988.8 |
| Bed outlet temperature (°C) | 716.9 | 680.3 | 729.3 | 806.1 |
| Syngas outlet temperature (°C) | 561.9 | 539.7 | 565.5 | 598.1 |
| Process gas pressure drop (bar) | 0.7435 | 0.3381 | 0.627 | 1.086 |
| Flue gas exhaust temperature (°C) | 579.2 | 552.4 | 580.2 | 612.3 |
| Draft margin (Pa) | 127.2 | 113.6 | 134.6 | 156.9 |
| Peak carbon activity on the return pipe | 1062 | 610.3 | 1028 | 1869 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 46% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.04 | -0.01 | -0.91 |
| `equipment_cost_uncertainty` | +0.80 | -0.08 | +0.05 | +0.07 |
| `flue_gas_heat_transfer_uncertainty` | -0.08 | +0.53 | +0.74 | +0.11 |
| `combustor_heat_loss_fraction` | +0.12 | -0.35 | -0.51 | +0.11 |
| `fitted_effectiveness_diameter` | -0.23 | +0.50 | -0.05 | +0.06 |
| `natural_gas_cost_uncertainty` | +0.39 | +0.03 | +0.01 | +0.01 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.15 | +0.29 | +0.06 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.05 | -0.28 |
| `gas_absorption_coefficient` | -0.12 | +0.23 | +0.15 | +0.01 |
| `heat_loss_uncertainty` | +0.12 | -0.23 | -0.14 | -0.00 |


## Monte Carlo, design 2: 2 10S / 2-1/2 10S / 3-1/2 10S

500 runs, 2 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.362 | 2.098 | 2.576 | 3.308 |
| Methane conversion (%) | 94.57 | 82.66 | 92.66 | 99.52 |
| Hydrogen (kg/day) | 4.562 | 4.027 | 4.478 | 4.69 |
| Peak tube wall temperature (°C) | 900.5 | 838.2 | 897.4 | 959.5 |
| Creep life / creep design life | 8.234e+04 | 1.255e+04 | 9.147e+04 | 7.459e+05 |
| Peak sleeve temperature (°C) | 972.8 | 923.1 | 971.9 | 1020 |
| Bed outlet temperature (°C) | 711.1 | 672.5 | 726.3 | 816.7 |
| Syngas outlet temperature (°C) | 557.6 | 535.4 | 561.4 | 595.2 |
| Process gas pressure drop (bar) | 0.7443 | 0.3388 | 0.6306 | 1.089 |
| Flue gas exhaust temperature (°C) | 666.2 | 633.5 | 666.9 | 702.8 |
| Draft margin (Pa) | 236.1 | 234.4 | 236.6 | 238.8 |
| Peak carbon activity on the return pipe | 1113 | 605.9 | 1013 | 1800 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 48% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 1% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `equipment_cost_uncertainty` | +0.80 | -0.08 | +0.05 | +0.04 |
| `flue_gas_heat_transfer_uncertainty` | -0.13 | +0.62 | +0.77 | +0.08 |
| `flue_gas_friction_uncertainty` | -0.08 | -0.03 | -0.00 | -0.71 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.04 | -0.51 |
| `fitted_effectiveness_diameter` | -0.23 | +0.44 | -0.08 | +0.06 |
| `combustor_heat_loss_fraction` | +0.12 | -0.32 | -0.40 | +0.15 |
| `natural_gas_cost_uncertainty` | +0.38 | +0.03 | +0.00 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | -0.00 | -0.32 |
| `gas_absorption_coefficient` | -0.15 | +0.31 | +0.23 | +0.04 |
| `draft_uncertainty` | +0.04 | +0.04 | -0.10 | +0.27 |


## Monte Carlo, design 3: 1-1/2 10S / 2 10S / 3 10S

500 runs, 2 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.398 | 2.127 | 2.611 | 3.348 |
| Methane conversion (%) | 92.72 | 80.68 | 90.89 | 98.63 |
| Hydrogen (kg/day) | 4.437 | 3.917 | 4.349 | 4.616 |
| Peak tube wall temperature (°C) | 899.6 | 839.8 | 896.8 | 954.2 |
| Creep life / creep design life | 3.958e+04 | 7125 | 4.354e+04 | 3.155e+05 |
| Peak sleeve temperature (°C) | 975.6 | 927.6 | 974.4 | 1019 |
| Bed outlet temperature (°C) | 715.7 | 680.1 | 728.9 | 801.6 |
| Syngas outlet temperature (°C) | 564.5 | 543 | 568.3 | 599.5 |
| Process gas pressure drop (bar) | 0.8944 | 0.4076 | 0.7557 | 1.299 |
| Flue gas exhaust temperature (°C) | 684.4 | 651.6 | 685.1 | 721.4 |
| Draft margin (Pa) | 229 | 226.7 | 229.8 | 232.7 |
| Peak carbon activity on the return pipe | 1462 | 927.6 | 1533 | 2629 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 900 °C | 47% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `equipment_cost_uncertainty` | +0.78 | -0.07 | +0.06 | +0.04 |
| `flue_gas_heat_transfer_uncertainty` | -0.16 | +0.64 | +0.76 | +0.09 |
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | +0.00 | -0.71 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.51 |
| `fitted_effectiveness_diameter` | -0.23 | +0.41 | -0.11 | +0.05 |
| `combustor_heat_loss_fraction` | +0.13 | -0.33 | -0.39 | +0.15 |
| `natural_gas_cost_uncertainty` | +0.39 | +0.02 | +0.00 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | -0.00 | -0.34 |
| `gas_absorption_coefficient` | -0.15 | +0.30 | +0.20 | +0.04 |
| `heat_loss_uncertainty` | +0.15 | -0.27 | -0.17 | -0.03 |

