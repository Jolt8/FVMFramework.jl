# Optimized reformer (304 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

38 sets of standard pipes with 2000 designs each, then 12 searches of 6000 over the best 6, 140 s. Results use 400 stations.

Objectives of the independent searches: 2.175, 2.179, 2.195, 2.195, 2.206, 2.208, 2.222, 2.222, 2.379, 2.380, 2.394, 2.394.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2-1/2 5S / 3 5S / 4 5S | 927 | 5.8 | 10.6 | 1.39 | 2.1753 | 2.1776 | 92.8 | 799 |
| 2 | 2-1/2 10S / 3 5S / 4 5S | 922 | 5.8 | 10.6 | 1.38 | 2.1950 | 2.1973 | 92.2 | 800 |
| 3 | 2-1/2 5S / 3 10S / 4 5S | 767 | 4.9 | 10.6 | 1.16 | 2.2064 | 2.2090 | 89.4 | 799 |
| 4 | 2-1/2 10S / 3 10S / 4 5S | 771 | 4.9 | 10.6 | 1.16 | 2.2218 | 2.2244 | 89.6 | 799 |
| 5 | 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 1343 | 9.3 | 11.3 | 2.03 | 2.3795 | 2.3817 | 93.5 | 800 |
| 6 | 2 5S / 3 10S / 4 5S | 1290 | 11.3 | 10.6 | 1.50 | 2.3943 | 2.3963 | 94.4 | 800 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective far above the others means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2-1/2 10S / 3 5S / 4 5S | 2.222 |
| 2-1/2 5S / 3 5S / 4 5S | 2.234 |
| 2-1/2 5S / 3 10S / 4 5S | 2.251 |
| 2-1/2 10S / 3 10S / 4 5S | 2.286 |
| 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 2.390 |
| 2 5S / 3 10S / 4 5S | 2.397 |
| 1-1/2 10S / 2-1/2 5S / 3-1/2 10S | 2.398 |
| 2 5S / 3 5S / 4 5S | 2.407 |
| 2 10S / 3 10S / 4 5S | 2.421 |
| 2 10S / 3 5S / 4 5S | 2.431 |
| 1-1/2 10S / 3 5S / 4 5S | 2.601 |
| 1-1/2 10S / 3 10S / 4 5S | 2.608 |
| 2 10S / 2-1/2 5S / 3-1/2 10S | 7.117 |
| 2 5S / 2-1/2 5S / 3-1/2 10S | 8.802 |
| 1-1/2 10S / 2 5S / 3 5S | 21.685 |
| 1-1/2 10S / 2 5S / 3 10S | 24.493 |
| 2 10S / 2-1/2 10S / 3-1/2 10S | 31.388 |
| 2 5S / 2-1/2 10S / 3-1/2 10S | 65.561 |
| 1-1/2 10S / 2 10S / 3 5S | 500.000 |
| 1-1/2 10S / 2 10S / 3 10S | 500.000 |
| 1-1/2 10S / 2-1/2 5S / 4 10S | 1094.026 |
| 1-1/2 10S / 2-1/2 10S / 4 10S | 1094.026 |
| 2 10S / 2-1/2 5S / 4 10S | 1094.026 |
| 2 10S / 2-1/2 10S / 4 10S | 1094.026 |
| 2 5S / 2-1/2 5S / 4 10S | 1094.026 |
| 2 5S / 2-1/2 10S / 4 10S | 1094.026 |
| 1-1/2 10S / 2-1/2 5S / 4 5S | 1128.671 |
| 1-1/2 10S / 2-1/2 10S / 4 5S | 1128.671 |
| 2 10S / 2-1/2 5S / 4 5S | 1128.671 |
| 2 10S / 2-1/2 10S / 4 5S | 1128.671 |
| 2 5S / 2-1/2 5S / 4 5S | 1128.671 |
| 2 5S / 2-1/2 10S / 4 5S | 1128.671 |
| 1-1/2 10S / 2 10S / 3-1/2 10S | 1228.111 |
| 1-1/2 10S / 2 5S / 3-1/2 10S | 1228.111 |
| 1-1/2 10S / 2 10S / 4 10S | 1489.877 |
| 1-1/2 10S / 2 5S / 4 10S | 1489.877 |
| 1-1/2 10S / 2 10S / 4 5S | 1527.283 |
| 1-1/2 10S / 2 5S / 4 5S | 1527.283 |

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 4.354 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.889 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.585 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 1.665e+05 | 2e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 121.7 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.008 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 927 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 927 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 927 |
| Bottom end cap, flat disc | – | 88.9 | 2.7 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 304. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.7 mm |
| Bed gap | 5.8 mm |
| Reactor length | 927 mm |
| Methane / hydrogen compressor power | 26 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.33 kg |
| Catalyst effective / sieve diameter | 0.97 / 1.39 mm |
| Combustor tube diameter × length | 69 × 138 mm |
| Combustor and cone height | 183 mm |
| Fuel orifice diameter | 2.02 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 596 holes of 2.0 mm |
| Dilution air port area | 2033 mm² |
| Steam / fuel flow | 0.856 / 0.140 g/s |
| Primary / dilution air flow | 3.132 / 3.096 g/s |
| Inlet gauge pressure | 0.65 bar (9.5 psig) |
| Pressurized internal diameter / volume | 85 mm / 5.2 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.178 |
| Methane conversion (%) | 92.82 |
| Hydrogen (kg/day) | 6.41 |
| Peak tube wall temperature (°C) | 799.4 |
| Creep life / creep design life | 1.915e+06 |
| Peak sleeve temperature (°C) | 842.8 |
| Bed outlet temperature (°C) | 653.8 |
| Syngas outlet temperature (°C) | 505.2 |
| Syngas outlet pressure (bar) | 1.165 |
| Process gas pressure drop (bar) | 0.5001 |
| Combustor outlet temperature (°C) | 949.1 |
| Flue gas exhaust temperature (°C) | 566.9 |
| Exhaust heat above 150 °C (kW) | 2.956 |
| Boiler heat needed (kW) | 2.932 |
| Heat into the reformer tube (kW) | 2.276 |
| Heat lost through the insulation (kW) | 0.6781 |
| Fuel heat reaching the reformer (%) | 32.56 |
| Draft (+ blower) available (Pa) | 258.9 |
| Flue gas pressure drop (Pa) | 47.04 |
| Draft margin (Pa) | 211.9 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.06 |
| Peak carbon activity on the return pipe | 411.3 |
| Peak tube thermal stress (MPa) | 4.529 |
| Catalyst effectiveness (%) | 19.16 |
| Energy imbalance (%) | -2.746e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2327 | 0.871 | 40.0% |  |
|   of which combustor and burner | 600 | 0.225 | 25.8% | Fixed |
|   of which boiler, base price | 500 | 0.187 | 21.5% | Fixed |
|   of which boiler, size dependent part | 293 | 0.110 | 12.6% | Steam heat (kW) |
|   of which 304 steel, fabricated | 427 | 0.160 | 18.4% | Steel mass |
|   of which catalyst | 106 | 0.040 | 4.6% | Catalyst mass |
|   of which insulation | 150 | 0.056 | 6.5% | Insulation volume |
|   of which blower | 250 | 0.094 | 10.7% | Fixed |
| Feed gas | 1512 | 0.566 | 26.0% | Methane feed |
| Fuel gas | 1208 | 0.452 | 20.8% | Fuel flow |
| Boiler gas | 633 | 0.237 | 10.9% | Steam flow |
| Water | 92 | 0.035 | 1.6% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 32 | 0.012 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5816 | 2.178 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 8.9 |
| Blower, available | 250.0 |
| Annulus friction | -23.1 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.7 |
| Turns around the cone | -12.8 |
| Chimney | -0.8 |
| **Margin** | 211.9 |

The blower runs at 38 Pa and draws 10 W.

Limits crossed by the nominal design: pressure_drop


## Monte Carlo, design 1: 2-1/2 5S / 3 5S / 4 5S

500 runs, 5 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.171 | 1.945 | 2.373 | 3.031 |
| Methane conversion (%) | 93.22 | 80.62 | 91.28 | 98.89 |
| Hydrogen (kg/day) | 6.43 | 5.628 | 6.3 | 6.669 |
| Peak tube wall temperature (°C) | 800.5 | 755.6 | 797.6 | 840.5 |
| Creep life / creep design life | 1.802e+06 | 2.275e+05 | 2.105e+06 | 2.217e+07 |
| Peak sleeve temperature (°C) | 843.4 | 806.8 | 842.1 | 875.4 |
| Bed outlet temperature (°C) | 656.4 | 624.4 | 665.3 | 731.5 |
| Syngas outlet temperature (°C) | 504.9 | 484.5 | 506.4 | 534.3 |
| Process gas pressure drop (bar) | 0.4982 | 0.2275 | 0.4176 | 0.7187 |
| Flue gas exhaust temperature (°C) | 565.7 | 540.7 | 565.4 | 594.8 |
| Draft margin (Pa) | 211.9 | 207.5 | 213.7 | 219.9 |
| Peak carbon activity on the return pipe | 392.6 | 244.1 | 404.7 | 727 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 800 °C | 46% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 10% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.00 | -0.82 |
| `flue_gas_heat_transfer_uncertainty` | -0.14 | +0.56 | +0.75 | +0.09 |
| `equipment_cost_uncertainty` | +0.72 | -0.08 | +0.05 | +0.05 |
| `fitted_effectiveness_diameter` | -0.26 | +0.48 | -0.05 | +0.06 |
| `combustor_heat_loss_fraction` | +0.14 | -0.33 | -0.47 | +0.13 |
| `natural_gas_cost_uncertainty` | +0.46 | +0.02 | +0.01 | -0.01 |
| `cone_tip_loss_coefficient` | +0.06 | -0.02 | +0.04 | -0.42 |
| `heat_loss_uncertainty` | +0.17 | -0.32 | -0.22 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | +0.00 | -0.26 |
| `gas_absorption_coefficient` | -0.15 | +0.26 | +0.18 | +0.03 |


## Monte Carlo, design 2: 2-1/2 10S / 3 5S / 4 5S

500 runs, 5 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.19 | 1.96 | 2.391 | 3.066 |
| Methane conversion (%) | 92.58 | 79.99 | 90.6 | 98.54 |
| Hydrogen (kg/day) | 6.391 | 5.587 | 6.259 | 6.654 |
| Peak tube wall temperature (°C) | 800.7 | 755.5 | 797.1 | 838.8 |
| Creep life / creep design life | 1.845e+06 | 2.562e+05 | 2.236e+06 | 2.321e+07 |
| Peak sleeve temperature (°C) | 844.5 | 807.5 | 843 | 875.9 |
| Bed outlet temperature (°C) | 653.1 | 622.8 | 662.3 | 721.7 |
| Syngas outlet temperature (°C) | 505.8 | 485.6 | 507.5 | 535.2 |
| Process gas pressure drop (bar) | 0.4957 | 0.2266 | 0.4152 | 0.7125 |
| Flue gas exhaust temperature (°C) | 563 | 537.5 | 562.9 | 592.2 |
| Draft margin (Pa) | 212.9 | 208.8 | 214.7 | 220.8 |
| Peak carbon activity on the return pipe | 398.9 | 240.7 | 399.6 | 711.4 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 5% |
| Tube wall above its sizing temperature, 800 °C | 46% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 10% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.00 | -0.82 |
| `flue_gas_heat_transfer_uncertainty` | -0.15 | +0.56 | +0.74 | +0.09 |
| `equipment_cost_uncertainty` | +0.72 | -0.08 | +0.06 | +0.05 |
| `fitted_effectiveness_diameter` | -0.26 | +0.48 | -0.06 | +0.06 |
| `combustor_heat_loss_fraction` | +0.14 | -0.33 | -0.47 | +0.13 |
| `natural_gas_cost_uncertainty` | +0.45 | +0.02 | +0.01 | -0.01 |
| `cone_tip_loss_coefficient` | +0.06 | -0.02 | +0.04 | -0.42 |
| `heat_loss_uncertainty` | +0.18 | -0.32 | -0.21 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | +0.01 | -0.26 |
| `gas_absorption_coefficient` | -0.15 | +0.26 | +0.17 | +0.03 |


## Monte Carlo, design 3: 2-1/2 5S / 3 10S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.201 | 1.958 | 2.403 | 3.077 |
| Methane conversion (%) | 89.85 | 77.43 | 87.85 | 96.69 |
| Hydrogen (kg/day) | 6.197 | 5.402 | 6.057 | 6.539 |
| Peak tube wall temperature (°C) | 800 | 754.7 | 796.1 | 835.4 |
| Creep life / creep design life | 3.055e+06 | 4.762e+05 | 3.775e+06 | 3.958e+07 |
| Peak sleeve temperature (°C) | 849.5 | 812.1 | 848.3 | 879.5 |
| Bed outlet temperature (°C) | 652.8 | 625.7 | 662.3 | 713.5 |
| Syngas outlet temperature (°C) | 511.1 | 491.1 | 513 | 541.4 |
| Process gas pressure drop (bar) | 0.5824 | 0.2658 | 0.4891 | 0.8438 |
| Flue gas exhaust temperature (°C) | 592.8 | 566.1 | 592.9 | 622.4 |
| Draft margin (Pa) | 215.4 | 211.5 | 216.9 | 222.3 |
| Peak carbon activity on the return pipe | 494.4 | 287.7 | 477.3 | 819.5 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 9% |
| Tube wall above its sizing temperature, 800 °C | 45% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 15% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.04 | -0.00 | -0.78 |
| `flue_gas_heat_transfer_uncertainty` | -0.18 | +0.59 | +0.74 | +0.09 |
| `equipment_cost_uncertainty` | +0.70 | -0.08 | +0.07 | +0.05 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.05 | -0.47 |
| `fitted_effectiveness_diameter` | -0.27 | +0.46 | -0.11 | +0.06 |
| `natural_gas_cost_uncertainty` | +0.46 | +0.02 | +0.01 | -0.01 |
| `combustor_heat_loss_fraction` | +0.16 | -0.34 | -0.44 | +0.14 |
| `heat_loss_uncertainty` | +0.18 | -0.29 | -0.17 | -0.03 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.03 | +0.00 | -0.29 |
| `gas_absorption_coefficient` | -0.16 | +0.26 | +0.16 | +0.03 |

