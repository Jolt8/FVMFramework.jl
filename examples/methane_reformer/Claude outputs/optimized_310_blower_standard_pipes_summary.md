# Optimized reformer (310 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

38 sets of standard pipes with 2000 designs each, then 12 searches of 6000 over the best 6, 188 s. Results use 400 stations.

Objectives of the independent searches: 2.107, 2.107, 2.115, 2.116, 2.131, 2.132, 2.136, 2.138, 2.175, 2.176, 2.201, 2.204.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2-1/2 5S / 3 5S / 4 5S | 670 | 5.8 | 10.6 | 1.38 | 2.1067 | 2.1082 | 95.8 | 899 |
| 2 | 2-1/2 5S / 3 10S / 4 5S | 587 | 4.9 | 10.6 | 1.17 | 2.1152 | 2.1168 | 94.5 | 899 |
| 3 | 2-1/2 10S / 3 5S / 4 5S | 676 | 5.8 | 10.6 | 1.38 | 2.1313 | 2.1327 | 96.3 | 900 |
| 4 | 2-1/2 10S / 3 10S / 4 5S | 584 | 4.9 | 10.6 | 1.15 | 2.1363 | 2.1380 | 94.6 | 899 |
| 5 | 2 5S / 2-1/2 5S / 3-1/2 10S | 545 | 4.2 | 11.3 | 1.01 | 2.1746 | 2.1769 | 88.1 | 900 |
| 6 | 2 10S / 2-1/2 5S / 3-1/2 10S | 551 | 4.2 | 11.2 | 1.01 | 2.2008 | 2.2032 | 89.0 | 899 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective far above the others means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2-1/2 5S / 3 5S / 4 5S | 2.139 |
| 2-1/2 5S / 3 10S / 4 5S | 2.151 |
| 2-1/2 10S / 3 10S / 4 5S | 2.165 |
| 2-1/2 10S / 3 5S / 4 5S | 2.170 |
| 2 5S / 2-1/2 5S / 3-1/2 10S | 2.223 |
| 2 10S / 2-1/2 5S / 3-1/2 10S | 2.236 |
| 2 5S / 3 5S / 4 5S | 2.324 |
| 2 5S / 3 10S / 4 5S | 2.342 |
| 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 2.345 |
| 1-1/2 10S / 2-1/2 5S / 3-1/2 10S | 2.355 |
| 2 10S / 3 5S / 4 5S | 2.363 |
| 2 10S / 3 10S / 4 5S | 2.365 |
| 1-1/2 10S / 3 5S / 4 5S | 2.501 |
| 1-1/2 10S / 3 10S / 4 5S | 2.528 |
| 1-1/2 10S / 2 5S / 3 5S | 13.382 |
| 1-1/2 10S / 2 5S / 3 10S | 15.280 |
| 2 10S / 2-1/2 10S / 3-1/2 10S | 17.168 |
| 2 5S / 2-1/2 10S / 3-1/2 10S | 66.469 |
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
| `steam_to_carbon_ratio` | 2.5 | 4.241 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.598 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.179 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 1.507e+05 | 2e+05 | Pa | **at its bound** |
| `catalyst_mass_per_molar_methane_feed` | 20 | 87.9 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.06 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (310 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 670 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 670 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 670 |
| Bottom end cap, flat disc | – | 88.9 | 2.2 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 310. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.2 mm |
| Bed gap | 5.8 mm |
| Reactor length | 670 mm |
| Methane / hydrogen compressor power | 21 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 0.96 kg |
| Catalyst effective / sieve diameter | 0.96 / 1.38 mm |
| Combustor tube diameter × length | 66 × 133 mm |
| Combustor and cone height | 177 mm |
| Fuel orifice diameter | 1.94 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 551 holes of 2.0 mm |
| Dilution air port area | 1286 mm² |
| Steam / fuel flow | 0.833 / 0.129 g/s |
| Primary / dilution air flow | 2.898 / 1.959 g/s |
| Inlet gauge pressure | 0.49 bar (7.2 psig) |
| Pressurized internal diameter / volume | 85 mm / 3.8 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.108 |
| Methane conversion (%) | 95.79 |
| Hydrogen (kg/day) | 6.541 |
| Peak tube wall temperature (°C) | 899.3 |
| Creep life / creep design life | 3.758e+05 |
| Peak sleeve temperature (°C) | 952.5 |
| Bed outlet temperature (°C) | 683.7 |
| Syngas outlet temperature (°C) | 539.5 |
| Syngas outlet pressure (bar) | 1.114 |
| Process gas pressure drop (bar) | 0.3929 |
| Combustor outlet temperature (°C) | 1093 |
| Flue gas exhaust temperature (°C) | 613.3 |
| Exhaust heat above 150 °C (kW) | 2.609 |
| Boiler heat needed (kW) | 2.856 |
| Heat into the reformer tube (kW) | 2.45 |
| Heat lost through the insulation (kW) | 0.529 |
| Fuel heat reaching the reformer (%) | 37.87 |
| Draft (+ blower) available (Pa) | 257.1 |
| Flue gas pressure drop (Pa) | 33.42 |
| Draft margin (Pa) | 223.6 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.38 |
| Peak carbon activity on the return pipe | 533.4 |
| Peak tube thermal stress (MPa) | 6.324 |
| Catalyst effectiveness (%) | 19.32 |
| Energy imbalance (%) | 4.433e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2372 | 0.870 | 41.3% |  |
|   of which combustor and burner | 600 | 0.220 | 25.3% | Fixed |
|   of which boiler, base price | 500 | 0.183 | 21.1% | Fixed |
|   of which boiler, size dependent part | 286 | 0.105 | 12.0% | Steam heat (kW) |
|   of which 310 steel, fabricated | 551 | 0.202 | 23.2% | Steel mass |
|   of which catalyst | 77 | 0.028 | 3.2% | Catalyst mass |
|   of which insulation | 109 | 0.040 | 4.6% | Insulation volume |
|   of which blower | 250 | 0.092 | 10.5% | Fixed |
| Feed gas | 1512 | 0.555 | 26.3% | Methane feed |
| Fuel gas | 1118 | 0.410 | 19.4% | Fuel flow |
| Boiler gas | 617 | 0.226 | 10.7% | Steam flow |
| Water | 90 | 0.033 | 1.6% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 25 | 0.009 | 0.4% | Methane feed and inlet pressure |
| **Total** | 5746 | 2.108 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 7.1 |
| Blower, available | 250.0 |
| Annulus friction | -14.9 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.4 |
| Turns around the cone | -8.9 |
| Chimney | -0.5 |
| **Margin** | 223.6 |

The blower runs at 26 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1: 2-1/2 5S / 3 5S / 4 5S

500 runs, 1 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.104 | 1.882 | 2.291 | 2.912 |
| Methane conversion (%) | 96.11 | 84.42 | 94.53 | 99.85 |
| Hydrogen (kg/day) | 6.555 | 5.818 | 6.459 | 6.67 |
| Peak tube wall temperature (°C) | 900.7 | 842.3 | 896.6 | 954.6 |
| Creep life / creep design life | 3.586e+05 | 5.988e+04 | 4.141e+05 | 3.035e+06 |
| Peak sleeve temperature (°C) | 953.3 | 906.4 | 951.7 | 995.5 |
| Bed outlet temperature (°C) | 687.2 | 646.7 | 701.3 | 804.6 |
| Syngas outlet temperature (°C) | 539.6 | 518.8 | 543.1 | 575.5 |
| Process gas pressure drop (bar) | 0.3915 | 0.1816 | 0.3321 | 0.5717 |
| Flue gas exhaust temperature (°C) | 611.8 | 580.4 | 611.7 | 646 |
| Draft margin (Pa) | 223.6 | 220.6 | 224.8 | 228.9 |
| Peak carbon activity on the return pipe | 511.3 | 291.6 | 487.8 | 968.9 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 47% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.04 | -0.01 | -0.79 |
| `flue_gas_heat_transfer_uncertainty` | -0.09 | +0.55 | +0.76 | +0.09 |
| `equipment_cost_uncertainty` | +0.75 | -0.09 | +0.04 | +0.06 |
| `fitted_effectiveness_diameter` | -0.24 | +0.49 | -0.01 | +0.05 |
| `natural_gas_cost_uncertainty` | +0.46 | +0.02 | +0.01 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.04 | -0.45 |
| `combustor_heat_loss_fraction` | +0.11 | -0.32 | -0.44 | +0.14 |
| `gas_absorption_coefficient` | -0.13 | +0.29 | +0.22 | +0.03 |
| `heat_loss_uncertainty` | +0.14 | -0.28 | -0.19 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | +0.00 | -0.28 |


## Monte Carlo, design 2: 2-1/2 5S / 3 10S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.112 | 1.896 | 2.304 | 2.929 |
| Methane conversion (%) | 94.88 | 83.09 | 93.23 | 99.61 |
| Hydrogen (kg/day) | 6.459 | 5.696 | 6.352 | 6.631 |
| Peak tube wall temperature (°C) | 900.6 | 841 | 896.3 | 951.8 |
| Creep life / creep design life | 5.659e+05 | 1.011e+05 | 6.577e+05 | 5.126e+06 |
| Peak sleeve temperature (°C) | 960.2 | 912.4 | 958 | 1002 |
| Bed outlet temperature (°C) | 686.2 | 650 | 700.2 | 792.7 |
| Syngas outlet temperature (°C) | 545.8 | 524.5 | 549.9 | 583 |
| Process gas pressure drop (bar) | 0.5103 | 0.233 | 0.4309 | 0.7448 |
| Flue gas exhaust temperature (°C) | 633.5 | 601.7 | 633.6 | 668.8 |
| Draft margin (Pa) | 225.2 | 222.5 | 226.2 | 229.9 |
| Peak carbon activity on the return pipe | 595.8 | 343.9 | 581.2 | 1079 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 47% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.01 | -0.76 |
| `flue_gas_heat_transfer_uncertainty` | -0.12 | +0.58 | +0.76 | +0.09 |
| `equipment_cost_uncertainty` | +0.74 | -0.08 | +0.06 | +0.05 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.05 | -0.48 |
| `fitted_effectiveness_diameter` | -0.24 | +0.48 | -0.06 | +0.06 |
| `natural_gas_cost_uncertainty` | +0.45 | +0.03 | +0.01 | -0.01 |
| `combustor_heat_loss_fraction` | +0.12 | -0.32 | -0.42 | +0.14 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | +0.01 | -0.29 |
| `gas_absorption_coefficient` | -0.15 | +0.29 | +0.20 | +0.03 |
| `heat_loss_uncertainty` | +0.14 | -0.26 | -0.16 | -0.03 |


## Monte Carlo, design 3: 2-1/2 10S / 3 5S / 4 5S

500 runs, 1 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.129 | 1.905 | 2.318 | 2.939 |
| Methane conversion (%) | 96.56 | 85.01 | 95.07 | 99.89 |
| Hydrogen (kg/day) | 6.569 | 5.849 | 6.475 | 6.664 |
| Peak tube wall temperature (°C) | 901 | 843 | 897.6 | 955.3 |
| Creep life / creep design life | 3.406e+05 | 5.632e+04 | 3.831e+05 | 2.823e+06 |
| Peak sleeve temperature (°C) | 952.4 | 905.2 | 951 | 995.5 |
| Bed outlet temperature (°C) | 692.5 | 649.6 | 705 | 817.2 |
| Syngas outlet temperature (°C) | 543 | 521.9 | 546.5 | 580.3 |
| Process gas pressure drop (bar) | 0.3918 | 0.1816 | 0.3338 | 0.5746 |
| Flue gas exhaust temperature (°C) | 615.2 | 584.4 | 615 | 649 |
| Draft margin (Pa) | 222.7 | 219.6 | 224 | 228.2 |
| Peak carbon activity on the return pipe | 546.4 | 309.4 | 521.7 | 1048 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 48% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.09 | -0.04 | -0.01 | -0.79 |
| `flue_gas_heat_transfer_uncertainty` | -0.08 | +0.56 | +0.77 | +0.09 |
| `equipment_cost_uncertainty` | +0.76 | -0.09 | +0.03 | +0.06 |
| `fitted_effectiveness_diameter` | -0.23 | +0.48 | +0.00 | +0.05 |
| `natural_gas_cost_uncertainty` | +0.46 | +0.02 | +0.01 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.04 | -0.45 |
| `combustor_heat_loss_fraction` | +0.11 | -0.32 | -0.44 | +0.15 |
| `gas_absorption_coefficient` | -0.12 | +0.28 | +0.22 | +0.03 |
| `heat_loss_uncertainty` | +0.14 | -0.28 | -0.20 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | +0.00 | -0.28 |

