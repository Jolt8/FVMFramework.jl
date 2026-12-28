# Optimized reformer (304 stainless, hydrogen at any pressure, blower, 0.125 g/s of methane)

90 sets of standard pipes with 2000 designs each, then 8 searches of 6000 over the best 4, 282 s. Results use 400 stations.

Objectives of the independent searches: 2.412, 2.417, 2.435, 2.438, 2.476, 2.477, 2.526, 2.528.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2 10S / 2-1/2 10S / 3 10S | 584 | 3.3 | 4.9 | 0.79 | 2.4124 | 2.4152 | 91.6 | 800 |
| 2 | 2-1/2 10S / 3 10S / 4 10S | 603 | 4.9 | 9.6 | 1.15 | 2.4353 | 2.4372 | 95.1 | 800 |
| 3 | 2 10S / 2-1/2 10S / 3-1/2 10S | 559 | 3.3 | 11.2 | 0.78 | 2.4762 | 2.4790 | 89.6 | 799 |
| 4 | 1-1/4 10S / 2 10S / 3 10S | 957 | 6.3 | 11.3 | 1.49 | 2.5258 | 2.5287 | 90.7 | 799 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective well above 3 means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2-1/2 10S / 3 10S / 4 10S | 2.452 |
| 2 10S / 2-1/2 10S / 3 10S | 2.482 |
| 2 10S / 2-1/2 10S / 3-1/2 10S | 2.517 |
| 1-1/4 10S / 2 10S / 3 10S | 2.585 |
| 1-1/2 10S / 2-1/2 10S / 3 10S | 2.622 |
| 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 2.648 |
| 2 10S / 3 10S / 4 10S | 2.710 |
| 1 10S / 2 10S / 3 10S | 2.759 |
| 1-1/4 10S / 2-1/2 10S / 3 10S | 2.766 |
| 1-1/4 10S / 2-1/2 10S / 3-1/2 10S | 2.775 |
| 2-1/2 10S / 3-1/2 10S / 5 10S | 2.781 |
| 1-1/2 10S / 3 10S / 4 10S | 2.910 |
| 1 10S / 2-1/2 10S / 3-1/2 10S | 2.912 |
| 1 10S / 2-1/2 10S / 3 10S | 2.927 |
| 2-1/2 10S / 4 10S / 5 10S | 2.948 |

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 4.385 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.963 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.749 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 2.987e+05 | 3e+05 | Pa | **at its bound** |
| `catalyst_mass_per_molar_methane_feed` | 20 | 48.94 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2 10S | 60.3 | 2.77 | 54.8 | 584 |
| Reformer tube | NPS 2-1/2 10S | 73.0 | 3.05 | 66.9 | 584 |
| Sleeve | NPS 3 10S | 88.9 | 3.05 | 82.8 | 584 |
| Bottom end cap, flat disc | – | 73.0 | 3.5 thick | – | – |

Grate: the bottom 3 mm of the return pipe is perforated, with holes smaller than the catalyst (0.8 mm sieve size).

Steel: 304. Pipes: return 2 10S, reformer 2-1/2 10S, sleeve 3 10S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 54.8 / 60.3 mm |
| Reformer tube inner / outer diameter | 66.9 / 73.0 mm (3.05 mm wall) |
| End cap thickness | 3.5 mm |
| Bed gap | 3.3 mm |
| Reactor length | 584 mm |
| Methane / hydrogen compressor power | 41 / 0 W |
| Flue gas gap / sleeve inner diameter | 4.9 / 82.8 mm |
| Insulation outer diameter | 229 mm |
| Catalyst mass | 0.38 kg |
| Catalyst effective / sieve diameter | 0.55 / 0.79 mm |
| Combustor tube diameter × length | 59 × 118 mm |
| Combustor and cone height | 154 mm |
| Fuel orifice diameter | 1.72 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 433 holes of 2.0 mm |
| Dilution air port area | 1669 mm² |
| Steam / fuel flow | 0.615 / 0.102 g/s |
| Primary / dilution air flow | 2.279 / 2.541 g/s |
| Inlet gauge pressure | 1.97 bar (28.6 psig) |
| Pressurized internal diameter / volume | 67 mm / 2.1 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.415 |
| Methane conversion (%) | 91.57 |
| Hydrogen (kg/day) | 4.488 |
| Peak tube wall temperature (°C) | 799.6 |
| Creep life / creep design life | 2.498e+05 |
| Peak sleeve temperature (°C) | 843.7 |
| Bed outlet temperature (°C) | 682.9 |
| Syngas outlet temperature (°C) | 528.5 |
| Syngas outlet pressure (bar) | 2.092 |
| Process gas pressure drop (bar) | 0.895 |
| Combustor outlet temperature (°C) | 901.7 |
| Flue gas exhaust temperature (°C) | 557 |
| Exhaust heat above 150 °C (kW) | 2.222 |
| Boiler heat needed (kW) | 2.109 |
| Heat into the reformer tube (kW) | 1.659 |
| Heat lost through the insulation (kW) | 0.3835 |
| Fuel heat reaching the reformer (%) | 32.61 |
| Draft (+ blower) available (Pa) | 255.9 |
| Flue gas pressure drop (Pa) | 200.4 |
| Draft margin (Pa) | 55.47 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 19.29 |
| Peak carbon activity on the return pipe | 838 |
| Peak tube thermal stress (MPa) | 8.136 |
| Catalyst effectiveness (%) | 31.96 |
| Energy imbalance (%) | 5.116e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 1975 | 1.056 | 43.7% |  |
|   of which combustor and burner | 600 | 0.321 | 30.4% | Fixed |
|   of which boiler, base price | 500 | 0.267 | 25.3% | Fixed |
|   of which boiler, size dependent part | 211 | 0.113 | 10.7% | Steam heat (kW) |
|   of which 304 steel, fabricated | 301 | 0.161 | 15.3% | Steel mass |
|   of which catalyst | 31 | 0.016 | 1.5% | Catalyst mass |
|   of which insulation | 82 | 0.044 | 4.1% | Insulation volume |
|   of which blower | 250 | 0.134 | 12.7% | Fixed |
| Feed gas | 1080 | 0.577 | 23.9% | Methane feed |
| Fuel gas | 879 | 0.470 | 19.5% | Fuel flow |
| Boiler gas | 455 | 0.244 | 10.1% | Steam flow |
| Water | 66 | 0.036 | 1.5% | Steam flow |
| Blower electricity | 12 | 0.006 | 0.3% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 49 | 0.026 | 1.1% | Methane feed and inlet pressure |
| **Total** | 4517 | 2.415 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 5.9 |
| Blower, available | 250.0 |
| Annulus friction | -140.6 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -8.2 |
| Turns around the cone | -48.5 |
| Chimney | -0.5 |
| **Margin** | 55.5 |

The blower runs at 195 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1: 2 10S / 2-1/2 10S / 3 10S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.407 | 2.148 | 2.628 | 3.356 |
| Methane conversion (%) | 91.99 | 80.08 | 89.88 | 97.16 |
| Hydrogen (kg/day) | 4.504 | 3.965 | 4.41 | 4.685 |
| Peak tube wall temperature (°C) | 800.7 | 764.3 | 798.4 | 829.1 |
| Creep life / creep design life | 2.355e+05 | 5.631e+04 | 2.652e+05 | 1.659e+06 |
| Peak sleeve temperature (°C) | 844.2 | 815.6 | 843.5 | 866.3 |
| Bed outlet temperature (°C) | 685.6 | 655.8 | 693.3 | 740.8 |
| Syngas outlet temperature (°C) | 528.1 | 507 | 529.6 | 558 |
| Process gas pressure drop (bar) | 0.892 | 0.4055 | 0.7469 | 1.296 |
| Flue gas exhaust temperature (°C) | 555.8 | 535.5 | 556.6 | 582.4 |
| Draft margin (Pa) | 55.38 | 34.42 | 66.86 | 103.1 |
| Peak carbon activity on the return pipe | 790.1 | 442.2 | 762 | 1365 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 5% |
| Tube wall above its sizing temperature, 800 °C | 48% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 2% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.03 | -0.00 | -0.92 |
| `equipment_cost_uncertainty` | +0.77 | -0.08 | +0.05 | +0.07 |
| `flue_gas_heat_transfer_uncertainty` | -0.12 | +0.53 | +0.72 | +0.09 |
| `combustor_heat_loss_fraction` | +0.15 | -0.37 | -0.56 | +0.11 |
| `fitted_effectiveness_diameter` | -0.26 | +0.49 | -0.07 | +0.06 |
| `natural_gas_cost_uncertainty` | +0.41 | +0.02 | +0.02 | +0.00 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.17 | +0.29 | +0.05 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.27 |
| `heat_loss_uncertainty` | +0.15 | -0.25 | -0.17 | +0.00 |
| `gas_absorption_coefficient` | -0.13 | +0.21 | +0.14 | +0.01 |


## Monte Carlo, design 2: 2-1/2 10S / 3 10S / 4 10S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.432 | 2.171 | 2.668 | 3.44 |
| Methane conversion (%) | 95.44 | 81.76 | 93.29 | 99.63 |
| Hydrogen (kg/day) | 4.794 | 4.117 | 4.692 | 4.913 |
| Peak tube wall temperature (°C) | 800.8 | 754.6 | 798.7 | 843.8 |
| Creep life / creep design life | 1.821e+07 | 1.817e+06 | 2.046e+07 | 2.699e+08 |
| Peak sleeve temperature (°C) | 846.1 | 808.8 | 845.3 | 879.5 |
| Bed outlet temperature (°C) | 655.4 | 619.8 | 665.7 | 744.4 |
| Syngas outlet temperature (°C) | 521.8 | 501.3 | 524.9 | 554.9 |
| Process gas pressure drop (bar) | 0.4851 | 0.2213 | 0.4085 | 0.7074 |
| Flue gas exhaust temperature (°C) | 577.4 | 553.7 | 577.7 | 607 |
| Draft margin (Pa) | 222.8 | 219.8 | 224 | 228 |
| Peak carbon activity on the return pipe | 178.8 | 90.08 | 163.8 | 340.4 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 800 °C | 48% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 13% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.03 | -0.01 | -0.80 |
| `flue_gas_heat_transfer_uncertainty` | -0.11 | +0.52 | +0.77 | +0.08 |
| `equipment_cost_uncertainty` | +0.77 | -0.08 | +0.04 | +0.05 |
| `fitted_effectiveness_diameter` | -0.29 | +0.55 | -0.02 | +0.06 |
| `combustor_heat_loss_fraction` | +0.12 | -0.30 | -0.46 | +0.14 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.46 |
| `natural_gas_cost_uncertainty` | +0.39 | +0.02 | +0.01 | -0.01 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.17 | +0.29 | +0.06 | -0.01 |
| `heat_loss_uncertainty` | +0.15 | -0.27 | -0.21 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | +0.00 | -0.27 |


## Monte Carlo, design 3: 2 10S / 2-1/2 10S / 3-1/2 10S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.47 | 2.203 | 2.707 | 3.487 |
| Methane conversion (%) | 90.02 | 77.24 | 87.61 | 96.66 |
| Hydrogen (kg/day) | 4.445 | 3.834 | 4.329 | 4.696 |
| Peak tube wall temperature (°C) | 799.9 | 753.1 | 798.2 | 841.4 |
| Creep life / creep design life | 2.705e+05 | 3.398e+04 | 2.943e+05 | 3.415e+06 |
| Peak sleeve temperature (°C) | 859.8 | 821.6 | 859 | 894.2 |
| Bed outlet temperature (°C) | 673 | 643.2 | 683.1 | 737.3 |
| Syngas outlet temperature (°C) | 524.9 | 504.3 | 527 | 556.7 |
| Process gas pressure drop (bar) | 0.879 | 0.4002 | 0.7404 | 1.272 |
| Flue gas exhaust temperature (°C) | 631.3 | 604.5 | 631.9 | 661 |
| Draft margin (Pa) | 228.1 | 225.6 | 228.9 | 232.1 |
| Peak carbon activity on the return pipe | 673.3 | 338.6 | 579 | 1066 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 10% |
| Tube wall above its sizing temperature, 800 °C | 47% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 32% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.19 | +0.63 | +0.76 | +0.07 |
| `equipment_cost_uncertainty` | +0.74 | -0.07 | +0.07 | +0.04 |
| `flue_gas_friction_uncertainty` | -0.06 | -0.03 | -0.01 | -0.71 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.52 |
| `fitted_effectiveness_diameter` | -0.27 | +0.44 | -0.14 | +0.05 |
| `combustor_heat_loss_fraction` | +0.15 | -0.33 | -0.41 | +0.15 |
| `natural_gas_cost_uncertainty` | +0.40 | +0.03 | +0.01 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.03 | -0.00 | -0.33 |
| `gas_absorption_coefficient` | -0.17 | +0.28 | +0.19 | +0.03 |
| `heat_loss_uncertainty` | +0.17 | -0.27 | -0.18 | -0.03 |

