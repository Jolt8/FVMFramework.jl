# Optimized reformer (310 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

38 sets of standard pipes with 2000 designs each, then 12 searches of 6000 over the best 6, 169 s. Results use 400 stations.

Objectives of the independent searches: 1.847, 1.848, 1.857, 1.858, 1.863, 1.866, 1.876, 1.877, 2000.000, 2000.000, 2000.000, 2000.000.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2-1/2 5S / 3 10S / 4 5S | 637 | 4.9 | 10.6 | 1.15 | 1.8467 | 1.8504 | 96.7 | 899 |
| 2 | 2-1/2 5S / 3 5S / 4 5S | 739 | 5.8 | 10.6 | 1.27 | 1.8572 | 1.8610 | 96.9 | 899 |
| 3 | 2-1/2 10S / 3 10S / 4 5S | 628 | 4.9 | 10.6 | 1.16 | 1.8631 | 1.8670 | 96.4 | 899 |
| 4 | 2-1/2 10S / 3 5S / 4 5S | 701 | 5.8 | 10.6 | 1.24 | 1.8763 | 1.8801 | 96.8 | 899 |
| 5 | 2 5S / 2-1/2 5S / 4 5S | | | | | 2000.0000 | the pipes 2 5S, 2-1/2 5S, 4 5S don't fit inside each other | | |
| 6 | 2 5S / 2-1/2 5S / 3-1/2 10S | | | | | 2000.0000 | the pipes 2 5S, 2-1/2 5S, 3-1/2 10S don't fit inside each other | | |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective far above the others means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2-1/2 5S / 3 10S / 4 5S | 1.871 |
| 2-1/2 5S / 3 5S / 4 5S | 1.881 |
| 2-1/2 10S / 3 5S / 4 5S | 1.891 |
| 2-1/2 10S / 3 10S / 4 5S | 1.893 |
| 2 5S / 2-1/2 5S / 4 5S | 2000.000 |
| 2 5S / 2-1/2 5S / 3-1/2 10S | 2000.000 |
| 2 5S / 2-1/2 5S / 4 10S | 2000.000 |
| 2 5S / 3 5S / 4 5S | 2000.000 |
| 2 5S / 2-1/2 10S / 4 5S | 2000.000 |
| 2 5S / 2-1/2 10S / 3-1/2 10S | 2000.000 |
| 2 5S / 2-1/2 10S / 4 10S | 2000.000 |
| 2 5S / 3 10S / 4 5S | 2000.000 |
| 1-1/2 10S / 2 5S / 3 5S | 2000.000 |
| 1-1/2 10S / 2 5S / 4 5S | 2000.000 |
| 1-1/2 10S / 2 5S / 3 10S | 2000.000 |
| 1-1/2 10S / 2 5S / 3-1/2 10S | 2000.000 |
| 1-1/2 10S / 2 5S / 4 10S | 2000.000 |
| 1-1/2 10S / 2-1/2 5S / 4 5S | 2000.000 |
| 1-1/2 10S / 2-1/2 5S / 3-1/2 10S | 2000.000 |
| 1-1/2 10S / 2-1/2 5S / 4 10S | 2000.000 |
| 1-1/2 10S / 3 5S / 4 5S | 2000.000 |
| 1-1/2 10S / 2 10S / 3 5S | 2000.000 |
| 1-1/2 10S / 2 10S / 4 5S | 2000.000 |
| 1-1/2 10S / 2 10S / 3 10S | 2000.000 |
| 1-1/2 10S / 2 10S / 3-1/2 10S | 2000.000 |
| 1-1/2 10S / 2 10S / 4 10S | 2000.000 |
| 1-1/2 10S / 2-1/2 10S / 4 5S | 2000.000 |
| 1-1/2 10S / 2-1/2 10S / 3-1/2 10S | 2000.000 |
| 1-1/2 10S / 2-1/2 10S / 4 10S | 2000.000 |
| 1-1/2 10S / 3 10S / 4 5S | 2000.000 |
| 2 10S / 2-1/2 5S / 4 5S | 2000.000 |
| 2 10S / 2-1/2 5S / 3-1/2 10S | 2000.000 |
| 2 10S / 2-1/2 5S / 4 10S | 2000.000 |
| 2 10S / 3 5S / 4 5S | 2000.000 |
| 2 10S / 2-1/2 10S / 4 5S | 2000.000 |
| 2 10S / 2-1/2 10S / 3-1/2 10S | 2000.000 |
| 2 10S / 2-1/2 10S / 4 10S | 2000.000 |
| 2 10S / 3 10S / 4 5S | 2000.000 |

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 3.175 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.698 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.198 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 1.59e+05 | 2e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 69.28 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.072 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (310 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 637 |
| Reformer tube | NPS 3 10S | 88.9 | 3.05 | 82.8 | 637 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 637 |
| Bottom end cap, flat disc | – | 88.9 | 2.2 thick | – | – |

Grate: the bottom 5 mm of the return pipe is perforated, with holes smaller than the catalyst (1.2 mm sieve size).

Steel: 310. Pipes: return 2-1/2 5S, reformer 3 10S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Return pipe plug diameter | 60.3 mm, leaves a 4.2 mm gap |
| Reformer tube inner / outer diameter | 82.8 / 88.9 mm (3.05 mm wall) |
| End cap thickness | 2.2 mm |
| Bed gap | 4.9 mm |
| Reactor length | 637 mm |
| Methane / hydrogen compressor power | 24 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 0.76 kg |
| Catalyst effective / sieve diameter | 0.81 / 1.15 mm |
| Combustor tube diameter × length | 67 × 135 mm |
| Combustor and cone height | 179 mm |
| Fuel orifice diameter | 1.97 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 567 holes of 2.0 mm |
| Dilution air port area | 1352 mm² |
| Steam / fuel flow | 0.624 / 0.133 g/s |
| Primary / dilution air flow | 2.978 / 2.058 g/s |
| Inlet gauge pressure | 0.58 bar (8.4 psig) |
| Pressurized internal diameter / volume | 83 mm / 3.4 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.85 |
| Methane conversion (%) | 96.65 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.136 |
| Hydrogen leaving the reformer (kg/day) | 6.356 |
| Steam to CO ratio in the syngas | 3.384 |
| Peak tube wall temperature (°C) | 898.9 |
| Creep life / creep design life | 1.157e+06 |
| Peak sleeve temperature (°C) | 949.5 |
| Bed outlet temperature (°C) | 714.2 |
| Syngas outlet temperature (°C) | 353.7 |
| Syngas outlet pressure (bar) | 1.114 |
| Process gas pressure drop (bar) | 0.4758 |
| Combustor outlet temperature (°C) | 1085 |
| Flue gas exhaust temperature (°C) | 613.9 |
| Exhaust heat above 150 °C (kW) | 2.708 |
| Boiler heat needed (kW) | 1.698 |
| Heat into the reformer tube (kW) | 2.527 |
| Heat lost through the insulation (kW) | 0.5025 |
| Fuel heat reaching the reformer (%) | 38 |
| Draft (+ blower) available (Pa) | 256.8 |
| Flue gas pressure drop (Pa) | 34.1 |
| Draft margin (Pa) | 222.7 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.64 |
| Peak carbon activity on the return pipe | 1458 |
| Peak tube thermal stress (MPa) | 8.707 |
| Catalyst effectiveness (%) | 22.74 |
| Energy imbalance (%) | 2.203e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2367 | 0.796 | 43.0% |  |
|   of which combustor and burner | 600 | 0.202 | 25.4% | Fixed |
|   of which boiler, base price | 500 | 0.168 | 21.1% | Fixed |
|   of which boiler, size dependent part | 170 | 0.057 | 7.2% | Steam heat (kW) |
|   of which 310 steel, fabricated | 683 | 0.230 | 28.9% | Steel mass |
|   of which catalyst | 60 | 0.020 | 2.6% | Catalyst mass |
|   of which insulation | 103 | 0.035 | 4.4% | Insulation volume |
|   of which blower | 250 | 0.084 | 10.6% | Fixed |
| Feed gas | 1512 | 0.508 | 27.5% | Methane feed |
| Fuel gas | 1149 | 0.386 | 20.9% | Fuel flow |
| Boiler gas | 367 | 0.123 | 6.7% | Steam flow |
| Water | 67 | 0.023 | 1.2% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 29 | 0.010 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5502 | 1.850 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 6.8 |
| Blower, available | 250.0 |
| Annulus friction | -14.9 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.5 |
| Turns around the cone | -9.5 |
| Chimney | -0.6 |
| **Margin** | 222.7 |

The blower runs at 27 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1: 2-1/2 5S / 3 10S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.839 | 1.641 | 1.999 | 2.514 |
| Methane conversion (%) | 97.27 | 86.38 | 96.26 | 99.99 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.179 | 6.408 | 7.107 | 7.351 |
| Peak tube wall temperature (°C) | 902.4 | 843.6 | 901.5 | 1006 |
| Creep life / creep design life | 1.019e+06 | 3.454e+04 | 1.053e+06 | 9.23e+06 |
| Peak sleeve temperature (°C) | 951.6 | 904.7 | 951.8 | 1026 |
| Bed outlet temperature (°C) | 722.6 | 670.3 | 731.3 | 946.8 |
| Syngas outlet temperature (°C) | 349.9 | 334.6 | 351.8 | 372.2 |
| Process gas pressure drop (bar) | 0.4753 | 0.2147 | 0.4054 | 0.7442 |
| Flue gas exhaust temperature (°C) | 612.4 | 585.1 | 613.2 | 645.9 |
| Draft margin (Pa) | 222.7 | 219.5 | 223.8 | 228 |
| Peak carbon activity on the return pipe | 1389 | 790.9 | 1320 | 3046 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 53% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 1% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.14 | +0.63 | +0.81 | +0.06 |
| `flue_gas_friction_uncertainty` | -0.07 | -0.06 | -0.02 | -0.77 |
| `equipment_cost_uncertainty` | +0.76 | -0.06 | +0.01 | +0.05 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.02 | -0.47 |
| `combustor_heat_loss_fraction` | +0.13 | -0.35 | -0.45 | +0.16 |
| `natural_gas_cost_uncertainty` | +0.44 | +0.02 | +0.03 | -0.01 |
| `fitted_effectiveness_diameter` | -0.18 | +0.34 | +0.06 | +0.04 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.31 | +0.01 | +0.12 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.03 | -0.01 | -0.29 |
| `heat_loss_uncertainty` | +0.15 | -0.28 | -0.22 | -0.02 |


## Monte Carlo, design 2: 2-1/2 5S / 3 5S / 4 5S

500 runs, 2 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.85 | 1.649 | 2.014 | 2.544 |
| Methane conversion (%) | 97.57 | 87 | 96.78 | 99.98 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.217 | 6.46 | 7.161 | 7.368 |
| Peak tube wall temperature (°C) | 902.2 | 844.7 | 900.9 | 995.7 |
| Creep life / creep design life | 3.543e+05 | 1.756e+04 | 3.711e+05 | 2.882e+06 |
| Peak sleeve temperature (°C) | 946 | 900.3 | 945.5 | 1013 |
| Bed outlet temperature (°C) | 718.9 | 664.2 | 728.7 | 937.3 |
| Syngas outlet temperature (°C) | 342.8 | 326.6 | 344.2 | 364 |
| Process gas pressure drop (bar) | 0.3866 | 0.1769 | 0.3316 | 0.6032 |
| Flue gas exhaust temperature (°C) | 576.8 | 549.2 | 577.3 | 609.6 |
| Draft margin (Pa) | 222.2 | 219 | 223.5 | 227.9 |
| Peak carbon activity on the return pipe | 1181 | 682.5 | 1180 | 2637 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 51% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.05 | -0.01 | -0.81 |
| `flue_gas_heat_transfer_uncertainty` | -0.13 | +0.60 | +0.79 | +0.06 |
| `equipment_cost_uncertainty` | +0.77 | -0.07 | -0.00 | +0.06 |
| `combustor_heat_loss_fraction` | +0.12 | -0.35 | -0.46 | +0.15 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.02 | -0.43 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.02 | +0.03 | -0.01 |
| `fitted_effectiveness_diameter` | -0.18 | +0.35 | +0.09 | +0.04 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.33 | +0.02 | +0.12 |
| `heat_loss_uncertainty` | +0.16 | -0.31 | -0.25 | -0.00 |
| `catalyst_thermal_conductivity` | -0.12 | +0.27 | +0.02 | +0.03 |


## Monte Carlo, design 3: 2-1/2 10S / 3 10S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.855 | 1.651 | 2.019 | 2.545 |
| Methane conversion (%) | 97.03 | 86.03 | 95.97 | 99.99 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.178 | 6.394 | 7.105 | 7.369 |
| Peak tube wall temperature (°C) | 902.3 | 843.5 | 902 | 1004 |
| Creep life / creep design life | 9.805e+05 | 3.568e+04 | 9.886e+05 | 8.816e+06 |
| Peak sleeve temperature (°C) | 953.4 | 906 | 954 | 1026 |
| Bed outlet temperature (°C) | 716.1 | 665.6 | 725.9 | 938.3 |
| Syngas outlet temperature (°C) | 343.3 | 327.2 | 345 | 365.9 |
| Process gas pressure drop (bar) | 0.4789 | 0.2173 | 0.4089 | 0.7496 |
| Flue gas exhaust temperature (°C) | 606 | 578.3 | 607 | 640.3 |
| Draft margin (Pa) | 224 | 220.9 | 225 | 229 |
| Peak carbon activity on the return pipe | 1259 | 688.8 | 1114 | 2509 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 54% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 1050 °C | 1% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.14 | +0.62 | +0.81 | +0.06 |
| `flue_gas_friction_uncertainty` | -0.07 | -0.05 | -0.01 | -0.77 |
| `equipment_cost_uncertainty` | +0.76 | -0.06 | +0.02 | +0.05 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.02 | -0.47 |
| `combustor_heat_loss_fraction` | +0.14 | -0.34 | -0.45 | +0.16 |
| `natural_gas_cost_uncertainty` | +0.42 | +0.02 | +0.03 | -0.01 |
| `fitted_effectiveness_diameter` | -0.19 | +0.36 | +0.04 | +0.05 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.31 | -0.00 | +0.12 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.04 | -0.01 | -0.29 |
| `heat_loss_uncertainty` | +0.15 | -0.27 | -0.21 | -0.02 |

