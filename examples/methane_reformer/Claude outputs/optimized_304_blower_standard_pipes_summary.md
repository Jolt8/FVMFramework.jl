# Optimized reformer (304 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

38 sets of standard pipes with 2000 designs each, then 12 searches of 6000 over the best 6, 164 s. Results use 400 stations.

Objectives of the independent searches: 1.932, 1.933, 1.946, 1.948, 1.951, 1.952, 1.963, 1.963, 2000.000, 2000.000, 2000.000, 2000.000.

## Best designs

| Design | Pipes (return / reformer / sleeve) | Length (mm) | Bed gap (mm) | Flue gas gap (mm) | Catalyst sieve (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2-1/2 5S / 3 5S / 4 5S | 995 | 5.8 | 10.6 | 1.38 | 1.9324 | 1.9372 | 93.9 | 799 |
| 2 | 2-1/2 10S / 3 5S / 4 5S | 961 | 5.8 | 10.6 | 1.39 | 1.9463 | 1.9511 | 94.1 | 799 |
| 3 | 2-1/2 5S / 3 10S / 4 5S | 867 | 4.9 | 10.6 | 1.17 | 1.9506 | 1.9556 | 92.3 | 799 |
| 4 | 2-1/2 10S / 3 10S / 4 5S | 869 | 4.9 | 10.6 | 1.17 | 1.9628 | 1.9678 | 92.3 | 799 |
| 5 | 2 5S / 2-1/2 5S / 4 5S | | | | | 2000.0000 | the pipes 2 5S, 2-1/2 5S, 4 5S don't fit inside each other | | |
| 6 | 2 5S / 2-1/2 5S / 3-1/2 10S | | | | | 2000.0000 | the pipes 2 5S, 2-1/2 5S, 3-1/2 10S don't fit inside each other | | |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Every pipe set, short searches

An objective far above the others means no design with those pipes met every limit.

| Pipes (return / reformer / sleeve) | Objective |
|---|---|
| 2-1/2 5S / 3 5S / 4 5S | 1.957 |
| 2-1/2 10S / 3 5S / 4 5S | 1.976 |
| 2-1/2 5S / 3 10S / 4 5S | 1.999 |
| 2-1/2 10S / 3 10S / 4 5S | 2.000 |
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
| `steam_to_carbon_ratio` | 2.5 | 3.732 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.923 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.637 | 4 | – |  |
| `reformer_inlet_pressure` | 1.5e+05 | 1.588e+05 | 2e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 130.6 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.053 | 30 | – | **at its bound** |

## Best design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 995 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 995 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 995 |
| Bottom end cap, flat disc | – | 88.9 | 2.6 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 304. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Return pipe plug diameter | 60.3 mm, leaves a 4.2 mm gap |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.6 mm |
| Bed gap | 5.8 mm |
| Reactor length | 995 mm |
| Methane / hydrogen compressor power | 24 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.42 kg |
| Catalyst effective / sieve diameter | 0.96 / 1.38 mm |
| Combustor tube diameter × length | 69 × 139 mm |
| Combustor and cone height | 183 mm |
| Fuel orifice diameter | 2.03 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 601 holes of 2.0 mm |
| Dilution air port area | 2134 mm² |
| Steam / fuel flow | 0.733 / 0.141 g/s |
| Primary / dilution air flow | 3.159 / 3.249 g/s |
| Inlet gauge pressure | 0.57 bar (8.3 psig) |
| Pressurized internal diameter / volume | 85 mm / 5.6 L |

### Performance

| Result | Value |  
|---|---|
| Cost (USD/kg H2) | 1.937 |
| Methane conversion (%) | 93.92 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.987 |
| Hydrogen leaving the reformer (kg/day) | 6.362 |
| Steam to CO ratio in the syngas | 5.539 |
| Peak tube wall temperature (°C) | 798.6 |
| Creep life / creep design life | 3.602e+06 |
| Peak sleeve temperature (°C) | 836.6 |
| Bed outlet temperature (°C) | 668.7 |
| Syngas outlet temperature (°C) | 327.5 |
| Syngas outlet pressure (bar) | 1.113 |
| Process gas pressure drop (bar) | 0.4742 |
| Combustor outlet temperature (°C) | 933.6 |
| Flue gas exhaust temperature (°C) | 539.5 |
| Exhaust heat above 150 °C (kW) | 2.829 |
| Boiler heat needed (kW) | 1.995 |
| Heat into the reformer tube (kW) | 2.406 |
| Heat lost through the insulation (kW) | 0.7109 |
| Fuel heat reaching the reformer (%) | 34.12 |
| Draft (+ blower) available (Pa) | 259.4 |
| Flue gas pressure drop (Pa) | 49.71 |
| Draft margin (Pa) | 209.7 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.02 |
| Peak carbon activity on the return pipe | 684 |
| Peak tube thermal stress (MPa) | 3.99 |
| Catalyst effectiveness (%) | 19.3 |
| Energy imbalance (%) | -4.547e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2359 | 0.810 | 41.8% |  |
|   of which combustor and burner | 600 | 0.206 | 25.4% | Fixed |
|   of which boiler, base price | 500 | 0.172 | 21.2% | Fixed |
|   of which boiler, size dependent part | 200 | 0.069 | 8.5% | Steam heat (kW) |
|   of which 304 steel, fabricated | 534 | 0.183 | 22.6% | Steel mass |
|   of which catalyst | 114 | 0.039 | 4.8% | Catalyst mass |
|   of which insulation | 161 | 0.055 | 6.8% | Insulation volume |
|   of which blower | 250 | 0.086 | 10.6% | Fixed |
| Feed gas | 1512 | 0.519 | 26.8% | Methane feed |
| Fuel gas | 1218 | 0.419 | 21.6% | Fuel flow |
| Boiler gas | 431 | 0.148 | 7.6% | Steam flow |
| Water | 79 | 0.027 | 1.4% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 29 | 0.010 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5640 | 1.937 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 9.4 |
| Blower, available | 250.0 |
| Annulus friction | -25.0 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.9 |
| Turns around the cone | -13.3 |
| Chimney | -0.8 |
| **Margin** | 209.7 |

The blower runs at 40 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1: 2-1/2 5S / 3 5S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.923 | 1.711 | 2.092 | 2.667 |
| Methane conversion (%) | 94.65 | 82.82 | 93.09 | 99.75 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.039 | 6.182 | 6.924 | 7.39 |
| Peak tube wall temperature (°C) | 801 | 757.6 | 798.8 | 856.4 |
| Creep life / creep design life | 3.163e+06 | 1.828e+05 | 3.571e+06 | 3.662e+07 |
| Peak sleeve temperature (°C) | 838 | 802.8 | 836.8 | 878.2 |
| Bed outlet temperature (°C) | 674.1 | 635.5 | 680.7 | 792.1 |
| Syngas outlet temperature (°C) | 323.5 | 308.8 | 324.7 | 342.8 |
| Process gas pressure drop (bar) | 0.4738 | 0.2151 | 0.4009 | 0.7023 |
| Flue gas exhaust temperature (°C) | 538.2 | 512.9 | 538.1 | 565.9 |
| Draft margin (Pa) | 209.7 | 205.1 | 211.7 | 218.4 |
| Peak carbon activity on the return pipe | 685.7 | 385 | 661 | 1416 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 3% |
| Tube wall above its sizing temperature, 800 °C | 48% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 9% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.05 | -0.01 | -0.83 |
| `flue_gas_heat_transfer_uncertainty` | -0.18 | +0.59 | +0.79 | +0.07 |
| `equipment_cost_uncertainty` | +0.72 | -0.07 | +0.03 | +0.06 |
| `combustor_heat_loss_fraction` | +0.16 | -0.36 | -0.49 | +0.14 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.01 | +0.03 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.03 | -0.41 |
| `fitted_effectiveness_diameter` | -0.23 | +0.41 | +0.02 | +0.05 |
| `heat_loss_uncertainty` | +0.19 | -0.33 | -0.26 | -0.01 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.27 | -0.05 | +0.11 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.04 | -0.01 | -0.26 |


## Monte Carlo, design 2: 2-1/2 10S / 3 5S / 4 5S

500 runs, 4 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.937 | 1.725 | 2.109 | 2.694 |
| Methane conversion (%) | 94.87 | 82.7 | 93.24 | 99.8 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.064 | 6.176 | 6.947 | 7.403 |
| Peak tube wall temperature (°C) | 801 | 757.6 | 799.3 | 859.4 |
| Creep life / creep design life | 3.161e+06 | 1.574e+05 | 3.467e+06 | 3.664e+07 |
| Peak sleeve temperature (°C) | 838.8 | 803.6 | 837.8 | 880 |
| Bed outlet temperature (°C) | 672.4 | 633.3 | 679.5 | 795.7 |
| Syngas outlet temperature (°C) | 321 | 305.9 | 321.9 | 340.6 |
| Process gas pressure drop (bar) | 0.4728 | 0.2152 | 0.3989 | 0.7033 |
| Flue gas exhaust temperature (°C) | 543.6 | 518.6 | 543.7 | 571.5 |
| Draft margin (Pa) | 210.1 | 205.5 | 212 | 218.6 |
| Peak carbon activity on the return pipe | 586.5 | 334.2 | 578.4 | 1201 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 3% |
| Tube wall above its sizing temperature, 800 °C | 49% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 10% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.05 | -0.01 | -0.82 |
| `flue_gas_heat_transfer_uncertainty` | -0.18 | +0.59 | +0.80 | +0.07 |
| `equipment_cost_uncertainty` | +0.72 | -0.07 | +0.03 | +0.06 |
| `combustor_heat_loss_fraction` | +0.16 | -0.35 | -0.49 | +0.14 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.01 | +0.02 | -0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.02 | +0.02 | -0.42 |
| `fitted_effectiveness_diameter` | -0.24 | +0.42 | +0.03 | +0.05 |
| `heat_loss_uncertainty` | +0.19 | -0.31 | -0.25 | -0.01 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.27 | -0.05 | +0.11 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | -0.01 | -0.26 |


## Monte Carlo, design 3: 2-1/2 5S / 3 10S / 4 5S

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.941 | 1.718 | 2.121 | 2.693 |
| Methane conversion (%) | 93.02 | 80.92 | 91.35 | 99.2 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.921 | 6.043 | 6.802 | 7.355 |
| Peak tube wall temperature (°C) | 800.9 | 757.9 | 799.2 | 847.9 |
| Creep life / creep design life | 3.037e+06 | 2.659e+05 | 3.335e+06 | 3.426e+07 |
| Peak sleeve temperature (°C) | 842.6 | 806.9 | 841.6 | 879.5 |
| Bed outlet temperature (°C) | 676 | 641.3 | 683.5 | 767.7 |
| Syngas outlet temperature (°C) | 329.7 | 315.3 | 331.3 | 349.5 |
| Process gas pressure drop (bar) | 0.5799 | 0.2626 | 0.4878 | 0.8552 |
| Flue gas exhaust temperature (°C) | 561 | 535.3 | 561 | 589 |
| Draft margin (Pa) | 211.8 | 207.5 | 213.6 | 219.7 |
| Peak carbon activity on the return pipe | 712.8 | 448.2 | 769.3 | 1503 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 800 °C | 49% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 11% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.21 | +0.62 | +0.80 | +0.08 |
| `flue_gas_friction_uncertainty` | -0.06 | -0.05 | -0.01 | -0.80 |
| `equipment_cost_uncertainty` | +0.71 | -0.07 | +0.04 | +0.05 |
| `combustor_heat_loss_fraction` | +0.17 | -0.36 | -0.48 | +0.14 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.03 | -0.45 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.02 | +0.02 | -0.01 |
| `fitted_effectiveness_diameter` | -0.24 | +0.40 | -0.03 | +0.05 |
| `heat_loss_uncertainty` | +0.19 | -0.31 | -0.23 | -0.02 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.03 | -0.01 | -0.28 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.25 | -0.09 | +0.11 |

