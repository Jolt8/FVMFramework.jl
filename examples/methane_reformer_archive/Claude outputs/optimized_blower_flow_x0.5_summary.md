# Optimized reformer (hydrogen at any pressure, blower, 0.175 g/s of methane)

8 searches of 6000 designs over the full ranges, then 8 of 3000 around the best one, 167 s. Results use 400 stations.

Objectives of the independent full range searches: 2.018, 2.030, 2.038, 2.051, 2.055, 2.057, 2.064, 2.066.

## Refined searches

| Search | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|
| 1 | 2.0274 | 2.0290 | 95.3 | 896 |
| 2 | 2.0358 | 2.0378 | 95.3 | 891 |
| 3 | 2.0409 | 2.0424 | 96.2 | 890 |
| 4 | 2.0421 | 2.0439 | 95.9 | 885 |
| 5 | 2.0431 | 2.0447 | 95.7 | 888 |
| 6 | 2.0473 | 2.0489 | 96.1 | 889 |
| 7 | 2.0499 | 2.0517 | 94.5 | 886 |
| 8 | 2.0530 | 2.0545 | 95.7 | 893 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `guessed_flue_gas_max_wall_temperature` | 1023 | 1173 | 1173 | K | **at its bound** |
| `steam_to_carbon_ratio` | 2.5 | 4.431 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.253 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.313 | 3 | – |  |
| `combustor_section_inlet_mass_flux` | 0.3 | 3.118 | 6 | kg/(m²·s) |  |
| `reformer_inlet_pressure` | 1.5e+05 | 2.22e+05 | 3e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 63.74 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.096 | 30 | – | **at its bound** |
| `reformer_section_inlet_superficial_mass_flux` | 0.2 | 0.9918 | 3 | kg/(m²·s) |  |
| `syngas_return_section_inlet_mass_flux` | 0.3 | 0.305 | 30 | kg/(m²·s) | **at its bound** |

## Best design

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 66.1 / 68.1 mm |
| Reformer tube inner / outer diameter | 77.3 / 80.3 mm (1.50 mm wall) |
| End cap thickness | 4.6 mm |
| Bed gap | 4.6 mm |
| Reactor length | 666 mm |
| Methane / hydrogen compressor power | 42 / 0 W |
| Flue gas gap / sleeve inner diameter | 5.7 / 91.6 mm |
| Insulation outer diameter | 235 mm |
| Catalyst mass | 0.70 kg |
| Catalyst effective / sieve diameter | 0.76 / 1.08 mm |
| Combustor tube diameter × length | 63 × 126 mm |
| Combustor and cone height | 166 mm |
| Fuel orifice diameter | 1.84 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 498 holes of 2.0 mm |
| Dilution air port area | 1340 mm² |
| Steam / fuel flow | 0.871 / 0.117 g/s |
| Primary / dilution air flow | 2.619 / 2.041 g/s |
| Inlet gauge pressure | 1.21 bar (17.5 psig) |
| Pressurized internal diameter / volume | 77 mm / 3.1 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.029 |
| Methane conversion (%) | 95.25 |
| Hydrogen (kg/day) | 6.507 |
| Peak tube wall temperature (°C) | 895.7 |
| Average creep life / design life | 94.46 |
| Peak sleeve temperature (°C) | 951.4 |
| Bed outlet temperature (°C) | 697.7 |
| Syngas outlet temperature (°C) | 535.1 |
| Syngas outlet pressure (bar) | 1.573 |
| Process gas pressure drop (bar) | 0.6467 |
| Combustor outlet temperature (°C) | 1041 |
| Flue gas exhaust temperature (°C) | 548 |
| Exhaust heat above 150 °C (kW) | 2.124 |
| Boiler heat needed (kW) | 2.984 |
| Heat into the reformer tube (kW) | 2.429 |
| Heat lost through the insulation (kW) | 0.4629 |
| Fuel heat reaching the reformer (%) | 41.53 |
| Draft (+ blower) available (Pa) | 271.4 |
| Flue gas pressure drop (Pa) | 138.4 |
| Draft margin (Pa) | 133 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 21.83 |
| Peak carbon activity on the return pipe | 716.5 |
| Peak tube thermal stress (MPa) | 5.396 |
| Catalyst effectiveness (%) | 24.08 |
| Energy imbalance (%) | -1.881e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2179 | 0.804 | 39.6% |  |
|   of which combustor and burner | 600 | 0.221 | 27.5% | Fixed |
|   of which boiler, base price | 500 | 0.184 | 22.9% | Fixed |
|   of which boiler, size dependent part | 298 | 0.110 | 13.7% | Steam heat (kW) |
|   of which 310S steel, fabricated | 258 | 0.095 | 11.9% | Steel mass |
|   of which catalyst | 56 | 0.021 | 2.6% | Catalyst mass |
|   of which insulation | 96 | 0.036 | 4.4% | Insulation volume |
|   of which chimney | 120 | 0.044 | 5.5% | Chimney height, not reactor size |
|   of which blower | 250 | 0.092 | 11.5% | Fixed |
| Feed gas | 1512 | 0.558 | 27.5% | Methane feed |
| Fuel gas | 1010 | 0.373 | 18.4% | Fuel flow |
| Boiler gas | 644 | 0.238 | 11.7% | Steam flow |
| Water | 94 | 0.035 | 1.7% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 50 | 0.018 | 0.9% | Methane feed and inlet pressure |
| **Total** | 5502 | 2.029 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 21.4 |
| Blower, available | 250.0 |
| Annulus friction | -96.7 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.8 |
| Turns around the cone | -31.4 |
| Chimney | -0.8 |
| **Margin** | 133.0 |

The blower runs at 117 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1

500 runs, 5 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.024 | 1.823 | 2.21 | 2.775 |
| Methane conversion (%) | 95.61 | 84.22 | 93.82 | 99.5 |
| Hydrogen (kg/day) | 6.523 | 5.792 | 6.417 | 6.659 |
| Peak tube wall temperature (°C) | 897.1 | 847.9 | 893.7 | 937.9 |
| Average creep life / design life | 90.46 | 26.51 | 100.5 | 445.9 |
| Peak sleeve temperature (°C) | 952.1 | 914.2 | 951 | 983 |
| Bed outlet temperature (°C) | 701.5 | 664.2 | 713.4 | 793.9 |
| Syngas outlet temperature (°C) | 535 | 512.3 | 537.6 | 568.7 |
| Process gas pressure drop (bar) | 0.6442 | 0.2966 | 0.5419 | 0.9265 |
| Flue gas exhaust temperature (°C) | 546.4 | 519.7 | 547.3 | 579.8 |
| Draft margin (Pa) | 133 | 118.4 | 140.9 | 165.2 |
| Peak carbon activity on the return pipe | 754.3 | 360.6 | 633.2 | 1233 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 43% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.03 | -0.00 | -0.92 |
| `equipment_cost_uncertainty` | +0.73 | -0.08 | +0.06 | +0.08 |
| `flue_gas_heat_transfer_uncertainty` | -0.08 | +0.50 | +0.73 | +0.11 |
| `fitted_effectiveness_diameter` | -0.24 | +0.53 | -0.04 | +0.07 |
| `combustor_heat_loss_fraction` | +0.12 | -0.34 | -0.50 | +0.11 |
| `natural_gas_cost_uncertainty` | +0.48 | +0.02 | +0.01 | +0.01 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.15 | +0.28 | +0.06 | -0.01 |
| `gas_absorption_coefficient` | -0.13 | +0.26 | +0.17 | +0.00 |
| `heat_loss_uncertainty` | +0.13 | -0.25 | -0.16 | +0.00 |
| `cone_tip_loss_coefficient` | +0.06 | -0.01 | +0.05 | -0.25 |


## Monte Carlo, design 2

500 runs, 9 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.032 | 1.828 | 2.202 | 2.772 |
| Methane conversion (%) | 95.69 | 85.5 | 94.36 | 99.41 |
| Hydrogen (kg/day) | 6.4 | 5.795 | 6.323 | 6.519 |
| Peak tube wall temperature (°C) | 891.9 | 847.3 | 887.7 | 928.3 |
| Average creep life / design life | 412.6 | 131 | 473.2 | 1870 |
| Peak sleeve temperature (°C) | 935.4 | 900.4 | 933.7 | 961.8 |
| Bed outlet temperature (°C) | 704 | 668.2 | 712.4 | 790.8 |
| Syngas outlet temperature (°C) | 517.6 | 496.5 | 519.3 | 547.1 |
| Process gas pressure drop (bar) | 0.5372 | 0.2482 | 0.4467 | 0.7543 |
| Flue gas exhaust temperature (°C) | 496.9 | 473.1 | 497.7 | 526.1 |
| Draft margin (Pa) | 30.97 | 4.391 | 47.07 | 92.95 |
| Peak carbon activity on the return pipe | 1159 | 705.3 | 1104 | 1827 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 898 °C | 32% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 3% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.09 | -0.04 | +0.00 | -0.95 |
| `equipment_cost_uncertainty` | +0.76 | -0.09 | +0.05 | +0.09 |
| `flue_gas_heat_transfer_uncertainty` | -0.05 | +0.47 | +0.68 | +0.12 |
| `combustor_heat_loss_fraction` | +0.10 | -0.37 | -0.57 | +0.10 |
| `fitted_effectiveness_diameter` | -0.22 | +0.49 | +0.01 | +0.07 |
| `natural_gas_cost_uncertainty` | +0.47 | +0.02 | +0.02 | +0.02 |
| `heat_loss_uncertainty` | +0.15 | -0.33 | -0.20 | +0.02 |
| `bed_radial_conductivity_uncertainty` | -0.04 | +0.26 | -0.21 | +0.12 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.13 | +0.25 | +0.08 | +0.00 |
| `gas_absorption_coefficient` | -0.13 | +0.24 | +0.16 | -0.00 |


## Monte Carlo, design 3

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.038 | 1.832 | 2.222 | 2.785 |
| Methane conversion (%) | 96.53 | 85.37 | 95.12 | 99.72 |
| Hydrogen (kg/day) | 6.574 | 5.876 | 6.49 | 6.666 |
| Peak tube wall temperature (°C) | 891.2 | 845.7 | 887.9 | 929 |
| Average creep life / design life | 354 | 108.1 | 394 | 1648 |
| Peak sleeve temperature (°C) | 935.6 | 900.6 | 934.8 | 963.5 |
| Bed outlet temperature (°C) | 700.7 | 661.9 | 710.5 | 798.6 |
| Syngas outlet temperature (°C) | 531.7 | 510.1 | 534.1 | 563.9 |
| Process gas pressure drop (bar) | 0.4959 | 0.2304 | 0.418 | 0.7129 |
| Flue gas exhaust temperature (°C) | 525.9 | 501.4 | 526.7 | 556.5 |
| Draft margin (Pa) | 60.84 | 38.38 | 73.63 | 113.2 |
| Peak carbon activity on the return pipe | 705.5 | 340.3 | 613.3 | 1178 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 31% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.04 | -0.01 | -0.94 |
| `equipment_cost_uncertainty` | +0.75 | -0.09 | +0.04 | +0.08 |
| `flue_gas_heat_transfer_uncertainty` | -0.05 | +0.46 | +0.71 | +0.11 |
| `combustor_heat_loss_fraction` | +0.11 | -0.34 | -0.56 | +0.11 |
| `fitted_effectiveness_diameter` | -0.23 | +0.53 | +0.02 | +0.07 |
| `natural_gas_cost_uncertainty` | +0.48 | +0.02 | +0.02 | +0.01 |
| `heat_loss_uncertainty` | +0.13 | -0.28 | -0.19 | +0.01 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.14 | +0.27 | +0.08 | -0.01 |
| `bed_radial_conductivity_uncertainty` | -0.05 | +0.25 | -0.17 | +0.12 |
| `gas_absorption_coefficient` | -0.12 | +0.24 | +0.18 | -0.00 |

