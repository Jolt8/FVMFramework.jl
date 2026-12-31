# Optimized reformer (hydrogen at any pressure, blower, 0.35 g/s of methane)

8 searches of 6000 designs over the full ranges, then 8 of 3000 around the best one, 171 s. Results use 400 stations.

Objectives of the independent full range searches: 1.785, 1.786, 1.787, 1.788, 1.791, 1.799, 1.808, 1.821.

## Refined searches

| Search | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|
| 1 | 1.7671 | 1.7688 | 94.6 | 895 |
| 2 | 1.7717 | 1.7734 | 95.3 | 898 |
| 3 | 1.7782 | 1.7797 | 96.0 | 885 |
| 4 | 1.7794 | 1.7811 | 94.2 | 896 |
| 5 | 1.7865 | 1.7880 | 95.9 | 890 |
| 6 | 1.7954 | 1.7973 | 94.3 | 886 |
| 7 | 1.7999 | 1.8013 | 96.3 | 877 |
| 8 | 1.8041 | 1.8055 | 96.0 | 870 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `guessed_flue_gas_max_wall_temperature` | 1023 | 1171 | 1173 | K | **at its bound** |
| `steam_to_carbon_ratio` | 2.5 | 3.973 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.225 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.315 | 3 | – |  |
| `combustor_section_inlet_mass_flux` | 0.3 | 3.911 | 6 | kg/(m²·s) |  |
| `reformer_inlet_pressure` | 1.5e+05 | 2.24e+05 | 3e+05 | Pa |  |
| `catalyst_mass_per_molar_methane_feed` | 20 | 103.9 | 600 | kg/(mol/s) |  |
| `reformer_gap_to_effective_catalyst_diameter_ratio` | 6 | 6.38 | 30 | – |  |
| `reformer_section_inlet_superficial_mass_flux` | 0.2 | 0.9673 | 3 | kg/(m²·s) |  |
| `syngas_return_section_inlet_mass_flux` | 0.3 | 0.3205 | 30 | kg/(m²·s) |  |

## Best design

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 87.2 / 89.2 mm |
| Reformer tube inner / outer diameter | 102.3 / 105.3 mm (1.50 mm wall) |
| End cap thickness | 5.9 mm |
| Bed gap | 6.6 mm |
| Reactor length | 1158 mm |
| Methane / hydrogen compressor power | 84 / 0 W |
| Flue gas gap / sleeve inner diameter | 6.9 / 119.1 mm |
| Insulation outer diameter | 262 mm |
| Catalyst mass | 2.27 kg |
| Catalyst effective / sieve diameter | 1.03 / 1.47 mm |
| Combustor tube diameter × length | 89 × 178 mm |
| Combustor and cone height | 231 mm |
| Fuel orifice diameter | 2.60 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 989 holes of 2.0 mm |
| Dilution air port area | 2664 mm² |
| Steam / fuel flow | 1.562 / 0.232 g/s |
| Primary / dilution air flow | 5.195 / 4.055 g/s |
| Inlet gauge pressure | 1.23 bar (17.8 psig) |
| Pressurized internal diameter / volume | 102 mm / 9.5 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.769 |
| Methane conversion (%) | 94.62 |
| Hydrogen (kg/day) | 12.8 |
| Peak tube wall temperature (°C) | 895.5 |
| Average creep life / design life | 33.58 |
| Peak sleeve temperature (°C) | 944.6 |
| Bed outlet temperature (°C) | 696.2 |
| Syngas outlet temperature (°C) | 515 |
| Syngas outlet pressure (bar) | 1.594 |
| Process gas pressure drop (bar) | 0.6463 |
| Combustor outlet temperature (°C) | 1040 |
| Flue gas exhaust temperature (°C) | 552.5 |
| Exhaust heat above 150 °C (kW) | 4.266 |
| Boiler heat needed (kW) | 5.352 |
| Heat into the reformer tube (kW) | 4.737 |
| Heat lost through the insulation (kW) | 0.9428 |
| Fuel heat reaching the reformer (%) | 40.85 |
| Draft (+ blower) available (Pa) | 275.9 |
| Flue gas pressure drop (Pa) | 206.4 |
| Draft margin (Pa) | 69.53 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 30.73 |
| Peak carbon activity on the return pipe | 990.4 |
| Peak tube thermal stress (MPa) | 4.545 |
| Catalyst effectiveness (%) | 18.16 |
| Energy imbalance (%) | 9.569e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2968 | 0.557 | 31.5% |  |
|   of which combustor and burner | 600 | 0.113 | 20.2% | Fixed |
|   of which boiler, base price | 500 | 0.094 | 16.8% | Fixed |
|   of which boiler, size dependent part | 535 | 0.100 | 18.0% | Steam heat (kW) |
|   of which 310S steel, fabricated | 586 | 0.110 | 19.7% | Steel mass |
|   of which catalyst | 181 | 0.034 | 6.1% | Catalyst mass |
|   of which insulation | 196 | 0.037 | 6.6% | Insulation volume |
|   of which chimney | 120 | 0.023 | 4.0% | Chimney height, not reactor size |
|   of which blower | 250 | 0.047 | 8.4% | Fixed |
| Feed gas | 3024 | 0.567 | 32.1% | Methane feed |
| Fuel gas | 2003 | 0.376 | 21.2% | Fuel flow |
| Boiler gas | 1156 | 0.217 | 12.3% | Steam flow |
| Water | 169 | 0.032 | 1.8% | Steam flow |
| Blower electricity | 12 | 0.002 | 0.1% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 101 | 0.019 | 1.1% | Methane feed and inlet pressure |
| **Total** | 9433 | 1.769 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 25.9 |
| Blower, available | 250.0 |
| Annulus friction | -144.3 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.8 |
| Turns around the cone | -49.3 |
| Chimney | -3.2 |
| **Margin** | 69.5 |

The blower runs at 180 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, design 1

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.764 | 1.6 | 1.917 | 2.353 |
| Methane conversion (%) | 95.02 | 84.42 | 93.49 | 99.42 |
| Hydrogen (kg/day) | 12.84 | 11.56 | 12.65 | 13.13 |
| Peak tube wall temperature (°C) | 896.8 | 848.9 | 893.7 | 938.6 |
| Average creep life / design life | 32.26 | 9.525 | 35.42 | 145.9 |
| Peak sleeve temperature (°C) | 945.3 | 906.8 | 944.5 | 978.3 |
| Bed outlet temperature (°C) | 699.8 | 662.6 | 709.4 | 789.7 |
| Syngas outlet temperature (°C) | 514.4 | 492.3 | 515.7 | 545.5 |
| Process gas pressure drop (bar) | 0.6437 | 0.2979 | 0.5407 | 0.9261 |
| Flue gas exhaust temperature (°C) | 550.8 | 524.3 | 551.5 | 584 |
| Draft margin (Pa) | 69.45 | 47.23 | 81.66 | 117.7 |
| Peak carbon activity on the return pipe | 960.6 | 532.2 | 930.5 | 1730 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 897 °C | 45% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.00 | -0.91 |
| `flue_gas_heat_transfer_uncertainty` | -0.10 | +0.54 | +0.73 | +0.11 |
| `equipment_cost_uncertainty` | +0.62 | -0.08 | +0.05 | +0.07 |
| `natural_gas_cost_uncertainty` | +0.61 | +0.03 | +0.01 | +0.01 |
| `combustor_heat_loss_fraction` | +0.12 | -0.36 | -0.51 | +0.11 |
| `fitted_effectiveness_diameter` | -0.20 | +0.47 | -0.03 | +0.06 |
| `heat_loss_uncertainty` | +0.15 | -0.28 | -0.17 | +0.00 |
| `gas_absorption_coefficient` | -0.14 | +0.28 | +0.18 | +0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.27 |
| `bed_radial_conductivity_uncertainty` | -0.06 | +0.27 | -0.22 | +0.12 |


## Monte Carlo, design 2

500 runs, 8 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.768 | 1.607 | 1.916 | 2.346 |
| Methane conversion (%) | 95.73 | 85.66 | 94.36 | 99.49 |
| Hydrogen (kg/day) | 12.91 | 11.71 | 12.75 | 13.14 |
| Peak tube wall temperature (°C) | 899.1 | 852.7 | 895.1 | 937.5 |
| Average creep life / design life | 32.36 | 10.55 | 36.58 | 139.2 |
| Peak sleeve temperature (°C) | 941.7 | 905.8 | 940.2 | 971.8 |
| Bed outlet temperature (°C) | 702.7 | 665.3 | 710.7 | 795.5 |
| Syngas outlet temperature (°C) | 497.2 | 475.6 | 497.8 | 526.1 |
| Process gas pressure drop (bar) | 0.5984 | 0.2778 | 0.5002 | 0.8351 |
| Flue gas exhaust temperature (°C) | 503.7 | 479.3 | 504.6 | 533.7 |
| Draft margin (Pa) | 12.4 | -16.02 | 29.36 | 78.63 |
| Peak carbon activity on the return pipe | 927.7 | 602.4 | 991.4 | 1747 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 900 °C | 44% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 16% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.04 | -0.00 | -0.94 |
| `flue_gas_heat_transfer_uncertainty` | -0.06 | +0.49 | +0.70 | +0.12 |
| `equipment_cost_uncertainty` | +0.65 | -0.09 | +0.05 | +0.08 |
| `natural_gas_cost_uncertainty` | +0.59 | +0.01 | +0.02 | +0.02 |
| `combustor_heat_loss_fraction` | +0.10 | -0.38 | -0.55 | +0.10 |
| `fitted_effectiveness_diameter` | -0.20 | +0.46 | +0.01 | +0.07 |
| `heat_loss_uncertainty` | +0.16 | -0.32 | -0.20 | +0.02 |
| `gas_absorption_coefficient` | -0.14 | +0.28 | +0.19 | +0.00 |
| `bed_radial_conductivity_uncertainty` | -0.05 | +0.27 | -0.22 | +0.12 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.13 | +0.23 | +0.08 | -0.01 |


## Monte Carlo, design 3

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.775 | 1.616 | 1.933 | 2.36 |
| Methane conversion (%) | 96.42 | 85.87 | 94.95 | 99.77 |
| Hydrogen (kg/day) | 12.96 | 11.74 | 12.8 | 13.14 |
| Peak tube wall temperature (°C) | 887.1 | 839.2 | 885 | 933.9 |
| Average creep life / design life | 38.83 | 9.8 | 41.43 | 179.5 |
| Peak sleeve temperature (°C) | 931.7 | 893.7 | 931.5 | 967 |
| Bed outlet temperature (°C) | 714.9 | 671.8 | 722.4 | 826.9 |
| Syngas outlet temperature (°C) | 514.5 | 492 | 515.6 | 546.3 |
| Process gas pressure drop (bar) | 0.6269 | 0.2917 | 0.5295 | 0.902 |
| Flue gas exhaust temperature (°C) | 556.2 | 532.4 | 557.5 | 588.4 |
| Draft margin (Pa) | 38.42 | 12.46 | 52.38 | 94.28 |
| Peak carbon activity on the return pipe | 1035 | 597.7 | 1061 | 2010 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 894 °C | 37% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 1% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.04 | -0.01 | -0.91 |
| `flue_gas_heat_transfer_uncertainty` | -0.08 | +0.54 | +0.75 | +0.10 |
| `natural_gas_cost_uncertainty` | +0.62 | +0.02 | +0.02 | +0.01 |
| `equipment_cost_uncertainty` | +0.62 | -0.08 | +0.03 | +0.08 |
| `combustor_heat_loss_fraction` | +0.11 | -0.36 | -0.52 | +0.11 |
| `fitted_effectiveness_diameter` | -0.19 | +0.46 | +0.02 | +0.06 |
| `heat_loss_uncertainty` | +0.14 | -0.28 | -0.20 | +0.01 |
| `gas_absorption_coefficient` | -0.13 | +0.28 | +0.21 | +0.01 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.03 | -0.27 |
| `bed_radial_conductivity_uncertainty` | -0.05 | +0.26 | -0.13 | +0.11 |

