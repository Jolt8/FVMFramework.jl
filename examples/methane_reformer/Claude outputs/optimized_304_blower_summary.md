# Optimized reformer (304 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

8 searches of 3000 designs over the full ranges, then 8 of 1500 around the best one, 115 s. Results use 400 stations.

Objectives of the independent searches: 1.972, 1.972, 1.972, 1.972, 1.972, 1.972, 1.973, 1.973.

## Refined searches

| Search | Length (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|
| 1 | 1111 | 1.9775 | 1.9827 | 94.5 | 799 |
| 2 | 1145 | 1.9775 | 1.9825 | 95.4 | 799 |
| 3 | 1075 | 1.9776 | 1.9827 | 95.0 | 799 |
| 4 | 1110 | 1.9789 | 1.9840 | 94.7 | 799 |
| 5 | 1171 | 1.9790 | 1.9839 | 95.9 | 799 |
| 6 | 1134 | 1.9793 | 1.9845 | 94.9 | 798 |
| 7 | 1079 | 1.9806 | 1.9856 | 95.2 | 798 |
| 8 | 1083 | 1.9807 | 1.9855 | 95.7 | 799 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 4.382 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.778 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.65 | 4 | – |  |
| `bed_length` | 0.3 | 1.105 | 2 | m |  |

## Best design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 1111 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 1111 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 1111 |
| Bottom end cap, flat disc | – | 88.9 | 3.2 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 304. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Return pipe plug diameter | 60.3 mm, leaves a 4.2 mm gap |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 3.2 mm |
| Bed gap | 5.8 mm |
| Reactor length (bed_length + the part beside the grate) | 1111 mm |
| Methane / hydrogen compressor power | 36 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.59 kg |
| Catalyst effective / sieve diameter | 0.97 / 1.39 mm |
| Combustor tube diameter × length | 68 × 136 mm |
| Combustor and cone height | 181 mm |
| Fuel orifice diameter | 1.99 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 579 holes of 2.0 mm |
| Dilution air port area | 2075 mm² |
| Steam / fuel flow | 0.861 / 0.136 g/s |
| Primary / dilution air flow | 3.042 / 3.159 g/s |
| Inlet gauge pressure | 0.99 bar (14.3 psig) |
| Pressurized internal diameter / volume | 85 mm / 6.3 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.983 |
| Methane conversion (%) | 94.5 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.055 |
| Hydrogen leaving the reformer (kg/day) | 6.477 |
| Steam to CO ratio in the syngas | 7.71 |
| Peak tube wall temperature (°C) | 798.9 |
| Creep life / creep design life | 2.791e+05 |
| Peak sleeve temperature (°C) | 835.4 |
| Bed outlet temperature (°C) | 677.6 |
| Syngas outlet temperature (°C) | 321 |
| Syngas outlet pressure (bar) | 1.543 |
| Process gas pressure drop (bar) | 0.4567 |
| Combustor outlet temperature (°C) | 929.8 |
| Flue gas exhaust temperature (°C) | 509.8 |
| Exhaust heat above 150 °C (kW) | 2.519 |
| Boiler heat needed (kW) | 2.343 |
| Heat into the reformer tube (kW) | 2.429 |
| Heat lost through the insulation (kW) | 0.774 |
| Fuel heat reaching the reformer (%) | 35.77 |
| Draft (+ blower) available (Pa) | 260.2 |
| Flue gas pressure drop (Pa) | 50.01 |
| Draft margin (Pa) | 210.2 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 22.55 |
| Peak carbon activity on the return pipe | 668.6 |
| Peak tube thermal stress (MPa) | 3.845 |
| Catalyst effectiveness (%) | 19.14 |
| Energy imbalance (%) | -1.022e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2488 | 0.847 | 42.7% |  |
|   of which combustor and burner | 600 | 0.204 | 24.1% | Fixed |
|   of which boiler, base price | 500 | 0.170 | 20.1% | Fixed |
|   of which boiler, size dependent part | 234 | 0.080 | 9.4% | Steam heat (kW) |
|   of which 304 steel, fabricated | 597 | 0.203 | 24.0% | Steel mass |
|   of which catalyst | 127 | 0.043 | 5.1% | Catalyst mass |
|   of which insulation | 180 | 0.061 | 7.2% | Insulation volume |
|   of which blower | 250 | 0.085 | 10.0% | Fixed |
| Feed gas | 1512 | 0.514 | 25.9% | Methane feed |
| Fuel gas | 1173 | 0.399 | 20.1% | Fuel flow |
| Boiler gas | 506 | 0.172 | 8.7% | Steam flow |
| Water | 93 | 0.032 | 1.6% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 43 | 0.015 | 0.7% | Methane feed and inlet pressure |
| **Total** | 5828 | 1.983 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 10.2 |
| Blower, available | 250.0 |
| Annulus friction | -26.1 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.9 |
| Turns around the cone | -12.5 |
| Chimney | -0.7 |
| **Margin** | 210.2 |

The blower runs at 40 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, best design

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.967 | 1.754 | 2.148 | 2.746 |
| Methane conversion (%) | 95.28 | 83.12 | 93.57 | 99.73 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.11 | 6.224 | 6.987 | 7.419 |
| Peak tube wall temperature (°C) | 801.9 | 757.4 | 799.6 | 858.3 |
| Creep life / creep design life | 2.395e+05 | 1.497e+04 | 2.699e+05 | 2.632e+06 |
| Peak sleeve temperature (°C) | 837.1 | 802.2 | 836 | 877.5 |
| Bed outlet temperature (°C) | 684.1 | 642 | 688.7 | 796.8 |
| Syngas outlet temperature (°C) | 317.2 | 302.3 | 318.3 | 336.3 |
| Process gas pressure drop (bar) | 0.4567 | 0.213 | 0.3902 | 0.6638 |
| Flue gas exhaust temperature (°C) | 508.4 | 483.4 | 508.5 | 536.7 |
| Draft margin (Pa) | 210.2 | 205.5 | 212.2 | 219.1 |
| Peak carbon activity on the return pipe | 642.8 | 367.4 | 617.8 | 1326 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 3% |
| Tube wall above its sizing temperature, 800 °C | 49% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 8% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.08 | -0.03 | -0.00 | -0.85 |
| `flue_gas_heat_transfer_uncertainty` | -0.17 | +0.58 | +0.78 | +0.07 |
| `equipment_cost_uncertainty` | +0.74 | -0.08 | +0.02 | +0.07 |
| `combustor_heat_loss_fraction` | +0.16 | -0.35 | -0.50 | +0.13 |
| `fitted_effectiveness_diameter` | -0.24 | +0.43 | +0.05 | +0.05 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.00 | +0.02 | +0.01 |
| `cone_tip_loss_coefficient` | +0.04 | -0.01 | +0.03 | -0.39 |
| `heat_loss_uncertainty` | +0.21 | -0.36 | -0.30 | +0.01 |
| `bed_radial_conductivity_uncertainty` | -0.09 | +0.25 | -0.04 | +0.11 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.04 | -0.01 | -0.24 |

