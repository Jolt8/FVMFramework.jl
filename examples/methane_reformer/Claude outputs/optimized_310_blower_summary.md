# Optimized reformer (310 stainless, hydrogen at any pressure, blower, 0.175 g/s of methane)

8 searches of 3000 designs over the full ranges, then 8 of 1500 around the best one, 106 s. Results use 400 stations.

Objectives of the independent searches: 1.899, 1.900, 1.900, 1.900, 1.900, 1.900, 1.900, 1.900.

## Refined searches

| Search | Length (mm) | Objective | Cost (USD/kg H2) | Conversion (%) | Peak tube wall (°C) |
|---|---|---|---|---|---|
| 1 | 741 | 1.9043 | 1.9085 | 96.3 | 899 |
| 2 | 742 | 1.9046 | 1.9088 | 96.1 | 899 |
| 3 | 768 | 1.9057 | 1.9099 | 96.7 | 898 |
| 4 | 753 | 1.9058 | 1.9101 | 95.8 | 898 |
| 5 | 774 | 1.9061 | 1.9102 | 96.8 | 898 |
| 6 | 727 | 1.9070 | 1.9114 | 95.6 | 898 |
| 7 | 764 | 1.9070 | 1.9109 | 97.1 | 899 |
| 8 | 812 | 1.9073 | 1.9113 | 97.3 | 898 |

Objective = cost + penalties. If it's clearly above the cost, that search never found a design inside every limit.

## Best design variables

| Variable | Min | Best | Max | Unit | |
|---|---|---|---|---|---|
| `steam_to_carbon_ratio` | 2.5 | 3.529 | 6 | – |  |
| `extra_fuel_mass_flow_fraction_over_ideal_SMR_reaction_heat` | 1.3 | 3.754 | 6 | – |  |
| `excess_air_ratio` | 1.1 | 2.26 | 4 | – |  |
| `bed_length` | 0.3 | 0.7347 | 2 | m |  |

## Best design

### Cut list

| Part (310 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 741 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 741 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 741 |
| Bottom end cap, flat disc | – | 88.9 | 2.8 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 310. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Return pipe plug diameter | 60.3 mm, leaves a 4.2 mm gap |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.8 mm |
| Bed gap | 5.8 mm |
| Reactor length (bed_length + the part beside the grate) | 741 mm |
| Methane / hydrogen compressor power | 36 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.06 kg |
| Catalyst effective / sieve diameter | 0.97 / 1.39 mm |
| Combustor tube diameter × length | 68 × 136 mm |
| Combustor and cone height | 180 mm |
| Fuel orifice diameter | 1.98 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 575 holes of 2.0 mm |
| Dilution air port area | 1467 mm² |
| Steam / fuel flow | 0.694 / 0.135 g/s |
| Primary / dilution air flow | 3.023 / 2.233 g/s |
| Inlet gauge pressure | 0.99 bar (14.3 psig) |
| Pressurized internal diameter / volume | 85 mm / 4.2 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.908 |
| Methane conversion (%) | 96.26 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.134 |
| Hydrogen leaving the reformer (kg/day) | 6.375 |
| Steam to CO ratio in the syngas | 4.241 |
| Peak tube wall temperature (°C) | 898.8 |
| Creep life / creep design life | 3.316e+04 |
| Peak sleeve temperature (°C) | 941.3 |
| Bed outlet temperature (°C) | 725.7 |
| Syngas outlet temperature (°C) | 353.9 |
| Syngas outlet pressure (bar) | 1.748 |
| Process gas pressure drop (bar) | 0.2521 |
| Combustor outlet temperature (°C) | 1061 |
| Flue gas exhaust temperature (°C) | 593.4 |
| Exhaust heat above 150 °C (kW) | 2.689 |
| Boiler heat needed (kW) | 1.887 |
| Heat into the reformer tube (kW) | 2.536 |
| Heat lost through the insulation (kW) | 0.5793 |
| Fuel heat reaching the reformer (%) | 37.59 |
| Draft (+ blower) available (Pa) | 257.6 |
| Flue gas pressure drop (Pa) | 37.58 |
| Draft margin (Pa) | 220 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.61 |
| Peak carbon activity on the return pipe | 1860 |
| Peak tube thermal stress (MPa) | 5.08 |
| Catalyst effectiveness (%) | 19.14 |
| Energy imbalance (%) | 1.095e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2457 | 0.827 | 43.3% |  |
|   of which combustor and burner | 600 | 0.202 | 24.4% | Fixed |
|   of which boiler, base price | 500 | 0.168 | 20.3% | Fixed |
|   of which boiler, size dependent part | 189 | 0.063 | 7.7% | Steam heat (kW) |
|   of which 310 steel, fabricated | 714 | 0.240 | 29.0% | Steel mass |
|   of which catalyst | 85 | 0.029 | 3.5% | Catalyst mass |
|   of which insulation | 120 | 0.040 | 4.9% | Insulation volume |
|   of which blower | 250 | 0.084 | 10.2% | Fixed |
| Feed gas | 1512 | 0.509 | 26.7% | Methane feed |
| Fuel gas | 1166 | 0.392 | 20.5% | Fuel flow |
| Boiler gas | 408 | 0.137 | 7.2% | Steam flow |
| Water | 75 | 0.025 | 1.3% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 43 | 0.015 | 0.8% | Methane feed and inlet pressure |
| **Total** | 5673 | 1.908 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 7.6 |
| Blower, available | 250.0 |
| Annulus friction | -17.5 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.7 |
| Turns around the cone | -10.1 |
| Chimney | -0.6 |
| **Margin** | 220.0 |

The blower runs at 30 Pa and draws 10 W.

Limits crossed by the nominal design: none


## Monte Carlo, best design

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.896 | 1.684 | 2.055 | 2.596 |
| Methane conversion (%) | 96.92 | 86.21 | 96.08 | 99.97 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 7.18 | 6.41 | 7.121 | 7.377 |
| Peak tube wall temperature (°C) | 902.2 | 846.2 | 900.5 | 986 |
| Creep life / creep design life | 2.971e+04 | 2322 | 3.141e+04 | 2.013e+05 |
| Peak sleeve temperature (°C) | 943.3 | 899.3 | 942 | 1005 |
| Bed outlet temperature (°C) | 734 | 679.7 | 742.6 | 928.1 |
| Syngas outlet temperature (°C) | 350.2 | 333.6 | 351.5 | 371.7 |
| Process gas pressure drop (bar) | 0.2522 | 0.12 | 0.2186 | 0.3783 |
| Flue gas exhaust temperature (°C) | 591.8 | 564.1 | 592.2 | 623.3 |
| Draft margin (Pa) | 220 | 216.4 | 221.4 | 226.2 |
| Peak carbon activity on the return pipe | 1652 | 962.8 | 1633 | 3605 |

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
| `flue_gas_friction_uncertainty` | -0.08 | -0.04 | -0.01 | -0.80 |
| `flue_gas_heat_transfer_uncertainty` | -0.14 | +0.61 | +0.80 | +0.06 |
| `equipment_cost_uncertainty` | +0.76 | -0.07 | +0.00 | +0.06 |
| `combustor_heat_loss_fraction` | +0.13 | -0.35 | -0.47 | +0.15 |
| `cone_tip_loss_coefficient` | +0.04 | -0.01 | +0.02 | -0.44 |
| `natural_gas_cost_uncertainty` | +0.44 | +0.01 | +0.02 | +0.00 |
| `fitted_effectiveness_diameter` | -0.19 | +0.35 | +0.07 | +0.04 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.33 | +0.02 | +0.11 |
| `heat_loss_uncertainty` | +0.16 | -0.30 | -0.25 | -0.00 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.04 | -0.01 | -0.27 |

