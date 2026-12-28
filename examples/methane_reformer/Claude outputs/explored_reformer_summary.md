# Explored reformer design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 800 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 800 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 800 |
| Bottom end cap, flat disc | – | 88.9 | 2.7 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 304. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Return pipe plug diameter | 60.3 mm, leaves a 4.2 mm gap |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.7 mm |
| Bed gap | 5.8 mm |
| Reactor length | 800 mm |
| Methane / hydrogen compressor power | 26 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.15 kg |
| Catalyst effective / sieve diameter | 0.96 / 1.37 mm |
| Combustor tube diameter × length | 70 × 139 mm |
| Combustor and cone height | 184 mm |
| Fuel orifice diameter | 2.03 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 605 holes of 2.0 mm |
| Dilution air port area | 2089 mm² |
| Steam / fuel flow | 0.924 / 0.142 g/s |
| Primary / dilution air flow | 3.181 / 3.181 g/s |
| Inlet gauge pressure | 0.64 bar (9.2 psig) |
| Pressurized internal diameter / volume | 85 mm / 4.5 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.015 |
| Methane conversion (%) | 90.3 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.763 |
| Hydrogen leaving the reformer (kg/day) | 6.311 |
| Steam to CO ratio in the syngas | 10.95 |
| Peak tube wall temperature (°C) | 789.4 |
| Creep life / creep design life | 3.669e+06 |
| Peak sleeve temperature (°C) | 835.4 |
| Bed outlet temperature (°C) | 638.4 |
| Syngas outlet temperature (°C) | 343.6 |
| Syngas outlet pressure (bar) | 1.222 |
| Process gas pressure drop (bar) | 0.428 |
| Combustor outlet temperature (°C) | 944.6 |
| Flue gas exhaust temperature (°C) | 567.7 |
| Exhaust heat above 150 °C (kW) | 3.025 |
| Boiler heat needed (kW) | 2.513 |
| Heat into the reformer tube (kW) | 2.397 |
| Heat lost through the insulation (kW) | 0.5768 |
| Fuel heat reaching the reformer (%) | 33.76 |
| Draft (+ blower) available (Pa) | 258 |
| Flue gas pressure drop (Pa) | 45.21 |
| Draft margin (Pa) | 212.7 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.2 |
| Peak carbon activity on the return pipe | 269.5 |
| Peak tube thermal stress (MPa) | 4.701 |
| Catalyst effectiveness (%) | 19.44 |
| Energy imbalance (%) | 5.205e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2254 | 0.800 | 39.7% |  |
|   of which combustor and burner | 600 | 0.213 | 26.6% | Fixed |
|   of which boiler, base price | 500 | 0.177 | 22.2% | Fixed |
|   of which boiler, size dependent part | 251 | 0.089 | 11.2% | Steam heat (kW) |
|   of which 304 steel, fabricated | 431 | 0.153 | 19.1% | Steel mass |
|   of which catalyst | 92 | 0.033 | 4.1% | Catalyst mass |
|   of which insulation | 130 | 0.046 | 5.8% | Insulation volume |
|   of which blower | 250 | 0.089 | 11.1% | Fixed |
| Feed gas | 1512 | 0.537 | 26.6% | Methane feed |
| Fuel gas | 1227 | 0.435 | 21.6% | Fuel flow |
| Boiler gas | 543 | 0.193 | 9.6% | Steam flow |
| Water | 100 | 0.035 | 1.8% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 31 | 0.011 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5678 | 2.015 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 8.0 |
| Blower, available | 250.0 |
| Annulus friction | -20.7 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.7 |
| Turns around the cone | -13.2 |
| Chimney | -0.8 |
| **Margin** | 212.7 |

The blower runs at 37 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 2 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.015 | 1.772 | 2.212 | 2.848 |
| Methane conversion (%) | 90.3 | 76.77 | 88.4 | 98.13 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.763 | 5.754 | 6.616 | 7.327 |
| Peak tube wall temperature (°C) | 789.4 | 746.8 | 787.1 | 830.3 |
| Creep life / creep design life | 3.669e+06 | 4.217e+05 | 4.156e+06 | 4.194e+07 |
| Peak sleeve temperature (°C) | 835.4 | 799.4 | 834.7 | 867.7 |
| Bed outlet temperature (°C) | 638.4 | 609.1 | 648.1 | 711.1 |
| Syngas outlet temperature (°C) | 343.6 | 328.3 | 345.5 | 365.5 |
| Process gas pressure drop (bar) | 0.428 | 0.1975 | 0.3619 | 0.6264 |
| Flue gas exhaust temperature (°C) | 567.7 | 541.4 | 567.7 | 597.1 |
| Draft margin (Pa) | 212.7 | 208.6 | 214.4 | 220.1 |
| Peak carbon activity on the return pipe | 269.5 | 175.8 | 296.3 | 540.1 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 11% |
| Tube wall above its sizing temperature, 800 °C | 31% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 4% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_heat_transfer_uncertainty` | -0.24 | +0.59 | +0.78 | +0.08 |
| `flue_gas_friction_uncertainty` | -0.05 | -0.05 | +0.00 | -0.78 |
| `equipment_cost_uncertainty` | +0.67 | -0.07 | +0.06 | +0.05 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.47 |
| `fitted_effectiveness_diameter` | -0.29 | +0.46 | -0.10 | +0.06 |
| `combustor_heat_loss_fraction` | +0.18 | -0.32 | -0.46 | +0.14 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.01 | +0.01 | -0.01 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.04 | +0.00 | -0.29 |
| `bed_radial_conductivity_uncertainty` | -0.13 | +0.28 | -0.17 | +0.12 |
| `heat_loss_uncertainty` | +0.20 | -0.27 | -0.18 | -0.02 |
