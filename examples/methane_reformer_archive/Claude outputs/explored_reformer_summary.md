# Explored reformer design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 1000 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 1000 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 1000 |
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
| Reactor length (bed_length + the part beside the grate) | 1000 mm |
| Methane / hydrogen compressor power | 36 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 1.43 kg |
| Catalyst effective / sieve diameter | 0.97 / 1.39 mm |
| Combustor tube diameter × length | 70 × 139 mm |
| Combustor and cone height | 184 mm |
| Fuel orifice diameter | 2.03 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 605 holes of 2.0 mm |
| Dilution air port area | 2202 mm² |
| Steam / fuel flow | 0.865 / 0.142 g/s |
| Primary / dilution air flow | 3.181 / 3.352 g/s |
| Inlet gauge pressure | 0.99 bar (14.3 psig) |
| Pressurized internal diameter / volume | 85 mm / 5.6 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.007 |
| Methane conversion (%) | 92.79 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.932 |
| Hydrogen leaving the reformer (kg/day) | 6.387 |
| Steam to CO ratio in the syngas | 8.262 |
| Peak tube wall temperature (°C) | 791.2 |
| Creep life / creep design life | 4.189e+05 |
| Peak sleeve temperature (°C) | 828.7 |
| Bed outlet temperature (°C) | 667.6 |
| Syngas outlet temperature (°C) | 329.5 |
| Syngas outlet pressure (bar) | 1.593 |
| Process gas pressure drop (bar) | 0.407 |
| Combustor outlet temperature (°C) | 923.9 |
| Flue gas exhaust temperature (°C) | 536.2 |
| Exhaust heat above 150 °C (kW) | 2.856 |
| Boiler heat needed (kW) | 2.353 |
| Heat into the reformer tube (kW) | 2.411 |
| Heat lost through the insulation (kW) | 0.7092 |
| Fuel heat reaching the reformer (%) | 33.95 |
| Draft (+ blower) available (Pa) | 259.5 |
| Flue gas pressure drop (Pa) | 50.66 |
| Draft margin (Pa) | 208.8 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23 |
| Peak carbon activity on the return pipe | 610.4 |
| Peak tube thermal stress (MPa) | 3.895 |
| Catalyst effectiveness (%) | 19.14 |
| Energy imbalance (%) | 4.417e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2400 | 0.831 | 41.4% |  |
|   of which combustor and burner | 600 | 0.208 | 25.0% | Fixed |
|   of which boiler, base price | 500 | 0.173 | 20.8% | Fixed |
|   of which boiler, size dependent part | 235 | 0.081 | 9.8% | Steam heat (kW) |
|   of which 304 steel, fabricated | 538 | 0.186 | 22.4% | Steel mass |
|   of which catalyst | 115 | 0.040 | 4.8% | Catalyst mass |
|   of which insulation | 162 | 0.056 | 6.8% | Insulation volume |
|   of which blower | 250 | 0.087 | 10.4% | Fixed |
| Feed gas | 1512 | 0.523 | 26.1% | Methane feed |
| Fuel gas | 1227 | 0.425 | 21.2% | Fuel flow |
| Boiler gas | 508 | 0.176 | 8.8% | Steam flow |
| Water | 93 | 0.032 | 1.6% | Steam flow |
| Blower electricity | 12 | 0.004 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 43 | 0.015 | 0.7% | Methane feed and inlet pressure |
| **Total** | 5796 | 2.007 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 9.5 |
| Blower, available | 250.0 |
| Annulus friction | -25.5 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -8.0 |
| Turns around the cone | -13.7 |
| Chimney | -0.8 |
| **Margin** | 208.8 |

The blower runs at 41 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.007 | 1.776 | 2.189 | 2.807 |
| Methane conversion (%) | 92.79 | 80.23 | 91.08 | 99.06 |
| Hydrogen, after the WGS reactor if there is one (kg/day) | 6.932 | 6.006 | 6.807 | 7.376 |
| Peak tube wall temperature (°C) | 791.2 | 749.6 | 789.1 | 832 |
| Creep life / creep design life | 4.189e+05 | 5.262e+04 | 4.658e+05 | 4.092e+06 |
| Peak sleeve temperature (°C) | 828.7 | 795.1 | 827.4 | 862.9 |
| Bed outlet temperature (°C) | 667.6 | 632.6 | 674.3 | 749 |
| Syngas outlet temperature (°C) | 329.5 | 314.6 | 330.8 | 349.2 |
| Process gas pressure drop (bar) | 0.407 | 0.1908 | 0.3471 | 0.5817 |
| Flue gas exhaust temperature (°C) | 536.2 | 510.9 | 536.2 | 563.7 |
| Draft margin (Pa) | 208.8 | 204 | 210.8 | 217.7 |
| Peak carbon activity on the return pipe | 610.4 | 341.3 | 575.2 | 1079 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 5% |
| Tube wall above its sizing temperature, 800 °C | 31% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 2% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.03 | -0.00 | -0.82 |
| `flue_gas_heat_transfer_uncertainty` | -0.21 | +0.59 | +0.79 | +0.07 |
| `equipment_cost_uncertainty` | +0.71 | -0.08 | +0.04 | +0.06 |
| `combustor_heat_loss_fraction` | +0.17 | -0.35 | -0.49 | +0.13 |
| `fitted_effectiveness_diameter` | -0.26 | +0.43 | -0.01 | +0.05 |
| `natural_gas_cost_uncertainty` | +0.43 | +0.00 | +0.01 | +0.00 |
| `cone_tip_loss_coefficient` | +0.04 | -0.00 | +0.03 | -0.42 |
| `heat_loss_uncertainty` | +0.21 | -0.33 | -0.25 | -0.00 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.04 | -0.01 | -0.26 |
| `bed_radial_conductivity_uncertainty` | -0.11 | +0.26 | -0.10 | +0.11 |
