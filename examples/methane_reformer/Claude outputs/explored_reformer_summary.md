# Explored reformer design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 5S | 73.0 | 2.11 | 68.8 | 686 |
| Reformer tube | NPS 3 5S | 88.9 | 2.11 | 84.7 | 686 |
| Sleeve | NPS 4 5S | 114.3 | 2.11 | 110.1 | 686 |
| Bottom end cap, flat disc | – | 88.9 | 2.7 thick | – | – |

Grate: the bottom 6 mm of the return pipe is perforated, with holes smaller than the catalyst (1.4 mm sieve size).

Steel: 304. Pipes: return 2-1/2 5S, reformer 3 5S, sleeve 4 5S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 68.8 / 73.0 mm |
| Reformer tube inner / outer diameter | 84.7 / 88.9 mm (2.11 mm wall) |
| End cap thickness | 2.7 mm |
| Bed gap | 5.8 mm |
| Reactor length | 686 mm |
| Methane / hydrogen compressor power | 26 / 0 W |
| Flue gas gap / sleeve inner diameter | 10.6 / 110.1 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 0.98 kg |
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
| Pressurized internal diameter / volume | 85 mm / 3.9 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.303 |
| Methane conversion (%) | 84.83 |
| Hydrogen (kg/day) | 5.982 |
| Peak tube wall temperature (°C) | 781.4 |
| Creep life / creep design life | 5.713e+06 |
| Peak sleeve temperature (°C) | 830.9 |
| Bed outlet temperature (°C) | 619.1 |
| Syngas outlet temperature (°C) | 513 |
| Syngas outlet pressure (bar) | 1.266 |
| Process gas pressure drop (bar) | 0.3837 |
| Combustor outlet temperature (°C) | 944.6 |
| Flue gas exhaust temperature (°C) | 614.6 |
| Exhaust heat above 150 °C (kW) | 3.383 |
| Boiler heat needed (kW) | 3.165 |
| Heat into the reformer tube (kW) | 2.101 |
| Heat lost through the insulation (kW) | 0.5151 |
| Fuel heat reaching the reformer (%) | 29.58 |
| Draft (+ blower) available (Pa) | 257.1 |
| Flue gas pressure drop (Pa) | 42.86 |
| Draft margin (Pa) | 214.2 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.2 |
| Peak carbon activity on the return pipe | 213.1 |
| Peak tube thermal stress (MPa) | 4.973 |
| Catalyst effectiveness (%) | 19.44 |
| Energy imbalance (%) | -8.809e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2174 | 0.872 | 37.9% |  |
|   of which combustor and burner | 600 | 0.241 | 27.6% | Fixed |
|   of which boiler, base price | 500 | 0.201 | 23.0% | Fixed |
|   of which boiler, size dependent part | 317 | 0.127 | 14.6% | Steam heat (kW) |
|   of which 304 steel, fabricated | 318 | 0.128 | 14.6% | Steel mass |
|   of which catalyst | 79 | 0.032 | 3.6% | Catalyst mass |
|   of which insulation | 111 | 0.045 | 5.1% | Insulation volume |
|   of which blower | 250 | 0.100 | 11.5% | Fixed |
| Feed gas | 1512 | 0.607 | 26.3% | Methane feed |
| Fuel gas | 1227 | 0.492 | 21.4% | Fuel flow |
| Boiler gas | 684 | 0.274 | 11.9% | Steam flow |
| Water | 100 | 0.040 | 1.7% | Steam flow |
| Blower electricity | 12 | 0.005 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 31 | 0.012 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5739 | 2.303 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 7.1 |
| Blower, available | 250.0 |
| Annulus friction | -18.3 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.7 |
| Turns around the cone | -13.2 |
| Chimney | -0.9 |
| **Margin** | 214.2 |

The blower runs at 36 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 0 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.303 | 2.034 | 2.531 | 3.273 |
| Methane conversion (%) | 84.83 | 71.82 | 82.75 | 92.77 |
| Hydrogen (kg/day) | 5.982 | 5.061 | 5.83 | 6.434 |
| Peak tube wall temperature (°C) | 781.4 | 738.1 | 776.8 | 811.9 |
| Creep life / creep design life | 5.713e+06 | 1.094e+06 | 7.38e+06 | 7.048e+07 |
| Peak sleeve temperature (°C) | 830.9 | 795.7 | 829.1 | 858.1 |
| Bed outlet temperature (°C) | 619.1 | 597.8 | 628.6 | 666.1 |
| Syngas outlet temperature (°C) | 513 | 494.5 | 516.3 | 542.6 |
| Process gas pressure drop (bar) | 0.3837 | 0.1792 | 0.3245 | 0.5558 |
| Flue gas exhaust temperature (°C) | 614.6 | 586.9 | 614.5 | 643.6 |
| Draft margin (Pa) | 214.2 | 210.1 | 215.7 | 221 |
| Peak carbon activity on the return pipe | 213.1 | 127.7 | 206.7 | 363.3 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 32% |
| Tube wall above its sizing temperature, 800 °C | 15% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 1% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.03 | +0.01 | -0.74 |
| `flue_gas_heat_transfer_uncertainty` | -0.22 | +0.57 | +0.69 | +0.07 |
| `equipment_cost_uncertainty` | +0.66 | -0.08 | +0.08 | +0.04 |
| `cone_tip_loss_coefficient` | +0.04 | -0.01 | +0.05 | -0.51 |
| `fitted_effectiveness_diameter` | -0.33 | +0.51 | -0.16 | +0.05 |
| `natural_gas_cost_uncertainty` | +0.45 | +0.02 | +0.00 | -0.01 |
| `combustor_heat_loss_fraction` | +0.17 | -0.31 | -0.42 | +0.14 |
| `annulus_turn_loss_coefficient` | +0.04 | -0.03 | +0.01 | -0.33 |
| `bed_radial_conductivity_uncertainty` | -0.10 | +0.23 | -0.30 | +0.12 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.19 | +0.27 | +0.01 | -0.01 |
