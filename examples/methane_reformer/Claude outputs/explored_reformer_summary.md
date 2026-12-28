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
| Cost (USD/kg H2) | 2.226 |
| Methane conversion (%) | 89.69 |
| Hydrogen (kg/day) | 6.279 |
| Peak tube wall temperature (°C) | 787.4 |
| Creep life / creep design life | 4.092e+06 |
| Peak sleeve temperature (°C) | 834.3 |
| Bed outlet temperature (°C) | 633.9 |
| Syngas outlet temperature (°C) | 510.8 |
| Syngas outlet pressure (bar) | 1.183 |
| Process gas pressure drop (bar) | 0.4673 |
| Combustor outlet temperature (°C) | 944.6 |
| Flue gas exhaust temperature (°C) | 590.6 |
| Exhaust heat above 150 °C (kW) | 3.199 |
| Boiler heat needed (kW) | 3.165 |
| Heat into the reformer tube (kW) | 2.208 |
| Heat lost through the insulation (kW) | 0.5919 |
| Fuel heat reaching the reformer (%) | 31.09 |
| Draft (+ blower) available (Pa) | 258 |
| Flue gas pressure drop (Pa) | 45.35 |
| Draft margin (Pa) | 212.6 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 23.2 |
| Peak carbon activity on the return pipe | 263.1 |
| Peak tube thermal stress (MPa) | 4.768 |
| Catalyst effectiveness (%) | 19.44 |
| Energy imbalance (%) | 4.855e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2257 | 0.863 | 38.8% |  |
|   of which combustor and burner | 600 | 0.229 | 26.6% | Fixed |
|   of which boiler, base price | 500 | 0.191 | 22.1% | Fixed |
|   of which boiler, size dependent part | 317 | 0.121 | 14.0% | Steam heat (kW) |
|   of which 304 steel, fabricated | 370 | 0.141 | 16.4% | Steel mass |
|   of which catalyst | 92 | 0.035 | 4.1% | Catalyst mass |
|   of which insulation | 130 | 0.050 | 5.7% | Insulation volume |
|   of which blower | 250 | 0.096 | 11.1% | Fixed |
| Feed gas | 1512 | 0.578 | 26.0% | Methane feed |
| Fuel gas | 1227 | 0.469 | 21.1% | Fuel flow |
| Boiler gas | 684 | 0.261 | 11.7% | Steam flow |
| Water | 100 | 0.038 | 1.7% | Steam flow |
| Blower electricity | 12 | 0.005 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 31 | 0.012 | 0.5% | Methane feed and inlet pressure |
| **Total** | 5823 | 2.226 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 8.0 |
| Blower, available | 250.0 |
| Annulus friction | -20.8 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -7.7 |
| Turns around the cone | -13.2 |
| Chimney | -0.9 |
| **Margin** | 212.6 |

The blower runs at 37 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 3 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.226 | 1.983 | 2.442 | 3.117 |
| Methane conversion (%) | 89.69 | 76.68 | 87.56 | 96.69 |
| Hydrogen (kg/day) | 6.279 | 5.389 | 6.128 | 6.653 |
| Peak tube wall temperature (°C) | 787.4 | 743.5 | 783.4 | 821 |
| Creep life / creep design life | 4.092e+06 | 6.83e+05 | 5.103e+06 | 5.096e+07 |
| Peak sleeve temperature (°C) | 834.3 | 798 | 833 | 862.9 |
| Bed outlet temperature (°C) | 633.9 | 608.2 | 643.7 | 693.4 |
| Syngas outlet temperature (°C) | 510.8 | 491.4 | 513.4 | 540.5 |
| Process gas pressure drop (bar) | 0.4673 | 0.2147 | 0.3932 | 0.6738 |
| Flue gas exhaust temperature (°C) | 590.6 | 563.9 | 590.2 | 620 |
| Draft margin (Pa) | 212.6 | 208.5 | 214.3 | 220.1 |
| Peak carbon activity on the return pipe | 263.1 | 154 | 260 | 459.3 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 11% |
| Tube wall above its sizing temperature, 800 °C | 26% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 1% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.04 | -0.00 | -0.78 |
| `flue_gas_heat_transfer_uncertainty` | -0.18 | +0.56 | +0.73 | +0.08 |
| `equipment_cost_uncertainty` | +0.68 | -0.08 | +0.07 | +0.05 |
| `fitted_effectiveness_diameter` | -0.30 | +0.51 | -0.12 | +0.06 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.05 | -0.47 |
| `natural_gas_cost_uncertainty` | +0.45 | +0.02 | +0.01 | -0.01 |
| `combustor_heat_loss_fraction` | +0.16 | -0.32 | -0.45 | +0.14 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | +0.01 | -0.29 |
| `heat_loss_uncertainty` | +0.18 | -0.28 | -0.17 | -0.03 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.18 | +0.27 | +0.03 | -0.01 |
