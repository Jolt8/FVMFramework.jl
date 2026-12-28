# Explored reformer design

### Cut list

| Part (304 stainless) | Size | Outer diameter (mm) | Wall (mm) | Inner diameter (mm) | Length (mm) |
|---|---|---|---|---|---|
| Return pipe | NPS 2-1/2 10S | 73.0 | 3.05 | 66.9 | 604 |
| Reformer tube | NPS 3 10S | 88.9 | 3.05 | 82.8 | 604 |
| Sleeve | NPS 4 10S | 114.3 | 3.05 | 108.2 | 604 |
| Bottom end cap, flat disc | – | 88.9 | 2.6 thick | – | – |

Grate: the bottom 5 mm of the return pipe is perforated, with holes smaller than the catalyst (1.1 mm sieve size).

Steel: 304. Pipes: return 2-1/2 10S, reformer 3 10S, sleeve 4 10S.

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 66.9 / 73.0 mm |
| Reformer tube inner / outer diameter | 82.8 / 88.9 mm (3.05 mm wall) |
| End cap thickness | 2.6 mm |
| Bed gap | 4.9 mm |
| Reactor length | 604 mm |
| Methane / hydrogen compressor power | 19 / 0 W |
| Flue gas gap / sleeve inner diameter | 9.6 / 108.2 mm |
| Insulation outer diameter | 254 mm |
| Catalyst mass | 0.72 kg |
| Catalyst effective / sieve diameter | 0.80 / 1.15 mm |
| Combustor tube diameter × length | 62 × 123 mm |
| Combustor and cone height | 168 mm |
| Fuel orifice diameter | 1.74 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 475 holes of 2.0 mm |
| Dilution air port area | 1640 mm² |
| Steam / fuel flow | 0.793 / 0.104 g/s |
| Primary / dilution air flow | 2.330 / 2.330 g/s |
| Inlet gauge pressure | 0.64 bar (9.2 psig) |
| Pressurized internal diameter / volume | 83 mm / 3.3 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 2.444 |
| Methane conversion (%) | 94.89 |
| Hydrogen (kg/day) | 4.774 |
| Peak tube wall temperature (°C) | 796.4 |
| Creep life / creep design life | 2.309e+07 |
| Peak sleeve temperature (°C) | 842 |
| Bed outlet temperature (°C) | 650.8 |
| Syngas outlet temperature (°C) | 520.6 |
| Syngas outlet pressure (bar) | 1.165 |
| Process gas pressure drop (bar) | 0.4846 |
| Combustor outlet temperature (°C) | 944.6 |
| Flue gas exhaust temperature (°C) | 577.6 |
| Exhaust heat above 150 °C (kW) | 2.27 |
| Boiler heat needed (kW) | 2.718 |
| Heat into the reformer tube (kW) | 1.677 |
| Heat lost through the insulation (kW) | 0.4459 |
| Fuel heat reaching the reformer (%) | 32.25 |
| Draft (+ blower) available (Pa) | 256.2 |
| Flue gas pressure drop (Pa) | 33.72 |
| Draft margin (Pa) | 222.5 |
| Flame holder hole velocity / flame speed | 5.597 |
| Combustor tube residence time (ms) | 22.04 |
| Peak carbon activity on the return pipe | 186.8 |
| Peak tube thermal stress (MPa) | 6.98 |
| Catalyst effectiveness (%) | 22.83 |
| Energy imbalance (%) | -6.908e-06 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2175 | 1.094 | 44.8% |  |
|   of which combustor and burner | 600 | 0.302 | 27.6% | Fixed |
|   of which boiler, base price | 500 | 0.251 | 23.0% | Fixed |
|   of which boiler, size dependent part | 272 | 0.137 | 12.5% | Steam heat (kW) |
|   of which 304 steel, fabricated | 398 | 0.200 | 18.3% | Steel mass |
|   of which catalyst | 57 | 0.029 | 2.6% | Catalyst mass |
|   of which insulation | 98 | 0.049 | 4.5% | Insulation volume |
|   of which blower | 250 | 0.126 | 11.5% | Fixed |
| Feed gas | 1080 | 0.543 | 22.2% | Methane feed |
| Fuel gas | 898 | 0.452 | 18.5% | Fuel flow |
| Boiler gas | 587 | 0.295 | 12.1% | Steam flow |
| Water | 86 | 0.043 | 1.8% | Steam flow |
| Blower electricity | 12 | 0.006 | 0.2% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 22 | 0.011 | 0.5% | Methane feed and inlet pressure |
| **Total** | 4861 | 2.444 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 6.2 |
| Blower, available | 250.0 |
| Annulus friction | -15.1 |
| Worse air branch (flame holder, or dilution ports) | -2.3 |
| Acceleration through the flame | -6.7 |
| Turns around the cone | -9.1 |
| Chimney | -0.5 |
| **Margin** | 222.5 |

The blower runs at 27 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 4 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 2.444 | 2.186 | 2.682 | 3.466 |
| Methane conversion (%) | 94.89 | 81.09 | 92.66 | 99.49 |
| Hydrogen (kg/day) | 4.774 | 4.086 | 4.669 | 4.914 |
| Peak tube wall temperature (°C) | 796.4 | 750.7 | 794.1 | 837.5 |
| Creep life / creep design life | 2.309e+07 | 2.487e+06 | 2.628e+07 | 3.365e+08 |
| Peak sleeve temperature (°C) | 842 | 805.3 | 841 | 874.5 |
| Bed outlet temperature (°C) | 650.8 | 617 | 661.3 | 733.7 |
| Syngas outlet temperature (°C) | 520.6 | 500.2 | 523.9 | 552.7 |
| Process gas pressure drop (bar) | 0.4846 | 0.221 | 0.4075 | 0.7054 |
| Flue gas exhaust temperature (°C) | 577.6 | 553.8 | 577.9 | 607.1 |
| Draft margin (Pa) | 222.5 | 219.5 | 223.7 | 227.8 |
| Peak carbon activity on the return pipe | 186.8 | 94.2 | 165.6 | 333.5 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 4% |
| Tube wall above its sizing temperature, 800 °C | 41% |
| Creep life shorter than the creep design life | 0% |
| Sleeve above 870 °C | 9% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.07 | -0.03 | -0.01 | -0.80 |
| `flue_gas_heat_transfer_uncertainty` | -0.12 | +0.52 | +0.76 | +0.08 |
| `equipment_cost_uncertainty` | +0.76 | -0.08 | +0.05 | +0.05 |
| `fitted_effectiveness_diameter` | -0.30 | +0.55 | -0.04 | +0.06 |
| `combustor_heat_loss_fraction` | +0.13 | -0.30 | -0.46 | +0.14 |
| `cone_tip_loss_coefficient` | +0.05 | -0.01 | +0.04 | -0.46 |
| `natural_gas_cost_uncertainty` | +0.39 | +0.02 | +0.01 | -0.01 |
| `reforming_kinetics_activity_effectiveness_factor` | -0.18 | +0.29 | +0.06 | -0.01 |
| `annulus_turn_loss_coefficient` | +0.05 | -0.03 | +0.00 | -0.27 |
| `heat_loss_uncertainty` | +0.15 | -0.27 | -0.20 | -0.02 |
