# Explored reformer design

### Hardware

| Part | Size |
|---|---|
| Return pipe inner / outer diameter | 87.3 / 89.3 mm |
| Reformer tube inner / outer diameter | 102.4 / 105.4 mm (1.50 mm wall) |
| End cap thickness | 5.9 mm |
| Bed gap | 6.6 mm |
| Reactor length | 1161 mm |
| Methane / hydrogen compressor power | 84 / 0 W |
| Flue gas gap / sleeve inner diameter | 6.9 / 119.1 mm |
| Insulation outer diameter | 262 mm |
| Catalyst mass | 2.27 kg |
| Catalyst effective / sieve diameter | 1.02 / 1.46 mm |
| Combustor tube diameter × length | 89 × 178 mm |
| Combustor and cone height | 230 mm |
| Fuel orifice diameter | 2.60 mm |
| Mixing tube diameter | not needed, the blower supplies the primary air |
| Flame holder | 987 holes of 2.0 mm |
| Dilution air port area | 2673 mm² |
| Steam / fuel flow | 1.564 / 0.231 g/s |
| Primary / dilution air flow | 5.186 / 4.069 g/s |
| Inlet gauge pressure | 1.23 bar (17.8 psig) |
| Pressurized internal diameter / volume | 102 mm / 9.6 L |

### Performance

| Result | Value |
|---|---|
| Cost (USD/kg H2) | 1.746 |
| Methane conversion (%) | 94.65 |
| Hydrogen (kg/day) | 12.81 |
| Peak tube wall temperature (°C) | 894 |
| Average creep life / design life | 35.05 |
| Peak sleeve temperature (°C) | 943 |
| Bed outlet temperature (°C) | 695.9 |
| Syngas outlet temperature (°C) | 514.2 |
| Syngas outlet pressure (bar) | 1.584 |
| Process gas pressure drop (bar) | 0.6562 |
| Combustor outlet temperature (°C) | 1038 |
| Flue gas exhaust temperature (°C) | 550.8 |
| Exhaust heat above 150 °C (kW) | 4.249 |
| Boiler heat needed (kW) | 5.361 |
| Heat into the reformer tube (kW) | 4.734 |
| Heat lost through the insulation (kW) | 0.944 |
| Fuel heat reaching the reformer (%) | 40.89 |
| Draft (+ blower) available (Pa) | 261.3 |
| Flue gas pressure drop (Pa) | 204.8 |
| Draft margin (Pa) | 56.51 |
| Flame holder hole velocity / flame speed | 6 |
| Combustor tube residence time (ms) | 30.69 |
| Peak carbon activity on the return pipe | 945.5 |
| Peak tube thermal stress (MPa) | 4.526 |
| Catalyst effectiveness (%) | 18.26 |
| Energy imbalance (%) | 1.159e-05 |

### Cost over 10000 h

Shares of the main rows are of the total cost. Shares of the "of which" rows are of the equipment cost.

| Item | USD | USD/kg H2 | Share | Fixed or varies with |
|---|---|---|---|---|
| **Equipment** | 2852 | 0.535 | 30.6% |  |
|   of which combustor and burner | 600 | 0.112 | 21.0% | Fixed |
|   of which boiler, base price | 500 | 0.094 | 17.5% | Fixed |
|   of which boiler, size dependent part | 536 | 0.100 | 18.8% | Steam heat (kW) |
|   of which 310S steel, fabricated | 588 | 0.110 | 20.6% | Steel mass |
|   of which catalyst | 182 | 0.034 | 6.4% | Catalyst mass |
|   of which insulation | 196 | 0.037 | 6.9% | Insulation volume |
|   of which blower | 250 | 0.047 | 8.8% | Fixed |
| Feed gas | 3024 | 0.567 | 32.5% | Methane feed |
| Fuel gas | 2000 | 0.375 | 21.5% | Fuel flow |
| Boiler gas | 1158 | 0.217 | 12.4% | Steam flow |
| Water | 169 | 0.032 | 1.8% | Steam flow |
| Blower electricity | 12 | 0.002 | 0.1% | Air flow and pressure drop, but never below the minimum power |
| Methane compression electricity | 101 | 0.019 | 1.1% | Methane feed and inlet pressure |
| **Total** | 9316 | 1.746 | 100.0% |  |

### Flue gas pressure budget

| Item | Pa |
|---|---|
| Draft | 11.3 |
| Blower, available | 250.0 |
| Annulus friction | -144.3 |
| Worse air branch (flame holder, or dilution ports) | -2.7 |
| Acceleration through the flame | -6.9 |
| Turns around the cone | -49.2 |
| Chimney | -1.7 |
| **Margin** | 56.5 |

The blower runs at 193 Pa and draws 10 W.

Limits crossed by the nominal design: none

## Monte Carlo

500 runs, 4 could not be solved (left out of the table below).

| Result | Nominal | P05 | P50 | P95 |
|---|---|---|---|---|
| Cost (USD/kg H2) | 1.746 | 1.583 | 1.899 | 2.334 |
| Methane conversion (%) | 94.65 | 84 | 93.04 | 99.24 |
| Hydrogen (kg/day) | 12.81 | 11.51 | 12.61 | 13.13 |
| Peak tube wall temperature (°C) | 894 | 846.6 | 889.7 | 933.6 |
| Average creep life / design life | 35.05 | 10.96 | 39.94 | 157.4 |
| Peak sleeve temperature (°C) | 943 | 904.8 | 941.9 | 974.6 |
| Bed outlet temperature (°C) | 695.9 | 660.3 | 705.1 | 779.5 |
| Syngas outlet temperature (°C) | 514.2 | 492.1 | 515.2 | 545.3 |
| Process gas pressure drop (bar) | 0.6562 | 0.303 | 0.55 | 0.9457 |
| Flue gas exhaust temperature (°C) | 550.8 | 524.2 | 551.4 | 583.9 |
| Draft margin (Pa) | 56.51 | 34.53 | 68.95 | 105.2 |
| Peak carbon activity on the return pipe | 945.5 | 548.6 | 940.2 | 1648 |

| Limit | Runs that cross it |
|---|---|
| Conversion below 80% | 2% |
| Tube wall above its sizing temperature, 898 °C | 39% |
| Average creep life shorter than the design life | 0% |
| Sleeve above 1050 °C | 0% |
| Not enough draft | 0% |

Inputs that matter most (rank correlation, +1 rises with the input, -1 falls):

| Input | Cost (USD/kg H2) | Methane conversion (%) | Peak tube wall temperature (°C) | Draft margin (Pa) |
|---|---|---|---|---|
| `flue_gas_friction_uncertainty` | -0.06 | -0.04 | -0.00 | -0.91 |
| `flue_gas_heat_transfer_uncertainty` | -0.10 | +0.53 | +0.72 | +0.12 |
| `natural_gas_cost_uncertainty` | +0.63 | +0.02 | +0.01 | +0.01 |
| `equipment_cost_uncertainty` | +0.60 | -0.08 | +0.05 | +0.07 |
| `combustor_heat_loss_fraction` | +0.12 | -0.36 | -0.50 | +0.10 |
| `fitted_effectiveness_diameter` | -0.21 | +0.47 | -0.04 | +0.06 |
| `heat_loss_uncertainty` | +0.16 | -0.28 | -0.16 | +0.00 |
| `gas_absorption_coefficient` | -0.14 | +0.28 | +0.17 | +0.01 |
| `cone_tip_loss_coefficient` | +0.06 | -0.02 | +0.04 | -0.27 |
| `bed_radial_conductivity_uncertainty` | -0.06 | +0.26 | -0.24 | +0.12 |
