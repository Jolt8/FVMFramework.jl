# Nozzle thermals: Monte Carlo uncertainty results

Generated 2026-12-04 11:47 from the unmodified nozzle_thermals.jl (counter-current march, mode = outlet_orifice_area).

- Samples: **300** (300 succeeded, 0 failed), seed 1234, 123.4 s total.
- Distribution: **triangular** on each uncertainty's (low, nominal, high); all inputs sampled independently.
- Cross-check: your `solve_overall_system!` gives outlet 104.485 °C, 117.5302 bar, orifice 0.83268 mm²; the recorded nominal run gives 104.485 °C, 117.5302 bar, 0.83267 mm².

## Design point (fixed in every run)

| Input | Value |
|---|---|
| Coolant mass flow | 0.076 kg/s |
| Coolant inlet pressure / temperature | 124.0 bar / 21.0 °C |
| Number of channels | 5.0 |
| Channel width × height | 1.0 × 1.75 mm |
| Land width | 1.0 mm |
| Number of ribs | 0.0 |
| Minimum wall thickness | 1.0 mm |
| Stations | 200 |

## Sampled inputs

| Input | Low | Nominal | High | Unit |
|---|---|---|---|---|
| `bartz_heat_flux_correlation_uncertainty` | 0.6000 | 1.000 | 1.300 | – |
| `radiative_heat_flux_uncertainty` | 0.5000 | 1.000 | 1.500 | – |
| `hot_wall_pressure_stress_uncertainty` | 0.8500 | 1.000 | 1.300 | – |
| `hot_wall_thermal_stress_uncertainty` | 0.9000 | 1.000 | 1.250 | – |
| `coolant_channels_heat_transfer_curvature_modifier` | 0.6000 | 0.8000 | 1.000 | – |
| `jens_lottes_fully_developed_boiling_heat_flux_uncertainty` | 0.7000 | 1.000 | 1.300 | – |
| `thom_fully_developed_boiling_heat_flux_uncertainty` | 0.7000 | 1.000 | 1.300 | – |
| `bergles_rohsenow_onset_of_nucleate_boiling_heat_flux_uncertainty` | 0.6000 | 1.000 | 1.400 | – |
| `chamber_pressure` | 19.000 | 20.000 | 23.000 | bar |
| `oxidizer_to_fuel_ratio` | 6.000 | 7.800 | 10.000 | – |
| `combustion_efficiency` | 0.8000 | 0.8500 | 0.9000 | – |
| `wall_emissivity` | 0.2500 | 0.3500 | 0.4500 | – |
| `gas_emissivity` | 0.0500 | 0.1000 | 0.2000 | – |
| `wall_coefficient_of_thermal_expansion` | 2e-05 | 2.2e-05 | 2.4e-05 | K^-1 |
| `wall_equivalent_sand_grain_roughness_uncertainty` | 1.000 | 2.000 | 5.000 | – |

## Whole-nozzle results

Nominal = all inputs at their nominal values. P05/P50/P95 = 5th/50th/95th percentile over the successful runs.

| Result | Nominal | Mean | Std | P05 | P50 | P95 | Min | Max |
|---|---|---|---|---|---|---|---|---|
| Coolant outlet temperature (°C) | 104.5 | 103.9 | 11.307 | 85.138 | 103.8 | 122.1 | 74.510 | 136.8 |
| Coolant outlet pressure (bar) | 117.5 | 116.9 | 0.7682 | 115.5 | 117.0 | 118.0 | 114.9 | 118.6 |
| Total coolant pressure drop (bar) | 6.470 | 7.127 | 0.7682 | 5.978 | 7.046 | 8.501 | 5.438 | 9.095 |
| Outlet orifice area (mm²) | 0.8327 | 0.8350 | 0.0047 | 0.8282 | 0.8345 | 0.8432 | 0.8248 | 0.8536 |
| Total heat into coolant (kW) | 26.773 | 26.553 | 3.609 | 20.550 | 26.564 | 32.338 | 17.090 | 36.952 |
| Peak gas-side wall temperature (°C) | 281.2 | 274.6 | 30.291 | 224.9 | 274.0 | 323.0 | 188.6 | 344.9 |
| …station of that peak | 100.0 | 100.0 | 0.0000 | 100.0 | 100.0 | 100.0 | 100.0 | 100.0 |
| Peak coolant-side wall temperature (°C) | 179.0 | 173.3 | 18.332 | 144.4 | 173.2 | 202.4 | 122.2 | 215.0 |
| Peak convective heat flux (MW/m²) | 17.463 | 17.291 | 2.269 | 13.445 | 17.290 | 20.972 | 11.312 | 23.931 |
| Minimum bulk subcooling (K) | 218.9 | 219.1 | 11.314 | 200.5 | 219.2 | 237.7 | 185.0 | 247.7 |
| Stations with nucleate boiling | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| Minimum CHF margin (boiling runs only) | — | — | — | — | — | — | — | — |
| Minimum thermal-stress margin (found) | 1.183 | 1.394 | 0.7002 | 0.5899 | 1.223 | 2.841 | 0.4200 | 4.566 |
| …station of that minimum | 100.0 | 100.0 | 0.0000 | 100.0 | 100.0 | 100.0 | 100.0 | 100.0 |
| Lowest yield strength at gas-side wall (MPa) | 68.520 | 78.837 | 27.663 | 44.264 | 74.250 | 133.1 | 35.660 | 187.4 |
| Max wall / thermal-stress max thickness | 0.8453 | 0.8924 | 0.4134 | 0.3520 | 0.8178 | 1.695 | 0.2190 | 2.381 |
| Minimum coolant Reynolds number | 11343 | 11343 | 5.47e-12 | 11343 | 11343 | 11343 | 11343 | 11343 |

## How often limits are crossed

Fraction of successful runs (out of 300). With N runs, a probability near 0 or 1 is only resolved to about ±1/N.

| Event | Probability |
|---|---|
| Thermal-stress margin below desired (1.5) anywhere | 0.653 |
| Thermal-stress margin below 1.0 anywhere | 0.337 |
| Wall thicker than thermal-stress max anywhere | 0.337 |
| Nucleate boiling at any station | 0.0 |
| Peak gas-side wall above 250 °C | 0.79 |
| Peak gas-side wall above 300 °C | 0.227 |
| Minimum coolant Reynolds number below 3000 (outside Gnielinski range) | 0.0 |
| Runs that failed to solve (see samples CSV) | 0.0 of all runs |

## Which inputs drive the results (Spearman rank correlation)

+1 / −1 = the result rises / falls monotonically with that input; near 0 = little effect. With 300 runs, |ρ| below about 0.12 is indistinguishable from noise.

| Input | Peak gas-side wall temperature (°C) | Minimum thermal-stress margin (found) | Peak convective heat flux (MW/m²) | Total coolant pressure drop (bar) | Coolant outlet temperature (°C) | Minimum bulk subcooling (K) |
|---|---|---|---|---|---|---|
| `wall_equivalent_sand_grain_roughness_uncertainty` | -0.16 | +0.11 | +0.04 | +1.00 | +0.03 | -0.07 |
| `bartz_heat_flux_correlation_uncertainty` | +0.87 | -0.87 | +0.91 | +0.04 | +0.90 | -0.90 |
| `combustion_efficiency` | +0.32 | -0.32 | +0.33 | +0.01 | +0.33 | -0.33 |
| `chamber_pressure` | +0.21 | -0.24 | +0.22 | +0.01 | +0.23 | -0.23 |
| `oxidizer_to_fuel_ratio` | +0.01 | -0.02 | -0.03 | -0.17 | -0.03 | +0.04 |
| `wall_coefficient_of_thermal_expansion` | +0.09 | -0.16 | +0.11 | +0.01 | +0.11 | -0.11 |
| `coolant_channels_heat_transfer_curvature_modifier` | -0.15 | +0.10 | +0.07 | -0.03 | +0.06 | -0.06 |
| `hot_wall_thermal_stress_uncertainty` | -0.09 | -0.05 | -0.11 | -0.01 | -0.10 | +0.10 |
| `jens_lottes_fully_developed_boiling_heat_flux_uncertainty` | -0.01 | +0.02 | +0.00 | +0.10 | +0.00 | -0.01 |
| `radiative_heat_flux_uncertainty` | -0.05 | +0.06 | -0.06 | -0.09 | -0.04 | +0.04 |
| `bergles_rohsenow_onset_of_nucleate_boiling_heat_flux_uncertainty` | -0.05 | +0.04 | -0.03 | +0.09 | -0.03 | +0.03 |
| `hot_wall_pressure_stress_uncertainty` | -0.07 | +0.07 | -0.06 | +0.03 | -0.07 | +0.07 |
| `gas_emissivity` | +0.04 | -0.05 | +0.04 | +0.02 | +0.07 | -0.07 |
| `wall_emissivity` | -0.03 | +0.02 | -0.04 | -0.05 | -0.03 | +0.04 |
| `thom_fully_developed_boiling_heat_flux_uncertainty` | +0.01 | -0.01 | -0.00 | +0.01 | -0.01 | +0.00 |

## Convergence check

Percentiles from the first half of the runs vs. all runs. Large differences mean more samples are needed.

| Result | P05 (first half) | P05 (all) | P95 (first half) | P95 (all) |
|---|---|---|---|---|
| Peak gas-side wall temperature (°C) | 226.6 | 224.9 | 324.3 | 323.0 |
| Minimum thermal-stress margin (found) | 0.5750 | 0.5899 | 2.758 | 2.841 |
| Peak convective heat flux (MW/m²) | 13.726 | 13.445 | 20.573 | 20.972 |
| Total coolant pressure drop (bar) | 5.921 | 5.978 | 8.286 | 8.501 |
| Coolant outlet temperature (°C) | 85.950 | 85.138 | 120.5 | 122.1 |
| Minimum bulk subcooling (K) | 202.4 | 200.5 | 237.1 | 237.7 |

## Selected stations (P05 / P50 / P95)

| # | x (mm) | M | q conv (MW/m²) | T gas wall (°C) | T cool wall (°C) | T bulk (°C) | Thermal-stress margin | P (bar) |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.0837 | 0.105 | 3.212 / 4.223 / 5.170 | 124.6 / 153.5 / 181.6 | 105.3 / 128.0 / 150.9 | 84.934 / 103.6 / 121.7 | 10.720 / 15.550 / 21.953 | 115.6 / 117.0 / 118.1 |
| 50 | 8.2821 | 0.21 | 5.774 / 7.569 / 9.254 | 145.8 / 177.5 / 210.8 | 110.9 / 133.1 / 155.8 | 73.689 / 88.875 / 103.6 | 4.722 / 7.672 / 11.671 | 117.7 / 118.8 / 119.6 |
| 90 | 14.9748 | 0.522 | 11.134 / 14.419 / 17.559 | 199.9 / 243.3 / 288.3 | 133.1 / 159.7 / 186.4 | 61.777 / 73.490 / 84.795 | 1.027 / 2.060 / 4.469 | 119.1 / 119.9 / 120.5 |
| 95 | 15.8114 | 0.634 | 12.261 / 15.821 / 19.240 | 212.0 / 258.3 / 305.2 | 138.3 / 166.2 / 194.1 | 60.040 / 71.264 / 82.091 | 0.7782 / 1.590 / 3.587 | 119.2 / 120.0 / 120.6 |
| 100 | 16.648 | 0.879 | 13.445 / 17.290 / 20.972 | 224.9 / 274.0 / 323.0 | 144.4 / 173.2 / 202.4 | 58.246 / 68.973 / 79.311 | 0.5899 / 1.223 / 2.841 | 119.3 / 120.1 / 120.7 |
| 101 | 16.8622 | 1.108 | 13.253 / 17.049 / 20.664 | 222.4 / 270.9 / 319.1 | 142.9 / 171.5 / 200.3 | 57.745 / 68.332 / 78.535 | 0.6217 / 1.285 / 2.989 | 119.4 / 120.2 / 120.7 |
| 105 | 17.9072 | 1.338 | 12.208 / 15.740 / 19.102 | 209.0 / 254.6 / 299.8 | 135.6 / 162.9 / 190.1 | 55.792 / 65.831 / 75.510 | 0.8194 / 1.666 / 3.720 | 119.5 / 120.3 / 120.8 |
| 110 | 19.2134 | 1.502 | 11.155 / 14.422 / 17.527 | 195.1 / 237.8 / 279.9 | 127.9 / 153.7 / 179.4 | 53.445 / 62.820 / 71.866 | 1.110 / 2.238 / 4.607 | 119.7 / 120.4 / 120.9 |
| 150 | 29.6632 | 2.19 | 6.250 / 8.190 / 10.040 | 124.3 / 151.6 / 178.9 | 86.286 / 103.2 / 121.1 | 37.211 / 41.934 / 46.506 | 5.654 / 8.086 / 11.312 | 121.4 / 121.8 / 122.1 |
| 200 | 42.7253 | 2.684 | 3.651 / 4.826 / 5.949 | 79.132 / 96.216 / 114.0 | 56.098 / 66.958 / 79.660 | 21.000 / 21.000 / 21.000 | 11.535 / 14.981 / 19.971 | 124.0 / 124.0 / 124.0 |

All stations and quantities (nominal, mean, std, P05, P50, P95): `nozzle_thermals_mc_station_stats.csv`. Every run's sampled inputs and results: `nozzle_thermals_mc_samples.csv`.
