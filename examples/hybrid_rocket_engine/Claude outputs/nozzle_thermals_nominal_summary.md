# Nozzle thermals: nominal case results

Generated 2026-12-04 11:32 from the unmodified nozzle_thermals.jl (nominal uncertainties, counter-current: coolant enters at the nozzle exit and leaves at the chamber end, mode = outlet_orifice_area).

## Inputs that set this run

| Input | Value |
|---|---|
| Chamber pressure | 20.0 bar |
| O/F | 7.8 |
| Combustion efficiency | 0.85 |
| Coolant mass flow | 0.076 kg/s |
| Coolant inlet pressure | 124.0 bar |
| Coolant inlet temperature | 21.0 °C |
| Number of channels | 5.0 |
| Channel width × height | 1.0 × 1.75 mm |
| Rib height / width | 0.875 / 0.5 mm |
| Land width | 1.0 mm |
| Stations | 200 (100 converging, 100 diverging) |

## Headline results

| Result | Value | Where |
|---|---|---|
| Coolant outlet temperature | 105.9 °C (rise 84.9 K) | chamber end (station 1) |
| Coolant outlet pressure | 111.392 bar (drop 12.608 bar) | chamber end (station 1) |
| Outlet orifice area (sized) | 0.8561 mm² (≈ 1.044 mm dia) | outlet |
| Total heat into coolant | 27.211 kW (gas side total 27.211 kW) | all stations |
| Peak gas-side wall temperature | 250.58 °C | station 100, x = 16.648 mm, M = 0.879 |
| Peak coolant-side wall temperature | 145.81 °C | station 100, x = 16.648 mm |
| Peak convective heat flux | 17.8997 MW/m² | station 100, x = 16.648 mm, M = 0.879 |
| Minimum bulk subcooling | 213.45 K | station 1, x = 0.084 mm |
| Stations with nucleate boiling | 0 of 200 | — |
| Minimum CHF margin (boiling stations) | n/a (no boiling) | — |
| Wall thickness range | 1.0 – 1.0 mm | manufacturing min = 1.0 mm |
| Stations where wall > thermal-stress max | 0 of 200 | — |
| Lowest yield strength at gas-side wall | 96.4 MPa | station 100 |
| Coolant Reynolds number range | 11343 – 41132 |  |
| Helix angle range | 4.94 – 10.29° | relative to circumference |

Cross-check: your own `solve_overall_system!` gives outlet 105.896 °C, 111.3921 bar, orifice 0.8561 mm²; this recording run gives 105.896 °C, 111.3921 bar, 0.8561 mm².

## Selected stations

Station numbers run from the chamber end (1) to the nozzle exit (200); the coolant flows from the exit toward the chamber.

| # | x (mm) | D (mm) | M | q conv (MW/m²) | T gas wall (°C) | T cool wall (°C) | T bulk (°C) | Subcool (K) | T ONB (°C) | Boil | t wall (mm) | t max thermal (mm) | P (bar) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.084 | 33.223 | 0.105 | 4.2846 | 149.45 | 123.83 | 105.625 | 213.45 | 327.57 | no | 1.0 | 16.2068 | 111.4681 |
| 25 | 4.099 | 28.587 | 0.143 | 5.588 | 155.44 | 122.25 | 98.738 | 221.49 | 328.82 | no | 1.0 | 12.2041 | 113.1782 |
| 50 | 8.282 | 23.757 | 0.21 | 7.7118 | 168.49 | 122.96 | 90.658 | 230.6 | 329.95 | no | 1.0 | 8.34 | 114.7265 |
| 75 | 12.465 | 18.927 | 0.344 | 11.3331 | 195.49 | 128.9 | 81.312 | 240.8 | 330.91 | no | 1.0 | 4.7349 | 116.036 |
| 90 | 14.975 | 16.029 | 0.522 | 14.8393 | 224.35 | 137.38 | 74.905 | 247.65 | 331.34 | no | 1.0 | 2.7229 | 116.7064 |
| 95 | 15.811 | 15.063 | 0.634 | 16.3322 | 237.1 | 141.45 | 72.613 | 250.07 | 331.48 | no | 1.0 | 2.0987 | 116.9106 |
| 100 | 16.648 | 14.097 | 0.879 | 17.8997 | 250.58 | 145.81 | 70.248 | 252.57 | 331.7 | no | 1.0 | 1.6235 | 117.1051 |
| 101 | 16.862 | 14.07 | 1.108 | 17.649 | 247.63 | 144.32 | 69.586 | 253.26 | 331.74 | no | 1.0 | 1.7018 | 117.1583 |
| 105 | 17.907 | 14.63 | 1.338 | 16.279 | 232.4 | 137.06 | 67.01 | 255.98 | 331.78 | no | 1.0 | 2.2393 | 117.3746 |
| 110 | 19.213 | 15.33 | 1.502 | 14.8963 | 216.59 | 129.28 | 63.91 | 259.26 | 331.96 | no | 1.0 | 2.9734 | 117.6522 |
| 125 | 23.132 | 17.43 | 1.827 | 11.7534 | 178.96 | 109.93 | 55.251 | 268.49 | 332.33 | no | 1.0 | 5.1389 | 118.5338 |
| 150 | 29.663 | 20.93 | 2.19 | 8.4048 | 135.18 | 85.61 | 42.448 | 282.33 | 333.08 | no | 1.0 | 8.5583 | 120.1623 |
| 175 | 36.194 | 24.43 | 2.462 | 6.3253 | 104.67 | 67.2 | 31.152 | 294.78 | 333.85 | no | 1.0 | 11.9034 | 121.9858 |
| 200 | 42.725 | 27.93 | 2.684 | 4.9403 | 81.93 | 52.51 | 21.0 | 306.2 | 334.72 | no | 1.0 | 15.2562 | 124.0 |

All 200 stations and more columns: `nozzle_thermals_nominal_stations.csv` (same folder).
