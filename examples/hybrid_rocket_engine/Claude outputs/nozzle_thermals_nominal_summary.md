# Nozzle thermals: nominal case results

Generated 2026-11-27 from the unmodified nozzle_thermals.jl (nominal uncertainties, mode = outlet_orifice_area).

## Inputs that set this run

| Input | Value |
|---|---|
| Chamber pressure | 20.0 bar |
| O/F | 7.8 |
| Combustion efficiency | 0.85 |
| Coolant mass flow | 0.085 kg/s |
| Coolant inlet pressure | 50.0 bar |
| Coolant inlet temperature | 21.0 °C |
| Number of channels | 5.0 |
| Channel width × height | 1.0 × 1.75 mm |
| Rib height / width | 0.875 / 0.5 mm |
| Land width | 1.0 mm |
| Stations | 200 (100 converging, 100 diverging) |

## Headline results

| Result | Value | Where |
|---|---|---|
| Coolant outlet temperature | 127.11 °C (rise 106.11 K) | exit |
| Coolant outlet pressure | 33.435 bar (drop 16.566 bar) | exit |
| Outlet orifice area (sized) | 2.0866 mm² (≈ 1.63 mm dia) | outlet |
| Total heat into coolant | 26.085 kW (gas side total 26.085 kW) | all stations |
| Peak gas-side wall temperature | 315.21 °C | station 100, x = 16.648 mm, M = 0.879 |
| Peak coolant-side wall temperature | 215.74 °C | station 100, x = 16.648 mm |
| Peak convective heat flux | 16.9875 MW/m² | station 100, x = 16.648 mm, M = 0.879 |
| Minimum bulk subcooling | 79.46 K | station 200, x = 42.725 mm |
| Stations with nucleate boiling | 0 of 200 | — |
| Minimum CHF margin (boiling stations) | n/a (no boiling) | — |
| Wall thickness range | 1.0 – 1.0 mm | manufacturing min = 1.0 mm |
| Stations where wall > thermal-stress max | 5 of 200 | worst: t/t_max = 1.176 at station 100 |
| Lowest yield strength at gas-side wall | 47.9 MPa | station 100 |
| Coolant Reynolds number range | 10255 – 52238 |  |
| Helix angle range | 4.94 – 10.29° | relative to circumference |

Cross-check: your own `solve_overall_system!` gives outlet 127.111 °C, 33.4345 bar, orifice 2.08662 mm²; this recording run gives 127.111 °C, 33.4345 bar, 2.08662 mm².

## Selected stations

| # | x (mm) | D (mm) | M | q conv (MW/m²) | T gas wall (°C) | T cool wall (°C) | T bulk (°C) | Subcool (K) | T ONB (°C) | Boil | t wall (mm) | t max thermal (mm) | P (bar) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.084 | 33.223 | 0.105 | 4.404 | 113.01 | 86.7 | 21.0 | 207.35 | 233.92 | no | 1.0 | 16.9861 | 50.0 |
| 25 | 4.099 | 28.587 | 0.143 | 5.6578 | 139.06 | 105.46 | 32.037 | 193.99 | 231.98 | no | 1.0 | 12.5982 | 48.0286 |
| 50 | 8.282 | 23.757 | 0.21 | 7.6677 | 176.01 | 130.73 | 44.309 | 179.49 | 230.14 | no | 1.0 | 8.0277 | 46.1965 |
| 75 | 12.465 | 18.927 | 0.344 | 11.0327 | 230.24 | 165.4 | 57.589 | 164.2 | 228.43 | no | 1.0 | 3.3985 | 44.5987 |
| 90 | 14.975 | 16.029 | 0.522 | 14.2395 | 276.84 | 193.35 | 66.153 | 154.56 | 227.55 | no | 1.0 | 1.5235 | 43.7566 |
| 95 | 15.811 | 15.063 | 0.634 | 15.5903 | 295.68 | 204.34 | 69.116 | 151.26 | 227.31 | no | 1.0 | 1.1326 | 43.4959 |
| 100 | 16.648 | 14.097 | 0.879 | 16.9875 | 315.21 | 215.74 | 72.125 | 147.93 | 227.08 | no | 1.0 | 0.8504 | 43.2453 |
| 101 | 16.862 | 14.07 | 1.108 | 16.7427 | 311.7 | 213.66 | 72.728 | 147.26 | 227.02 | no | 1.0 | 0.8943 | 43.1965 |
| 105 | 17.907 | 14.63 | 1.338 | 15.4562 | 294.42 | 203.86 | 75.978 | 143.65 | 226.66 | no | 1.0 | 1.1576 | 42.9193 |
| 110 | 19.213 | 15.33 | 1.502 | 14.145 | 277.74 | 194.8 | 79.829 | 139.32 | 226.19 | no | 1.0 | 1.5183 | 42.5597 |
| 125 | 23.132 | 17.43 | 1.827 | 11.1258 | 242.07 | 176.68 | 90.266 | 127.33 | 224.73 | no | 1.0 | 2.8895 | 41.3929 |
| 150 | 29.663 | 20.93 | 2.19 | 7.8656 | 208.69 | 162.26 | 104.796 | 109.73 | 221.75 | no | 1.0 | 6.1157 | 39.1542 |
| 175 | 36.194 | 24.43 | 2.462 | 5.832 | 191.91 | 157.3 | 116.714 | 94.05 | 217.99 | no | 1.0 | 9.4522 | 36.5452 |
| 200 | 42.725 | 27.93 | 2.684 | 4.4828 | 183.51 | 156.75 | 126.742 | 79.46 | 213.43 | no | 1.0 | 13.0663 | 33.5617 |

All 200 stations and more columns: `nozzle_thermals_nominal_stations.csv` (same folder).
