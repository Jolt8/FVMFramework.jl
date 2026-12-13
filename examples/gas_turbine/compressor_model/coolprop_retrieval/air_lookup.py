# pip install CoolProp
# Builds rectangular lookup tables of air properties from CoolProp, read by air_lookup_table.jl
#   coolprop_tables/air_table_PT.csv : grid over pressure and temperature
#   coolprop_tables/air_table_HP.csv : grid over specific enthalpy and pressure
# Enthalpy and entropy use CoolProp's default reference state for "Air" (h ~ 424 kJ/kg at 298 K, 1 atm)
from CoolProp.CoolProp import PropsSI
import csv
import numpy as np
import os

fluid = "Air"

T_min = 200.0   # K, kept well above air's critical point (132.5 K) so nothing is near the dome at high P
T_max = 2000.0  # K, CoolProp's upper limit for Air
P_min = 1_000.0       # Pa
P_max = 10_000_000.0  # Pa

pressures = np.logspace(np.log10(P_min), np.log10(P_max), 60)  # log spaced, Gridded(Linear()) handles uneven knots
temperatures = np.linspace(T_min, T_max, 181)                  # 10 K steps

# The HP grid has to be rectangular, so the enthalpy range is the band that stays inside [T_min, T_max] at every pressure
H_min = max(PropsSI("H", "T", T_min, "P", P, fluid) for P in pressures)
H_max = min(PropsSI("H", "T", T_max, "P", P, fluid) for P in pressures)
enthalpies = np.linspace(H_min, H_max, 181)

property_columns = ["T", "P", "H", "S", "rho", "cp", "cv", "gamma", "a", "mu", "k", "prandtl", "Z"]
    

def air_state(input_1, value_1, input_2, value_2):
    T = PropsSI("T", input_1, value_1, input_2, value_2, fluid)
    P = PropsSI("P", input_1, value_1, input_2, value_2, fluid)
    H = PropsSI("H", input_1, value_1, input_2, value_2, fluid)
    S = PropsSI("S", input_1, value_1, input_2, value_2, fluid)
    rho = PropsSI("D", input_1, value_1, input_2, value_2, fluid)
    cp = PropsSI("CPMASS", input_1, value_1, input_2, value_2, fluid)
    cv = PropsSI("CVMASS", input_1, value_1, input_2, value_2, fluid)
    a = PropsSI("A", input_1, value_1, input_2, value_2, fluid)
    mu = PropsSI("V", input_1, value_1, input_2, value_2, fluid)
    k = PropsSI("L", input_1, value_1, input_2, value_2, fluid)
    Z = PropsSI("Z", input_1, value_1, input_2, value_2, fluid)
    return [T, P, H, S, rho, cp, cv, cp / cv, a, mu, k, cp * mu / k, Z]


table_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "coolprop_tables")
os.makedirs(table_dir, exist_ok=True)

with open(os.path.join(table_dir, "air_table_PT.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(property_columns)
    for P in pressures:
        for T in temperatures:
            row = air_state("P", P, "T", T)
            row[0], row[1] = T, P  # write the requested knots exactly so the Julia side gets a clean rectangular grid
            writer.writerow(row)

with open(os.path.join(table_dir, "air_table_HP.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(property_columns)
    for P in pressures:
        for H in enthalpies:
            row = air_state("H", H, "P", P)
            row[1], row[2] = P, H  # write the requested knot exactly so the Julia side gets a clean rectangular grid
            writer.writerow(row)
