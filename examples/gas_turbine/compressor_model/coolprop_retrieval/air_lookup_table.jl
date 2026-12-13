using CSV
using DataFrames
using Interpolations

# Air property lookups built from the CoolProp tables written by air_lookup.py
# All inputs and outputs are SI: P [Pa], T [K], H [J/kg], S [J/kg-K], rho [kg/m^3],
# cp/cv [J/kg-K], a [m/s], mu [Pa-s], k [W/m-K]
# H and S use CoolProp's default reference state for Air (h ~ 424 kJ/kg at 298 K, 1 atm)
#
# Usage:
#   air_cp_from_PT(100_000, 300)      # P, T
#   air_T_from_HP(424_000, 100_000)   # H, P
#
# Gridded(Linear()) throws a BoundsError outside the table instead of extrapolating
# PT table: P = 1 kPa to 10 MPa, T = 200 K to 2000 K
# HP table: P = 1 kPa to 10 MPa, H ~ 326 kJ/kg to 2378 kJ/kg (the band that stays within 200-2000 K at every P)

# Reshapes the flat CSV into a grid over (axis_1, axis_2) and builds one interpolator per property column
function build_air_interps(csv_path, axis_1_column, axis_2_column, property_columns)
    df = CSV.read(csv_path, DataFrame)

    axis_1 = sort(unique(df[!, axis_1_column]))
    axis_2 = sort(unique(df[!, axis_2_column]))
    axis_1_indices = Dict(value => index for (index, value) in enumerate(axis_1))
    axis_2_indices = Dict(value => index for (index, value) in enumerate(axis_2))

    interps = Dict{Symbol, Any}()
    for property in property_columns
        grid = fill(NaN, length(axis_1), length(axis_2))
        for row in eachrow(df)
            grid[axis_1_indices[row[axis_1_column]], axis_2_indices[row[axis_2_column]]] = row[property]
        end
        any(isnan, grid) && error("The air $property table in $csv_path is not a complete rectangular grid")
        interps[property] = interpolate((axis_1, axis_2), grid, Gridded(Linear()))
    end
    return interps
end

air_table_dir = joinpath(@__DIR__, "coolprop_tables")

air_PT_interps = build_air_interps(
    joinpath(air_table_dir, "air_table_PT.csv"), :P, :T,
    [:H, :S, :rho, :cp, :cv, :gamma, :a, :mu, :k, :prandtl, :Z],
)

air_HP_interps = build_air_interps(
    joinpath(air_table_dir, "air_table_HP.csv"), :H, :P,
    [:T, :S, :rho, :cp, :cv, :gamma, :a, :mu, :k, :prandtl, :Z],
)

# Typed constants so the functions below don't hit a Dict{Symbol, Any} lookup on every call
const air_H_from_PT_interp = air_PT_interps[:H]
const air_S_from_PT_interp = air_PT_interps[:S]
const air_rho_from_PT_interp = air_PT_interps[:rho]
const air_cp_from_PT_interp = air_PT_interps[:cp]
const air_cv_from_PT_interp = air_PT_interps[:cv]
const air_gamma_from_PT_interp = air_PT_interps[:gamma]
const air_a_from_PT_interp = air_PT_interps[:a]
const air_mu_from_PT_interp = air_PT_interps[:mu]
const air_k_from_PT_interp = air_PT_interps[:k]
const air_prandtl_from_PT_interp = air_PT_interps[:prandtl]
const air_Z_from_PT_interp = air_PT_interps[:Z]

const air_T_from_HP_interp = air_HP_interps[:T]
const air_S_from_HP_interp = air_HP_interps[:S]
const air_rho_from_HP_interp = air_HP_interps[:rho]
const air_cp_from_HP_interp = air_HP_interps[:cp]
const air_cv_from_HP_interp = air_HP_interps[:cv]
const air_gamma_from_HP_interp = air_HP_interps[:gamma]
const air_a_from_HP_interp = air_HP_interps[:a]
const air_mu_from_HP_interp = air_HP_interps[:mu]
const air_k_from_HP_interp = air_HP_interps[:k]
const air_prandtl_from_HP_interp = air_HP_interps[:prandtl]
const air_Z_from_HP_interp = air_HP_interps[:Z]

# From pressure [Pa] and temperature [K]
air_H_from_PT(P, T) = air_H_from_PT_interp(P, T)
air_S_from_PT(P, T) = air_S_from_PT_interp(P, T)
air_rho_from_PT(P, T) = air_rho_from_PT_interp(P, T)
air_cp_from_PT(P, T) = air_cp_from_PT_interp(P, T)
air_cv_from_PT(P, T) = air_cv_from_PT_interp(P, T)
air_gamma_from_PT(P, T) = air_gamma_from_PT_interp(P, T)
air_a_from_PT(P, T) = air_a_from_PT_interp(P, T)
air_mu_from_PT(P, T) = air_mu_from_PT_interp(P, T)
air_k_from_PT(P, T) = air_k_from_PT_interp(P, T)
air_prandtl_from_PT(P, T) = air_prandtl_from_PT_interp(P, T)
air_Z_from_PT(P, T) = air_Z_from_PT_interp(P, T)

# From specific enthalpy [J/kg] and pressure [Pa]
air_T_from_HP(H, P) = air_T_from_HP_interp(H, P)
air_S_from_HP(H, P) = air_S_from_HP_interp(H, P)
air_rho_from_HP(H, P) = air_rho_from_HP_interp(H, P)
air_cp_from_HP(H, P) = air_cp_from_HP_interp(H, P)
air_cv_from_HP(H, P) = air_cv_from_HP_interp(H, P)
air_gamma_from_HP(H, P) = air_gamma_from_HP_interp(H, P)
air_a_from_HP(H, P) = air_a_from_HP_interp(H, P)
air_mu_from_HP(H, P) = air_mu_from_HP_interp(H, P)
air_k_from_HP(H, P) = air_k_from_HP_interp(H, P)
air_prandtl_from_HP(H, P) = air_prandtl_from_HP_interp(H, P)
air_Z_from_HP(H, P) = air_Z_from_HP_interp(H, P)
