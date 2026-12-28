using CoolProp
using Unitful

initial_water_enthalpy = PropsSI("H", "T", 291.15, "P", 200000, "water") * u"J/kg"

saturated_steam_enthalpy = PropsSI("H", "Q", 1, "P", 200000, "water") * u"J/kg"

superheated_steam_enthalpy = PropsSI("H", "T", (500.0 + 273), "P", 200000, "water") * u"J/kg"

water_flow = 1.0u"g/s"

boiler_power_required = (saturated_steam_enthalpy - initial_water_enthalpy) * water_flow |> u"W"

superheater_power_required = (superheated_steam_enthalpy - saturated_steam_enthalpy) * water_flow |> u"W"

