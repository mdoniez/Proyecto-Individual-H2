# Available Presets (Tanks & Mixtures)

`Cryoevap.jl` comes bundled with several pre-configured tank geometries and cryogenic mixtures, stored as plain CSV files. You can load these presets using their string identifiers.

## Available Tank Geometries

Tanks are loaded using `init_tank("TankName")`. This reads `src/tank/storage_tanks/<TankName>_tank.csv`, and sets the geometry, initial fill level and pressure, and the heat-transfer coefficients (`U_L`, `U_V`, `U_bot`, `U_roof`, `Q_slab`) found in the CSV. The CSV columns `T_air` and `T_L` are **ignored**: `tank.T_air` stays at its struct default (298.15 K) unless you set it directly, and the initial temperature is instead computed from the Antoine saturation condition at `P_0`. The CSV `LF_0` and `P0` values are also overridden by the `LF` and `P_0` arguments of [`set_simulation_properties!`](api.md#set_simulation_properties).

| Preset | V [m³] | d_i [m] | H [m] | Default U [W/(m²·K)] | Notes |
|---|---|---|---|---|---|
| `"RFCC"` | 193 | 3.85 | 16.6 | 0.022 | Large flat-bottom storage tank. |
| `"Kang"` | 0.01 | 0.130 | 0.758 | 0 | Small (10 L) laboratory vessel. |
| `"H2"` | 2033 | 8.0 | 40.4 | 0.003 | Liquid hydrogen storage tank. |
| `"H2_Appel"` | 72 | 2.73 | 12.3 | 0.00373 | Liquid hydrogen storage tank. |
| `"H2_kawasaki"` | 50 000 | 60 | 17.7 | 0.012 | Large-scale liquid hydrogen storage tank; `Q_slab` = 35 000 W. |
| `"Ghafri"` | 0.0061 | 0.201 | 0.213 | 0 | Small vessel. |
| `"Heo"` | 0.045 | 0.250 | 0.935 | 0 | Small vessel. |
| `"Perez"` | 0.00673 | 0.201 | 0.213 | 0.34-0.35 | Small vessel. |
| `"Rino"` | 165 000 | 76.4 | 36.0 | 0.0371 | Large LNG tank; `Q_slab` = 60 000 W. |
| `"Seo"` | 0.00676 | 0.201 | 0.213 | 0.09 | Small vessel. |
| `"small"` | 8 | 1.604 | 3.96 | 0.019 | Generic scaled-down tank. |
| `"mid"` | 80.36 | 2.854 | 12.6 | 0.011 | Generic mid-scale tank; `Q_slab` = 17.335 W. |

Sizes are given for orientation only; no literature source is claimed beyond what each preset name suggests.

!!! note "Presets with zero heat-transfer coefficients"
    `"Ghafri"`, `"Heo"` and `"Kang"` have `U_L = U_V = U_bot = U_roof = 0` in their CSV. Always call [`set_heat_transfer_params!`](api.md#set_heat_transfer_params) after `init_tank` for these presets, or the tank will not exchange heat with the environment.

A minimal tank CSV needs the columns `height, d_i, d_o, V, LF_0, P0, U_L, U_V, U_bot, U_roof, Q_slab` (column order is free); see [Extending Cryoevap.jl](extending.md) to add a new one.

---

## Available Fluid Mixtures

Mixtures are specified via the `cryogen` string argument of [`set_simulation_properties!`](api.md#set_simulation_properties). The name is matched exactly (case-sensitive) against the `Mixture` column of `LNG_mixcomp.csv`.

!!! warning "Current limitation: IdealGas does not resolve mixture VLE"
    With the `IdealGas` thermodynamic model, all fugacity coefficients equal 1, so the vapour/liquid equilibrium ratio `K = 1` and the vapour composition tracks the liquid composition exactly: no weathering is computed. Multicomponent mixtures require `EOS = ["PengRobinson", "PengRobinson"]`.

The internal database (`LNG_mixcomp.csv`) defines each mixture as **mole fractions** of Methane, Ethane, Propane, Butane, Isobutane, Pentane, Isopentane, Oxygen, CO2, Nitrogen, Hydrogen and Heptane.

### Pure fluids
All twelve species in `LNG_mixcomp.csv` are also available as single-component "mixtures" (100 % one species): `"Methane"`, `"Ethane"`, `"Propane"`, `"Butane"`, `"Isobutane"`, `"Pentane"`, `"Isopentane"`, `"Oxygen"`, `"CO2"`, `"Nitrogen"`, `"Hydrogen"`, `"Heptane"`.

- `"Q_Methane"`: quasi-pure methane (99.9 % CH4, 0.1 % C2H6). This is still a two-component mixture and needs Peng-Robinson if VLE matters.

Antoine saturation temperatures (used to set the initial condition) are only valid over the ranges tabulated in `src/thermo/init/Antoine_parameters.csv` (`T min`/`T max` rows). Check that your chosen `P_0` gives a saturation temperature inside that range for the selected species.

### LNG-type mixtures

| Name | Main components (mole fraction) |
|---|---|
| `"Light"` | 96.13 % CH4, 3.4 % C2H6, 0.39 % C3H8, plus traces of butane/isobutane/N2 |
| `"Heavy"` | 91.64 % CH4, 5.76 % C2H6, 2.04 % C3H8, plus traces |
| `"Heavy_2"` | 92 % CH4, 6 % C2H6, 2 % C3H8 |
| `"Heavy_3"` | 70 % CH4, 20 % C2H6, 10 % C3H8 |
| `"C1_C2"` | 93 % CH4, 7 % C2H6 |
| `"Ghafri"` | 97 % CH4, 3 % C2H6 |
| `"MJ1"` | 97.18 % CH4, 2.48 % C2H6, 0.17 % C3H8, plus traces of butane/isobutane/pentane/N2 |
| `"MJ2"` | 90.3 % CH4, 6.16 % C2H6, 2.25 % C3H8, plus traces of butane/isobutane/isopentane/N2 |
| `"MJ3"` | 87.417 % CH4, 8.95 % C2H6, 2.226 % C3H8, plus smaller fractions of butane, isobutane, pentane, isopentane and N2 |

!!! note "`\"CH4_N2\"` is not a methane-nitrogen binary"
    Despite the name, `"CH4_N2"` is 96.13 % methane and 3.88 % ethane, with only 0.01 % nitrogen. For an actual methane-nitrogen mixture, use `"N2_15"` (98.5 % CH4, 1.5 % N2) or `"N2_35"` (96.5 % CH4, 3.5 % N2).

### Air
- `"LAES"`: Liquid Air Energy Storage composition (21 % Oxygen, 79 % Nitrogen).

See also: [API Reference](api.md#units-and-conventions) for the units convention, and [Extending Cryoevap.jl](extending.md) for adding a new tank or mixture.
