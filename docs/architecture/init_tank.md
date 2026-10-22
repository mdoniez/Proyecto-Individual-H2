# Initialization

The initialization functions (`src/tank/Init_Tank_module.jl`) provide high-level helpers to configure a `Tank` for simulation. They are plain functions in `Cryoevap`, not a Julia module.

## Functions

### `init_tank`

```julia
init_tank(tank_name::String, verbose::Bool = false) -> Tank{Float64}
```

Builds a bare `Tank` from a bundled preset CSV. Both arguments are positional; `tank_name` is required (there is no default preset).

- **Arguments:**
    - `tank_name::String` — the preset name, e.g. `"RFCC"`, `"Kang"`. See [Available Presets](../presets.md#available-tank-geometries).
    - `verbose::Bool` — when `true`, prints a confirmation message. Default: `false`.
- **What it does:** reads `src/tank/storage_tanks/<tank_name>_tank.csv` and calls the internal validator `Test_add_tank`, which requires the columns `height, d_i, d_o, V, LF_0, P0, U_L, U_V, U_bot, U_roof, Q_slab`. The CSV columns `T_air` and `T_L`, if present, are ignored. Every other `Tank` field keeps its struct default.
- **Returns:** a `Tank{Float64}` with `name, d_i, d_o, V, H, A_T, U_L, U_V, U_bot, U_roof, LF_0, P0, Q_slab` set from the CSV.
- **Errors:** a missing file raises `"The file <name> could not be read..."`; a missing required column raises `"The following parameters are missing from the CSV file: ..."`.

`n_L` and `n_V` (see below) are numbers of mesh **nodes**, not cells.

### `set_simulation_properties!`

```julia
set_simulation_properties!(tank::Tank, time_simulation::Float64 = 3600.0, time_step::Float64 = 1.0,
                            P_0::Float64 = 101325.0, n_L::Int = 100, n_V::Int = 100,
                            algorithm::String = "trapezoidal", LF::Float64 = 0.9,
                            cryogen::String = "Nitrogen", EOS::Vector{String} = ["IdealGas", "IdealGas"],
                            const_thermophysical::Bool = true, open_tank::Bool = false) -> nothing
```

All arguments are positional; there are no keyword arguments, and every `Float64`/`Int` argument is strictly typed (passing an `Int` literal such as `3600` where a `Float64` is expected is a `MethodError`).

- **Arguments:**
    - `time_simulation` — total simulated time [s].
    - `time_step` — output sampling step [s].
    - `P_0` — initial pressure [Pa].
    - `n_L`, `n_V` — number of mesh nodes for the liquid and vapour phases.
    - `algorithm` — quadrature rule used for spatial averages (`field_average`): `"trapezoidal"` or `"spline"`. It is not a discretization scheme.
    - `LF` — initial liquid fraction [–], overwrites the CSV `LF_0`.
    - `cryogen` — a fluid or mixture name from `LNG_mixcomp.csv`. See [Available Fluid Mixtures](../presets.md#available-fluid-mixtures).
    - `EOS` — `[liquid_EOS, vapour_EOS]`, each `"IdealGas"` or `"PengRobinson"`. Mixtures require `"PengRobinson"`: with `"IdealGas"`, the fugacity coefficient is 1, so `K = 1` and the phases never separate.
    - `const_thermophysical` — use constant (tabulated) cp and k when `true`, temperature-dependent polynomials when `false`.
    - `open_tank` — `true` selects the isobaric (open, vented) regime; `false` selects the non-isobaric (closed) regime.
- **What it does:**
    1. Sets `time_simulation, time_step, LF_0, cryogen, P0, open_tank` on the tank.
    2. Builds `mesh_L = Mesh1D(n_L; int_algorithm=algorithm)` and the matching `mesh_V`.
    3. Looks up `cryogen` in the `Mixture` column of `LNG_mixcomp.csv`, keeps the components with nonzero fraction, and sets `comp_ids` and `comp_names`.
    4. Reads `Antoine_parameters.csv` into `tank.antoine_params`.
    5. Sets the initial temperature to the mole-fraction-weighted Antoine `T_sat(P_0)`, uniform in both phases.
    6. Builds `tank.liquid_phase` (`V = V·LF`, `EOS[1]`) and `tank.vapour_phase` (`V = V·(1−LF)`, `EOS[2]`).
    7. Wires `tank.liquid_dae = liquid_model_1D`; if `open_tank`, `tank.vapour_dae = vapour_model_1D_isobaric` and `tank.dae_system = dae_isobaric`, otherwise `vapour_model_1D` and `dae_nonisobaric`.
- **Returns:** `nothing` (mutates `tank` in place).
- **Errors:** an unknown `cryogen` raises `"Cryogen X not found in mixture data."`; an unsupported `algorithm` only errors at the first `field_average` call (inside mixture initialization); an unsupported `EOS` string errors; non-`Float64`/`Int` literals raise a `MethodError`.

### `set_heat_transfer_params!`

```julia
set_heat_transfer_params!(tank::Tank{Tt}, U_L, U_V, U_bot, U_roof, eta, Q_slab) -> Tank
```

Sets the six heat-transfer parameters, in this fixed order (there is no `Q_VLI`, `U_r` or `U_b` argument).

- **Arguments:** `U_L, U_V, U_bot, U_roof` [W/(m²·K)], `eta` [–] (the fraction of the vapour-wall heat ingress routed directly to the interface — see [Types of Systems](../systems.md)), `Q_slab` [W] (a fixed bottom heat flow that replaces `U_bot` when nonzero).
- **Returns:** if the promoted type of the arguments equals `Tt`, mutates `tank` and returns it; otherwise (e.g. `ForwardDiff.Dual` arguments) returns a **new** `Tank` built with `rebuild_tank`, leaving the original tank unchanged. Always rebind: `tank = set_heat_transfer_params!(tank, ...)`.
- **Note:** `tank.eta` defaults to `0.97` if this function is never called.

## Validation

`Test_add_tank` (internal) checks that the preset CSV has the required columns before `init_tank` builds the tank; see the error messages above.

## Optional: `init_polyTv!`

`init_polyTv!(tank, a)` sets an initial polynomial vapour-temperature profile. It is documented in [Thermodynamics](thermo.md#init_polytv), because it lives in the thermo layer; call it after `set_simulation_properties!`, `set_heat_transfer_params!` and setting `boundary_roof`.

## See also

- [Tank](tank.md)
- [API Reference](../api.md#init_tank)
- [Available Presets](../presets.md)
