# API Reference

Everything listed below is available after `using Cryoevap`. Functions in the `Mixture` and `Thermo` submodules are called with the module prefix (for example `Mixture.rho_avg(tank.vapour_phase)`, `Thermo.rho(obj, mix)`).

## Units and conventions

**The model is molar, not mass-based.** Densities (`rho_L`, `rho_V`, `Mixture.rho*`) are in mol/m³, heat capacities in J/(mol·K), enthalpies and latent heats in J/mol, evaporation and boil-off rates in mol/s, and cumulative amounts in mol. Temperature is in K, pressure in Pa, time in s, lengths in m, volumes in m³, areas in m², heat-transfer coefficients in W/(m²·K), and heat flows in W. Dimensionless quantities are written [–].

Node ordering in the mesh-resolved fields: liquid node 1 is the tank bottom and node `end` is the liquid–vapour interface; vapour node 1 is the interface and node `end` is the roof.

Three related terms are used throughout this page:

- **Evaporation rate** — `tank.data["dB_L"]`, the rate at which moles leave the liquid [mol/s].
- **BOG** ("boil-off gas") — `tank.data["BOG"]`, the vented gas rate [mol/s]. Identically zero for a closed (non-isobaric) tank.
- **BOR** — appears only in the function name `sensitivity_BOR`, which differentiates the `"BOG"` series. There is no separate `"BOR"` data key.

!!! note "Rebinding after promotion to `Dual`"
    `set_heat_transfer_params!` and `Mixture.update_mixture!` return a **new** object when their inputs are promoted to `ForwardDiff.Dual` (for example during a sensitivity calculation), and leave the original untouched otherwise. Always rebind the result:
    ```julia
    tank = set_heat_transfer_params!(tank, 5.0, 5.0, 5.0, 5.0, 0.97, 0.0)
    ```

## Tank setup and solution

### `init_tank`

```julia
init_tank(tank_name::String, verbose::Bool = false) -> Tank
```

Initialize a `Tank` from the bundled CSV preset `<tank_name>_tank.csv`.

**Arguments**

- `tank_name::String` — name of the preset (no default; the file `src/tank/storage_tanks/<tank_name>_tank.csv` must exist). See [available tank geometries](presets.md#available-tank-geometries).
- `verbose::Bool` — print validation messages while loading. Default: `false`.

**Returns**

- `Tank{Float64}` with `name, d_i, d_o, V, H, A_T, U_L, U_V, U_bot, U_roof, LF_0, P0, Q_slab` set from the CSV. Every other field keeps its struct default (see `architecture/tank.md`).

**Notes**

- The CSV columns `T_air` and `T_L` are read but **ignored**; `tank.T_air` stays at its default (298.15 K) unless set explicitly.
- `LF_0` and `P0` read from the CSV are overwritten by the `LF` and `P_0` arguments of [`set_simulation_properties!`](#set_simulation_properties).

**Errors**

- A missing file raises `error("The file <name> could not be read...")`.
- A missing required column (`height, d_i, d_o, V, LF_0, P0, U_L, U_V, U_bot, U_roof, Q_slab`) raises `error("The following parameters are missing from the CSV file: ...")`.

Source: `src/tank/Init_Tank_module.jl`

---

### `set_simulation_properties!`

```julia
set_simulation_properties!(tank::Tank, time_simulation::Float64 = 3600.0, time_step::Float64 = 1.0,
                            P_0::Float64 = 101325.0, n_L::Int = 100, n_V::Int = 100,
                            algorithm::String = "trapezoidal", LF::Float64 = 0.9,
                            cryogen::String = "Nitrogen", EOS::Vector{String} = ["IdealGas", "IdealGas"],
                            const_thermophysical::Bool = true, open_tank::Bool = false) -> nothing
```

Set the simulation time grid, build the liquid and vapour meshes and mixtures, and wire the DAE functions onto `tank`.

!!! warning "Positional arguments only"
    There are no keyword arguments; every argument is positional, and each has a strict type (an `Int` literal such as `3600` where a `Float64` is expected raises a `MethodError`). To change only `cryogen`, pass every earlier argument explicitly:
    ```julia
    set_simulation_properties!(tank, 3600.0, 1.0, 101325.0, 100, 100,
                                "trapezoidal", 0.9, "Methane")
    ```

**Arguments**

- `tank::Tank` — the tank to configure.
- `time_simulation::Float64` — total simulated time [s]. Default: `3600.0`.
- `time_step::Float64` — output sampling interval [s]. Default: `1.0`.
- `P_0::Float64` — initial pressure [Pa]. Default: `101325.0`.
- `n_L::Int` — number of liquid mesh nodes (not cells). Default: `100`.
- `n_V::Int` — number of vapour mesh nodes (not cells). Default: `100`.
- `algorithm::String` — quadrature rule used for spatial averages (`field_average`), either `"trapezoidal"` or `"spline"`; it is not a discretization scheme. Default: `"trapezoidal"`.
- `LF::Float64` — initial liquid fraction, in [0, 1]. Default: `0.9`.
- `cryogen::String` — fluid or mixture name looked up in the `Mixture` column of `LNG_mixcomp.csv`. See [available fluid mixtures](presets.md#available-fluid-mixtures). Default: `"Nitrogen"`.
- `EOS::Vector{String}` — `[liquid EOS, vapour EOS]`, each `"IdealGas"` or `"PengRobinson"`. Mixtures need `"PengRobinson"` for both phases: with `"IdealGas"`, the fugacity coefficients are 1, so K = 1 and the vapour and liquid compositions never separate (no weathering). Default: `["IdealGas", "IdealGas"]`.
- `const_thermophysical::Bool` — use constant cp and k correlations (`true`) or T-dependent polynomials (`false`). Default: `true`.
- `open_tank::Bool` — `true` selects the isobaric (open, vented) regime; `false` selects the non-isobaric (closed) regime. Default: `false`.

**What it wires**

- `tank.mesh_L = Mesh1D(n_L; int_algorithm = algorithm)` and the matching `tank.mesh_V`.
- `tank.liquid_phase` (volume `V·LF`) and `tank.vapour_phase` (volume `V·(1-LF)`), built with the selected EOS and the mole-fraction-weighted Antoine saturation temperature as the initial, uniform T in both phases.
- `tank.liquid_dae = liquid_model_1D` always. If `open_tank`, `tank.vapour_dae = vapour_model_1D_isobaric` and `tank.dae_system = dae_isobaric`; otherwise `vapour_model_1D` and `dae_nonisobaric`.

**Returns**

- `nothing`. `tank` is modified in place.

**Errors**

- Unknown `cryogen`: `error("Cryogen X not found in mixture data.")`.
- Unknown `EOS` string, or unsupported `algorithm` (the latter only errors on the first `field_average` call, inside mixture initialization).
- Wrong argument type (e.g. `Int` instead of `Float64`): `MethodError`.

---

### `set_heat_transfer_params!`

```julia
set_heat_transfer_params!(tank::Tank{Tt}, U_L, U_V, U_bot, U_roof, eta, Q_slab) -> Tank
```

Set the environmental heat-transfer parameters. Supports `ForwardDiff.Dual` inputs for sensitivity analysis.

**Arguments**

- `tank::Tank{Tt}` — the tank to modify.
- `U_L` — lateral heat-transfer coefficient, wetted (liquid) wall [W/(m²·K)].
- `U_V` — lateral heat-transfer coefficient, dry (vapour) wall [W/(m²·K)].
- `U_bot` — bottom heat-transfer coefficient [W/(m²·K)]. Ignored where `Q_slab != 0` (see below).
- `U_roof` — roof heat-transfer coefficient [W/(m²·K)].
- `eta` — vapour wall-heat partition coefficient [–], the fraction of the vapour-wall heat ingress `Q_Vin` routed directly to the interface (evaporation) rather than heating the vapour bulk. The tank-level default is `0.97` if this function is never called. Use only this name for `eta`; do not call it "efficiency" or "effectiveness".
- `Q_slab` — explicit bottom heat flow [W]. If `Q_slab != 0`, it replaces the `U_bot`-based bottom heat flow (`Q_b = Q_slab`); otherwise `Q_b = U_bot·A_T·(T_air - T_L,avg)`.

Lateral heat flows use the outer diameter: `Q_Vin = U_V·π·d_o·L_dry·(T_air - T_V,avg)` and `Q_Lin = U_L·π·d_o·L_wet·(T_air - T_L,avg)`, with `L_dry = V_V/A_T` and `L_wet = V_L/A_T`.

**Returns**

- The same `tank`, mutated in place, if the promoted type of the arguments equals `Tt`.
- A **new** `Tank{T}` (built with the internal `rebuild_tank`) if the arguments promote to a different type, e.g. `ForwardDiff.Dual`. The original tank is left unchanged.

!!! tip "Always rebind the result"
    Because the return value may be a different object, write
    ```julia
    tank = set_heat_transfer_params!(tank, 5.0, 5.0, 5.0, 5.0, 0.97, 0.0)
    ```
    even for plain `Float64` calls, so the code keeps working unchanged if the arguments are later promoted to duals.

---

### `solve_tank_dae!`

```julia
solve_tank_dae!(tank::Tank; autodiff::Union{Bool, ADTypes.AbstractADType} = false) -> nothing
```

Solve the DAE system for `tank` over `tank.time_simulation`, using `DifferentialEquations.jl`'s `DFBDF` integrator.

**Arguments**

- `tank::Tank` — a tank configured with [`set_simulation_properties!`](#set_simulation_properties) and [`set_heat_transfer_params!`](#set_heat_transfer_params).
- `autodiff` (keyword) — selects the integrator's Jacobian mode: `false` uses finite differences, `true` uses `ForwardDiff`, and an `ADTypes.AbstractADType` may also be passed. This flag only affects how the Jacobian is computed; `ForwardDiff.Dual` numbers already carried by the tank's parameters (e.g. from `set_heat_transfer_params!`) propagate through the solve regardless of this flag. Default: `false`.

Initial conditions are found from the bubble point of the mixture (a Brent root of Σxᵢ Kᵢ − 1 with an inner successive-substitution solve for y), and consistent initial derivatives from a Broyden solve. The solver uses `reltol = abstol = 1e-6` and saves at `0:time_step:time_simulation`.

**Returns**

- `nothing`. Fills `tank.sol`, `tank.sol_d` and [`tank.data`](#simulation-results-tankdata).

---

## Simulation results (tank.data)

After `solve_tank_dae!`, `tank.data::Dict{String,Any}` holds the saved time series. Let `n_t` be the number of saved times (the length of `tank.data["Time"]`).

| key | shape | unit | notes |
|---|---|---|---|
| `"Time"` | range, `n_t` | s | `0:time_step:time_simulation`; call `collect` if a `Vector` is needed |
| `"V_L"`, `"V_V"` | `n_t` | m³ | |
| `"rho_L"`, `"rho_V"` | `n_t` | mol/m³ | isobaric: `rho_L` is constant |
| `"P"` | `n_t` | Pa | isobaric: constant at `P0` |
| `"B_L"` | `n_t` | mol | cumulative moles evaporated from the liquid |
| `"B"` | `n_t` | mol | cumulative moles vented; all zeros for a closed (non-isobaric) tank |
| `"x"`, `"y"` | `(n_c, n_t)` | – | liquid and vapour mole fractions |
| `"T_L"` | `(n_L, n_t)` | K | isobaric: uniform and constant (the liquid is lumped, not resolved) |
| `"T_V"` | `(n_V, n_t)` | K | |
| `"z_L"`, `"z_V"` | `(n, n_t)` | m | physical node heights |
| `"dB_L"` | `n_t` | mol/s | liquid evaporation rate |
| `"BOG"` | `n_t` | mol/s | vented boil-off gas rate; isobaric only |

!!! warning "BOG is zero for closed tanks"
    For a non-isobaric (closed) tank, `tank.data["BOG"]` is identically 0, and so is `sensitivity_BOR`. To study a closed tank's response, use [`sensitivity_variable`](#sensitivity_variable) on `"P"` or `"B_L"` instead.

!!! note "Current limitation: biased first BOG sample"
    The post-processing sets `dV/dt` and `dρ/dt` to zero at `t = 0`, which biases the first `"BOG"` sample (visible as a jump in `docs/assets/case1_BOG.png`).

Example: read the final BOG and plot pressure.

```julia
solve_tank_dae!(tank)
final_BOG = tank.data["BOG"][end]   # mol/s
fig = plot_P(tank, "h")
fig.savefig("pressure.png")
```

## Sensitivity analysis

### `sensitivity_BOR`

```julia
sensitivity_BOR(tank::Tank, time::Real, param) -> Float64
```

Derivative of the vented BOG rate with respect to a heat-transfer parameter, at a given time. Despite the name, it differentiates the `"BOG"` data series (there is no separate `"BOR"` key).

**Arguments**

- `tank::Tank` — an already-solved tank (`tank.data` must exist).
- `time::Real` — evaluation time [s]; `tank.data["BOG"]` is linearly interpolated at this time.
- `param` — `"U_L"`, `"U_V"`, `"U_bot"`, `"U_roof"` or `"eta"` (`String` or `Symbol`). `"Q_slab"` and `"T_air"` are **not** accepted, even though both are differentiable `Tank` fields; use the manual `ForwardDiff.jacobian` pattern shown in `cases.md` for those.

**Returns**

- `d(BOG)/d(param)` at `time`, in mol/s per unit of `param`.

**Notes**

- **Cost**: every call `deepcopy`s the tank, resets it to the `t = 0` state stored in `tank.data`, and re-runs the *entire* simulation with `autodiff = true` and one parameter promoted to `Dual`. Each call is at least one full re-solve.
- For a closed (non-isobaric) tank, BOG ≡ 0, so this always returns 0; see the warning under [Simulation results](#simulation-results-tankdata).

---

### `sensitivity_variable`

```julia
sensitivity_variable(tank::Tank, variable, param) -> (Time, dvar, mean)
```

Time-resolved derivative of any `tank.data` series with respect to a heat-transfer parameter.

**Arguments**

- `tank::Tank` — an already-solved tank.
- `variable` — any key of `tank.data`, or `"T_V_avg"` / `"T_L_avg"`. For 2-D entries (`"T_V"`, `"T_L"`, `"x"`, `"y"`, `"z_L"`, `"z_V"`), the mean over the first axis (nodes, or components for `x`/`y`) is used automatically.
- `param` — same allowed set as [`sensitivity_BOR`](#sensitivity_bor): `"U_L"`, `"U_V"`, `"U_bot"`, `"U_roof"` or `"eta"`.

**Returns** — a `NamedTuple`:

- `Time::Vector{Float64}` — `collect(tank.data["Time"])`, in s.
- `dvar::Vector` — `d(variable)/d(param)` at each time, same length as `Time`, in the unit of `variable` per unit of `param`.
- `mean` — the time average of `dvar`.

!!! note
    For `variable in ("x", "y")`, the first-axis average is a mean over mixture components, which has no direct physical meaning. Prefer a per-time series such as `"P"`, `"T_V_avg"` or `"T_L_avg"` instead.

Each call has the same cost as `sensitivity_BOR` (one full re-solve).

**Example**

```julia
result = sensitivity_variable(tank, "P", "U_V")
result.mean   # time-averaged dP/dU_V, in Pa per W/(m²·K)
```

---

## Plotting

All plotting functions share the signature

```julia
f(tank, unit = "h") -> PyPlot.Figure
```

where `unit` is `"h"` (hours), `"s"` (seconds) or `"d"` (days); any other value errors. Each returns a `matplotlib` figure, saved with `fig.savefig("file.png")`. Requires PyPlot's Python/matplotlib backend (`Cryoevap` sets `ENV["KMP_DUPLICATE_LIB_OK"] = "TRUE"` on load). See [Figures](figures.md) and `architecture/plots.md` for rendered examples.

| function | shows | units |
|---|---|---|
| `plot_volume` | 2×2 grid: `V_L`, `V_V`, `rho_L`, `rho_V` | m³, m³, mol/m³, mol/m³ |
| `plot_P` | pressure and evaporation rate `dB_L` | kPa, mol/s |
| `plot_TL` | liquid temperature profiles at 6 evenly spaced times | K vs. physical height [m] |
| `plot_TV` | vapour temperature profiles at 6 evenly spaced times | K vs. physical height [m] |
| `plot_TV_adim` | vapour temperature profiles vs. dimensionless height | K vs. [–] (only the height axis is dimensionless) |
| `plot_mix` | one subplot per component: liquid `x` and vapour `y` over time | – |
| `plot_BOG` | vented BOG rate | mol/s (identically 0 for a closed tank) |

```julia
fig = plot_volume(tank, "h")
fig.savefig("volumes.png")
```

## Mixture module

The functions below belong to the `Mixture` submodule and operate on `MixtureModel` objects, in particular `tank.liquid_phase` and `tank.vapour_phase`.

### `MixtureModel`

```julia
mutable struct MixtureModel{S<:Real, C<:Thermo.AbstractThermo}
```

| field | type | meaning | unit |
|---|---|---|---|
| `T` | `Vector{S}` | nodal temperature profile | K |
| `T_avg` | `S` | spatial average of `T` | K |
| `T_sat` | `S` | interface temperature (`T[1]` for vapour, `T[end]` for liquid) | K |
| `V` | `S` | phase volume | m³ |
| `P` | `S` | pressure | Pa |
| `x` | `Vector{S}` | mole fractions | – |
| `comp_ids` | `Vector{Int}` | component ids (see the `comp_id` table under [Thermodynamic models](#thermodynamic-models-eos-and-property-utilities)) | – |
| `components` | `Vector{C}` | per-component EOS objects | – |
| `phase` | `String` | `"liquid"` or `"vapour"` | – |
| `EOS` | `String` | `"IdealGas"` or `"PengRobinson"` | – |
| `const_thermophysical` | `Bool` | constant vs. T-dependent cp/k | – |
| `mesh` | `Mesh` | mesh used for spatial averages | – |

`S` is `Float64` for ordinary runs and a `ForwardDiff.Dual` under automatic differentiation.

### `Mixture.init_Mixture`

```julia
Mixture.init_Mixture(T::Vector, V, P, x::Vector, comp_ids::Vector{Int},
                      phase::String = "vapour", EOS::String = "IdealGas",
                      const_thermophysical::Bool = true, mesh::Union{Mesh, Nothing} = nothing) -> MixtureModel
```

All arguments are positional. In practice `mesh` must be a real `Mesh` (not `nothing`), because `field_average(nothing, T)` fails.

### `Mixture.update_mixture!`

```julia
Mixture.update_mixture!(mix::MixtureModel, T, V, P, x) -> MixtureModel
```

Updates a mixture's state. May return a **new** object when the number type of the inputs differs from `mix`'s (e.g. duals). Always rebind: `mix = Mixture.update_mixture!(mix, T, V, P, x)`.

### `Mixture.rho_avg`

```julia
Mixture.rho_avg(mix::MixtureModel) -> Float64
```

Spatially averaged **molar** density [mol/m³], computed with `field_average` over the nodal `Mixture.rho(mix)` field.

### `Mixture.cp_L_avg` / `Mixture.cp_V_avg`

```julia
Mixture.cp_L_avg(mix::MixtureModel) -> Float64
Mixture.cp_V_avg(mix::MixtureModel) -> Float64
```

Molar heat capacity [J/(mol·K)], evaluated at `mix.T_avg`. The nodal (non-averaged) versions are `Mixture.cp_L` and `Mixture.cp_V`.

### `Mixture.k_L_avg` / `Mixture.k_V_avg`

```julia
Mixture.k_L_avg(mix::MixtureModel) -> Float64
Mixture.k_V_avg(mix::MixtureModel) -> Float64
```

Thermal conductivity [W/(m·K)], evaluated at `mix.T_avg`. The nodal versions are `Mixture.k_L` and `Mixture.k_V`.

### `Mixture.h_mix`

```julia
Mixture.h_mix(mix::MixtureModel) -> Float64
```

Mole-fraction-weighted sum of the component EOS enthalpies at `mix.T_avg` [J/mol].

### Other accessors

- `Mixture.MW(mix)` — molar mass [g/mol].
- `Mixture.T_avg(mix)` — same value as the `T_avg` field [K].
- `Mixture.phi(mix)` — vector of fugacity coefficients [–], computed from `mix.components[1]` (valid because every component object holds the mixture-level state).
- `Mixture.rho(mix)` — nodal molar density [mol/m³] (see `Mixture.rho_avg` above for the spatial average).
- `Mixture.nu(mix)` — molar volume [m³/mol].

Two functions used internally by the solver are not exported but remain reachable with the module prefix: `Mixture.rho_L_avg` (the polynomial liquid molar density used regardless of EOS) and `Mixture.h_sat` (the saturated enthalpy used to build `dHvap = h_sat(vapour) - h_sat(liquid)`).

## Thermodynamic models (EOS) and property utilities

### `init_IdealGas` / `init_PengRobinson`

```julia
init_IdealGas(comp_id::Int, const_thermophysical::Bool = true) -> IdealGas
init_PengRobinson(comp_id::Int, const_thermophysical::Bool = true) -> PengRobinson
```

Build a single-component EOS object. `init_PengRobinson` additionally loads `Tc`, `Pc`, `ω` (`PR_LNG.csv`) and the binary interaction parameters `k_ij` (`PRKijtable.csv`); both store full library vectors rather than per-component scalars.

`comp_id` (1-based, from `MW.csv`):

| id | component | id | component |
|---|---|---|---|
| 1 | Methane | 7 | Isopentane |
| 2 | Ethane | 8 | Oxygen |
| 3 | Propane | 9 | CO2 |
| 4 | Butane | 10 | Nitrogen |
| 5 | Isobutane | 11 | Hydrogen |
| 6 | Pentane | 12 | Heptane |

### `Thermo` generic functions

Defined on `Thermo.AbstractThermo` subtypes (`IdealGas`, `PengRobinson`); each throws `MethodError` unless the EOS provides a method.

- `Thermo.rho(obj, mix)` — molar density [mol/m³].
- `Thermo.nu(obj, mix)` — molar volume [m³/mol].
- `Thermo.P(obj, mix, rho_val)` — pressure [Pa] from a given density.
- `Thermo.drho_dt(obj, mix, dT_dt)` — density time-derivative.
- `Thermo.phi(obj, mix)` — fugacity coefficient [–].
- `Thermo.enthalpy(obj, mix)` — molar enthalpy at `mix.T_avg` [J/mol].
- `Thermo.enthalpy_sat(obj, mix)` — saturated molar enthalpy at `mix.T_sat` [J/mol] (not exported; call as `Thermo.enthalpy_sat`).
- `Thermo.z(obj, mix)` — compressibility factor [–].

!!! note "Heat capacities"
    Heat capacities are not part of the EOS interface. The solver takes `cp_L` and `cp_V` from the correlations selected by `const_thermophysical` (`Mixture.cp_L_avg`, `Mixture.cp_V_avg`), for both EOS.

### `antoine` / `antoine_P`

```julia
antoine(pol::Vector, P) -> T_sat   # K, P in Pa
antoine_P(pol::Vector, T) -> P_sat # Pa, T in K
```

`pol = [A, B, C]`, in the convention `log10(P / bar) = A - B/(T + C)`. Coefficients and validity ranges are in `src/thermo/init/Antoine_parameters.csv`.

```julia
antoine([3.7362, 264.651, -6.788], 101325.0)   # ≈ 77.3 K (nitrogen)
```

### Thermophysical initializers

All take a `comp_id::Int` (see the table above) and return closures or constants, not values:

- `init_cp(comp_id, const_thermophysical::Bool)` — returns `(liquid_fn, vapour_fn)`, each a closure `T -> cp` [J/(mol·K)].
- `init_k(comp_id, const_thermophysical::Bool)` — returns `(liquid_fn, vapour_fn)`, each a closure `T -> k` [W/(m·K)].
- `init_rho_L(comp_id)` — returns a closure `T -> rho_L` [mol/m³] (always a cubic polynomial, regardless of EOS).
- `init_h_ig(comp_id)` — returns a closure `T -> h_ig` [J/mol] (cubic polynomial).
- `init_dhvap(comp_id)` — returns a `Float64`, the tabulated latent heat [J/mol].

`const_thermophysical = true` selects constant cp and k correlations (`cp_constants.csv`, `k_constants.csv`); `false` selects T-dependent polynomials (quintic for `cp_L`/`k_L`, cubic for `cp_V`/`k_V`).

### `init_polyTv!`

```julia
init_polyTv!(tank, a) -> tank
```

Sets the vapour temperature profile to `a[1] + a[2]*z + a[3]*z^2 + a[4]*z^3` over the **dimensionless** `tank.mesh_V.z_grid`, then corrects the roof node to satisfy `tank.boundary_roof`. Call it after `set_simulation_properties!` and `set_heat_transfer_params!` (and after setting `tank.boundary_roof`, if not using the default).

## Mesh

- `Mesh` — struct with fields `n_z::Int`, `z_grid::Vector{Float64}` (uniform nodes on [0, 1]), `D1::Matrix{Float64}`, `D2::Matrix{Float64}` (n_z×3 first- and second-derivative stencils with respect to the dimensionless coordinate) and `int_algorithm::String`.
- `Mesh1D(n_z::Int = 100; int_algorithm::String = "trapezoidal") -> Mesh` — a constructor function, not a type.
- `field_average(mesh::Mesh, F) -> scalar` — spatial mean of `F` over [0, 1] (`F[1]` if `length(F) == 1`); `"trapezoidal"` or `"spline"` (cubic spline integrated with `QuadGK`), any other `int_algorithm` errors.

Physical derivatives require dividing the stencil result by `L` (and by `L²` for the second derivative), where `L` is `L_wet` or `L_dry`. See `architecture/mesh.md` for the stencil layout and worked examples.

## Model layer (advanced)

These functions assemble the DAE residuals solved by `solve_tank_dae!`; most users do not call them directly. See `architecture/model.md` for the full state-vector layout.

- `Q_VLI(T, tank::Tank, L, phase::String) -> Q` — interfacial conductive heat flow [W]; `phase` is `"vapour"` or `"liquid"`.
- `vapour_model_1D(T_vap, dz_dt, dT_LNG, tank::Tank) -> (dT, S_bc)` — non-isobaric vapour temperature ODE; `dT` [K/s], `S_bc` [W] a lumped energy correction.
- `vapour_model_1D_isobaric(T_vap, v_z, tank::Tank) -> (dT, S_bc)` — isobaric vapour temperature ODE.
- `liquid_model_1D(T_liq, dz_dt, tank::Tank) -> (dT, S_be)` — liquid temperature ODE (non-isobaric regime only; never called in the isobaric regime).
- `dae_nonisobaric(residual, du, u, p, t)` / `dae_isobaric(residual, du, u, p, t)` — in-place DAE residual functions (`p = tank`); both return `nothing`.
