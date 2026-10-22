# Tank Layer

The tank layer (`src/tank/Tank_module.jl`) is not a Julia module: its types and functions are defined directly in `Cryoevap`. It defines the `Tank` struct, which holds all geometry, boundary conditions, meshes, and simulation state, and `solve_tank_dae!`, which runs the simulation.

## Types

### `Tank`

A mutable, parametric struct `Tank{T<:Real}` (built with `@with_kw`) that holds all information for the simulation. `T` is `Float64` for an ordinary tank, or a `ForwardDiff.Dual` type when the tank has been promoted for automatic differentiation (see [Differentiability](#differentiability)).

| Field | Type | Default | Unit | Set by |
|---|---|---|---|---|
| `name` | `String` | – | – | `init_tank` |
| `d_i`, `d_o` | `Float64` | – | m | `init_tank` |
| `V` | `Float64` | – | m³ | `init_tank` |
| `H` | `Float64` | – | m | `init_tank` (CSV `height`) |
| `A_T` | `Float64` | – | m² | `init_tank` (`π(d_i/2)²`) |
| `U_L`, `U_V`, `U_bot`, `U_roof` | `T` | – | W/(m²·K) | `init_tank`, `set_heat_transfer_params!` |
| `Q_slab` | `T` | – | W | `init_tank`, `set_heat_transfer_params!` |
| `eta` | `T` | `0.97` | – | `set_heat_transfer_params!`, or user |
| `T_air` | `T` | `298.15` | K | user (`tank.T_air = …`) |
| `LF_0` | `Float64` | – | – | `init_tank`, overwritten by `set_simulation_properties!` |
| `P0` | `Float64` | – | Pa | `init_tank`, overwritten by `set_simulation_properties!` |
| `time_simulation` | `Float64` | `NaN` | s | `set_simulation_properties!` |
| `time_step` | `Float64` | `1.0` | s | `set_simulation_properties!` |
| `boundary_roof` | `String` | `"Robin"` | – | user |
| `boundary_bot` | `String` | `"Newmann"` (sic) | – | user |
| `open_tank` | `Bool` | `false` | – | `set_simulation_properties!` |
| `mesh_L`, `mesh_V` | `Mesh` or `nothing` | `nothing` | – | `set_simulation_properties!` |
| `cryogen` | `String` | `"Nitrogen"` | – | `set_simulation_properties!` |
| `comp_names` | `Vector{String}` | – | – | `set_simulation_properties!` |
| `antoine_params` | `Vector{Vector{Float64}}` | – | – | `set_simulation_properties!` |
| `liquid_phase`, `vapour_phase` | `MixtureModel` or `nothing` | `nothing` | – | `set_simulation_properties!`, solver |
| `vapour_dae`, `liquid_dae`, `dae_system` | `Function` or `nothing` | `nothing` | – | `set_simulation_properties!` |
| `sol`, `sol_d`, `data` | – | – | – | `solve_tank_dae!` |

There is no field named `H_T`; the tank height is `H` and the cross-sectional area is `A_T`.

## Boundary conditions

- `boundary_roof` and `boundary_bot` only special-case the exact string `"Robin"`. Any other value — including `"Neumann"`, `"Dirichlet"` and the default `"Newmann"` — is treated as a zero-gradient (Neumann) condition. There is no Dirichlet option.
- Roof, `"Robin"`: the heat flux uses `U_roof·(1−eta)` and `T_air`.
- Bottom, `"Robin"`: adds a source `U_bot·A_T·(T_air − T_L[1])/V_L`. In every case the bottom node is also driven by `Q_slab` through a Neumann-type relation (`Q_b = Q_slab` when `Q_slab != 0`, otherwise `U_bot·A_T·(T_air − T_L,avg)`).
- `boundary_bot` has no effect at all in isobaric runs, because the isobaric DAE never calls `liquid_model_1D`.

!!! note
    The default string `"Newmann"` is a typo in the source; it behaves the same as any other non-`"Robin"` value (zero-gradient). Set `boundary_bot = "Neumann"` explicitly for readability — the behaviour is unchanged.

## Differentiability

`Tank{T}` is generic in its parameter type so that heat-transfer coefficients and similar quantities can carry `ForwardDiff.Dual` numbers through the DAE solve.

- `PARAM_FIELDS = (:U_L, :U_V, :U_bot, :U_roof, :Q_slab, :eta, :T_air)` lists the fields that may be promoted.
- `paramtype(tank)` returns the tank's number type `T`.
- `rebuild_tank(tank, T; kw...)` builds a new `Tank{T}`, converting existing fields and overriding any of `PARAM_FIELDS` passed as keywords.
- Initial conditions are always computed in `Float64` internally (`_value_tank` strips duals before the root-finding step), then promoted back.
- `_sensnorm` makes the integrator's adaptive step-size control ignore the dual (derivative) components, so step selection depends only on the primal values.

See [Automatic Differentiation](autodiff.md) for how these pieces fit together, and [Initialization](init_tank.md) for `set_heat_transfer_params!`, which is the function most users call to trigger a promotion.

## Functions

### `solve_tank_dae!`

```julia
solve_tank_dae!(tank::Tank; autodiff = false) -> nothing
```

Solves the differential-algebraic equation (DAE) system that governs the tank evolution over time, and stores the result on `tank`.

- **Arguments:**
    - `tank::Tank` — a tank already configured by `init_tank`, `set_simulation_properties!` and `set_heat_transfer_params!`.
    - `autodiff` — `Bool` or an `ADTypes.AbstractADType`. Selects the Jacobian method used by the `DFBDF` integrator: `false` (default) uses finite differences, `true` uses `ForwardDiff`, and an explicit `ADTypes` backend may also be passed. This flag is independent of whether `tank`'s parameters already carry `Dual` numbers — those propagate through the solve regardless of this flag.
- **Returns:** `nothing`.
- **What it does, internally:**
    1. Computes consistent initial conditions: a bubble-point search for mixtures (Brent's method on `Σ xᵢKᵢ = 1`, with an inner successive-substitution loop for `y`), then a Broyden solve for consistent initial derivatives.
    2. Builds a `DAEProblem` from `tank.dae_system` (`dae_isobaric` or `dae_nonisobaric`).
    3. Integrates it with `DFBDF`, using `reltol = abstol = 1e-6` and `saveat = 0:time_step:time_simulation`.
    4. Calls `save_results!` and `evap_rate` to populate `tank.data` from the raw solution.
    5. Stores the raw solution objects on `tank.sol` and `tank.sol_d`, and the processed history on `tank.data`.

See [`tank.data`](../api.md#simulation-results-tankdata) in the API reference for the full schema of the results dictionary; it is not duplicated here.

## See also

- [API Reference: tank setup and solution](../api.md#init_tank)
- [Initialization](init_tank.md)
- [Automatic Differentiation](autodiff.md)
