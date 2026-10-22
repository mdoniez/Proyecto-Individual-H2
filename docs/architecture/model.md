# Model (DAE) Layer

The model layer (`src/model/`) assembles the governing equations for the liquid and vapour phases and the DAE residual functions passed to the solver. It is a set of plain functions in `Cryoevap`, not a Julia module.

The phase functions (`vapour_model_1D`, `vapour_model_1D_isobaric`, `liquid_model_1D`) each return a pair `(dT, S)`: `dT` [K/s] is the vector of nodal temperature time-derivatives, and `S` [W] is a lumped energy correction fed into the interface energy balance. The DAE residual functions (`dae_nonisobaric`, `dae_isobaric`) call these phase functions and assemble the full residual vector.

Average users do not call these functions directly — they are wired automatically by `set_simulation_properties!` into `tank.vapour_dae`, `tank.liquid_dae` and `tank.dae_system`, and invoked by `solve_tank_dae!`.

## Functions

### `Q_VLI`

```julia
Q_VLI(T, tank::Tank, L, phase::String) -> Q  # [W]
```

Computes `Q = A_T·k·dT/dz` at the interface, from the first three entries of `T` and a one-sided stencil (the reversed roof row of `mesh_V.D1`), scaled by `1/L`.

- **Arguments:** `T` — the temperature vector for the phase; `tank::Tank`; `L` — the phase height [m] (`L_dry` or `L_wet`); `phase::String` — `"vapour"` (uses `k_V_avg`) or `"liquid"` (uses `k_L_avg`); any other value errors.
- **Usage:** `Q_VI = Q_VLI(T_V, tank, L_dry, "vapour")`, `Q_IL = -Q_VLI(reverse(T_L), tank, L_wet, "liquid")`.

### `vapour_model_1D`

```julia
vapour_model_1D(T_vap, dz_dt, dT_LNG, tank::Tank) -> (dT::Vector, S_bc)
```

Non-isobaric vapour energy equation. `dz_dt = -dV_V/A_T` is the interface velocity; `dT_LNG` is imposed as `dT[1]` (continuity with the liquid). Interior nodes follow `dT = dT/dz·dz_dt + α d²T/dz² + (α/k)(S_wall + S_c)`, with `S_wall = 4U_V(1-eta)d_o/d_i²·(T_air - T)` and `S_c` a relaxation term with hard-coded `alpha_cond = 100`. `S_bc` [W] is a lumped correction fed into the energy residual.

### `vapour_model_1D_isobaric`

```julia
vapour_model_1D_isobaric(T_vap, v_z, tank::Tank) -> (dT, S_bc)
```

Isobaric vapour energy equation, advected at `v_int - v_z`, where `v_int = v_z·ρ_V/ρ_L`. `dT[1] = 0`.

### `liquid_model_1D`

```julia
liquid_model_1D(T_liq, dz_dt, tank::Tank) -> (dT, S_be)
```

Liquid energy equation, with a superheat relaxation term (`S_b`, hard-coded `alpha_neq = 1`). `S_be` [W] is a lumped bulk-boiling correction. Not called in the isobaric regime (see below).

### `dae_nonisobaric` / `dae_isobaric`

```julia
dae_nonisobaric(residual, du, u, p, t)
dae_isobaric(residual, du, u, p, t)
```

The DAE residual functions passed to `DFBDF`, with `p = tank`. Each writes into `residual` in place and returns `nothing` — neither returns a residual vector. Both temporarily rebind `tank.liquid_phase` and `tank.vapour_phase` during evaluation and restore them in a `finally` block. Neither the phase functions above nor `Q_VLI` take a time argument; only these two residual functions do.

!!! note
    The isobaric regime never calls `liquid_model_1D`: the liquid is lumped and isothermal (see [Types of Systems](../systems.md)).

## State vector layout

### Isobaric (`dae_isobaric`)

`u = [V_L, V_V, rho_V, B_L, B, x(1:n_c), y(1:n_c), T_V(1:n_V)]`, length `5 + 2n_c + n_V`. `P` is not a state; it stays fixed at `P0`.

| Index range | Symbol | Unit |
|---|---|---|
| 1 | `V_L` | m³ |
| 2 | `V_V` | m³ |
| 3 | `rho_V` | mol/m³ |
| 4 | `B_L` | mol |
| 5 | `B` | mol |
| 6 : 5+n_c | `x` | – |
| 6+n_c : 5+2n_c | `y` | – |
| 6+2n_c : 5+2n_c+n_V | `T_V` | K |

Residuals: mass/volume closure, `B` (vented moles) from `B_L` and `d(rho_V V_V)/dt`, mole-fraction constraints, and the interface energy balance `-dB_L·Δh_vap + Q_b + Q_VI + Q_Lin - S_bc + eta·Q_Vin = 0`.

### Non-isobaric (`dae_nonisobaric`)

`u = [V_L, V_V, rho_L, rho_V, B_L, P, x(1:n_c), y(1:n_c), T_L(1:n_L), T_V(1:n_V)]`, length `6 + 2n_c + n_L + n_V`.

| Index range | Symbol | Unit |
|---|---|---|
| 1 | `V_L` | m³ |
| 2 | `V_V` | m³ |
| 3 | `rho_L` | mol/m³ |
| 4 | `rho_V` | mol/m³ |
| 5 | `B_L` | mol |
| 6 | `P` | Pa |
| 7 : 6+n_c | `x` | – |
| 7+n_c : 6+2n_c | `y` | – |
| 7+2n_c : 6+2n_c+n_L | `T_L` | K |
| 7+2n_c+n_L : 6+2n_c+n_L+n_V | `T_V` | K |

Residuals: total-mass conservation `d(ρ_L V_L + ρ_V V_V)/dt = 0` (closed tank), volume closure `dV_L + dV_V = 0`, the energy balance `-dB_L·Δh_vap + Q_VI - Q_IL + S_be - S_bc + eta·Q_Vin = 0`, interface continuity `T_L[end] = T_V[1]`, and (for mixtures) mole-fraction and VLE constraints `Σx = 1`, `Σy = 1`, `y = Kx`.

For pure fluids (`n_c = 1`), `x` and `y` are fixed (`dx = dy = 0`), and the interface temperature is set by the Antoine saturation relation `T_sat(P)`, whichever EOS is chosen.

## Numerical parameters

`alpha_cond = 100` (vapour) and `alpha_neq = 1` (liquid) are hard-coded relaxation coefficients that enforce quasi-equilibrium at the interface. They are not user-configurable through the public API.

## Replacing model functions

`tank.vapour_dae`, `tank.liquid_dae` and `tank.dae_system` are function-valued fields. They may be reassigned after `set_simulation_properties!`, as long as the replacement keeps the same argument order and return contract described above. See [Extending the Code](../extending.md) for a worked example (adding a new EOS).

## Sensitivities

`sensitivity_BOR` and `sensitivity_variable` (`src/model/sensitivity.jl`) compute finite-difference-free sensitivities of simulation outputs to a small set of tank parameters, by re-running the simulation with `Dual` numbers. See [Automatic Differentiation](autodiff.md) for the mechanism and cost.

## See also

- [Automatic Differentiation](autodiff.md)
- [Types of Systems](../systems.md)
- [API Reference](../api.md)
