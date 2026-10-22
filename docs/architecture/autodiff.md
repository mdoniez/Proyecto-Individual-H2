# Automatic Differentiation

Cryoevap.jl supports first-order derivatives of simulation outputs with respect to tank parameters, computed via automatic differentiation (AD) with `ForwardDiff.jl`, to machine precision rather than by finite-difference approximation.

## Use Cases

### 1. System calibration

When matching experimental data (boil-off rates, temperature profiles), you calibrate parameters such as the heat-transfer coefficients ($U_L, U_V$). AD-based gradients (via the manual `ForwardDiff.jacobian` pattern, see below) can drive a gradient-based optimizer such as `Optim.jl`'s `BFGS`.

### 2. Optimization

In design scenarios (e.g., choosing a liquid fraction or insulation thickness to minimize BOG), a cost function of the design variables can be differentiated the same way to drive a gradient-based minimization.

### 3. Uncertainty computations

The **Fisher Information Matrix (FIM)** is built from a manually computed Jacobian $J$ of the simulation output with respect to the calibrated parameters, as $FIM = J^\top J$ (optionally weighted by measurement variance, $FIM = J^\top \Sigma^{-1} J$). Inverting the FIM gives the parameter covariance matrix, from which standard errors and correlations follow.

## How it works

- `Tank{T}` is parametric in its number type. `PARAM_FIELDS = (:U_L, :U_V, :U_bot, :U_roof, :Q_slab, :eta, :T_air)` lists the fields that may hold `Dual` numbers.
- Promotion happens through `set_heat_transfer_params!` (when passed `Dual` arguments) or directly through `rebuild_tank(tank, T; kw...)`. Both return a **new** tank when the number type changes — always rebind, e.g. `tank = set_heat_transfer_params!(tank, ...)`.
- Initial conditions are still computed in `Float64` internally (`_value_tank` strips duals before the root-finding step used to find consistent initial conditions), then the promoted values are reattached.
- `_sensnorm` makes the integrator's adaptive step-size control depend only on the primal part of the state, ignoring the dual (derivative) components.
- **Two independent things can produce derivatives:**
    - The `autodiff` keyword of `solve_tank_dae!` only selects the Jacobian method used *internally* by the `DFBDF` integrator (finite differences by default, `ForwardDiff` if `true`, or an explicit `ADTypes` backend). It does not by itself differentiate the simulation output with respect to a parameter.
    - Feeding `Dual` numbers through `tank`'s parameters (via `set_heat_transfer_params!` or `rebuild_tank`) propagates derivatives of `tank.data` through the whole solve, **regardless of the `autodiff` flag**.

## Ready-made helpers

- [`sensitivity_BOR`](../api.md#sensitivity_bor) — derivative of the vented `"BOG"` series with respect to one of `"U_L", "U_V", "U_bot", "U_roof", "eta"`, at a given time. Each call `deepcopy`s the tank, resets it to the `t = 0` state stored in `tank.data`, promotes the parameter to a `Dual`, and re-runs the **full simulation** with `autodiff = true` — at least one full solve per call. Returns 0 for closed tanks, since `BOG ≡ 0` there.
- [`sensitivity_variable`](../api.md#sensitivity_variable) — the same mechanism, generalized to any `tank.data` key (plus `"T_V_avg"`/`"T_L_avg"`), returning the full time series, not just one instant. `Q_slab` and `T_air` are not accepted by either helper, even though they are differentiable `Tank` fields; use the manual pattern below for those.

## Manual Jacobians

For parameters outside `PARAM_FIELDS`'s allowed subset, or to build a full Jacobian/FIM, differentiate a `simulate(θ)` function manually:

```julia
using ForwardDiff

function simulate(theta)
    tank = init_tank("RFCC")
    set_simulation_properties!(tank, 3600.0, 1.0, 101325.0, 100, 100,
                                "trapezoidal", 0.9, "Nitrogen",
                                ["IdealGas", "IdealGas"], true, false)
    tank = set_heat_transfer_params!(tank, theta[1], theta[2], 5.0, 5.0, 0.97, 0.0)
    solve_tank_dae!(tank; autodiff = true)
    return tank.data["P"]  # or any other output series
end

theta0 = [10.0, 10.0]  # U_L, U_V
J = ForwardDiff.jacobian(simulate, theta0)
```

This is the pattern used in `paper/Fig_3.jl` and `paper/LAES/LAES_calibration.jl`, and is the only way to differentiate with respect to `Q_slab` or `T_air`. See [Explaining Cases](../cases.md) for a worked calibration/FIM example. (`ForwardDiff` is a package dependency; after `Pkg.activate(".")` in the repository it is already available.)

## See also

- [Tank: Differentiability](tank.md#differentiability)
- [Model (DAE): Sensitivities](model.md#sensitivities)
- [API Reference: sensitivity analysis](../api.md#sensitivity_bor)
