# Explaining Cases (Tutorials)

`Cryoevap.jl` simulates evaporation and (for mixtures) weathering in cryogenic storage tanks. Below are complete, run-ready examples (as you would run them in a Jupyter Notebook), together with the plots they produce.

---

## Case 1: Pure Fluid, Isobaric (Open Tank)

The simplest case: a tank filled with pure liquid nitrogen (LN2) that is open to the atmosphere through a pressure regulator, so pressure is fixed at `P0` and boil-off gas (BOG) is vented.

**Cell 1: Initialization**
```julia
using Cryoevap

# Load the "RFCC" preset tank geometry (see presets.md#available-tank-geometries)
tank = init_tank("RFCC")

# set_simulation_properties!(tank, time_simulation, time_step, P_0, n_L, n_V,
#                             algorithm, LF, cryogen, EOS, const_thermophysical, open_tank)
set_simulation_properties!(tank,
    3600.0, 10.0, 101325.0, 100, 10,
    "trapezoidal", 0.9, "Nitrogen", ["PengRobinson", "PengRobinson"], true, true)

# set_heat_transfer_params!(tank, U_L, U_V, U_bot, U_roof, eta, Q_slab) [W/(m^2 K), W/(m^2 K), W/(m^2 K), W/(m^2 K), -, W]
tank = set_heat_transfer_params!(tank, 0.022, 0.018, 0.022, 0.018, 0.9, 0.0)

# Boundary conditions ("Robin" is the only special-cased value; anything else behaves as Neumann)
tank.boundary_roof = "Neumann"
tank.boundary_bot = "Neumann"
```

`open_tank = true` selects `dae_isobaric` and `vapour_model_1D_isobaric` (see [systems.md](systems.md#1-regimes-isobaric-vs-non-isobaric)). `tank.boundary_bot` has no effect in this regime: the isobaric model never calls `liquid_model_1D`.

**Cell 2: Execution**
```julia
# Solve the DAE system using the default finite-difference Jacobian
solve_tank_dae!(tank; autodiff = false)
```

**Cell 3: Results & Plotting**
```julia
# Plot the liquid temperature profile
plot_TL(tank)

# Plot the vented boil-off gas (BOG) molar rate over time
plot_BOG(tank)
```

*Expected result:*

- The isobaric regime models the liquid as a single lumped, isothermal node (see the note in [systems.md](systems.md#1-regimes-isobaric-vs-non-isobaric)): `plot_TL` shows a **flat, unchanging profile** at the initial saturation temperature (about 77.7 K), as in the image below. There is no liquid stratification in this regime; that requires the non-isobaric model of Case 2.
- `plot_BOG` shows a molar boil-off rate of about 0.18 mol/s that decreases slowly as the wetted area (liquid level) drops. The first sample is a start-up artifact of the post-processing (see the warning in [`api.md#simulation-results-tankdata`](api.md#simulation-results-tankdata)).

![Liquid Temperature Profile](assets/case1_TL.png)
![BOG Profile](assets/case1_BOG.png)

---

## Case 2: Multicomponent Mixture, Non-Isobaric (Closed Tank)

A sealed tank filled with liquefied natural gas (LNG), a mixture of methane, ethane, propane and traces of heavier components and nitrogen. Because the tank is closed, heat ingress raises the pressure over time, and the vapour and liquid compositions drift (weathering).

**Cell 1: Initialization**
```julia
using Cryoevap

tank = init_tank("Kang") # a different tank geometry

# "MJ1" is an LNG mixture (see presets.md#available-fluid-mixtures); open_tank = false selects
# the non-isobaric regime. PengRobinson is required for mixtures to resolve VLE.
set_simulation_properties!(tank,
    86400.0, 60.0, 110000.0, 500, 50,
    "trapezoidal", 0.9, "MJ1", ["PengRobinson", "PengRobinson"], true, false)

tank = set_heat_transfer_params!(tank, 0.015, 0.010, 0.015, 0.010, 0.9, 0.0)

# Only "Robin" is special-cased; any other string (including "Neumann") behaves as zero-gradient.
# There is no Dirichlet option.
tank.boundary_roof = "Neumann"
tank.boundary_bot = "Neumann"
```

!!! warning "Current limitation"
    Boundary-condition strings are not validated. Passing any value other than `"Robin"` (including a typo or an unsupported name such as `"Dirichlet"`) silently falls back to a zero-gradient (Neumann) condition. Use `"Robin"` or `"Neumann"` explicitly.

`open_tank = false` selects `dae_nonisobaric`: both `plot_TL` and `plot_TV` resolve a spatial temperature profile (stratification), and pressure is a state variable.

500 liquid nodes over a 24-hour simulation is a comparatively long run; expect it to take noticeably longer than Case 1.

**Cell 2: Execution**
```julia
solve_tank_dae!(tank; autodiff = false)
```

**Cell 3: Results & Plotting**
```julia
# Pressure build-up and evaporation rate
plot_P(tank)

# Vapour/liquid mole fractions over time
plot_mix(tank)
```

*Expected result:*

- **Pressure build-up:** `plot_P(tank)` shows the pressure rising nearly **linearly** from about 110 kPa to about 430 kPa over 24 hours, and its second panel shows the evaporation rate `dB_L` (of order 1e-5 mol/s) decaying over the run.
- **Weathering:** `plot_mix(tank)` shows the liquid mole fractions staying nearly constant (only a small fraction of the liquid evaporates in a closed tank over 24 h), while the vapour becomes richer in methane and its nitrogen mole fraction falls (from about 0.0075 to about 0.0036).
- `tank.data["BOG"]` is identically zero throughout, because nothing is vented from a closed tank.

![Pressure Profile](assets/case2_P.png)
![Mixture Fractions](assets/case2_mix.png)

---

## 3. Sensitivity Analysis and the Fisher Information Matrix

### 3a. Quick sensitivities with helper functions

For an open-tank case such as Case 1, `sensitivity_BOR` differentiates the `tank.data["BOG"]` series at a given time with respect to one heat-transfer parameter:

```julia
# Sensitivity of the boil-off gas rate (BOG, mol/s) to U_V, at the final simulation time [s].
# The result is in (mol/s) per (W/(m^2 K)).
sens = sensitivity_BOR(tank, tank.data["Time"][end], "U_V")
println("d(BOG)/d(U_V) at t_end: ", sens)
```

`sensitivity_variable` differentiates any `tank.data` series (or `"T_V_avg"`/`"T_L_avg"`), returning a `Time`/`dvar`/`mean` NamedTuple:

```julia
result = sensitivity_variable(tank, "T_V_avg", "U_V")
println("Mean d(T_V_avg)/d(U_V) over the run: ", result.mean)
# result.dvar[i] is the sensitivity at result.Time[i]
```

!!! note "Cost and parameter subset"
    Each call to `sensitivity_BOR` or `sensitivity_variable` `deepcopy`s the tank, resets it to its initial (t = 0) state, and **re-solves the whole simulation** with one parameter promoted to a `ForwardDiff.Dual` (`autodiff = true`). This is at least one full DAE solve per call. Only `"U_L"`, `"U_V"`, `"U_bot"`, `"U_roof"` and `"eta"` are accepted; `"Q_slab"` and `"T_air"` are differentiable `Tank` fields but are **not** accepted by these helpers — use the manual `ForwardDiff` pattern in section 3b instead. For a closed tank, BOG is identically zero, so `sensitivity_BOR` returns 0; use `sensitivity_variable(tank, "P", "U_V")` or `"B_L"` instead.

### 3b. Full Jacobian and Fisher Information Matrix

Because `Tank` parameters can carry `ForwardDiff.Dual` numbers through the entire solve, you can wrap a simulation in a function and differentiate its output trajectory with respect to several parameters at once — useful for parameter calibration and identifiability analysis (FIM).

```julia
using ForwardDiff
using LinearAlgebra
using Cryoevap

# 1. Define a wrapper function that takes an array of parameters θ
function simulate_bog(θ)
    t = init_tank("RFCC")
    set_simulation_properties!(t, 3600.0, 10.0, 101325.0, 100, 10, "trapezoidal", 0.9, "Nitrogen", ["PengRobinson", "PengRobinson"], true, true)

    # Pass the parameters (θ) directly into the heat transfer setter; always rebind.
    t = set_heat_transfer_params!(t, θ[1], θ[2], θ[3], θ[4], 0.9, 0.0)

    # Dual numbers propagate through the solve; the `autodiff` flag only changes the
    # integrator's own Jacobian, not whether derivatives propagate.
    solve_tank_dae!(t)

    # Return the target trajectory (e.g., the boil-off gas rate)
    return t.data["BOG"]
end

# 2. Set your baseline (true or guess) parameters [U_L, U_V, U_bot, U_roof]
θ_guess = [0.022, 0.018, 0.022, 0.018]

# 3. Calculate the Jacobian matrix (exact to machine precision, not finite-difference)
J = ForwardDiff.jacobian(simulate_bog, θ_guess)

# 4. Compute the Fisher Information Matrix
FIM = J' * J
println("Fisher Information Matrix:")
display(FIM)
```

This manual pattern — not `sensitivity_BOR`/`sensitivity_variable` — is what `paper/Fig_3.jl` and `paper/LAES/LAES_calibration.jl` use, and it is the way to differentiate with respect to parameters such as `Q_slab` or `T_air` that the helper functions do not accept. The resulting `FIM` can be inverted to estimate the Cramér-Rao lower bound on parameter variances, or used directly in Levenberg-Marquardt calibration against measured data. Optionally, weight `J` by the measurement noise: $FIM = J^\top \Sigma^{-1} J$.
