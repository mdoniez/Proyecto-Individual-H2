
# Cryoevap.jl

Cryoevap provides lightweight Julia tools for modeling evaporation and weathering of cryogenic liquids (e.g., LN2, LH2, LO2, LAES, LNG, etc.). It includes thermodynamic models, 1D liquid/vapour models, tank DAE solvers and thermophysical utilities.

## Quick install

```shell
git clone https://github.com/Ignacio-TG/Cryoevap-Julia.git
cd Cryoevap-Julia
```

From the Julia REPL:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
using Cryoevap
```

Developed and tested with Julia 1.11.5; the stdlib compat bounds require Julia 1.11.x. Plotting uses PyPlot, which requires a Python/matplotlib backend (PyCall installs a private Conda matplotlib if none is configured).

### Quick start

```julia
using Cryoevap

tank = init_tank("RFCC")                          # bundled preset CSV (see docs/presets.md)

set_simulation_properties!(tank,
    3600.0, 10.0, 101325.0, 100, 10,               # time_simulation, time_step, P_0, n_L, n_V
    "trapezoidal", 0.9, "Nitrogen",                # algorithm, LF, cryogen
    ["PengRobinson", "PengRobinson"], true, true)  # EOS, const_thermophysical, open_tank

tank = set_heat_transfer_params!(tank, 0.022, 0.018, 0.022, 0.018, 0.9, 0.0)

solve_tank_dae!(tank)                              # fills tank.data

plot_BOG(tank)                                     # vented boil-off gas rate [mol/s]
plot_P(tank)                                       # pressure and evaporation rate
```

## Automatic differentiation and sensitivity analysis

The solver and the thermodynamic model are differentiable. `solve_tank_dae!` accepts an `autodiff` keyword that selects how the integrator builds its Jacobian:

```julia
solve_tank_dae!(tank)                    # finite-difference Jacobian (default, usually faster)
solve_tank_dae!(tank; autodiff = true)   # ForwardDiff Jacobian
```

It is supported in every regime — non-isobaric and isobaric, pure and multicomponent.

After a run, `sensitivity_BOR` and `sensitivity_variable` give parameter sensitivities: each call re-solves the tank from its saved initial state with `autodiff = true` and differentiates the result with `ForwardDiff` (parameters: `U_L`, `U_V`, `U_bot`, `U_roof`, `eta`; note that `sensitivity_BOR` returns 0 for closed tanks, since `BOG` is identically zero there):

```julia
sensitivity_BOR(tank, tank.data["Time"][end], "U_V")  # d(BOG)/d(U_V) [mol/s per W/(m^2 K)] at a time [s]

s = sensitivity_variable(tank, "T_V_avg", "U_V")      # any tank.data variable vs any parameter
s.dvar    # d(variable)/d(param) at each saved time
s.mean    # its time-average (mean impact)
```

### End-to-end differentiability

`Tank` is parametrized on the scalar type of its heat-transfer / environment parameters (`U_L`, `U_V`, `U_bot`, `U_roof`, `eta`, `Q_slab`, `T_air`), so a full `solve_tank_dae!` is differentiable with respect to them. Pass dual numbers through `set_heat_transfer_params!` (rebinding the tank, since it is promoted to the dual type) and differentiate any solved profile — the temperature field, pressure, volumes, boil-off, etc.:

```julia
using ForwardDiff

t_final = 3600.0; time_step = 10.0; P0 = 101325.0; n_L = 100; n_V = 10
algorithm = "trapezoidal"; LF = 0.9; cryogen = "Nitrogen"
EOS = ["PengRobinson", "PengRobinson"]; const_thermophysical = true; open_tank = true

function simulate(θ)                      # θ = [U_L, U_V, U_bot, eta]
    tank = init_tank("RFCC")
    set_simulation_properties!(tank, t_final, time_step, P0, n_L, n_V,
                               algorithm, LF, cryogen, EOS, const_thermophysical, open_tank)
    tank = set_heat_transfer_params!(tank, θ[1], θ[2], θ[3], θ[2], θ[4], 0.0)
    tank.boundary_roof = "Neumann"; tank.boundary_bot = "Neumann"
    solve_tank_dae!(tank)
    return tank.data["T_V"][:, end]       # any profile / output
end

J = ForwardDiff.jacobian(simulate, [0.022, 0.018, 0.022, 0.9])
```

This is the building block for sensitivity over the full transient, identifiability and correlation analysis, and gradient-based calibration.

## Example notebooks (in `Tests/`)

- `Tests/Test_IdealGas_isobaric.ipynb`
- `Tests/Test_IdealGas_nonisobaric.ipynb`
- `Tests/Test_PengRobinson_isobaric.ipynb`
- `Tests/Test_PengRobinson_nonisobaric.ipynb`
- `Tests/Test_PengRobinson_isobaric_mix.ipynb`
- `Tests/Test_PengRobinson_nonisobaric_mix.ipynb`
- `Tests/Test_PengRobinson_nonisobaric_H2.ipynb`

Speed test: `Tests/Test_CPU_Time.jl`

Documentation: see `docs/` (MkDocs; `mkdocs serve`)

Author: Ignacio-TG <iptapia@uc.cl>
