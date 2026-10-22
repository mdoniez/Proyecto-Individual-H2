# Getting Started

Welcome to the documentation for **Cryoevap.jl**.

`Cryoevap.jl` provides lightweight Julia tools for modeling evaporation and weathering of cryogenic liquids (e.g., Liquid Nitrogen (LN2), Liquid Hydrogen (LH2), Liquid Oxygen (LO2), LAES, Liquefied Natural Gas (LNG), etc.).

It includes:

- Thermodynamic models (Equations of State)
- 1D liquid and vapour models
- Tank DAE (Differential-Algebraic Equation) solvers
- Thermophysical utilities
- Automatic differentiation and sensitivity analysis tools

---

## Installation

To get started, you can simply clone the repository and instantiate it within Julia.

```shell
git clone https://github.com/Ignacio-TG/Cryoevap-Julia.git
cd Cryoevap-Julia
```

From the Julia REPL, press `]` to enter the Pkg REPL or use the `Pkg` module directly:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
using Cryoevap
```

---

## Julia Version Requirements

!!! important "Julia version"
    Cryoevap.jl is developed and tested with Julia 1.11.5; its standard-library compat bounds require Julia 1.11.x. Other versions are untested.

!!! note "Plotting backend"
    Plotting uses PyPlot, which requires a Python installation with matplotlib. If none is configured, PyCall installs a private Conda matplotlib.

---

## Basic Example

Here is a quick end-to-end example simulating an isobaric (`open_tank = true`) tank. The heat-transfer parameters passed to `set_heat_transfer_params!` are the fields that can carry `ForwardDiff.Dual` numbers for sensitivity analysis (see [Why Cryoevap.jl?](why.md) and [Automatic Differentiation](architecture/autodiff.md)).

```julia
using Cryoevap

# Initialize tank configuration from a bundled preset CSV (see Available Presets)
tank = init_tank("RFCC")

# Set simulation properties (all positional, no keyword arguments):
# time_simulation [s], time_step [s], P_0 [Pa], n_L, n_V (mesh nodes),
# algorithm (quadrature), LF (initial liquid fraction), cryogen,
# EOS = [liquid, vapour], const_thermophysical, open_tank
set_simulation_properties!(tank,
    3600.0, 10.0, 101325.0, 100, 10,
    "trapezoidal", 0.9, "Nitrogen", ["PengRobinson", "PengRobinson"], true, true)

# Set the environmental heat transfer parameters: U_L, U_V, U_bot, U_roof [W/(m^2 K)], eta [-], Q_slab [W]
tank = set_heat_transfer_params!(tank, 0.022, 0.018, 0.022, 0.018, 0.9, 0.0)

# Set boundary conditions
tank.boundary_roof = "Neumann"
tank.boundary_bot = "Neumann"

# Solve the governing equations (autodiff selects the integrator's Jacobian: finite
# differences by default, or autodiff = true for a ForwardDiff Jacobian)
solve_tank_dae!(tank; autodiff = false)

# Plot the results!
plot_volume(tank)
plot_P(tank)
```

Results are stored in `tank.data`, a `Dict` keyed by series name (see [`tank.data` reference](api.md#simulation-results-tankdata)), e.g. `tank.data["BOG"]` is the vented boil-off gas rate [mol/s].

### Typical workflow

1. [`init_tank`](api.md#init_tank) — load a preset tank geometry.
2. [`set_simulation_properties!`](api.md#set_simulation_properties) — set the simulation, mesh, cryogen and EOS.
3. [`set_heat_transfer_params!`](api.md#set_heat_transfer_params) — set (or later differentiate) the heat-transfer parameters.
4. [`solve_tank_dae!`](api.md#solve_tank_dae) — solve and populate [`tank.data`](api.md#simulation-results-tankdata).

For more comprehensive test cases, see the Jupyter notebooks in `Tests/` (e.g. `Tests/Test_PengRobinson_isobaric.ipynb`).

Next steps: [Cases of study](cases.md), [Governing equations](systems.md), [Available Presets](presets.md).

---

## Contact

**Author:** Ignacio-TG  
**Email:** [iptapia@uc.cl](mailto:iptapia@uc.cl)  
**GitHub:** [Ignacio-TG/Cryoevap-Julia](https://github.com/Ignacio-TG/Cryoevap-Julia)

Feel free to open an issue on GitHub if you find a bug or have a feature request!
