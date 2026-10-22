# Architecture of the Code

The `Cryoevap.jl` system models the evaporation and weathering of cryogenic liquids stored in a tank. The code is organized into a tank layer, an initialization layer, a spatial mesh, a thermodynamic property layer, and a model (DAE) layer.

Instead of navigating the complex source tree, you can understand the overarching flow of data through the system diagram below:

![Architecture Diagram](assets/architecture.png)

## Modules vs. file groupings

Only a few of the components shown above are real Julia submodules: `Thermo`, `Mixture`, `Mesh_module`, `Thermophysical`, `IdealGasModel` and `PengRobinsonModel`. The tank, initialization, model and plotting functions ("Tank layer", "Initialization", "Model layer", "Plotting") are defined directly in `Cryoevap` and are called without any prefix; they are file groupings, not Julia modules.

In the diagram, "struct Mixture" refers to the `MixtureModel` type, defined in the `Mixture` module, and "module Plots" refers to the set of `plot_*` functions backed by PyPlot (the package does not depend on Plots.jl). The diagram image itself is not editable from these docs.

## Data flow

1. [`init_tank`](architecture/init_tank.md) reads a preset CSV and builds a bare `Tank` with its geometry and initial heat-transfer coefficients.
2. [`set_simulation_properties!`](architecture/init_tank.md) builds the liquid and vapour meshes, looks up the cryogen composition, builds the `MixtureModel`s, and wires `tank.liquid_dae`, `tank.vapour_dae` and `tank.dae_system`.
3. [`set_heat_transfer_params!`](architecture/init_tank.md) sets the heat-transfer coefficients (and, when passed `Dual` numbers, promotes the tank).
4. [`solve_tank_dae!`](architecture/tank.md) computes consistent initial conditions, builds the `DAEProblem`, integrates it with `DFBDF`, and calls `save_results!` and `evap_rate` to populate `tank.data`.
5. `tank.data` feeds the [plotting functions](architecture/plots.md) and the [sensitivity helpers](architecture/autodiff.md).

## Components

| Component | Source path | Page |
|---|---|---|
| Tank layer | `src/tank/Tank_module.jl` | [Tank](architecture/tank.md) |
| Initialization | `src/tank/Init_Tank_module.jl` | [Initialization](architecture/init_tank.md) |
| Mesh | `src/mesh/Mesh_module.jl` | [Mesh](architecture/mesh.md) |
| Thermodynamics | `src/thermo/` | [Thermodynamics](architecture/thermo.md) |
| Model (DAE) | `src/model/` | [Model (DAE)](architecture/model.md) |
| Automatic differentiation | `src/tank/Tank_module.jl`, `src/model/sensitivity.jl` | [Automatic Differentiation](architecture/autodiff.md) |
| Plotting | `src/plots/Plots_module.jl` | [Plotting](architecture/plots.md) |

> For a complete, detailed list of functions, their parameters, and their specific behaviors, please refer to the [API Reference](api.md).
