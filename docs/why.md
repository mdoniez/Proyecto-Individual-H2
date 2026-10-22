# Why Cryoevap.jl?

Cryogenic liquids (like LNG, Liquid Hydrogen, and Liquid Nitrogen) are essential to modern energy and industrial sectors. However, simulating their behavior inside storage tanks involves tightly coupled heat transfer, phase equilibrium, and moving boundary problems.

`Cryoevap.jl` unifies previous research and independent works developed across Matlab and Python into a single Julia framework, for 1D cryogenic tank modeling in both isobaric (open) and non-isobaric (closed) regimes.

### 1. Method of Lines on Julia's DifferentialEquations.jl
`Cryoevap.jl` discretizes the 1D liquid and vapour energy equations with the Method of Lines (MOL) and solves the resulting DAE system with a stiff BDF integrator (`DFBDF`, from DifferentialEquations.jl). Typical single-tank cases run in seconds to minutes on a laptop; see `Tests/Test_CPU_Time.jl` for timings.

### 2. Differentiable Physics
Because the codebase — from the thermodynamic models to the spatial meshes — is written in pure Julia, `Tank` can carry `ForwardDiff.Dual` numbers through the solve. This gives ForwardDiff (exact, not finite-difference) gradients with respect to seven parameters (`U_L`, `U_V`, `U_bot`, `U_roof`, `Q_slab`, `eta`, `T_air`), which can be used for sensitivity analysis, Fisher Information Matrices and parameter calibration; see [Automatic Differentiation](architecture/autodiff.md).

### 3. Modular Thermodynamics
The Equation of State (EOS) is set per phase through the `EOS` argument of `set_simulation_properties!`. `IdealGas` is suited to pure fluids; multicomponent mixtures require `PengRobinson`, since `IdealGas` gives a unit K-factor (no vapour-liquid equilibrium). See [How to add a new thermodynamic model (EOS)](extending.md) for extending the set of models.

### 4. Transparent data
Tank presets and thermophysical properties are plain CSV files under `src/tank/storage_tanks/` and `src/thermo/thermophysical/Parameters/`, not hard-coded in the source. See [Extending Cryoevap.jl](extending.md).
