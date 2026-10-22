# How to Contribute

We welcome contributions to `Cryoevap.jl`! Whether you are fixing a bug, adding a new Equation of State, or improving documentation, your help is appreciated.

## Contribution Workflow

1. **Fork the Repository:** Create your own fork of `Ignacio-TG/Cryoevap-Julia` on GitHub.
2. **Clone Locally:**
   ```shell
   git clone https://github.com/YOUR_USERNAME/Cryoevap-Julia.git
   cd Cryoevap-Julia
   ```
3. **Branch Out:** Create a new branch for your feature or bugfix.
   ```shell
   git checkout -b feature/new-eos-model
   ```
4. **Develop:** Make your changes. Ensure you are following the architectural guidelines (see [Architecture of the Code](architecture.md)).
5. **Test:** There is no automated test suite. Run the notebooks in `Tests/` (e.g. `Tests/Test_PengRobinson_isobaric.ipynb`), `Tests/generate_plots.jl` (regenerates the documentation figures) and `Tests/Test_CPU_Time.jl` to check that you haven't broken existing functionality. If your change touches a differentiable code path, also run one case with `set_heat_transfer_params!` receiving `ForwardDiff.Dual`s, and check that dual numbers propagate through the solve without being stripped (e.g. by an over-typed function argument).
6. **Commit and Push:** Commit with a clear, descriptive message and push to your fork.
7. **Pull Request:** Open a Pull Request (PR) against the main repository. Describe what you changed and why.

## Code Style Guidelines

- Keep the code lightweight. Do not add heavy dependencies unless strictly necessary.
- Use explicit typing for structs, but leave function arguments loosely typed where possible to allow `ForwardDiff.Dual` numbers to flow through the solver for sensitivity analysis.
- Comment complex physical equations or algorithmic steps.

## Navigating the Codebase for Modifications

If you want to modify...
- **Heat transfer or PDE discretization?** Look in `src/model/`.
- **Sensitivity analysis?** Look in `src/model/sensitivity.jl`.
- **Spatial discretization (finite-difference mesh)?** Look in `src/mesh/`.
- **Thermodynamic properties?** Look in `src/thermo/`.
- **Tank presets (bundled CSV geometries)?** Look in `src/tank/storage_tanks/`.
- **Thermophysical property data (CSV files)?** Look in `src/thermo/thermophysical/Parameters/`.
- **Tank configurations?** Look in `src/tank/`.
- **Plotting?** Look in `src/plots/`. Plotting uses PyPlot, which requires a Python installation with matplotlib (PyCall installs a private Conda matplotlib if none is configured).
- **Documentation?** Look in `docs/` and `mkdocs.yml`. Preview locally with `pip install mkdocs` and then `mkdocs serve`.

Thank you for contributing!
