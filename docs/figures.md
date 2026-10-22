# Figures and Plotting

`Cryoevap.jl` provides several top-level plotting functions (defined in `src/plots/Plots_module.jl`) to visualize the results of a simulation. There is no `Plots` Julia module: these are plain functions in `Cryoevap`, built on `PyPlot` (which requires a Python installation with matplotlib). Each function operates directly on a `Tank` object after `solve_tank_dae!` has populated `tank.data`.

All seven functions share the signature `f(tank, unit = "h") -> PyPlot.Figure`, where `unit` is `"h"` (hours), `"s"` (seconds) or `"d"` (days) for the time axis; any other value raises an error. Save a figure with `fig.savefig("file.png")`.

## Available Plotting Functions

### `plot_volume(tank, unit = "h")`
A 2x2 grid of the liquid and vapour volumes `V_L`, `V_V` [m³] and the liquid and vapour molar densities `rho_L`, `rho_V` [mol/m³], all against time.

### `plot_P(tank, unit = "h")`
Two panels: the tank pressure `P` [kPa] and the liquid evaporation rate `dB_L` [mol/s]. In isobaric (open-tank) cases, the pressure panel is a flat line at `P0`.

![Pressure and evaporation rate for Case 2](assets/case2_P.png)
*Pressure and evaporation rate over 24 h for the multicomponent, non-isobaric tank of [Case 2](cases.md#case-2-multicomponent-mixture-non-isobaric-closed-tank).*

### `plot_TL(tank, unit = "h")`
Liquid temperature profiles at six evenly spaced times, against physical height [m] (node 1 is the tank bottom, the last node is the liquid-vapour interface).

!!! warning "Current limitation: flat profile in isobaric runs"
    The isobaric regime models the liquid as lumped and isothermal (`liquid_model_1D` is never called), so `plot_TL` shows a single vertical line at the initial saturation temperature, not a stratified profile. Stratification is only resolved in the non-isobaric regime.

![Liquid temperature for Case 1 (isobaric)](assets/case1_TL.png)
*`plot_TL` for the isobaric, pure-fluid tank of [Case 1](cases.md#case-1-pure-fluid-isobaric-open-tank): a flat, constant profile, as expected for the lumped liquid.*

### `plot_TV(tank, unit = "h")`
Vapour temperature profiles at six evenly spaced times, against physical height [m] (node 1 is the interface, the last node is the roof). Useful to observe the temperature gradient from the cryogenic interface up to the warm roof.

### `plot_TV_adim(tank, unit = "h")`
Vapour temperature profile against a **dimensionless** height coordinate on `[0, 1]`. Only the vertical axis is non-dimensionalized; the temperature itself is still in K.

### `plot_mix(tank, unit = "h")`
One subplot per component, showing both the liquid mole fraction `x` and the vapour mole fraction `y` over time. This is the key plot for visualizing weathering in multicomponent mixtures (it requires the `PengRobinson` thermodynamic model; see [Available Fluid Mixtures](presets.md#available-fluid-mixtures)).

![Mixture composition for Case 2](assets/case2_mix.png)
*`plot_mix` for [Case 2](cases.md#case-2-multicomponent-mixture-non-isobaric-closed-tank): liquid mole fractions stay nearly constant while the vapour becomes richer in methane.*

### `plot_BOG(tank, unit = "h")`
The vented boil-off gas rate `BOG` [mol/s]. This is only nonzero for isobaric (open) tanks; it is identically zero for closed (non-isobaric) tanks, because nothing is vented.

![Boil-off gas rate for Case 1](assets/case1_BOG.png)
*`plot_BOG` for [Case 1](cases.md#case-1-pure-fluid-isobaric-open-tank). The first sample is a start-up artifact of the post-processing (see [API Reference](api.md#simulation-results-tankdata)).*

## Customizing Plots

Since the plotting functions are built on `PyPlot`, they return standard `PyPlot.Figure` objects that you can customize with `PyPlot` syntax, or you can extract the raw arrays directly from `tank.data` (see [`tank.data`](api.md#simulation-results-tankdata)) to build fully custom figures. Time is in seconds and pressure in Pa in the raw data (the plotting functions convert units for display).

```julia
# Extracting raw data for custom plotting
time_vector = tank.data["Time"]   # [s]
pressure_vector = tank.data["P"]  # [Pa]

# Use PyPlot directly to create custom graphs
using PyPlot
figure()
plot(time_vector, pressure_vector, label="Tank Pressure")
xlabel("Time (s)")
ylabel("Pressure (Pa)")
legend()
```

A temperature profile at the final saved time, against physical vapour height:

```julia
using PyPlot
figure()
plot(tank.data["T_V"][:, end], tank.data["z_V"][:, end])
xlabel("Temperature (K)")
ylabel("Height (m)")
```

See also: [`architecture/plots.md`](architecture/plots.md) for the internal structure of the plotting functions, and [API Reference](api.md#plotting) for the compact function list.
