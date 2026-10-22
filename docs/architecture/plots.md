# Plotting

The plotting functions (`src/plots/Plots_module.jl`) are top-level `Cryoevap` functions, not a Julia module — there is no `Plots` submodule, and the package does not depend on Plots.jl. They use `PyPlot`, which requires a working Python/matplotlib backend (`__init__` sets `ENV["KMP_DUPLICATE_LIB_OK"] = "TRUE"` to avoid a common OpenMP conflict).

All seven functions share the signature `f(tank, unit = "h")`, where `unit` is `"h"` (hours), `"s"` (seconds) or `"d"` (days) — any other value errors — and return a `PyPlot.Figure`:

```julia
fig = plot_P(tank, "h")
fig.savefig("case1_P.png")
```

## Functions

### `plot_volume`

2×2 grid: `V_L`, `V_V` [m³] (top) and `rho_L`, `rho_V` [mol/m³] (bottom).

### `plot_P`

Two panels: pressure `P` [kPa] and evaporation rate `dB_L` [mol/s].

### `plot_TL` / `plot_TV`

1D temperature profiles at 6 evenly spaced times, against physical height [m]. In the isobaric regime, `plot_TL` shows a flat (constant) profile, because the liquid is lumped and isothermal there — see [Types of Systems](../systems.md).

### `plot_TV_adim`

Vapour temperature against the **dimensionless** mesh coordinate (`[0, 1]`), instead of physical height. Only the height axis is non-dimensional; the temperature values are still in K.

### `plot_mix`

One subplot per component, showing both the liquid mole fraction `x` and the vapour mole fraction `y` over time.

### `plot_BOG`

Vented boil-off gas rate `BOG` [mol/s]. Identically zero for closed tanks (`open_tank = false`), since nothing is vented.

## See also

- [Figures](../figures.md)
- [API Reference: plotting](../api.md#plotting)
