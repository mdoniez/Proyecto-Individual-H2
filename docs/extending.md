# Extending the Code

`Cryoevap.jl` combines plain CSV data files (tank geometries, mixture compositions, thermophysical correlations) with Julia's multiple dispatch (thermodynamic models) to make it possible to add new tanks, fluid mixtures, or new equations of state (EOS).

---

## How to Add a New Tank

Tank presets are plain CSV files read by [`init_tank`](api.md#init_tank); no code change is needed.

**Steps to add a tank:**

1. Create `src/tank/storage_tanks/<Name>_tank.csv` with one header row and one data row.
2. Required columns (any order): `height [m], d_i [m], d_o [m], V [m³], LF_0 [–], P0 [Pa], U_L, U_V, U_bot, U_roof [W/(m²·K)], Q_slab [W]`. `T_air` and `T_L` may also be present but are **ignored** by `init_tank`.
3. Load it with `init_tank("<Name>")`. A missing column raises an error naming the missing columns; pass `init_tank("<Name>", true)` for a confirmation message on success.

Minimal example:
```text
height,d_i,d_o,V,LF_0,P0,U_L,U_V,U_bot,U_roof,Q_slab
2.0,1.0,1.05,1.57,0.9,101325,0.02,0.02,0.02,0.02,0.0
```

`A_T` (the tank cross-section) is computed from `d_i`, not read from the CSV; `V` and `height` should be geometrically consistent, since only `V` and `A_T` are used to derive the liquid and vapour column heights ($L_{wet} = V_L/A_T$, $L_{dry} = V_V/A_T$).

---

## How to Add a Mixture

**(a) A new composition of existing species.** Add a row to `src/thermo/thermophysical/Parameters/LNG_mixcomp.csv`: the mixture name in the `Mixture` column, and **mole fractions** (not mass fractions) summing to 1 across the species columns. Then pass that name as the `cryogen` argument of [`set_simulation_properties!`](api.md#set_simulation_properties). Mixtures require `EOS = ["PengRobinson", "PengRobinson"]`, because IdealGas gives $K_i = 1$ for every component (no VLE).

**(b) A new species (advanced).** Add a column or row, keeping the **same species order**, to every one of:

- `MW.csv` (molar mass)
- `PR_LNG.csv` ($T_c$, $P_c$, $\omega$)
- `PRKijtable.csv` (a new row and column of $k_{ij}$)
- `Antoine_parameters.csv`
- `cp_constants.csv`, `k_constants.csv`
- `cp_L_parameters.csv`, `cp_V_parameters.csv`, `k_L_parameters.csv`, `k_V_parameters.csv`
- `rho_L_parameters.csv`
- `h_ig_poly.csv`
- `dhvap_constants.csv`
- `LNG_mixcomp.csv`

!!! warning "Column order matters"
    `comp_id` is a positional index into these files: `MW.csv` row/column *n* must refer to the same species as row/column *n* everywhere else. Adding a species out of order silently mismatches its properties.

---

## How to Add a New Thermodynamic Model (EOS)

To add a new EOS (e.g. SRK, GERG-2008), implement the `Thermo` generic interface for a new type. Use `src/thermo/EOS/PengRobinson.jl` and `src/thermo/EOS/IdealGas.jl` as templates.

1. **Define the struct.** Create `mutable struct SRK <: Thermo.AbstractThermo` in a new file under `src/thermo/EOS/`, holding the fields the solver reads directly: `MW`, `cp_l_func`, `cp_v_func`, `k_l_func`, `k_v_func`, `rho_L_fun` and `const_thermophysical`.
2. **Write the constructor.** `init_SRK(comp_id::Int, const_thermophysical::Bool = true)`, built from `init_cp`, `init_k` and `init_rho_L` (see [`api.md`](api.md#thermodynamic-models-eos-and-property-utilities)).
3. **Implement the `Thermo` generic functions** for `(obj::SRK, mix)` signatures: `Thermo.rho`, `Thermo.nu`, `Thermo.P(obj, mix, rho_val)`, `Thermo.drho_dt(obj, mix, dT_dt)`, `Thermo.phi` (a vector over `mix.components`, as in `PengRobinson.jl`), `Thermo.enthalpy`, `Thermo.enthalpy_sat` and `Thermo.z`. Heat capacities are not part of this interface: the solver uses `Mixture.cp_L_avg`/`Mixture.cp_V_avg`.
4. **Register the type.** `include` the new file in `src/Cryoevap.jl`, and add an `EOS == "SRK"` branch to `Mixture.init_Mixture` so that `set_simulation_properties!(tank, ..., ["SRK", "SRK"], ...)` builds it.

!!! tip "Dual compatibility"
    Avoid over-typing arguments (for example, do not annotate a temperature argument as `::Float64`), so that the new methods keep working when `Tank` parameters are promoted to `ForwardDiff.Dual` (see [`architecture/autodiff.md`](architecture/autodiff.md)).

---

## How to Modify the DAE Model

The phase and residual functions are ordinary function-valued fields on `Tank`: `tank.vapour_dae`, `tank.liquid_dae` and `tank.dae_system`. They can be reassigned after [`set_simulation_properties!`](api.md#set_simulation_properties), as long as the replacement keeps the same call signature and return contract described in [`architecture/model.md`](architecture/model.md):

```julia
tank.vapour_dae = my_custom_vapour_model
```

!!! warning "Current limitation"
    `solve_tank_dae!` builds the initial conditions and the differential/algebraic variable mask assuming the built-in state layouts (see `architecture/model.md#state-vector-layout`). A genuinely new state layout (different length or ordering) also requires matching changes in `src/tank/Tank_module.jl`, not just a new `dae_system` function.
