# Thermodynamics

The thermodynamics layer (`src/thermo/`) evaluates equation-of-state (EOS) and thermophysical properties for the liquid and vapour phases. The real Julia submodules are `Thermo`, `Mixture`, `Thermophysical`, `IdealGasModel` and `PengRobinsonModel`.

All densities, heat capacities and enthalpies in this layer are **molar**: ρ in mol/m³, cp in J/(mol·K), h and Δh_vap in J/mol, k in W/(m·K), MW in g/mol.

## Types

### `Thermo.AbstractThermo`

The abstract type shared by every EOS component (`IdealGas`, `PengRobinson`). Generic functions dispatch on it.

### `Mixture.MixtureModel`

`MixtureModel{S<:Real, C<:AbstractThermo}`, defined in the `Mixture` module, represents one phase (liquid or vapour) of the tank.

| Field | Type | Unit | Description |
|---|---|---|---|
| `T` | `Vector{S}` | K | Nodal temperature profile |
| `T_avg` | `S` | K | Spatial average of `T` |
| `T_sat` | `S` | K | Interface value: `T[1]` for vapour, `T[end]` for liquid |
| `V` | `S` | m³ | Phase volume |
| `P` | `S` | Pa | Pressure |
| `x` | `Vector{S}` | – | Mole fractions |
| `comp_ids` | `Vector{Int}` | – | Component ids (index into `MW.csv`, 1-based) |
| `components` | `Vector{C}` | – | Per-component EOS objects |
| `phase` | `String` | – | `"liquid"` or `"vapour"` |
| `EOS` | `String` | – | `"IdealGas"` or `"PengRobinson"` |
| `const_thermophysical` | `Bool` | – | Constant vs. polynomial cp/k |
| `mesh` | `Mesh` | – | The phase's spatial mesh |

`comp_ids` holds integers, not component name strings, and `EOS` is a string label, not an object.

### `IdealGas` / `PengRobinson`

Per-component EOS objects (module `IdealGasModel` / `PengRobinsonModel`). `IdealGas` stores only the constant-property closures. `PengRobinson` additionally stores `Tc`, `Pc`, `ω` (from `PR_LNG.csv`) and the binary interaction matrix `k_ij` (from `PRKijtable.csv`) as full library vectors/matrices, not per-component scalars.

## Generic interface (`Thermo`)

All functions take `(obj, mix)` except where noted:

| Function | Signature | Evaluated at |
|---|---|---|
| `Thermo.rho` | `rho(obj, mix)` | nodal `T` |
| `Thermo.nu` | `nu(obj, mix)` | nodal `T` |
| `Thermo.P` | `P(obj, mix, rho_val)` | – |
| `Thermo.drho_dt` | `drho_dt(obj, mix, dT_dt)` | – |
| `Thermo.phi` | `phi(obj, mix)` | `T_sat` (PR), 1 (IdealGas) |
| `Thermo.enthalpy` | `enthalpy(obj, mix)` | `T_avg` |
| `Thermo.enthalpy_sat` | `enthalpy_sat(obj, mix)` | `T_sat` |
| `Thermo.z` | `z(obj, mix)` | `T_sat` (PR), 1 (IdealGas) |

`Thermo.enthalpy_sat` is defined but not exported; call it as `Thermo.enthalpy_sat`. Fallbacks (no matching method) throw `MethodError`.

## Functions

### `init_IdealGas`

```julia
init_IdealGas(comp_id::Int, const_thermophysical::Bool = true) -> IdealGas
```

Builds a single ideal-gas component from an integer id.

### `init_PengRobinson`

```julia
init_PengRobinson(comp_id::Int, const_thermophysical::Bool = true) -> PengRobinson
```

Builds a single Peng-Robinson component from an integer id, additionally loading `Tc`, `Pc`, `ω` and `k_ij`.

**Component id map** (1-based, from `MW.csv`):

| id | Component | id | Component |
|---|---|---|---|
| 1 | Methane | 7 | Isopentane |
| 2 | Ethane | 8 | Oxygen |
| 3 | Propane | 9 | CO2 |
| 4 | Butane | 10 | Nitrogen |
| 5 | Isobutane | 11 | Hydrogen |
| 6 | Pentane | 12 | Heptane |

### `antoine` / `antoine_P`

```julia
antoine(pol::Vector, P) -> T_sat   # [K], P in [Pa]
antoine_P(pol::Vector, T) -> P_sat # [Pa], T in [K]
```

`pol = [A, B, C]`, with `log10(P/bar) = A − B/(T + C)`. Coefficients and validity ranges are in `src/thermo/init/Antoine_parameters.csv`.

```julia
antoine([3.7362, 264.651, -6.788], 101325.0)  # ≈ 77.3 K (N2)
```

### `init_polyTv!`

```julia
init_polyTv!(tank::Tank, a::Vector) -> tank
```

Sets the vapour temperature profile to `a[1] + a[2]z + a[3]z² + a[4]z³` over the **dimensionless** `mesh_V.z_grid`, then corrects the roof node to satisfy the roof boundary condition. Call it after `set_simulation_properties!`, `set_heat_transfer_params!` and setting `tank.boundary_roof`.

### Thermophysical initializers

| Function | Returns | Unit |
|---|---|---|
| `init_cp(comp_id, const_thermophysical)` | `(liquid_fn, vapour_fn)`, closures of `T` | J/(mol·K) |
| `init_k(comp_id, const_thermophysical)` | `(liquid_fn, vapour_fn)`, closures of `T` | W/(m·K) |
| `init_rho_L(comp_id)` | closure of `T` | mol/m³ |
| `init_h_ig(comp_id)` | closure of `T` | J/mol |
| `init_dhvap(comp_id)` | `Float64` | J/mol |

`const_thermophysical = true` uses constant cp and k (`cp_constants.csv`, `k_constants.csv`); `false` uses temperature polynomials (quintic for `cp_L`/`k_L`, cubic for `cp_V`/`k_V`). `rho_L` is always a cubic polynomial and `h_ig` a cubic polynomial, regardless of `const_thermophysical`.

## Data files (`src/thermo/...`)

| File | Contents |
|---|---|
| `thermophysical/Parameters/MW.csv` | Molar mass per component [g/mol] |
| `EOS/PR/PR_LNG.csv` | `Tc, Pc, ω` per component |
| `EOS/PR/PRKijtable.csv` | Binary interaction parameters |
| `thermophysical/Parameters/LNG_mixcomp.csv` | Mole fractions per named mixture/cryogen |
| `init/Antoine_parameters.csv` | Antoine `[A, B, C]` coefficients and validity range |
| `thermophysical/Parameters/cp_constants.csv`, `cp_*_parameters.csv` | Constant / polynomial heat capacities |
| `thermophysical/Parameters/k_constants.csv`, `k_*_parameters.csv` | Constant / polynomial conductivities |
| `thermophysical/Parameters/rho_L_parameters.csv` | Liquid density polynomial |
| `thermophysical/Parameters/h_ig_poly.csv` | Ideal-gas enthalpy polynomial |
| `thermophysical/Parameters/dhvap_constants.csv` | Latent heat constants |

!!! warning "Current limitations"
    - Heat capacities are not part of the EOS interface: the solver uses `Mixture.cp_L_avg`/`Mixture.cp_V_avg` for both EOS, and Peng-Robinson has no cp departure function.
    - IdealGas gives `phi = 1`, so `K = φ_L/φ_V = 1`: ideal-gas mixtures never separate (no weathering). Use Peng-Robinson for mixtures.
    - The fields `V_KM`, `k1_ERKM`, `k2_ERKM` and `Ps_CH4_fun` on `PengRobinson` are reserved placeholders and are currently always `nothing`.

## See also

- [API Reference: Mixture module](../api.md#mixture-module)
- [API Reference: thermodynamic models](../api.md#units-and-conventions)
- [Initialization](init_tank.md)
