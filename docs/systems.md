# Types of Systems

`Cryoevap.jl` combines modular differential-algebraic equation (DAE) models with thermodynamic Equations of State (EOS) to represent the physics of a storage system. The model is **molar**: moles, molar density and molar enthalpy throughout. See [Units and conventions](api.md#units-and-conventions) for the full convention.

Symbol | Code | Unit
---|---|---
$N_L$, $N_V$ | `rho_L .* V_L`, `rho_V .* V_V` | mol
$\rho_L$, $\rho_V$ | `tank.data["rho_L"]`, `tank.data["rho_V"]` | mol/m³
$V_L$, $V_V$ | `tank.data["V_L"]`, `tank.data["V_V"]` | m³
$B_L$ | `tank.data["B_L"]` | mol (cumulative evaporated from the liquid)
$B$ | `tank.data["B"]` | mol (cumulative vented; 0 when closed)
$P$ | `tank.data["P"]` | Pa
$\Delta h_{vap}$ | `dHvap` | J/mol
$Q_{Vin}$, $Q_{Lin}$, $Q_b$ | heat ingress to vapour, liquid, bottom | W
$Q_{VI}$, $Q_{IL}$ | conduction to/from the interface | W
$\eta$ | `tank.eta` | – (vapour wall-heat partition coefficient)
$U_L, U_V, U_{bot}, U_{roof}$ | `tank.U_L`, `tank.U_V`, `tank.U_bot`, `tank.U_roof` | W/(m²·K) (heat-transfer coefficients, **not** energy)

No mass-based balances are used anywhere in the solver.

## 1. Regimes (Isobaric vs Non-Isobaric)

The solver selects one of two DAE systems depending on `tank.open_tank` (set by [`set_simulation_properties!`](api.md#set_simulation_properties)). See [`architecture/model.md`](architecture/model.md) for the exact residuals and the full state-vector layout.

### Isobaric Systems (open tank, `open_tank = true`)

Governed by `dae_isobaric`. Pressure is **not a state**: $P$ stays fixed at `P0` for the whole simulation.

- Total moles (venting allowed): $\dfrac{d}{dt}(\rho_L V_L + \rho_V V_V) = -\dot B$
- Volume: $\dot V_L + \dot V_V = 0$
- Interface energy balance: $\dot B_L \, \Delta h_{vap} = Q_b + Q_{Lin} + Q_{VI} + \eta\, Q_{Vin} - S_{bc}$
- Vented moles: $\dot B = \dot B_L - \dfrac{d}{dt}(\rho_V V_V)$
- The vapour temperature field follows a 1-D advection-diffusion equation with a wall heat source; the vapour advects with the vent velocity $v_z = 4\dot B_L/(\rho_V \pi d_i^2)$.

!!! note "The liquid is lumped"
    In the isobaric regime, the liquid is **not** spatially resolved: `liquid_model_1D` is never called, and $T_L$ stays uniform at its initial saturation value. There is no liquid stratification in this regime; see [Case 1](cases.md#case-1-pure-fluid-isobaric-open-tank).

### Non-Isobaric Systems (closed tank, `open_tank = false`)

Governed by `dae_nonisobaric`. Pressure **is** a state variable.

- Total moles (closed): $\dfrac{d}{dt}(\rho_L V_L + \rho_V V_V) = 0$
- Volume, in differential form: $\dot V_L + \dot V_V = 0$
- Interface energy balance: $\dot B_L \, \Delta h_{vap} = Q_{VI} - Q_{IL} + \eta\, Q_{Vin} + S_{be} - S_{bc}$
- Evaporated moles: $\dot B_L = -\dfrac{d}{dt}(\rho_L V_L)$
- Both $T_L$ and $T_V$ are resolved as 1-D profiles, coupled through interface continuity $T_L[\text{end}] = T_V[1]$ and the phase-equilibrium condition at the interface (Antoine for a pure fluid, or the VLE relations described in section 3 for a mixture).

In a closed tank, heat ingress raises the vapour inventory and hence the pressure; there is no venting ($B \equiv 0$, so `plot_BOG` and `sensitivity_BOR` are not useful for this regime — see [Case 2](cases.md#case-2-multicomponent-mixture-non-isobaric-closed-tank)).

### Heat flows and the partition coefficient

Lateral heat ingress uses the tank's **outer** diameter $d_o$:

$$ Q_{Vin} = U_V \pi d_o L_{dry} (T_{air} - T_{V,avg}), \qquad Q_{Lin} = U_L \pi d_o L_{wet} (T_{air} - T_{L,avg}) $$

with $L_{dry} = V_V/A_T$ and $L_{wet} = V_L/A_T$. The bottom heat flow $Q_b$ is `Q_slab` when it is nonzero, otherwise $U_{bot} A_T (T_{air} - T_{L,avg})$.

$\eta$ (`tank.eta`, default 0.97) is the **vapour wall-heat partition coefficient**: the fraction of the vapour-wall heat ingress $Q_{Vin}$ routed directly to interfacial evaporation (the $\eta\, Q_{Vin}$ term above). The remaining $(1-\eta)$ fraction heats the vapour bulk through wall and roof source terms scaled by $(1-\eta)$. See [`set_heat_transfer_params!`](api.md#set_heat_transfer_params) for the full definition.

---

## 2. Equations of State (EOS)

Density, heat capacity, enthalpy and vapour-liquid equilibrium are computed by an EOS attached to each phase (`tank.liquid_phase`, `tank.vapour_phase`). `Cryoevap.jl` ships two thermodynamic models (EOS).

### Ideal Gas Model (`IdealGas`)

A simplified model:

- The vapour phase behaves as an ideal gas ($P = \rho R T$, $\rho$ in mol/m³).
- Liquid density is estimated via an empirical polynomial (`rho_L`), independent of the chosen EOS.
- Vapour enthalpy is integrated from an ideal-gas heat-capacity polynomial; the latent heat $\Delta h_{vap}$ is a tabulated constant per component.
- The fugacity coefficient is $\phi = 1$ for every component. Consequently $K_i = \phi_{L,i}/\phi_{V,i} = 1$: **IdealGas mixtures do not separate** (no VLE, no weathering). Use PengRobinson for mixtures.
- The pure-fluid saturation temperature, for either EOS, is always obtained from the Antoine equation, not from the EOS itself.

*Best for: fast approximations of pure substances, where no VLE is needed.*

### Peng-Robinson Model (`PengRobinson`)

A cubic equation of state:

- Handles vapour and liquid non-idealities via the cubic roots of the compressibility factor $Z$.
- Computes an enthalpy departure function, evaluated at the phase's `T_sat` (interface) or `T_avg` (bulk).
- Computes fugacity coefficients for each component, used to build $K_i = \phi_{L,i}/\phi_{V,i}$ for mixture VLE.
- Uses van der Waals one-fluid mixing rules with binary interaction parameters $k_{ij}$.
- The liquid density used in the balances is still the polynomial `rho_L` (`Mixture.rho_L_avg`), regardless of the EOS choice.

!!! note "Heat capacities"
    Peng-Robinson is used for densities, pressure and fugacities only; it does not provide a heat-capacity departure function. `cp_L` and `cp_V` always come from the correlations selected by `const_thermophysical` (`Mixture.cp_L_avg`, `Mixture.cp_V_avg`), independent of the EOS.

*Best for: multicomponent mixtures (like LNG), where VLE and non-isobaric pressure build-up must be resolved.*

`const_thermophysical` (an argument of `set_simulation_properties!`) selects constant cp/k correlations (`true`) or temperature-dependent polynomials (`false`), independently of the EOS choice.

---

## 3. Composition (Pure vs Mixture)

The number of components (`length(tank.comp_names)`, set from the chosen `cryogen`) changes how state variables are allocated in the DAE system.

### Pure Fluids

- A single species is defined (e.g. `cryogen = "Nitrogen"`).
- Mole fractions $x$, $y$ are fixed; they are not part of the state.
- The interface temperature is always the Antoine saturation temperature $T_{sat}(P)$, whichever EOS is selected.

### Mixtures

- Represented by a [`MixtureModel`](api.md#mixture-module) (module `Mixture`), one instance per phase (`tank.liquid_phase`, `tank.vapour_phase`).
- The state vector carries both liquid and vapour mole fractions: $n_c$ values of $x_i$ and $n_c$ values of $y_i$, closed by $\sum x_i = 1$, $\sum y_i = 1$ and the equilibrium relation $y_i = K_i x_i$, with $K_i = \phi_{L,i}/\phi_{V,i}$.
- Mixing rules (van der Waals one-fluid with binary interaction parameters $k_{ij}$, for Peng-Robinson) evaluate mixture fugacities, enthalpies and densities.
- With IdealGas, $K_i \equiv 1$ (see section 2): mixtures require `EOS = ["PengRobinson", "PengRobinson"]` to resolve weathering — the preferential evaporation of lighter components (e.g. nitrogen or methane), which changes the vapour and liquid composition over time (and, as a consequence, properties such as the heating value; the code does not compute a Wobbe Index).
- **Initialization:** the initial equilibrium is found by a Brent root search on $\sum_i x_i K_i(T) = 1$ (the bubble point), with an inner successive-substitution loop for $y$. The liquid is set uniform at the resulting bubble temperature.

See also: [`api.md#mixture-module`](api.md#mixture-module), [`architecture/thermo.md`](architecture/thermo.md), [`architecture/model.md`](architecture/model.md).
