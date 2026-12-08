import Parameters: @with_kw
import ForwardDiff

import DifferentialEquations: DAEProblem, DAEFunction, solve, DFBDF, NoInit, ShampineCollocationInit, BrownFullBasicInit
import NonlinearSolve: NonlinearProblem, Broyden, solve as nlsolve
import DiffEqCallbacks: SavedValues, SavingCallback
using Roots: Brent, find_zero

"""
Data structure to hold tank properties and simulation data.

Parametrized on the scalar type `T` of the heat-transfer / environment parameters
(`U_L`, `U_V`, `U_bot`, `U_roof`, `eta`, `Q_slab`, `T_air`). With `T = Float64` this
is the ordinary tank; building a `Tank` whose parameters are `ForwardDiff.Dual`
makes a full `solve_tank_dae!` differentiable with respect to those parameters.
"""
@with_kw mutable struct Tank{T<:Real}
    # Tank properties
    name    ::String    # Name of the tank
    d_i     ::Float64   # Inner diameter in meters
    d_o     ::Float64   # Outer diameter in meters
    V       ::Float64   # Volume in cubic meters
    H       ::Float64   # Height in meters
    A_T     ::Float64   # Cross sectional area in square meters
    U_L     ::T         # Heat transfer coefficient for the liquid phase
    U_V     ::T         # Heat transfer coefficient for the vapor phase
    U_bot   ::T         # Heat transfer coefficient for the bottom
    U_roof  ::T         # Heat transfer coefficient for the roof
    LF_0    ::Float64   # Initial liquid fraction
    P0      ::Float64   # Initial pressure in Pascals
    Q_slab  ::T         # Heat transfer through the bottom slab
    eta     ::T = 0.97  # Vapour heat partitioning coefficient

    # Simulation properties
    time_simulation ::Float64 = NaN       # Simulation time in seconds
    time_step       ::Float64 = 1.0       # Time step in seconds
    T_air           ::T = 298.15          # Temperature in Kelvin
    boundary_roof   ::String  = "Robin"   # Boundary condition for the roof
    boundary_bot    ::String  = "Newmann" # Boundary condition for the bottom
    open_tank       ::Bool    = false     # If the tank is open or closed
    mesh_L          ::Union{Mesh, Nothing} = nothing       # Mesh for liquid phase
    mesh_V          ::Union{Mesh, Nothing} = nothing       # Mesh for vapor phase
    
    # Mixture
    cryogen        ::String  = "Nitrogen" # Cryogen used in the tank
    comp_names     ::Vector{String} = [""]   # Component names for the cryogen
    antoine_params ::Vector{Vector{Float64}} = [[]] # Antoine parameters for the cryogen
    liquid_phase   ::Union{MixtureModel, Nothing} = nothing  # Liquid phase thermodynamic properties
    vapour_phase   ::Union{MixtureModel, Nothing} = nothing  # Vapor phase thermodynamic properties

    # Model
    vapour_dae ::Union{Function, Nothing} = nothing  # Vapour phase temperature model
    liquid_dae ::Union{Function, Nothing} = nothing  # Liquid phase temperature model
    dae_system ::Union{Function, Nothing} = nothing  # Combined DAE residual

    # Ortho-para conversion
    k_op  ::T       = 0.0
    dH_op ::Float64 = 1417.16

    # Solution
    sol    = nothing  # Solution of the DAE system
    sol_d  = nothing  # Derivative of the solution
    data   = nothing  # Data for plotting or analysis

end

# Differentiable parameters and the scalar type carrying them
const PARAM_FIELDS = (:U_L, :U_V, :U_bot, :U_roof, :Q_slab, :eta, :T_air, :k_op)
paramtype(::Tank{T}) where {T} = T

"""
Rebuild a tank at scalar type `T`, optionally overriding parameter fields by keyword.
Used to promote a `Tank{Float64}` to dual numbers (and back) for differentiation.
"""
function rebuild_tank(tank::Tank, ::Type{T}; kw...) where {T<:Real}
    vals = map(fieldnames(Tank)) do f
        v = haskey(kw, f) ? kw[f] : getfield(tank, f)
        f in PARAM_FIELDS ? convert(T, v) : v
    end
    return Tank{T}(vals...)
end

# Tank with the parameter values stripped of any dual part (for Float64 initialization)
_value_tank(tank::Tank{Float64}) = tank
_value_tank(tank::Tank) = rebuild_tank(tank, Float64; (f => ForwardDiff.value(getfield(tank, f)) for f in PARAM_FIELDS)...)

# Step-size error norm based only on the physical state (the value part of any dual
# numbers). When differentiating through the solve, this keeps the adaptive step
# control driven by the trajectory rather than by the parameter sensitivities, which
# avoids spurious step rejections. For Float64 it is the usual RMS norm.
_sensnorm(u::AbstractArray, t) = sqrt(sum(x -> abs2(ForwardDiff.value(x)), u) / length(u))
_sensnorm(u, t) = abs(ForwardDiff.value(u))

"""
# Initialize the temperature and vapour composition for a non-isobaric tank with a mixture.
------
# Inputs:
- tank: Tank data structure containing properties and initial conditions.
------
# Return:
- u0: Vector of initial conditions for the tank DAE system.
"""
function initial_conditions_mix(tank::Tank)
    # Extract initial values
    T_L_orig = copy(tank.liquid_phase.T)
    T_V_orig = copy(tank.vapour_phase.T)
    V_L, V_V, P0 = tank.liquid_phase.V, tank.vapour_phase.V, tank.P0
    xL = copy(tank.liquid_phase.x); xL ./= sum(xL)
    n  = length(xL)

    # Calculate K_i(T,P0) and yV iteratively for a given T
    function Ky_at_T(T; itmax=20, tol=1e-10)
        y_old   = copy(tank.vapour_phase.x)
        for _ in 1:itmax
            # Update states
            Mixture.update_mixture!(tank.liquid_phase, fill(T, tank.mesh_L.n_z), V_L, P0, xL)
            Mixture.update_mixture!(tank.vapour_phase, fill(T, tank.mesh_V.n_z), V_V, P0, y_old)
            phiL  = Mixture.phi(tank.liquid_phase)
            phiV  = Mixture.phi(tank.vapour_phase)
            Kvec  = phiL ./ phiV
            y_new = Kvec .* xL;
            y_new ./= sum(y_new)
            if maximum(abs.(y_new .- y_old)) < tol
                return Kvec, y_new
            end
            y_old = y_new
        end
        # Last consistent evaluation
        Mixture.update_mixture!(tank.liquid_phase, fill(T, tank.mesh_L.n_z), V_L, P0, xL)
        Mixture.update_mixture!(tank.vapour_phase, fill(T, tank.mesh_V.n_z), V_V, P0, y_old)
        phiL = Mixture.phi(tank.liquid_phase); phiV = Mixture.phi(tank.vapour_phase)
        Kvec = phiL ./ phiV
        y_out = y_old ./ sum(y_old)
        return Kvec, y_out
    end

    # Para/ortho isomer mixtures are pseudo-pure: the bubble point is the Antoine
    # saturation temperature at P0 and y = x. This must match the algebraic closure used
    # in `dae_nonisobaric`, otherwise the initial state is inconsistent (the solver runs
    # with `initializealg = NoInit`).
    isomers = is_isomer_mixture(tank)

    # Bubble point residual
    last_y = Ref{Vector{Float64}}(copy(xL))
    F(T) = begin
        Kvec, y_out = Ky_at_T(T)
        last_y[] = y_out
        sum(xL .* Kvec) - 1.0
    end

    if isomers
        Tstar = sum(xL[i] * antoine(tank.antoine_params[i], P0) for i in 1:n)
        yV    = copy(xL)
    else
        # Seed and bracket
        Tseed = T_L_orig[end]
        Tlo, Thi = Tseed - 10.0, Tseed + 10.0
        flo, fhi = F(Tlo), F(Thi)
        for _ in 1:6
            if isfinite(flo) && isfinite(fhi) && sign(flo) != sign(fhi); 
                break
            end
            Tlo -= 10.0; Thi += 10.0
            flo, fhi = F(Tlo), F(Thi)
        end

        # Solve for bubble point temperature
        Tstar = find_zero(F, (Tlo, Thi), Brent(); xtol=1e-8, maxevals=200)
        yV    = last_y[]
    end
    
    if mean(T_V_orig) == T_V_orig # Uniform
        T_V_upd = fill(Tstar, tank.mesh_V.n_z)
    else # Non-uniform
        T_V_upd = T_V_orig 
    end
    # Restore original temperature profiles but apply bubble point at interface
    tank.liquid_phase.T .= ones(tank.mesh_L.n_z) * Tstar
    tank.vapour_phase.T .= T_V_upd
    tank.liquid_phase.T[end] = Tstar
    tank.vapour_phase.T[1] = Tstar
    tank.vapour_phase.x .= yV

    Mixture.update_mixture!(tank.liquid_phase, tank.liquid_phase.T, V_L, P0, xL)
    Mixture.update_mixture!(tank.vapour_phase, tank.vapour_phase.T, V_V, P0, yV)

    rhoL = Mixture.rho_L_avg(tank.liquid_phase)
    rhoV = Mixture.rho_avg(tank.vapour_phase)

    # Return initial conditions vector
    return [V_L, V_V, rhoL, rhoV, 0.0, P0, xL..., yV..., tank.liquid_phase.T..., tank.vapour_phase.T...]
end

"""
# Initialize the derivatives of the initial conditions for the tank DAE system.
------
# Inputs:
- tank: Tank data structure containing properties and initial conditions.
------
# Return:
- u0: Vector of initial conditions for the tank DAE system.
- du0: Vector of derivatives of the initial conditions for the tank DAE system.
"""
function initial_conditions_derivatives(tank::Tank, u0)
    # Initial derivatives
    du0  = zeros(length(u0))
    res0 = zeros(length(u0))

    # Function to compute the residuals
    function residual!(res, vars, p)
        tank.dae_system(res0, vars, u0, tank, 0.0)
        res .= res0
        return nothing  
    end

    # Solve for the derivatives using a nonlinear solver
    sol = nlsolve(NonlinearProblem(residual!, du0, nothing), Broyden(), abstol=1e-8, maxiters=1000)

    return u0, sol.u
end

"""
# Solve the DAE system for the tank over the specified simulation time.
------
# Inputs:
- tank: Tank data structure containing properties and initial conditions.
- autodiff: Jacobian mode for the integrator. `false` (default) uses finite
  differences; `true` uses ForwardDiff (more accurate, usually slower). An
  `ADTypes.AbstractADType` may also be passed.
------
# Return:
- Nothing. The solution is stored in the tank data structure.
"""
function solve_tank_dae!(tank::Tank; autodiff = false)
    n_components = length(tank.liquid_phase.comp_ids)

    # Initial conditions are computed in Float64 (they do not depend on the
    # differentiable parameters); `vtank` strips any dual part for that step.
    T     = paramtype(tank)
    vtank = _value_tank(tank)

    if tank.open_tank # Isobaric tank
        if length(tank.liquid_phase.x) == 1
            u0 = [vtank.liquid_phase.V, vtank.vapour_phase.V, Mixture.rho_avg(vtank.vapour_phase),
                0.0, 0.0, vtank.liquid_phase.x..., vtank.vapour_phase.x..., vtank.vapour_phase.T...]
            u0, du0 = initial_conditions_derivatives(vtank, u0)
        else
            u0_mix = initial_conditions_mix(vtank)
            u0 = vcat(
                u0_mix[1], u0_mix[2], u0_mix[4], 0.0, 0.0,
                u0_mix[7:6+n_components],
                u0_mix[7+n_components:6+2*n_components],
                u0_mix[7 + 2*n_components + tank.mesh_L.n_z : end]
            )
            u0, du0 = initial_conditions_derivatives(vtank, u0)
        end

        differentiable_var = trues(length(u0));
        differentiable_var[1:6+2*n_components] .= false;
        differentiable_var[3] = true; # rho_V is differentiable

    else # Non isobaric tank
        if length(tank.liquid_phase.x) == 1
            u0 = [vtank.liquid_phase.V, vtank.vapour_phase.V, Mixture.rho_L_avg(vtank.liquid_phase),
                  Mixture.rho_avg(vtank.vapour_phase), 0.0, vtank.P0, vtank.liquid_phase.x...,
                  vtank.vapour_phase.x..., vtank.liquid_phase.T..., vtank.vapour_phase.T...]
            u0, du0 = initial_conditions_derivatives(vtank, u0)
        else
            u0      = initial_conditions_mix(vtank)
            u0, du0 = initial_conditions_derivatives(vtank, u0)
        end

        differentiable_var = trues(length(u0));
        differentiable_var[vcat([1, 2, 3, 4, 6], 7:6+2*n_components)] .= false;
    end

    # Promote so the solve propagates dual numbers when the parameters are dual.
    u0  = convert(Vector{T}, u0)
    du0 = convert(Vector{T}, du0)

    tspan = (0.0, tank.time_simulation)

    # Cache for derivatives at the saved times
    saved_du = SavedValues(Float64, Vector{T})
    saving_du = SavingCallback(
        (u, t, integ) -> copy(integ(t, Val{1})),
        saved_du;
        saveat = tspan[1]:tank.time_step:tspan[2]
    )

    prob = DAEProblem(DAEFunction(tank.dae_system), du0, u0, tspan, tank, differential_vars = differentiable_var);

    tank.sol = solve(prob, DFBDF(autodiff=autodiff),
                reltol=1e-6,
                abstol=1e-6,
                initializealg=NoInit(),
                maxiters=1e8,
                internalnorm = _sensnorm,
                callback = saving_du,
                saveat = tspan[1]:tank.time_step:tspan[2])

    tank.sol_d = saved_du

    save_results!(tank)  # Save results in the tank data structure

    return nothing
end

"""
# Calculate evaporation and boil-off gas rates for the tank.
------
# Inputs:
- tank: Tank data structure containing properties and simulation data.
------
# Return:
- dB_L: Evaporation rate from the liquid phase (mol/s).
- BOG: Total boil-off gas rate (mol/s).
"""
function evap_rate(tank::Tank)

    # Parameters
    t_export = collect(0.0:tank.time_step:tank.time_simulation)
    n        = length(t_export)
    n_L      = tank.mesh_L.n_z
    n_V      = tank.mesh_V.n_z
    n_components = length(tank.liquid_phase.comp_ids)

    # Extract variables from tank data
    T_L   = tank.data["T_L"]
    T_V   = tank.data["T_V"]
    rho_V = tank.data["rho_V"]
    V_V   = tank.data["V_V"]
    V_L   = tank.data["V_L"]
    x     = tank.data["x"]
    y     = tank.data["y"]
    L_wet = V_L ./ tank.A_T

    # Temporal derivatives
    drho_V = dydt(t_export, rho_V)
    dV_V   = dydt(t_export, V_V)

    # Initialize output arrays
    dB_L = similar(rho_V)
    BOG  = similar(rho_V)

    @inbounds for i in 1:n
        # Geometry
        L_dry = V_V[i] / tank.A_T
        
        # Update mixture properties at current state
        Mixture.update_mixture!(tank.liquid_phase, T_L[:,i], V_L[i], tank.liquid_phase.P, x[:,i])
        Mixture.update_mixture!(tank.vapour_phase, T_V[:,i], V_V[i], tank.vapour_phase.P, y[:,i])

        # Heat fluxes
        Q_Vin = tank.U_V  * pi * tank.d_o * L_dry     * (tank.T_air - Mixture.T_avg(tank.vapour_phase))
        Q_Lin = tank.U_L  * pi * tank.d_o * L_wet[i]  * (tank.T_air - Mixture.T_avg(tank.liquid_phase))
        Q_b   = tank.Q_slab != 0 ? tank.Q_slab : tank.U_bot * tank.A_T * (tank.T_air - Mixture.T_avg(tank.liquid_phase))
        Q_VI  = Q_VLI(T_V[:,i], tank, L_dry, "vapour")
        Q_IL  = -Q_VLI(reverse(T_L[:,i]), tank, L_wet[i], "liquid")
        # Heat of vaporization
        dHvap = Mixture.h_sat(tank.vapour_phase) - Mixture.h_sat(tank.liquid_phase)

        # Evaporation rate from the liquid phase and BOG
        if tank.open_tank
            dB_L[i] = (Q_b + Q_VI + Q_Lin + Q_Vin * tank.eta) / dHvap
            BOG[i]  = dB_L[i] - rho_V[i] * dV_V[i] - V_V[i] * drho_V[i]
        else
            dB_L[i] = (Q_b + Q_VI - Q_IL + Q_Vin * tank.eta) / dHvap
            BOG[i]  = 0.0
        end
        
    end

    return dB_L, BOG
end

"""
Calculate state variable derivative finite difference approximation dydt from
the numerical solution y evaluated in the discretized time domain t.
------
# Inputs:
- y: Dependent variable 
- t: Discretized time domain
------
# Return:
- dy: State variable derivative
"""
function dydt(t, y)
    dy = zeros(eltype(y), length(t))
    # dydt|t=0 = 0
    # Assume equally spaced dt
    dt = t[2] - t[1]
    # Second order central differences
    dy[2:end-1] = (y[3:end] - y[1:end-2]) / (2*dt)
    # Second order backward differences
    dy[end] = (3*y[end] - 4*y[end-1] + y[end-2]) / (2*dt)
    
    return dy

end
"""
# Save the results of the tank simulation at specified time points.
------
# Inputs:
- tank: Tank data structure containing simulation results.
------
# Return:
- Nothing. The results are stored in the tank data structure.
------
"""
function save_results!(tank::Tank)

    # Define the time points where results will be saved
    t_export = 0.0:tank.time_step:tank.time_simulation 

    # Interpolate the solution at the specified time points
    tank.data = tank.sol(t_export)

    # Save the results in a structured format
    n_L = tank.mesh_L.n_z
    n_V = tank.mesh_V.n_z
    n_components = length(tank.liquid_phase.comp_ids)

    if tank.open_tank # Isobaric case
        rho_L = Mixture.rho_L_avg(tank.liquid_phase)
        P     = tank.P0
        T_L   = tank.liquid_phase.T[1]

        tank.data = Dict(
            "Time"   => t_export,
            "V_L"    => tank.data[1, :],
            "V_V"    => tank.data[2, :],
            "rho_L"  => fill(rho_L, length(t_export)),
            "rho_V"  => tank.data[3, :],
            "B_L"    => tank.data[4, :],
            "P"      => fill(P, length(t_export)),
            "B"      => tank.data[5, :],
            "x"      => tank.data[6:5+n_components, :],
            "y"      => tank.data[6+n_components:5+2*n_components, :],
            "T_L"    => fill(T_L, (n_L, length(t_export))),
            "T_V"    => tank.data[6 + 2*n_components : 5 + 2*n_components + n_V, :],
            "z_L"    => tank.mesh_L.z_grid .* tank.data[1, :]' ./ tank.A_T,
            "z_V"    => tank.mesh_V.z_grid .* tank.data[2, :]' ./ tank.A_T,
            "BOG"    => fill(0, length(t_export)),
            "dB_L"   => fill(0, length(t_export))
            )
        
        # Replace B and B_L with correct values
        dB_L, BOG = evap_rate(tank) 
        tank.data["BOG"]  = BOG
        tank.data["dB_L"] = dB_L

    else # Non isobaric case
        tank.data = Dict(
            "Time"   => t_export,
            "V_L"    => tank.data[1, :],
            "V_V"    => tank.data[2, :],
            "rho_L"  => tank.data[3, :],
            "rho_V"  => tank.data[4, :],
            "B_L"    => tank.data[5, :],
            "P"      => tank.data[6, :],
            "B"      => fill(0, length(t_export)),
            "x"      => tank.data[7:6+n_components, :],
            "y"      => tank.data[7+n_components:6+2*n_components, :],
            "T_L"    => tank.data[7 + 2*n_components : 6 + 2*n_components + n_L, :],
            "T_V"    => tank.data[7 + 2*n_components + n_L : 6 + 2*n_components + n_L + n_V, :],
            "z_L"    => tank.mesh_L.z_grid .* tank.data[1, :]' ./ tank.A_T,
            "z_V"    => tank.mesh_V.z_grid .* tank.data[2, :]' ./ tank.A_T,
            "BOG"    => fill(0, length(t_export)),
            "dB_L"   => fill(0, length(t_export))
            )
        
        # Replace B and B_L with correct values
        dB_L, BOG = evap_rate(tank)  
        tank.data["BOG"]  = BOG
        tank.data["dB_L"] = dB_L

    end

    return nothing
end
