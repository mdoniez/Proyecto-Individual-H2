"""
DAE system for liquid-vapour tank with non-isobaric operation.
"""
function dae_nonisobaric(residual, du, u, p, t)

    tank = p

    # Restore the phases on exit: they are rebuilt as dual numbers under autodiff.
    saved_liq = tank.liquid_phase
    saved_vap = tank.vapour_phase
    try

    n_z_V = tank.mesh_V.n_z
    n_z_L = tank.mesh_L.n_z
    n_components = length(tank.liquid_phase.comp_ids)

    # Unpack state variables
    V_L     = u[1]
    V_V     = u[2]
    rho_L   = u[3]
    rho_V   = u[4]
    B_L     = u[5]
    P       = u[6]
    x       = u[7 : 6 + n_components]
    y       = u[7 + n_components : 6 + 2*n_components]
    T_L_vec = @view u[7 + 2*n_components : 6 + 2*n_components + n_z_L]
    T_V_vec = @view u[7 + 2*n_components + n_z_L : 6 + 2*n_components + n_z_L + n_z_V]

    # Unpack derivatives
    dV_L     = du[1]
    dV_V     = du[2]
    drho_L   = du[3]
    drho_V   = du[4]
    dB_L     = du[5]
    dP       = du[6]
    dx       = du[7 : 6 + n_components]
    dy       = du[7 + n_components : 6 + 2*n_components]
    dT_L_vec = @view du[7 + 2*n_components : 6 + 2*n_components + n_z_L]
    dT_V_vec = @view du[7 + 2*n_components + n_z_L : 6 + 2*n_components + n_z_L + n_z_V]

    # Update thermodynamics
    tank.liquid_phase = Mixture.update_mixture!(tank.liquid_phase, T_L_vec, V_L, P, x)
    tank.vapour_phase = Mixture.update_mixture!(tank.vapour_phase, T_V_vec, V_V, P, y)
    rho_L_calc = Mixture.rho_L_avg(tank.liquid_phase)
    rho_V_calc = Mixture.rho_avg(tank.vapour_phase)

    # Partition coefficient
    K = Mixture.phi(tank.liquid_phase) ./ Mixture.phi(tank.vapour_phase)
    
    # Vaporization heat
    dHvap = Mixture.h_sat(tank.vapour_phase) - Mixture.h_sat(tank.liquid_phase)

    # Heights of phases
    L_dry = tank.vapour_phase.V / tank.A_T 
    L_wet = tank.liquid_phase.V / tank.A_T
    
    # Heat flows
    Q_Vin = tank.U_V * pi * tank.d_o * L_dry * (tank.T_air - Mixture.T_avg(tank.vapour_phase))
    Q_VI  =  Q_VLI(T_V_vec, tank, L_dry, "vapour")
    Q_IL  = -Q_VLI(reverse(T_L_vec), tank, L_wet, "liquid")

    # Calculate temperature derivatives in vapor and liquid phases
    dT_V_calc, S_bc = tank.vapour_dae(T_V_vec, -dV_V / tank.A_T, dT_L_vec[end], tank)
    dT_L_calc, S_be = tank.liquid_dae(T_L_vec, -dV_V / tank.A_T, tank)

    # Residuals 

    # Total mass balance
    residual[1] = rho_L * dV_L + V_L * drho_L + rho_V * dV_V + V_V * drho_V

    # Total volume constant
    residual[2] = dV_L + dV_V

    # Liquid density
    residual[3] = rho_L - rho_L_calc

    # Energy balance
    residual[4] = -dB_L * dHvap + (Q_VI - Q_IL + S_be - S_bc + Q_Vin * tank.eta)

    # Liquid mass balance
    residual[5] = dB_L + rho_L * dV_L + V_L * drho_L

    # Vapor density
    residual[6] = rho_V - rho_V_calc

    # Liquid temperature ODEs
    residual[7 + 2*n_components : 6 + 2*n_components + n_z_L] .= dT_L_vec .- dT_L_calc

    # Vapor temperature ODEs
    residual[7 + 2*n_components + n_z_L : 6 + 2*n_components + n_z_L + n_z_V] .= dT_V_vec .- dT_V_calc

    # Continuity at interface
    residual[7 + 2*n_components + n_z_L] = T_L_vec[end] - T_V_vec[1]

    # Component balance
    if n_components == 1
        # Pure mixture
        residual[7 : 6 + n_components] .= dx
        residual[7 + n_components : 6 + 2*n_components] .= dy

        # Saturation temperature calculated with Antoine at pressure P
        residual[6 + 2*n_components + n_z_L] = T_L_vec[end] - antoine(tank.antoine_params[end], P)
    
    else
        # Vapour phase
        residual[7 + n_components : 6 + 2*n_components] .=  y .- K .* x
        residual[6 + 2*n_components]  = 1 - sum(y)

        # Liquid phase
        residual[7 : 6 + n_components] .=  (rho_L*dV_L + V_L*drho_L) .* x .+ rho_L*V_L.*dx .+ (rho_V*dV_V + V_V*drho_V).* y .+ rho_V*V_V.*dy
        residual[6 + n_components]      = 1 - sum(x)

        # T_L[end]: saturation temperature must satisfy equilibrium at pressure P
        residual[6 + 2*n_components + n_z_L] = sum(y - K .* x)
    end

    return nothing

    finally
        tank.liquid_phase = saved_liq
        tank.vapour_phase = saved_vap
    end
end
