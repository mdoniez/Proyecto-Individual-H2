"""
DAE system for liquid-vapour tank with isobaric operation.
"""
function dae_isobaric(residual, du, u, p, t)
    tank = p

    # Restore the phases on exit: they are rebuilt as dual numbers under autodiff.
    saved_liq = tank.liquid_phase
    saved_vap = tank.vapour_phase
    try

    n_z_V = tank.mesh_V.n_z
    n_components = length(tank.liquid_phase.comp_ids)

    # Unpack state variables
    V_L     = u[1]
    V_V     = u[2]
    rho_V   = u[3]
    B_L     = u[4]
    B       = u[5]
    x       = u[6 : 5 + n_components]
    y       = u[6 + n_components : 5 + 2*n_components]
    T_V_vec = @view u[6 + 2*n_components : 5 + 2*n_components + n_z_V]

    # Unpack derivatives
    dV_L     = du[1]
    dV_V     = du[2]
    drho_V   = du[3]
    dB_L     = du[4]
    dB       = du[5]
    dx       = du[6 : 5 + n_components]
    dy       = du[6 + n_components : 5 + 2*n_components]
    dT_V_vec = @view du[6 + 2*n_components : 5 + 2*n_components + n_z_V]

    # Update thermodynamics
    tank.liquid_phase = Mixture.update_mixture!(tank.liquid_phase, tank.liquid_phase.T, V_L, tank.liquid_phase.P, x)
    tank.vapour_phase = Mixture.update_mixture!(tank.vapour_phase, T_V_vec, V_V, tank.vapour_phase.P, y)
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
    Q_Lin = tank.U_L * pi * tank.d_o * L_wet * (tank.T_air - Mixture.T_avg(tank.liquid_phase))
    Q_b   = tank.Q_slab != 0 ? tank.Q_slab : tank.U_bot * tank.A_T * (tank.T_air - Mixture.T_avg(tank.liquid_phase))
    Q_VI  = Q_VLI(T_V_vec, tank, L_dry, "vapour")
    B_0   = (Q_Lin + Q_Vin*tank.eta + Q_b) / (dHvap)
    v_z   = 4 * B_0 / (rho_V_calc * pi * tank.d_i^2)

    # Calculate temperature derivatives in vapor phase
    dT_V_calc, S_bc = tank.vapour_dae(T_V_vec, v_z, tank)

    # Residuals 

    # Total mass balances
    residual[1] = dB + rho_L_calc * dV_L +  rho_V_calc * dV_V + V_V * drho_V

    # Total volume constant
    residual[2] = dV_L + dV_V

    # Vapour density definition
    residual[3] = rho_V - rho_V_calc

    # Energy balance
    residual[4] = -dB_L * dHvap + (Q_b + Q_VI + Q_Lin - S_bc + Q_Vin * tank.eta)

    # Vapour mass balance
    residual[5] = dB_L - dB - (rho_V_calc * dV_V + V_V * drho_V)

    # Component balance
    if n_components == 1
        residual[6 : 5 + n_components] .= dx
        residual[6 + n_components : 5 + 2*n_components] .= dy
    else
        # Vapour phase
        residual[6 + n_components : 5 + 2*n_components] .=  y .- K .* x
        residual[5 + 2*n_components]  = 1 - sum(y)

        # Liquid phase
        residual[6 : 5 + n_components] .=  (rho_L_calc*dV_L + V_L*0) .* x .+ rho_L_calc*V_L.*dx .+ (rho_V*dV_V + V_V*drho_V).* y .+ rho_V*V_V.*dy + dB.*y
        residual[5 + n_components]      = 1 - sum(x)
    end

    # Vapour temperature ODEs
    residual[6 + 2*n_components : 5 + 2*n_components + n_z_V] .= dT_V_vec .- dT_V_calc

    return nothing

    finally
        tank.liquid_phase = saved_liq
        tank.vapour_phase = saved_vap
    end
end
