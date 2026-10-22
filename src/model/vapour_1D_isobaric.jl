import Statistics: mean
"""
Computes the temperature derivative along the vapour phase in the tank under isobaric conditions.
"""
function vapour_model_1D_isobaric(T_vap, v_z, tank::Tank)

    # Mesh and parameters
    z_grid = tank.mesh_V.z_grid
    n      = length(z_grid)
    dz     = diff(z_grid)

    # Output vectors (TT promotes the dual type under autodiff)
    TT  = promote_type(eltype(T_vap), eltype(tank.vapour_phase.T), eltype(tank.liquid_phase.T), typeof(v_z))
    dT  = zeros(TT, n)
    S_c = zeros(TT, n)
    T_local = T_vap

    # Dimensions and properties
    d_i   = tank.d_i
    d_o   = tank.d_o
    A_T   = tank.A_T
    V_V   = tank.vapour_phase.V
    L_dry = V_V / A_T

    # Environmental temperature
    T_air = tank.T_air

    # Mixture properties
    vap_mix   = tank.vapour_phase
    MW        = Mixture.MW(vap_mix)
    rho_V_avg = Mixture.rho_avg(vap_mix)
    cp        = Mixture.cp_V_avg(vap_mix)
    k_gas     = Mixture.k_V_avg(vap_mix)
    alpha     = k_gas / (rho_V_avg * cp)

    # Interface velocity
    v_int = v_z * rho_V_avg / (Mixture.rho_L_avg(tank.liquid_phase))

    # Condensation coefficient
    alpha_cond = 100.0

    # Heat transfer coefficients
    eta      = tank.eta
    U_gas    = tank.U_V   * (1.0 - eta)
    U_roof   = tank.U_roof * (1.0 - eta)

    # Precompute for boundary conditions
    D1_roof = view(tank.mesh_V.D1, n, :)
    D1_i, D1_i_1, D1_i_2 = D1_roof[end], D1_roof[end-1], D1_roof[end-2]

    # Apply roof boundary condition 
    T_local[end] = if tank.boundary_roof == "Robin"
        numer = U_roof * (L_dry / k_gas) * T_air - D1_i_1*T_local[end-1] - D1_i_2*T_local[end-2]
        denom = D1_i + U_roof * L_dry / k_gas
        numer / denom
    else
        (-1 / D1_i) * (D1_i_2*T_local[end-2] + D1_i_1*T_local[end-1])
    end

    # Internal nodes
    @inbounds for i in 2:n-1
        D1 = @view tank.mesh_V.D1[i, :]
        D2 = @view tank.mesh_V.D2[i, :]

        dT_dz   = (1/L_dry)     * (D1[1]*T_local[i-1] + D1[2]*T_local[i] + D1[3]*T_local[i+1])
        d2T_dz2 = (1/(L_dry^2)) * (D2[1]*T_local[i-1] + D2[2]*T_local[i] + D2[3]*T_local[i+1])

        S_wall = (4 * U_gas * d_o / (d_i^2)) * (T_air - T_local[i])

        diffT  = T_local[1] - T_local[i]
        S_c[i] = diffT > 0 ? alpha_cond * diffT : 0.0

        dT[i] = dT_dz * (v_int - v_z) + alpha * d2T_dz2 + (alpha / k_gas) * (S_wall)
    end

    # Boundary conditions
    dT[1] = 0.0

    dT[end] = if tank.boundary_roof == "Robin"
        (- D1_i_2*dT[end-2] - D1_i_1*dT[end-1]) / (D1_i + U_roof * L_dry / k_gas)
    else
        (-1 / D1_i) * (D1_i_2*dT[end-2] + D1_i_1*dT[end-1])
    end

    # Condensation source term
    S_bc = mean(S_c) * V_V * rho_V_avg * cp / alpha_cond

    return dT, S_bc
end
