import Statistics: mean
"""
Computes the temperature derivative along the liquid phase in the tank.
"""
function liquid_model_1D(T_liq, dz_dt, tank::Tank)

    # Mesh and grid
    z_grid = tank.mesh_L.z_grid
    dz     = diff(z_grid)
    n      = length(z_grid)

    # Output vectors (TT promotes the dual type under autodiff)
    TT     = promote_type(eltype(T_liq), eltype(tank.liquid_phase.T), typeof(dz_dt))
    dT     = zeros(TT, n)
    S_b    = zeros(TT, n)
    S_wall = zeros(TT, n)
    T_local = T_liq

    # Dimensions and properties
    d_i   = tank.d_i
    d_o   = tank.d_o
    A_T   = tank.A_T
    V_L   = tank.liquid_phase.V
    L_wet = V_L / A_T

    # Environmental temperature
    T_air  = tank.T_air

    # Heat transfer coefficient and quantity
    U_wet  = tank.U_L
    Q_slab = tank.Q_slab

    # Mixture properties
    rho_L_avg = Mixture.rho_L_avg(tank.liquid_phase)
    cp        = Mixture.cp_L_avg(tank.liquid_phase)
    k_L       = Mixture.k_L_avg(tank.liquid_phase)
    alpha     = k_L / (rho_L_avg * cp)

    # Evaporation coefficients
    alpha_neq = 1.0

    # Apply Neumann condition: -k_L dT/dz = Q_slab/A_T at z=0, i.e. dT/dξ = -Q_slab*L_wet/(A_T*k_L)
    D1_bot     = @view tank.mesh_L.D1[1, :]
    T_local[1] = -(Q_slab * L_wet / (A_T * k_L) * dz[1] + D1_bot[2]*T_local[2] + D1_bot[3]*T_local[3]) / ( D1_bot[1])

    # Boundary condition at z=0 (bottom)
    S_bot = tank.boundary_bot == "Robin" ? 
            tank.U_bot * A_T * (T_air - T_local[1]) / V_L : 
            0.0

    # Volumetric heat generation from ortho-para conversion
    # (no `k_op != 0` guard, so dual parts of k_op survive at k_op = 0; the term is exactly 0 then)
    q_rxn = if length(tank.liquid_phase.comp_ids) == 2
        T_L_avg = Mixture.T_avg(tank.liquid_phase)
        x_ortho = tank.liquid_phase.x[2]
        r_conv  = tank.k_op * rho_L_avg * (x_ortho - x_ortho_eq(T_L_avg))
        r_conv * tank.dH_op
    else
        zero(TT)
    end

    # Internal nodes
    @inbounds for i in 2:n-1
        D1 = @view tank.mesh_L.D1[i, :]
        D2 = @view tank.mesh_L.D2[i, :]

        T_window = @view T_local[i-1:i+1]

        dT_dz   = (1 / L_wet)   * sum(D1 .* T_window)
        d2T_dz2 = (1 / L_wet)^2 * sum(D2 .* T_window)

        S_wall[i] = (4 * U_wet * d_o / d_i^2) * (T_air - T_local[i])

        diffT  = T_local[i] - T_local[end]
        S_b[i] = diffT > 0 ? alpha_neq * diffT : 0.0

        dT[i] = dT_dz * dz_dt + alpha * d2T_dz2 + (alpha / k_L) * (S_wall[i] + S_bot - S_b[i] + q_rxn)
    end

    # Boundary condition at the interface (top of the liquid domain)
    dT[1]  = (D1_bot[2]*dT[2] + D1_bot[3]*dT[3]) / (-D1_bot[1])  
    # Energy source term from bulk boiling
    S_be = mean(S_b) * V_L * rho_L_avg * cp / alpha_neq

    return dT, S_be
end 

