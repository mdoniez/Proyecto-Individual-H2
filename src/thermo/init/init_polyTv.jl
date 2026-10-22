"""
Initializes vapour temperature based on experimental initial conditions
---------
# Inputs:
- tank : storage tank object
- a    : coefficients for T = a[1] + a[2]*x + a[3]*x^2 + a[4]*x^3
---------
# Return:
-tank : storage tank object with temperature initialized at vapour phase,
        including a correction with the end node of liquid phase.
---------
# Example:
    a = [78.3620, 71.6110, -87.5080, 71.2860]
"""
function init_polyTv!(tank, a)
      # Vapour temperature fitting polynomial of 3rd degree to experimental data
    f(z) = a[1] + a[2]*z + a[3]*z^2 + a[4]*z^3
    
    # Set temperature
    tank.vapour_phase.T = f.(tank.mesh_V.z_grid)
    
    # Get the number of nodes
    n = length(tank.mesh_V.z_grid)
    
    # Get dz
    dz  = diff(tank.mesh_V.z_grid)

    # Override roof temperature to apply a roof temperature
    # consistent with the boundary conditions
    
    if tank.boundary_roof == "Robin"
        # Calculate the temperature in the boundary node using the
        # convection-conduction boundary condition at the tank roof
        
        U_roof = tank.U_roof * (1 - tank.eta)
        k_gas  = Mixture.k_V_avg(tank.vapour_phase)
        L_dry  = tank.vapour_phase.V / tank.A_T
         # k_poly = [-1.02395e-3, 1.12716e-4, -9.1367e-8, 5.17227e-11]
        # T_avg = sum(T)/(length(T))
        # k = k_poly[end] * T_avg^3 + k_poly[end-1] * T_avg^2 + k_poly[end-2] * T_avg^1 + k_poly[end-3]
       
        tank.vapour_phase.T[n] = (U_roof * L_dry/k_gas * tank.T_air - 
                                 tank.mesh_V.D1[n,1] * tank.vapour_phase.T[n-2] - 
                                 tank.mesh_V.D1[n,2] * tank.vapour_phase.T[n-1]) / 
                                (tank.mesh_V.D1[n,3] + U_roof * L_dry/k_gas)
    else
        # By default, use an homogeneous Neumann boundary condition 
        tank.vapour_phase.T[n] = (-1/tank.mesh_V.D1[n,3]) * 
                                (tank.mesh_V.D1[n,1] * tank.vapour_phase.T[n-2] + 
                                 tank.mesh_V.D1[n,2] * tank.vapour_phase.T[n-1])
    end
    
    return tank
end