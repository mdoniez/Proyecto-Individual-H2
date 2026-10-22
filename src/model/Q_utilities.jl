""" 
Calculates the heat flow between the vapour and liquid phases along the interface.
-------
# Inputs:
- T: Temperature vector of the phase (vapour or liquid).
- tank: Tank object containing properties and mesh information.
- L: Height of the phase (L_dry for vapour, L_wet for liquid).
- phase: String indicating the phase ("vapour" or "liquid").
# Outputs:
- Heat flow Q at the interface.
"""
function Q_VLI(T, tank::Tank, L, phase::String)
    A_T     = tank.A_T
    n       = length(tank.mesh_V.z_grid)
    D1      = - reverse(view(tank.mesh_V.D1, n, :))

    dTdz = (1 / L) * (D1[1]*T[1] + D1[2]*T[2] + D1[3]*T[3])

    if phase == "vapour"
        k  = Mixture.k_V_avg(tank.vapour_phase)
    elseif phase == "liquid"
        k  = Mixture.k_L_avg(tank.liquid_phase)
    else
        error("Phase must be either \"vapour\" or \"liquid\".")
    end

    return A_T * k * dTdz
end
