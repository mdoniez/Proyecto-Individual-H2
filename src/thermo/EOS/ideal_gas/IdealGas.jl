module IdealGasModel

import ..Thermophysical: init_cp, init_k, init_rho_L, init_h_ig, init_dhvap, load_csv
import ..Thermo

export IdealGas, init_IdealGas

"""
Struct representing an ideal gas thermodynamic model.
"""
mutable struct IdealGas <: Thermo.AbstractThermo
    R         ::Float64
    name      ::String
    MW        ::Float64
    comp_id   ::Int
    k_v_func  ::Union{Function, Nothing}
    k_l_func  ::Union{Function, Nothing}
    cp_v_func ::Union{Function, Nothing}
    cp_l_func ::Union{Function, Nothing}
    rho_L_fun ::Union{Function, Nothing}
    h_ig_fun  ::Union{Function, Nothing}
    dhvap     ::Union{Float64, Nothing}
    const_thermophysical::Bool
end

"""
Initialize an IdealGas object with thermophysical property functions.
-------
# Inputs:
- comp_id: Compound identifier (integer).
- const_thermophysical: Boolean indicating if thermophysical properties are constant.
-------
# Return:
- IdealGas object with initialized properties.
"""
function init_IdealGas(comp_id::Int, const_thermophysical::Bool = true)
    R                = 8.3144598
    kl_fun, kv_fun   = init_k(comp_id, const_thermophysical)
    cpl_fun, cpv_fun = init_cp(comp_id, const_thermophysical)
    rho_L_fun        = init_rho_L(comp_id)
    h_ig_fun         = init_h_ig(comp_id)
    dhvap            = init_dhvap(comp_id)

    csv_path = joinpath(@__DIR__, "../../thermophysical/Parameters/MW.csv")
    data = load_csv(csv_path)
    
    mw   = data.MW[comp_id]
    name = string(data.compound[comp_id])
    
    return IdealGas(R, name, mw, comp_id, kv_fun, kl_fun,
                    cpv_fun, cpl_fun, rho_L_fun, h_ig_fun,
                    dhvap, const_thermophysical)
end

# ====== Polymorphic methods: override Thermo ======

Thermo.P(obj::IdealGas  , mix , rho_val)    = rho_val .* obj.R .* mix.T
Thermo.rho(obj::IdealGas, mix)              = mix.P ./ (obj.R .* mix.T) 
Thermo.nu(obj::IdealGas , mix)              = obj.R .* mix.T ./ mix.P
Thermo.phi(obj::IdealGas, mix)              = 1.0
Thermo.drho_dt(obj::IdealGas, mix, dT_dt)   = -mix.P ./ (obj.R .* mix.T.^2) .* dT_dt
Thermo.enthalpy(obj::IdealGas, mix)         = obj.h_ig_fun(mix.T_avg)
Thermo.enthalpy_sat(obj::IdealGas, mix)     = mix.phase == "vapour" ? obj.dhvap : 0.0
Thermo.z(obj::IdealGas  , mix)              = 1.0

end # module
