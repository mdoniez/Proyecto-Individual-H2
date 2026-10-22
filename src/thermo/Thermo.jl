module Thermo

export AbstractThermo, rho, nu, P, drho_dt, phi, enthalpy, z

abstract type AbstractThermo end

# Polymorphic function definitions for EOS implementations

"""
Calculate density using EOS
"""
function rho(obj::AbstractThermo, mix)
    throw(MethodError(rho, (typeof(obj), mix)))
end

"""
Calculate specific volume using EOS
"""
function nu(obj::AbstractThermo, mix)
    throw(MethodError(nu, (typeof(obj), mix)))
end

"""
Calculate pressure using EOS
"""
function P(obj::AbstractThermo, mix, rho_val)
    throw(MethodError(P, (typeof(obj), mix, rho_val)))
end

"""
Calculate derivative of density with respect to temperature
"""
function drho_dt(obj::AbstractThermo, mix, dT_dt)
    throw(MethodError(drho_dt, (typeof(obj), mix, dT_dt)))
end

"""
Calculate fugacity coefficient using EOS
"""
function phi(obj::AbstractThermo, mix)
    throw(MethodError(phi, (typeof(obj), mix)))
end

"""
Calculate enthalpy using EOS
"""
function enthalpy(obj::AbstractThermo, mix)
    throw(MethodError(enthalpy, (typeof(obj), mix)))
end

"""
Calculate saturated enthalpy using EOS
"""
function enthalpy_sat(obj::AbstractThermo, mix)
    throw(MethodError(enthalpy_sat, (typeof(obj), mix)))
end

"""
Calculate compressibility factor using EOS
"""
function z(obj::AbstractThermo, mix)
    throw(MethodError(z, (typeof(obj), mix)))
end 

end # module