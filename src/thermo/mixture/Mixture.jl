module Mixture

import Statistics: mean
import ..Thermo
import ..IdealGasModel: init_IdealGas
import ..PengRobinsonModel: init_PengRobinson
import ..Mesh_module: Mesh, field_average

export MixtureModel, init_Mixture, update_mixture!, rho, phi, nu, h_mix, MW, T_avg,
       cp_L_avg, cp_V_avg, cp_L, cp_V, k_L_avg, k_V_avg, k_L, k_V, rho_avg

"""
Data structure to hold mixture properties and components. Parametrized on the
scalar type `S` (`Float64` for normal runs, a `ForwardDiff.Dual` under autodiff)
and the component EOS type `C`.
"""
mutable struct MixtureModel{S<:Real, C<:Thermo.AbstractThermo}
    T        ::Vector{S}         # Temperatures of the mixture components
    T_avg    ::S                 # Average temperature of the mixture
    T_sat    ::S                 # Saturation temperature
    V        ::S                 # Volume
    P        ::S                 # Pressure (Pa)
    x        ::Vector{S}         # Mole fractions of the components
    comp_ids ::Vector{Int}       # Component IDs
    components::Vector{C}        # Component EOS models
    phase    ::String            # Phase of the mixture ("vapour" or "liquid")
    EOS      ::String            # Equation of state ("IdealGas" or "PengRobinson")
    const_thermophysical::Bool   # Use constant thermophysical properties
    mesh     ::Mesh              # Mesh for spatially varying properties
end

"""
Initialize a MixtureModel instance
-------
# Inputs
- `T::Vector{T1}`: Temperatures of the mixture components
- `V::T2`: Volume of the mixture
- `P::T2`: Pressure of the mixture
- `x::Vector{T1}`: Mole fractions of the components
- `comp_ids::Vector{Int}`: Component IDs
- `phase::String`: Phase of the mixture ("vapour" or "liquid")
- `EOS::String`: Equation of state ("IdealGas" or "PengRobinson")
- `const_thermophysical::Bool`: Use constant thermophysical properties
- `mesh::Union{Mesh, Nothing}`: Mesh for spatially varying properties
-------
# Outputs
- `MixtureModel`: Initialized mixture model instance
"""
function init_Mixture(T::Vector{T1}, V::T2, P::T2, x::Vector{T1},
                      comp_ids::Vector{Int}, phase::String = "vapour", EOS::String = "IdealGas",
                      const_thermophysical::Bool = true, mesh::Union{Mesh, Nothing} = nothing) where {T1,T2}

    T_sat = phase == "vapour" ? T[1] : T[end]

    components = if EOS == "PengRobinson"
        [init_PengRobinson(id, const_thermophysical) for id in comp_ids]
    elseif EOS == "IdealGas"
        [init_IdealGas(id, const_thermophysical) for id in comp_ids]
    else
        error("EOS \"$EOS\" not recognized. Available options are \"IdealGas\" and \"PengRobinson\".")
    end

    return MixtureModel{Float64, eltype(components)}(
        collect(Float64, T), field_average(mesh, T), Float64(T_sat),
        Float64(V), Float64(P), collect(Float64, x), collect(Int, comp_ids),
        components, phase, EOS, const_thermophysical, mesh)
end

# Thermodynamic properties of the mixture

MW(mix::MixtureModel)     = sum(comp.MW * xi for (comp, xi) in zip(mix.components, mix.x))
T_avg(mix::MixtureModel)  = field_average(mix.mesh, mix.T) 
phi(mix::MixtureModel)    = Thermo.phi(mix.components[1], mix)
h_mix(mix::MixtureModel)  = sum(Thermo.enthalpy(comp, mix) * xi for (comp, xi) in zip(mix.components, mix.x))
h_sat(mix::MixtureModel)  = sum(Thermo.enthalpy_sat(comp, mix) * xi for (comp, xi) in zip(mix.components, mix.x)) 

# Thermophysical properties
cp_L_avg(mix::MixtureModel) = sum(comp.cp_l_func(T_avg(mix)) * xi for (comp, xi) in zip(mix.components, mix.x))
cp_V_avg(mix::MixtureModel) = sum(comp.cp_v_func(T_avg(mix)) * xi for (comp, xi) in zip(mix.components, mix.x))
cp_L(mix::MixtureModel)     = sum(comp.cp_l_func.(mix.T) .* xi for (comp, xi) in zip(mix.components, mix.x))
cp_V(mix::MixtureModel)     = sum(comp.cp_v_func.(mix.T) .* xi for (comp, xi) in zip(mix.components, mix.x))

k_L_avg(mix::MixtureModel)  = sum(comp.k_l_func(T_avg(mix)) * xi for (comp, xi) in zip(mix.components, mix.x))
k_V_avg(mix::MixtureModel)  = sum(comp.k_v_func(T_avg(mix)) * xi for (comp, xi) in zip(mix.components, mix.x))
k_L(mix::MixtureModel)      = sum(comp.k_l_func.(mix.T) .* xi for (comp, xi) in zip(mix.components, mix.x))
k_V(mix::MixtureModel)      = sum(comp.k_v_func.(mix.T) .* xi for (comp, xi) in zip(mix.components, mix.x))

nu(mix::MixtureModel)        = sum(Thermo.nu(comp, mix) .* xi for (comp, xi) in zip(mix.components, mix.x))
rho(mix::MixtureModel)       = sum(Thermo.rho(comp, mix) .* xi for (comp, xi) in zip(mix.components, mix.x)) # Using EOS
rho_avg(mix::MixtureModel)   = field_average(mix.mesh, rho(mix))
rho_L(mix::MixtureModel)     = sum(comp.rho_L_fun.(mix.T) .* xi for (comp, xi) in zip(mix.components, mix.x))  # Using polynomial fitting from Coolprop
rho_L_avg(mix::MixtureModel) = sum(comp.rho_L_fun(T_avg(mix)) * xi for (comp, xi) in zip(mix.components, mix.x))

"""
Update the mixture state and return the mixture. The update is done in place when
the incoming number type matches the stored one; otherwise (e.g. dual numbers under
autodiff) a mixture of the right type is rebuilt, reusing the component models.
Callers should rebind the result: `mix = update_mixture!(mix, T, V, P, x)`.
"""
function update_mixture!(mix::MixtureModel{S}, T, V, P, x) where {S}
    T_sat = mix.phase == "vapour" ? T[1] : T[end]

    if promote_type(eltype(T), eltype(x), typeof(V), typeof(P)) <: S
        mix.T     = T
        mix.x     = x
        mix.T_avg = mean(T)
        mix.T_sat = T_sat
        mix.V     = V
        mix.P     = P
        return mix
    end

    # Number type changed (autodiff): rebuild at the promoted type.
    Snew = promote_type(eltype(T), eltype(x), typeof(V), typeof(P))
    return MixtureModel{Snew, eltype(mix.components)}(
        collect(Snew, T), Snew(mean(T)), Snew(T_sat), Snew(V), Snew(P), collect(Snew, x),
        mix.comp_ids, mix.components, mix.phase, mix.EOS, mix.const_thermophysical, mix.mesh)
end

end # module