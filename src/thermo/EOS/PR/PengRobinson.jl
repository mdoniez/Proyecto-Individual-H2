module PengRobinsonModel

import LinearAlgebra: dot
import ..Thermophysical: init_cp, init_k, init_rho_L, init_h_ig, load_csv
import ..Thermo

export PengRobinson, init_PengRobinson

# ----------------------------------------------------------------------------
# Peng–Robinson EOS model compatible with Thermo.AbstractThermo
# ----------------------------------------------------------------------------

"""
Struct representing the Peng-Robinson equation of state.
"""
mutable struct PengRobinson <: Thermo.AbstractThermo
    # Universal constant and metadata
    R::Float64
    name::String
    comp_id
    MW::Float64
    const_thermophysical::Bool

    # PR pure–component parameters (vectors over library of species)
    a   ::Vector{Float64}
    b   ::Vector{Float64}
    w   ::Vector{Float64}
    m   ::Vector{Float64}
    Tc  ::Vector{Float64}
    Pc  ::Vector{Float64}
    Kij ::Matrix{Float64}

    # Transport / auxiliary property function handles
    k_v_func  ::Union{Function, Nothing}
    k_l_func  ::Union{Function, Nothing}
    cp_v_func ::Union{Function, Nothing}
    cp_l_func ::Union{Function, Nothing}
    rho_L_fun ::Union{Function, Nothing}
    h_ig_fun  ::Union{Function, Nothing}


    # ERKM / density auxiliaries (placeholders; provide implementations elsewhere)
    V_KM      ::Union{Vector{Float64}, Nothing}
    k1_ERKM   ::Union{Vector{Float64}, Nothing}
    k2_ERKM   ::Union{Vector{Float64}, Nothing}
    Ps_CH4_fun::Union{Function, Nothing}
end

"""
Initialize a Peng-Robinson thermodynamic model for a given component ID.
------------
# Inputs
- `comp_id::Int`: Component identifier corresponding to the component in the PR parameters table.
- `const_thermophysical::Bool=true`: Whether to use constant thermophysical properties.
# Returns
- `PengRobinson`: An instance of the PengRobinson struct initialized for the specified component.
"""
function init_PengRobinson(comp_id::Int, const_thermophysical::Bool=true)
    R = 8.3144598

    # Load component critical properties and acentric factors
    pr_params_path = joinpath(@__DIR__, "Parameters_PR/PR_LNG.csv")
    df   = load_csv(pr_params_path)
    Tc   = Vector{Float64}(df.Tc)
    Pc   = Vector{Float64}(df.Pc)
    w    = Vector{Float64}(df.w)
    mw   = df.MW[comp_id]
    name = df.Component[comp_id]

    # Pure–component PR parameters
    a = 0.45724 .* R.^2 .* Tc.^2 ./ Pc
    b = 0.07780 .* R .* Tc ./ Pc
    m = 0.37464 .+ 1.54226 .* w .- 0.26992 .* w.^2

    # Binary interaction parameters (Kij)
    kij_path = joinpath(@__DIR__, "Parameters_PR/PRKijtable.csv")
    Kij = Matrix(load_csv(kij_path)) |> x->Float64.(x)

    # ERKM polynomial data (provide KM_polygen! to return V_KM, k1, k2 externally if desired)
    V_KM = nothing; k1_ERKM = nothing; k2_ERKM = nothing

    # Saturation pressure function for CH4 (set externally if needed)
    Ps_CH4_fun = nothing

    # Transport & cp closures
    kl_fun, kv_fun   = init_k(comp_id, const_thermophysical)
    cpl_fun, cpv_fun = init_cp(comp_id, const_thermophysical)
    rho_L_fun        = init_rho_L(comp_id)
    h_ig_fun         = init_h_ig(comp_id)


    return PengRobinson(
        R, name, comp_id, mw, const_thermophysical,
        a, b, w, m, Tc, Pc, Kij,
        kv_fun, kl_fun, cpv_fun, cpl_fun, rho_L_fun, h_ig_fun,
        V_KM, k1_ERKM, k2_ERKM, Ps_CH4_fun
    )
end

"""
Calculate the compressibility factor (z) for a given phase using the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition, pressure, and phase information.
- `T`: Temperature of the mixture.
# Return
- `Float64`: Compressibility factor (z) for the specified phase.
"""
function z_phase_PR(thermo::PengRobinson, mix, T)
    Am = a_m(thermo, mix, T)
    Bm = b_m(thermo, mix, T)

    # Compressibility factor as the relevant real root of the PR cubic
    #   Z^3 - (1 - Bm) Z^2 + (Am - 3 Bm^2 - 2 Bm) Z - (Am Bm - Bm^2 - Bm^3) = 0
    # Vapour takes the largest root, liquid the smallest.
    return pr_cubic_root(Am, Bm, mix.phase == "vapour")
end

"""
Smallest (liquid) or largest (vapour) real root of the Peng-Robinson cubic in Z,
solved analytically to avoid the cost of a generic eigenvalue root finder.
"""
function pr_cubic_root(Am, Bm, want_max::Bool)
    # Monic cubic Z^3 + a2 Z^2 + a1 Z + a0
    a2 = -(1.0 - Bm)
    a1 = Am - 3*Bm^2 - 2*Bm
    a0 = -(Am*Bm - Bm^2 - Bm^3)

    # Depressed cubic t^3 + p t + q with Z = t - a2/3
    shift = a2 / 3
    p = a1 - a2^2 / 3
    q = 2*a2^3 / 27 - a2*a1 / 3 + a0
    disc = (q / 2)^2 + (p / 3)^3

    if disc > 0
        # Single real root
        s = sqrt(disc)
        return cbrt(-q/2 + s) + cbrt(-q/2 - s) - shift
    end

    # Three real roots (trigonometric form)
    m     = 2 * sqrt(-p / 3)
    theta = acos(clamp(3*q / (p*m), -1.0, 1.0)) / 3
    root = want_max ? m * cos(theta) : m * cos(theta + 2*pi/3)
    return root - shift
end

"""
Calculate the mixture parameter 'a' for the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `x::Vector{Float64}`: Mole fraction vector of the mixture.
- `T`: Temperature of the mixture.
- `comp_id`: Component identifiers for the mixture.
# Return
- `Tuple{Float64, Matrix{Float64}}`: Mixture parameter 'a_mix' and the interaction matrix 'aij'.
"""
function amix_PR(thermo::PengRobinson, x::AbstractVector, T, comp_id)
    Tc  = thermo.Tc
    m   = thermo.m
    a   = thermo.a
    Kij = thermo.Kij
    
    # Calculate alpha and a_alpha for each component   
    Tr      = max.(T ./ Tc[comp_id], zero(T))
    alpha   = (1.0 .+ m[comp_id] .* (1.0 .- sqrt.(Tr))).^2
    a_alpha = a[comp_id] .* alpha
    
    # Vectorized calculation of aij matrix
    sqrt_a_alpha = sqrt.(a_alpha)
    aij          = (1.0 .- Kij[comp_id, comp_id]) .* (sqrt_a_alpha * sqrt_a_alpha')

    # Calculate mixture parameter
    a_mix = sum(x .* (aij * x))
    
    return a_mix, aij
end

"""
Calculate the mixture parameter 'b' for the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `x::Vector{Float64}`: Mole fraction vector of the mixture.
- `comp_id`: Component identifiers for the mixture.
# Return
- `Float64`: Mixture parameter 'b_mix'.
"""
function bmix_PR(thermo::PengRobinson, x::AbstractVector, comp_id)
    return dot(x, thermo.b[comp_id]);
end

"""
Calculate the mixture parameter 'a' normalized for the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition and pressure information.
- `T`: Temperature of the mixture.
# Return
- `Float64`: Normalized mixture parameter 'a_m'.
"""
function a_m(thermo::PengRobinson, mix, T)
    a_m, _ = amix_PR(thermo, mix.x, T, mix.comp_ids)
    return a_m .* mix.P ./ (thermo.R * T).^2
end

"""
Calculate the mixture parameter 'b' normalized for the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition and pressure information.
- `T`: Temperature of the mixture.
# Return
- `Float64`: Normalized mixture parameter 'b_m'.
"""
function b_m(thermo::PengRobinson, mix, T)
    b_m_out = dot(mix.x, thermo.b[mix.comp_ids]);
    return b_m_out * mix.P ./ (thermo.R * T)
end

"""
Calculate the density for a given mixture using the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition, pressure, and phase information.
# Return
- `Vector`: Density of the mixture.
"""
function rho_PR(thermo::PengRobinson, mix)
    # if mix.phase == "vapour"
    return 1.0 ./ Thermo.nu(thermo, mix)
    # else
        # return thermo.rho_L_fun(mix.T)
    # end
end

"""
Calculate the fugacity coefficients for a given mixture using the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition, pressure, and phase information.
- `T`: Temperature of the mixture.
# Return
- `Vector`: Fugacity coefficients of the mixture components.
"""
function phi_PR(thermo::PengRobinson, mix, T)

    a_m, aij = amix_PR(thermo, mix.x, T, mix.comp_ids)
    b_m_out  = bmix_PR(thermo, mix.x, mix.comp_ids)
    Bm       = b_m(thermo, mix, T)
    b_comp   = thermo.b[mix.comp_ids]
    z        = z_phase_PR(thermo, mix, T)

    # Calculate fugacity coefficients
    diff_z = z - Bm
    diff_val = diff_z > 0 ? diff_z : eps(Float64)
    arg_num = z .+ Bm*(1 + sqrt(2))
    arg_den = z .+ Bm*(1 - sqrt(2))
    arg2 = arg_num ./ arg_den
    arg2_val = map(v -> v > 0 ? v : eps(Float64), arg2)

    ln_phi = -log.(diff_val) .+ b_comp./b_m_out .* (z - 1) .-
             a_m./(b_m_out * thermo.R * T * 2 * sqrt(2)) .*
             (2 * aij * mix.x / a_m .- b_comp./b_m_out) .*
             log.(arg2_val)

    return exp.(ln_phi)
end

"""
Calculate the temperature derivative of the mixture parameter 'a' for the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition information.
- `T`: Temperature of the mixture.
# Return
- `Float64`: Temperature derivative of the mixture parameter 'a'.
"""

function dadT(thermo::PengRobinson, mix, T)
    Tc      = thermo.Tc
    m       = thermo.m
    a       = thermo.a
    Kij     = thermo.Kij
    x       = mix.x
    comp_id = mix.comp_ids
    R       = thermo.R
    Pc      = thermo.Pc

    # Pure component case
    if length(x) == 1
        i = comp_id[1]
        return -0.45724 * R^2 * Tc[i]^2 / Pc[i] * m[i] *
               (1 + m[i] * (1 - (T/Tc[i])^0.5)) / sqrt(T * Tc[i])
    end

    # Mixture case
    n = length(x)
    Tr = max.(T ./ Tc[comp_id], zero(T))

    # Calculate alpha terms
    alpha_terms = 1.0 .+ m[comp_id] .* (1.0 .- sqrt.(Tr))
    g = alpha_terms * alpha_terms'

    # Calculate derivative of g with respect to T
    sT = sqrt(max(T, oftype(T, 1e-12)))   # guard: solver trial states may have T <= 0
    dg = zeros(promote_type(eltype(x), typeof(T)), n, n)
    for i in 1:n
        for j in 1:n
            dg[i,j] = -m[comp_id[j]] / (2*sT*sqrt(Tc[comp_id[j]])) - 
                      m[comp_id[i]] / (2*sT*sqrt(Tc[comp_id[i]])) + 
                      m[comp_id[i]] * m[comp_id[j]] * (-1/(2*sT*sqrt(Tc[comp_id[j]])) - 
                      1/(2*sT*sqrt(Tc[comp_id[i]])) + 1/sqrt(Tc[comp_id[i]]*Tc[comp_id[j]]))
        end
    end
    
    # Calculate mixture terms
    f = x * x'
    nT = (1.0 .- Kij[comp_id, comp_id]) .* sqrt.(a[comp_id] * a[comp_id]')
    
    dadT = sum(sum((f .* dg) .* nT))
    
    return dadT
end

"""
Calculate the enthalpy for a given mixture using the Peng-Robinson EOS.
------------
# Inputs
- `thermo::PengRobinson`: Instance of the PengRobinson struct.
- `mix`: Mixture object containing composition, pressure, and phase information.
- `T`: Temperature of the mixture.
# Return
- `Vector`: Enthalpy of the mixture.
"""
function h_PR(thermo::PengRobinson, mix, T)
    h_id = thermo.h_ig_fun(T)
    dadt = dadT(thermo, mix, T)

    z      = z_phase_PR(thermo, mix, T)
    a_m, _ = amix_PR(thermo, mix.x, T, mix.comp_ids)
    b_m    = bmix_PR(thermo, mix.x, mix.comp_ids)
    nu     = z .* T * thermo.R / mix.P

    # Use broadcasting for vector operations
    h_pr = h_id .+ thermo.R .* T .* (z .- 1) .- 1/(2*sqrt(2)*b_m) .* (a_m .- T.*dadt) .* log.((nu .+ (1+sqrt(2))*b_m)./(nu .+ (1-sqrt(2))*b_m))
    return h_pr
end

# ====== Polymorphic methods: override Thermo ======
Thermo.z(obj::PengRobinson, mix)            = z_phase_PR(obj, mix, mix.T_sat)
Thermo.nu(obj::PengRobinson, mix)           = Thermo.z(obj, mix) .* mix.T * obj.R / mix.P
Thermo.rho(obj::PengRobinson, mix)          = rho_PR(obj, mix)
Thermo.phi(obj::PengRobinson, mix)          = phi_PR(obj, mix, mix.T_sat)
Thermo.P(obj::PengRobinson, mix, rho_val)   = rho_val .* Thermo.z(obj, mix) .* mix.P ./ (obj.R .* mix.T)
Thermo.enthalpy(obj::PengRobinson, mix)     = h_PR(obj, mix, mix.T_avg)
Thermo.enthalpy_sat(obj::PengRobinson, mix) = h_PR(obj, mix, mix.T_sat)

end
