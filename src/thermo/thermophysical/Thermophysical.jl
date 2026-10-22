module Thermophysical
import CSV: read
import DataFrames: DataFrame

export init_cp, init_k, init_rho_L, init_h_ig, init_dhvap, load_csv

const _CSV_CACHE = Dict{String,DataFrame}()
load_csv(path::AbstractString) = get!(() -> read(path, DataFrame), _CSV_CACHE, path)

"""
Initialize specific heat capacity functions for liquid and vapor phases.
# Inputs
- `comp_id::Int`: Compound identifier (index).
- `const_thermophysical::Bool`: Flag to determine if constant properties are used.
# Returns
- `cp_l_function::Function`: Function for liquid phase specific heat capacity.
- `cp_v_function::Function`: Function for vapor phase specific heat capacity.
"""
function init_cp(comp_id::Int, const_thermophysical::Bool)

    if const_thermophysical
        csv_path  = joinpath(@__DIR__, "Parameters", "cp_constants.csv")
        constants = load_csv(csv_path)

        if comp_id > size(constants, 1)
            error("Compound ID $(comp_id) is out of bounds in cp_constants.csv")
        end

        cpL_constant = constants.cp_L[comp_id]
        cpV_constant = constants.cp_V[comp_id]

        cp_l_function = x -> cpL_constant
        cp_v_function = x -> cpV_constant

    else 
        csv_path_L = joinpath(@__DIR__, "Parameters", "cp_L_parameters.csv")
        csv_path_V = joinpath(@__DIR__, "Parameters", "cp_V_parameters.csv")
        cp_L_params = load_csv(csv_path_L)
        cp_V_params = load_csv(csv_path_V)

        if comp_id > (size(cp_L_params, 2) + 1)
            error("Compound column index $(comp_id) is out of range.")
        end

        # Define polynomial labels
        poly_labels_l = ["x^5", "x^4", "x^3", "x^2", "x^1", "bias"]
        poly_labels_v = ["x^3", "x^2", "x^1", "bias"]

        # Extract liquid phase coefficients (degree 5)
        poly_cp_l = [cp_L_params[cp_L_params.Polynomial .== label, comp_id+1][1] for label in poly_labels_l]

        # Extract vapor phase coefficients (degree 3)
        poly_cp_v = [cp_V_params[cp_V_params.Polynomial .== label, comp_id+1][1] for label in poly_labels_v]

        # Define polynomial functions using closures
        cp_l_function = x -> sum(poly_cp_l[i] * x.^(6 - i) for i in 1:6)
        cp_v_function = x -> sum(poly_cp_v[i] * x.^(4 - i) for i in 1:4)
    end

    return cp_l_function, cp_v_function
end

"""
Initialize thermal conductivity functions for liquid and vapor phases.
---------
# Inputs
- `comp_id::Int`: Compound identifier (index).
- `const_thermophysical::Bool`: Flag to determine if constant properties are used.
---------
# Returns
- `k_l_function::Function`: Function for liquid phase thermal conductivity.
- `k_v_function::Function`: Function for vapor phase thermal conductivity.
"""
function init_k(comp_id::Int, const_thermophysical::Bool)

    if const_thermophysical
        csv_path  = joinpath(@__DIR__, "Parameters", "k_constants.csv")
        constants = load_csv(csv_path)

        if comp_id > size(constants, 1)
            error("Compound ID $(comp_id) is out of bounds in k_constants.csv")
        end

        kL_constant = constants.k_L[comp_id]
        kV_constant = constants.k_V[comp_id]

        k_l_function = x -> kL_constant
        k_v_function = x -> kV_constant

    else 
        csv_path_L = joinpath(@__DIR__, "Parameters", "k_L_parameters.csv")
        csv_path_V = joinpath(@__DIR__, "Parameters", "k_V_parameters.csv")
        k_L_params = load_csv(csv_path_L)
        k_V_params = load_csv(csv_path_V)

        if comp_id > (size(k_L_params, 2) + 1)
            error("Compound column index $(comp_id) is out of range.")
        end

        # Define polynomial labels
        poly_labels_l = ["x^5", "x^4", "x^3", "x^2", "x^1", "bias"]
        poly_labels_v = ["x^3", "x^2", "x^1", "bias"]

        # Extract liquid phase coefficients (degree 5)
        poly_k_l = [k_L_params[k_L_params.Polynomial .== label, comp_id+1][1] for label in poly_labels_l]

        # Extract vapor phase coefficients (degree 3)
        poly_k_v = [k_V_params[k_V_params.Polynomial .== label, comp_id+1][1] for label in poly_labels_v]

        # Define polynomial functions using closures
        k_l_function = x -> sum(poly_k_l[i] * x.^(6 - i) for i in 1:6)
        k_v_function = x -> sum(poly_k_v[i] * x.^(4 - i) for i in 1:4)
    end

    return k_l_function, k_v_function
end

"""
Initialize liquid density function.
--------
# Inputs
- `comp_id::Int`: Compound identifier (index).
--------    
# Return
- `rho_l_function::Function`: Function for liquid density.
"""
function init_rho_L(comp_id::Int)

    csv_path = joinpath(@__DIR__, "Parameters", "rho_L_parameters.csv")
    rho_L_params = load_csv(csv_path)

    if comp_id > (size(rho_L_params, 2) + 1)
        error("Compound column index $(comp_id) is out of range.")
    end

    # Define polynomial labels
    poly_labels = ["x^3", "x^2", "x^1", "bias"]

    # Extract coefficients (degree 5)
    poly_rho_l = [rho_L_params[rho_L_params.Polynomial .== label, comp_id+1][1] for label in poly_labels]

    # Define polynomial function using closures
    rho_l_function = x -> sum(poly_rho_l[i] * x.^(4 - i) for i in 1:4)

    return rho_l_function

end

"""
Initialize ideal gas enthalpy function.
--------
# Inputs
- `comp_id::Int`: Compound identifier (index).
--------
# Return
- `h_ig_function::Function`: Function for ideal gas enthalpy.
"""
function init_h_ig(comp_id::Int)
    csv_path  = joinpath(@__DIR__, "Parameters", "h_ig_poly.csv")
    h_id_poly = load_csv(csv_path)

    if comp_id > size(h_id_poly, 1)
        error("Compound ID $(comp_id) is out of bounds in h_ig_poly.csv")
    end

    # Define polynomial labels
    poly_labels = ["x^3", "x^2", "x^1", "bias"]

    # Extract coefficients (degree 3)
    poly_h_ig = [h_id_poly[!, label][comp_id] for label in poly_labels]

    # Define polynomial function using closures
    h_ig_function = x -> sum(poly_h_ig[i] * x.^(4 - i) for i in 1:4)

    return h_ig_function
end

"""
Initialize heat of vaporization constant.
--------
# Inputs
- `comp_id::Int`: Compound identifier (index).
--------
# Return
- `dHvap::Float64`: Heat of vaporization constant.
"""
function init_dhvap(comp_id::Int)
    csv_path  = joinpath(@__DIR__, "Parameters", "dhvap_constants.csv")
    dh_values = load_csv(csv_path)

    if comp_id > size(dh_values, 1)
        error("Compound ID $(comp_id) is out of bounds in dhvap_constants.csv")
    end

    dHvap = dh_values.dHvap[comp_id]

    return dHvap
end
end
