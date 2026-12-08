import CSV:read
import DataFrames:DataFrame

"""
# Initialize a Tank object from a CSV file containing tank parameters.
------
# Inputs
- `tank_name::String`: The name of the tank (used to locate the CSV file in "/tank/storage_tanks" folder).
- `verbose::Bool`: Whether to print validation messages. Default is false.
------
# Return
- `Tank`: An initialized Tank object with parameters read from the CSV file.
------
"""
function init_tank(tank_name::String, verbose::Bool = false)

    # Check if the tank name is valid
    Test_add_tank(tank_name, verbose)
    
    # Build the CSV file path
    csv_dir     = @__DIR__
    csv_path    = joinpath(csv_dir, "storage_tanks", tank_name * "_tank.csv")

    # Read the tank parameters from the CSV file
    tank_param  = read(csv_path, DataFrame)

    # Create the Tank object using the parameters from the CSV file
    return Tank(name   = tank_name,
                d_i    = Float64(tank_param.d_i[1]),
                d_o    = Float64(tank_param.d_o[1]),
                V      = Float64(tank_param.V[1]),
                H      = Float64(tank_param.height[1]),
                A_T    = pi * (Float64(tank_param.d_i[1]) / 2)^2,
                U_L    = Float64(tank_param.U_L[1]),
                U_V    = Float64(tank_param.U_V[1]),
                U_bot  = Float64(tank_param.U_bot[1]),
                U_roof = Float64(tank_param.U_roof[1]),
                LF_0   = Float64(tank_param.LF_0[1]),
                P0     = Float64(tank_param.P0[1]),
                Q_slab = Float64(tank_param.Q_slab[1])
            )
end

"""
# Validate the tank CSV file for required parameters.
------
# Inputs
- `tank_name::String`: The name of the tank (used to locate the CSV file in "/tank/storage_tanks" folder).
- `verbose::Bool`: Whether to print validation messages. Default is true.
------
# Return
- Nothing. Raises an error if validation fails.
------
"""
function Test_add_tank(tank_name::String, verbose::Bool = true)
    # Build the CSV file path
    csv_dir  = @__DIR__
    csv_path = joinpath(csv_dir, "storage_tanks", tank_name * "_tank.csv")

    # Attempt to read the CSV file
    tank_param = try
        read(csv_path, DataFrame)
    catch e
        error("The file $tank_name could not be read. Please check that the file exists and is accessible.")
    end

    # Define the required parameters
    required_params = [
        "height", "d_i", "d_o", "V", "LF_0", "P0",
        "U_L", "U_V", "U_bot", "U_roof", "Q_slab"
    ]

    # Check for missing parameters
    missing_params = setdiff(required_params, names(tank_param))

    if !isempty(missing_params)
        error("The following parameters are missing from the CSV file: $(join(missing_params, ", ")).")
    elseif verbose
        println("The tank file \"$tank_name\" has been successfully validated and loaded. The tank is ready to be used in your simulations.")
    end
end


"""
# Set simulation properties for the tank.
------
# Inputs
- `tank::Tank`: The tank object to set properties for.
- `time_simulation::Float64`: Total simulation time in seconds. Default is 3600.0 seconds (1 hour).
- `time_step::Float64`: Time step for the simulation in seconds. Default is 1.0 second.
- `P_0::Float64`: Initial pressure in Pascals. Default is 101325.0 Pa (1 atm).
- `n_L::Int`: Number of mesh points for the liquid phase. Default is 100.
- `n_V::Int`: Number of mesh points for the vapor phase. Default is 100.
- `algorithm::String`: Integration algorithm for the mesh. Default is "trapezoidal".
- `LF::Float64`: Initial liquid fraction. Default is 0.9.
- `cryogen::String`: Type of cryogenic fluid. Default is "Nitrogen".
- `EOS::Vector{String}`: Equations of state for liquid and vapor phases. Default is ["IdealGas", "IdealGas"].
- `const_thermophysical::Bool`: Whether to use constant thermophysical properties. Default is true.
- `open_tank::Bool`: Whether the tank is open to the atmosphere. Default is false.
------
# Return
- Nothing. The tank object is modified in place.
------
"""
function set_simulation_properties!(tank::Tank, time_simulation::Float64 = 3600.0, time_step::Float64 = 1.0, P_0::Float64 = 101325.0, n_L::Int = 100, n_V::Int = 100, algorithm::String = "trapezoidal",
                                    LF::Float64 = 0.9, cryogen::String = "Nitrogen", EOS::Vector{String} = ["IdealGas", "IdealGas"], const_thermophysical::Bool = true, open_tank::Bool = false)

    # Set simulation properties in the tank object
    tank.time_simulation = time_simulation
    tank.time_step       = time_step
    tank.LF_0            = LF
    tank.cryogen         = cryogen
    tank.P0              = P_0
    tank.open_tank       = open_tank

    # Initialize the mesh for liquid and vapor phases
    tank.mesh_L = Mesh1D(n_L, int_algorithm = algorithm)
    tank.mesh_V = Mesh1D(n_V, int_algorithm = algorithm)

    # Read the mixture composition for the cryogen
    csv_path    = joinpath(@__DIR__, "..", "thermo", "thermophysical", "Parameters", "LNG_mixcomp.csv")
    mix_comp_df = read(csv_path, DataFrame)
    
    if !(cryogen in mix_comp_df[!, "Mixture"])
        error("Cryogen $(cryogen) not found in mixture data.")
    end
    
    # Initialize composition
    mix                  = mix_comp_df[mix_comp_df[!, "Mixture"] .== cryogen, :]
    components           = [(i, names(mix)[i]) for i in 2:length(names(mix)) if !all(==(0), skipmissing(mix[!, names(mix)[i]]))]
    comp_ids, comp_names = [t[1]-1 for t in components], [t[2] for t in components]
    composition          = mix[!, comp_names][1, :] |> Vector
    tank.comp_names      = comp_names

    # Read Antoine parameters of Cryogen
    antoine_path = joinpath(@__DIR__, "..", "thermo", "init", "Antoine_parameters.csv")
    antoine_df   = read(antoine_path, DataFrame)
    
    # Extract Antoine parameters (A, B, C) for the cryogen
    a = antoine_df[antoine_df.Parameters .== "A",comp_names][1,:]|> Vector
    b = antoine_df[antoine_df.Parameters .== "B",comp_names][1,:]|> Vector
    c = antoine_df[antoine_df.Parameters .== "C",comp_names][1,:]|> Vector

    # Save as vectors in tank object
    tank.antoine_params =  [[a[i], b[i], c[i]] for i in 1:length(comp_names)]

    # Set initial temperature
    T_initial = sum(antoine(tank.antoine_params[i], P_0)*composition[i] for i in 1:length(comp_names))

    # Initialize temperature vectors
    T_L     = fill(T_initial, n_L)
    T_V     = fill(T_initial, n_V)

    # Initialize the liquid and vapor phases
    tank.liquid_phase = Mixture.init_Mixture(T_L, tank.V*LF, P_0, composition, comp_ids, "liquid", EOS[1], const_thermophysical, tank.mesh_L)
    tank.vapour_phase = Mixture.init_Mixture(T_V, tank.V*(1-LF), P_0, composition, comp_ids, "vapour", EOS[2], const_thermophysical, tank.mesh_V)

    # Wire the model functions for the operating regime (can be overridden afterwards).
    tank.liquid_dae = liquid_model_1D
    if open_tank
        tank.vapour_dae = vapour_model_1D_isobaric
        tank.dae_system = dae_isobaric
    else
        tank.vapour_dae = vapour_model_1D
        tank.dae_system = dae_nonisobaric
    end

    return nothing
end


"""
# Set heat transfer parameters for the tank.
------
# Inputs
- `tank::Tank`: The tank object to set heat transfer parameters for.
- `U_L::Float64`: Heat transfer coefficient for the lateral surface in W/m²K.
- `U_V::Float64`: Heat transfer coefficient for the vapor surface in W/m²K.
- `U_bot::Float64`: Heat transfer coefficient for the bottom surface in W/m²K.
- `U_roof::Float64`: Heat transfer coefficient for the roof surface in W/m²K.
- `eta::Float64`: Efficiency factor (dimensionless).
- `Q_slab::Float64`: Heat transfer rate through the slab in Watts.
------
# Return
- The tank. With `Float64` arguments it is modified in place; with dual-number
  arguments a tank promoted to that type is returned, so rebind the result:
  `tank = set_heat_transfer_params!(tank, ...)`.
"""
function set_heat_transfer_params!(tank::Tank{Tt}, U_L, U_V, U_bot, U_roof, eta, Q_slab) where {Tt}
    T = promote_type(Tt, typeof(U_L), typeof(U_V), typeof(U_bot), typeof(U_roof), typeof(eta), typeof(Q_slab))
    if T == Tt
        tank.U_L = U_L; tank.U_V = U_V; tank.U_bot = U_bot
        tank.U_roof = U_roof; tank.eta = eta; tank.Q_slab = Q_slab
        return tank
    end
    return rebuild_tank(tank, T; U_L = U_L, U_V = U_V, U_bot = U_bot, U_roof = U_roof, eta = eta, Q_slab = Q_slab)
end

"""
# Set ortho-para conversion kinetic and thermodynamic parameters for the tank.
------
# Inputs
- `tank::Tank`: The tank object to set parameters for.
- `k_op`: Reaction rate constant in s⁻¹ (e.g. 3.2e-6).
- `dH_op::Float64`: Heat of conversion in J/mol (default: 1417.16).
------
# Return
- The tank (promoted if k_op is dual).
"""
function set_ortho_para_params!(tank::Tank{Tt}, k_op, dH_op::Float64 = 1417.16) where {Tt}
    T = promote_type(Tt, typeof(k_op))
    if T == Tt
        tank.k_op = k_op
        tank.dH_op = dH_op
        return tank
    end
    return rebuild_tank(tank, T; k_op = k_op, dH_op = dH_op)
end
