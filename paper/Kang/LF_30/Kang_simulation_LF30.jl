using Cryoevap
using CSV, DataFrames

# Initialize a tank
tanque = init_tank("Kang");


# General conditions
P_0       = 100000.0 # Pa
V         = tanque.V
LF        = 0.3
t_final   = 8400.0 # in seconds
time_step = 100.0

# Mesh
n_l = 100 # number of nodes in the liquid phase
n_v = 100 # number of nodes in the vapor phase
algorithm = "spline" # integration algorithm: "trapezoidal" or "spline"

# Cryogenic fluid
Cryogen = "Nitrogen"

# Thermodynamic properties
EOS = ["IdealGas", "IdealGas"] # Liquid and vapour EOS
const_thermophysical = true # use constant thermophysical properties

# Close tank
open_tank = false

# Set the simulation properties
set_simulation_properties!(tanque, t_final, time_step, P_0, n_l, n_v, algorithm, LF, Cryogen, EOS, const_thermophysical, open_tank);

# Thermophysical properties
U_L     = 0.356459
U_V     = 0.0915613
U_bot   = 2.71
U_roof  = U_V
eta     = 0.935565
Q_slab  = 0.0

set_heat_transfer_params!(tanque, U_L, U_V, U_bot, U_roof, eta, Q_slab);

tanque.boundary_roof = "Neumann";
tanque.boundary_bot  = "Robin";

# Define the DAE system
tanque.liquid_dae = liquid_model_1D;
tanque.vapour_dae = vapour_model_1D;
tanque.dae_system = dae_nonisobaric;

# Set initial conditions
a = [78.1330  106.6340 -128.9560  117.7760];

init_polyTv!(tanque, a);

# Solve the DAE system
solve_tank_dae!(tanque)

# Export tanque.data as file

time = tanque.data["Time"]           # Time vector (in seconds)
T_L = tanque.data["T_L"]             # Liquid temperature profile (nodes x time)
T_V = tanque.data["T_V"]             # Vapor temperature profile (nodes x time)
V_L = tanque.data["V_L"]             # Liquid volume (vector, time)
V_V = tanque.data["V_V"]             # Vapor volume (vector, time)
Pressure = tanque.data["P"]   # Pressure (vector, time)
A_T = tanque.A_T                     # Tank cross-sectional area
z_L_adim = tanque.mesh_L.z_grid      # Adimensional liquid height grid
z_V_adim = tanque.mesh_V.z_grid      # Adimensional vapor height grid


# Compute dimensional liquid height profile (nodes x time)
H_L = z_L_adim .* V_L' ./ A_T        # Each column: height profile at a time step
H_V = z_V_adim .* V_V' ./ A_T                # Vapor height profile (nodes x time)

# Prepare DataFrame: flatten T_L, T_V, H_L for export
n_nodes, n_times = size(T_L)
df = DataFrame(
    Time = repeat(time, inner=n_nodes),
    Node = repeat(1:n_nodes, outer=n_times),
    T_L = vec(T_L),
    T_V = vec(T_V),
    H_L = vec(H_L),
    H_V = vec(H_V),
    Pressure = repeat(Pressure, inner=n_nodes)
)

CSV.write("paper/Kang/LF_30/Kang_simulation_LF30.csv", df)
