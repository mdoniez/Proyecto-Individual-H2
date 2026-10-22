using Cryoevap
using DataFrames, CSV
using Statistics
using Interpolations

# Initialize a tank
tanque = init_tank("Heo");

P_0       = 121000.0 # Pa
LF        = 61.94049159/93.5
t_final   = 60.0 * 14  
time_step = 6.0
n_l = 80 
n_v = 80 
algorithm = "trapezoidal" 
Cryogen = "LAES"
EOS = ["PengRobinson", "PengRobinson"] 
const_thermophysical = true 
open_tank = false

set_simulation_properties!(tanque, t_final, time_step, P_0, n_l, n_v, algorithm, LF, Cryogen, EOS, const_thermophysical, open_tank);
tanque.T_air = 21.5 + 273.15; 
tanque.liquid_dae = liquid_model_1D;
tanque.vapour_dae = vapour_model_1D;
tanque.dae_system = dae_nonisobaric;

T_L_0 = copy(tanque.liquid_phase.T);
T_V_0 = copy(tanque.vapour_phase.T);
V_L_0 = tanque.liquid_phase.V;
V_V_0 = tanque.vapour_phase.V;
x_0 = [0.1362709832, 1 - 0.1362709832];
y_0 = x_0;
init_state = [P_0, T_L_0, T_V_0, x_0, y_0, V_L_0, V_V_0];
a_poly_2 = [79.7921334603571, -5.142189974785358, 348.4122771229361, 0.0] # Ensure it's 4th order for compatibility
init_polyTv!(tanque, a_poly_2)
init_state[3] = copy(tanque.vapour_phase.T)

# Load optimal params
df_opt = CSV.read("paper/LAES/optimal_parameters.csv", DataFrame)
U_L = df_opt.U_L[1]
U_V = df_opt.U_V[1]
eta = df_opt.eta[1]

function simulate_LAES_tank(U_L, U_V, eta, tank, init_st)
    P_0, TL_0, TV_0, x_0, y_0, V_L, V_V = init_st
    Mixture.update_mixture!(tank.liquid_phase, copy(TL_0), V_L, P_0, copy(x_0))
    Mixture.update_mixture!(tank.vapour_phase, copy(TV_0), V_V, P_0, copy(y_0))
    
    tank = set_heat_transfer_params!(tank, U_L, U_V, U_L, 0.0, eta, 0.0)
    tank.boundary_roof = "Neumann"
    tank.boundary_bot  = "Neumann"
    
    solve_tank_dae!(tank)
    return tank
end

println("Simulating with optimal parameters and finer timestep...")
tanque = simulate_LAES_tank(U_L, U_V, eta, tanque, init_state)

# Save temperature profiles at t=14m (idx = end)
idx_14 = argmin(abs.(tanque.data["Time"] .- 14*60.0))
T_L_pred_14 = tanque.data["T_L"][:, idx_14]
T_V_pred_14 = tanque.data["T_V"][:, idx_14]
z_L_grid = tanque.mesh_L.z_grid
z_V_grid = tanque.mesh_V.z_grid
V_L_pred = tanque.data["V_L"][idx_14]
H_L_pred = (V_L_pred / tanque.A_T) * 100
H_tank = 0.935 * 100

H_L_pred_profile = z_L_grid .* H_L_pred
H_V_pred_profile = H_L_pred .+ z_V_grid .* (H_tank - H_L_pred)

df_T_L = DataFrame(Height = H_L_pred_profile, T_L = T_L_pred_14)
df_T_V = DataFrame(Height = H_V_pred_profile, T_V = T_V_pred_14)
CSV.write("paper/LAES/simulated_T_L_14.csv", df_T_L)
CSV.write("paper/LAES/simulated_T_V_14.csv", df_T_V)

# Save temperature profiles at t=0
T_L_pred_0 = tanque.data["T_L"][:, 1]
T_V_pred_0 = tanque.data["T_V"][:, 1]
V_L_pred_0 = tanque.data["V_L"][1]
H_L_pred_0 = (V_L_pred_0 / tanque.A_T) * 100

H_L_pred_profile_0 = z_L_grid .* H_L_pred_0
H_V_pred_profile_0 = H_L_pred_0 .+ z_V_grid .* (H_tank - H_L_pred_0)

df_T_L_0 = DataFrame(Height = H_L_pred_profile_0, T_L = T_L_pred_0)
df_T_V_0 = DataFrame(Height = H_V_pred_profile_0, T_V = T_V_pred_0)
CSV.write("paper/LAES/simulated_T_L_0.csv", df_T_L_0)
CSV.write("paper/LAES/simulated_T_V_0.csv", df_T_V_0)

# Save concentration profile vs time
Time_sim = tanque.data["Time"]
x_O2_pred = tanque.data["x"][1, :] * 100

df_conc = DataFrame(Time = Time_sim, x_O2 = x_O2_pred)
CSV.write("paper/LAES/simulated_x_O2.csv", df_conc)

println("Saved files successfully.")

# Compute Root Mean Squared Error (RMSE) against experimental data at t=14 min
data_exp = CSV.read("paper/LAES/Temperature_data.csv", DataFrame)
data_x_exp = CSV.read("paper/LAES/Concentration_data.csv", DataFrame)
H_L_exp_14 = dropmissing(data_exp, :H_L_14)[!, :H_L_14]
H_V_exp_14 = dropmissing(data_exp, :H_V_14)[!, :H_V_14]
T_L_exp_14 = dropmissing(data_exp, :T_L_14)[!, :T_L_14]
T_V_exp_14 = dropmissing(data_exp, :T_V_14)[!, :T_V_14]

itp_L = linear_interpolation(H_L_pred_profile, T_L_pred_14, extrapolation_bc = Line())
itp_V = linear_interpolation(H_V_pred_profile, T_V_pred_14, extrapolation_bc = Line())

T_L_pred_at_exp = itp_L.(H_L_exp_14)
T_V_pred_at_exp = itp_V.(H_V_exp_14)
    
RMSE_TL = maximum(abs.((T_L_pred_at_exp .- T_L_exp_14) ./ T_L_exp_14)) * 100
RMSE_TV = maximum(abs.((T_V_pred_at_exp .- T_V_exp_14) ./ T_V_exp_14)) * 100
RMSE_x  = abs(x_O2_pred[end] - data_x_exp.O2_avg[end-1]) / data_x_exp.O2_avg[end-1] * 100

println("RMSE T_L (%): ", RMSE_TL)
println("RMSE T_V (%): ", RMSE_TV)
println("RMSE x_O2 (%): ", RMSE_x)

df_rmse = DataFrame(Metric=["RMSE_T_L", "RMSE_T_V", "RMSE_x"], Value=[RMSE_TL, RMSE_TV, RMSE_x])
CSV.write("paper/LAES/RMSE_metrics.csv", df_rmse)
println("RMSE metrics saved to paper/LAES/RMSE_metrics.csv")
