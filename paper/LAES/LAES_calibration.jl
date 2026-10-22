using Cryoevap
import Statistics: mean, std
using Interpolations
using DataFrames, CSV
using Random
using Optim
using LinearAlgebra
using Polynomials
using PyPlot
using ForwardDiff

# Initialize a tank
tanque = init_tank("Heo");

P_0       = 120000.0 # Pa
LF        = 61.94049159/93.5
t_final   = 60.0 * 14  
time_step = 30.0 * 14  
n_l = 25 
n_v = 25 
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

# Initial vapour temperature
a_poly_2 = [79.7921334603571, -5.142189974785358, 348.4122771229361, 0.0] # Ensure it's 4th order for compatibility
init_polyTv!(tanque, a_poly_2)

# Init state
T_L_0 = copy(tanque.liquid_phase.T);
T_V_0 = copy(tanque.vapour_phase.T);
V_L_0 = tanque.liquid_phase.V;
V_V_0 = tanque.vapour_phase.V;
x_0 = [0.1362709832, 1 - 0.1362709832];
y_0 = x_0;
init_state = [P_0, T_L_0, T_V_0, x_0, y_0, V_L_0, V_V_0];

# Load experimental data
data_exp   = CSV.read("paper/LAES/Temperature_data.csv", DataFrame)
conc_exp   = CSV.read("paper/LAES/Concentration_data.csv", DataFrame)
x_exp      = conc_exp[!, "O2_avg"][1:2]
t_exp      = 14 * 60.0 # seconds
H_tank     = 0.935 * 100 # cm
H_L_0_tank = 0.65 * H_tank # cm

function simulate_LAES_tank(U_L, U_V, eta, tank, init_st)
    P_0, TL_0, TV_0, x_0, y_0, V_L, V_V = init_st
    
    Mixture.update_mixture!(tank.liquid_phase, copy(TL_0), V_L, P_0, copy(x_0))
    Mixture.update_mixture!(tank.vapour_phase, copy(TV_0), V_V, P_0, copy(y_0))
    
    # Must re-assign tank because if types change (e.g. Duals), it returns a new struct!
    tank = set_heat_transfer_params!(tank, U_L, U_V, U_L, 0.0, eta, 0.0)
    
    tank.boundary_roof = "Neumann"
    tank.boundary_bot  = "Neumann"
    
    solve_tank_dae!(tank)
    return tank
end

function get_residuals(p; return_sim=false)
    U_L, U_V, eta = p
    tank_sim = deepcopy(tanque)
    tank_sim = simulate_LAES_tank(U_L, U_V, eta, tank_sim, init_state)
    
    H_L_exp_14 = dropmissing(data_exp, :H_L_14)[!, :H_L_14]
    H_V_exp_14 = dropmissing(data_exp, :H_V_14)[!, :H_V_14]
    T_L_exp_14 = dropmissing(data_exp, :T_L_14)[!, :T_L_14]
    T_V_exp_14 = dropmissing(data_exp, :T_V_14)[!, :T_V_14]

    t_exp_s = 14 * 60.0 # seconds
    Time_sim = tank_sim.data["Time"]
    
    # Strip duals for argmin
    Time_sim_vals = ForwardDiff.value.(Time_sim)
    idx_t = argmin(abs.(Time_sim_vals .- t_exp_s))

    V_L_pred = tank_sim.data["V_L"][idx_t]
    H_L_pred = (V_L_pred / tank_sim.A_T) * 100

    T_L_pred_profile   = tank_sim.data["T_L"][:, idx_t]
    T_V_pred_profile   = tank_sim.data["T_V"][:, idx_t]
    z_L_grid           = tank_sim.mesh_L.z_grid
    z_V_grid           = tank_sim.mesh_V.z_grid

    H_L_pred_profile = z_L_grid .* H_L_pred
    H_V_pred_profile = H_L_pred .+ z_V_grid .* (H_tank - H_L_pred)

    itp_L = linear_interpolation(H_L_pred_profile, T_L_pred_profile, extrapolation_bc = Line())
    itp_V = linear_interpolation(H_V_pred_profile, T_V_pred_profile, extrapolation_bc = Line())

    T_L_exp_h = itp_L.(H_L_exp_14)
    T_V_exp_h = itp_V.(H_V_exp_14)
    
    # Create residual vectors such that sum(res.^2) exactly equals total_loss
    res_TL = (T_L_exp_h .- T_L_exp_14) ./ T_L_exp_14
    res_TV = (T_V_exp_h .- T_V_exp_14) ./ T_V_exp_14

    x_pred    = tank_sim.data["x"][1,:] * 100
    res_x     = [(x_pred[end] - x_exp[end]) / x_exp[end]]

    res_total = vcat(res_TL, res_TV, res_x)
    
    if return_sim
        return res_total, tank_sim, idx_t, H_L_pred
    else
        return res_total
    end
end

function loss_LAES(p)
    res_total = get_residuals(p)
    res_total[end]     *= sqrt(1) # Scale the last residual for x_o2_loss
    res_total[1:end-1] *= sqrt(1 / (length(res_total) - 1)) # Scale the temperature residuals
    return sum(res_total.^2)
end

function calibrate_params(p0, lb, ub)
    # Define an in-place gradient function using ForwardDiff
    function g!(G, p)
        G .= ForwardDiff.gradient(loss_LAES, p)
    end
    
    df = OnceDifferentiable(loss_LAES, g!, p0)
    
    # Use BFGS with explicit bound constraints via Fminbox.
    # For small parameter spaces (N=3), full BFGS is often more efficient in terms of objective evaluations than L-BFGS.
    res = optimize(df, lb, ub, p0, Fminbox(BFGS()), Optim.Options(iterations = 100, f_reltol = 1e-4))
    return Optim.minimizer(res)
end

println("Starting Calibration...")
lb_p = [0.001, 0.001, 0.7]
ub_p = [10.0, 10.0, 0.99]
p0   = [0.1, 0.1, 0.97]

p_opt = calibrate_params(p0, lb_p, ub_p)
println("Optimal parameters:")
println("U_L = ", p_opt[1])
println("U_V = ", p_opt[2])
println("eta = ", p_opt[3])

df_opt = DataFrame(U_L = [p_opt[1]], U_V = [p_opt[2]], eta = [p_opt[3]])
CSV.write("paper/LAES/optimal_parameters.csv", df_opt)

println("Computing Sensitivity Matrix and Identifiability using exact AD derivatives...")

J = ForwardDiff.jacobian(get_residuals, p_opt)

# Compute Fisher Information Matrix (FIM)
# NOTE: Because get_residuals scales the residuals internally by sqrt(Sigma^-1),
# J' * J is mathematically exactly equivalent to J_raw^T * Sigma^-1 * J_raw.
FIM = J' * J

println("Sensitivity Matrix (Jacobian):")
display(J)
println("Fisher Information Matrix (FIM):")
display(FIM)

eigenvalues = eigvals(FIM)
println("Eigenvalues of FIM: ", eigenvalues)
if minimum(eigenvalues) < 1e-6
    println("Warning: Parameters might not be fully identifiable (minimum eigenvalue close to 0).")
else
    println("Parameters are identifiable.")
end

try
    cov_matrix = inv(FIM)
    std_errors = sqrt.(diag(cov_matrix))
    corr_matrix = cov_matrix ./ (std_errors * std_errors')
    println("Correlation Matrix:")
    display(corr_matrix)
    
    # Export correlation matrix
    df_corr = DataFrame(corr_matrix, :auto)
    rename!(df_corr, ["U_L", "U_V", "eta"])
    df_corr[!, :Parameter] = ["U_L", "U_V", "eta"]
    CSV.write("paper/LAES/correlation_matrix.csv", df_corr)

    # Plotting the correlation matrix
    fig2 = figure(figsize=(6, 5))
    cax = matshow(corr_matrix, cmap="coolwarm", vmin=-1, vmax=1)
    colorbar(cax)
    xticks(0:2, ["U_L", "U_V", "eta"])
    yticks(0:2, ["U_L", "U_V", "eta"])
    title("Parameter Correlation Matrix")
    for i in 1:3
        for j in 1:3
            text(j-1, i-1, round(corr_matrix[i, j], digits=2), ha="center", va="center", color="black")
        end
    end
    savefig("paper/LAES/correlation_matrix.png")
    println("Correlation matrix plot saved to paper/LAES/correlation_matrix.png")
    
    # Plotting average sensitivity on the states
    fig3 = figure(figsize=(8, 4))
    avg_sens = mean(abs.(J), dims=1)[1, :]
    
    # Export sensitivity
    df_sens = DataFrame(Parameter = ["U_L", "U_V", "eta"], Sensitivity = avg_sens)
    CSV.write("paper/LAES/average_sensitivity.csv", df_sens)

    bar(["U_L", "U_V", "eta"], avg_sens, color="orange")
    ylabel("Average Absolute Sensitivity")
    title("Average Parameter Sensitivity on Residuals")
    grid(axis="y")
    savefig("paper/LAES/average_sensitivity.png")
    println("Average sensitivity plot saved to paper/LAES/average_sensitivity.png")
catch e
    println("Could not compute correlation matrix (FIM is singular).")
    println(e)
end

# Make Plots using the optimal parameters
println("Generating plots for optimal parameters...")
tanque     = simulate_LAES_tank(p_opt[1], p_opt[2], p_opt[3], tanque, init_state)
H_L_exp_14 = dropmissing(data_exp, :H_L_14)[!, :H_L_14]
H_V_exp_14 = dropmissing(data_exp, :H_V_14)[!, :H_V_14]
T_L_exp_14 = dropmissing(data_exp, :T_L_14)[!, :T_L_14]
T_V_exp_14 = dropmissing(data_exp, :T_V_14)[!, :T_V_14]

H_L_exp_0 = dropmissing(data_exp, :H_L_0)[!, :H_L_0]
H_V_exp_0 = dropmissing(data_exp, :H_V_0)[!, :H_V_0]
T_L_exp_0 = dropmissing(data_exp, :T_L_0)[!, :T_L_0]
T_V_exp_0 = dropmissing(data_exp, :T_V_0)[!, :T_V_0]

t_exp = 14 * 60.0 # seconds
Time_sim = tanque.data["Time"]
idx_t = argmin(abs.(Time_sim .- t_exp))

V_L_pred = tanque.data["V_L"][idx_t]
H_L_pred = (V_L_pred / tanque.A_T) * 100

V_L_pred_0 = tanque.data["V_L"][1]
H_L_pred_0 = (V_L_pred_0 / tanque.A_T) * 100

T_L_pred_profile = tanque.data["T_L"][:, idx_t]
T_V_pred_profile = tanque.data["T_V"][:, idx_t]
T_L_pred_profile_0 = tanque.data["T_L"][:, 1]
T_V_pred_profile_0 = tanque.data["T_V"][:, 1]
z_L_grid = tanque.mesh_L.z_grid
z_V_grid = tanque.mesh_V.z_grid

H_L_pred_profile = z_L_grid .* H_L_pred
H_V_pred_profile = H_L_pred .+ z_V_grid .* (H_tank - H_L_pred)

H_L_pred_profile_0 = z_L_grid .* H_L_pred_0
H_V_pred_profile_0 = H_L_pred_0 .+ z_V_grid .* (H_tank - H_L_pred_0)

fig = figure(figsize=(12, 5))

# Plot 1: Liquid and Vapour Temperature
subplot(1, 2, 1)

# Initial conditions (t=0)
plot(T_L_exp_0, H_L_exp_0, "co", label="Exp Liquid T (t=0)")
plot(T_V_exp_0, H_V_exp_0, "mo", label="Exp Vapour T (t=0)")
plot(T_L_exp_14, H_L_exp_14, "bo", label="Exp Liquid T (t=14m)")
plot(T_V_exp_14, H_V_exp_14, "ro", label="Exp Vapour T (t=14m)")

plot(T_L_pred_profile_0, H_L_pred_profile_0, "b-", label="Initial condition liquid")
plot(T_V_pred_profile_0, H_V_pred_profile_0, "r-", label="Initial condition vapour")
plot(T_L_pred_profile, H_L_pred_profile, "b-", label="Simulated Liquid T (t=14m)")
plot(T_V_pred_profile, H_V_pred_profile, "r-", label="Simulated Vapour T (t=14m)")
xlim(70, 140)


ylabel("Height [cm]")
xlabel("Temperature [K]")
title("Temperature Profiles")
legend(fontsize=8)
grid(true)

# Plot 2: Liquid Composition of Oxygen
x_pred = tanque.data["x"][1,:] * 100
t_pred = tanque.data["Time"]

x_exp = conc_exp[!, "O2_avg"][1:2]
t_exp = conc_exp[!, "Time"][1:2] * 60


subplot(1, 2, 2)
plot(t_pred, x_pred, "b-", label="Simulated Liquid O2")
plot(t_exp, x_exp, "bo", label="Exp Liquid O2 (t=14m)")
xlabel("Time [s]")
ylabel("Oxygen Concentration [%]")
title("Liquid O2 Composition")
legend()
grid(true)
ylim(10, 18)
tight_layout()
savefig("paper/LAES/LAES_concentration_result.png", dpi=300)

