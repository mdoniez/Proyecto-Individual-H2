using Distributed
using SharedArrays
using PyPlot
using DataFrames, CSV
using StatsBase: percentile
import Statistics: mean, std

if nworkers() < 4
    addprocs(5 - nprocs()) # Ensure exactly 4 workers (5 total processes)
end

@everywhere begin
    using Cryoevap
    import Statistics: mean, std
    using Interpolations
    using DataFrames, CSV
    using StatsBase: percentile
    using Random
    using Optim
    using LinearAlgebra

    # Initialize a tank
    tanque = init_tank("Ghafri");
    
    # General conditions
    P_0       = 150000.0 # Pa
    V         = tanque.V
    LF        = 0.95
    t_final   = 3600.0*40  # in seconds
    time_step = 3600.0
    
    # Mesh
    n_l = 5 # number of nodes in the liquid phase
    n_v = 20 # number of nodes in the vapor phase
    algorithm = "trapezoidal" # integration algorithm
    
    # Cryogenic fluid
    Cryogen = "Ghafri"
    
    # Thermodynamic properties
    EOS = ["PengRobinson", "PengRobinson"] # Liquid and vapour EOS
    const_thermophysical = true # use constant thermophysical properties
    
    # Close tank
    open_tank = true
    
    # Set the simulation properties
    set_simulation_properties!(tanque, t_final, time_step, P_0, n_l, n_v, algorithm, LF, Cryogen, EOS, const_thermophysical, open_tank);
    
    # Set environmental temperature
    tanque.T_air = 126.3;
    
    # Thermophysical properties
    U_L     = 1.05
    U_V     = 1.05
    U_bot   = U_L
    U_roof  = U_V
    eta     = 0.88
    Q_slab  = 0.0
    
    set_heat_transfer_params!(tanque, U_L, U_V, U_bot, U_roof, eta, Q_slab);
    
    tanque.boundary_roof = "Neumann";
    tanque.boundary_bot  = "Neumann";
    
    # Define the DAE system
    tanque.liquid_dae = liquid_model_1D;
    tanque.vapour_dae = vapour_model_1D_isobaric;
    tanque.dae_system = dae_isobaric;
    
    # Save init state (copies, so the simulations do not overwrite them)
    T_L_0 = copy(tanque.liquid_phase.T);
    T_V_0 = copy(tanque.vapour_phase.T);
    V_L_0 = tanque.liquid_phase.V;
    V_V_0 = tanque.vapour_phase.V;
    x_0   = [0.965, 1.0-0.965];
    y_0   = [0.965, 1.0-0.965];
    init_state = [P_0, T_L_0, T_V_0, x_0, y_0, V_L_0, V_V_0];
    
    # Cargar datos experimentales
    data_exp = CSV.read("paper/LNG/data_exp.csv", DataFrame)
    init_time = 31
    Time_exp  = data_exp[init_time:end, 1] .- data_exp[1,1]
    BOG_exp   = data_exp[!, "BOG"][init_time:end]
    T_exp     = Matrix(data_exp[init_time:end, 5:9] .+ 273.15)
    T_avg_exp = mean(T_exp, dims=2)[:, 1]
    n_data    = length(Time_exp)
    
    const T_scale   = maximum(T_avg_exp)
    const BOG_scale = maximum(BOG_exp)
    
    function simulate_LNG_tank(U_L, U_V, eta, tank, initial_state)
        P_0, TL_0, TV_0, x_0, y_0, V_L, V_V = initial_state
        Mixture.update_mixture!(tank.liquid_phase, TL_0, V_L, P_0, x_0)
        Mixture.update_mixture!(tank.vapour_phase, TV_0, V_V, P_0, y_0)
    
        tank = set_heat_transfer_params!(tank, U_L, U_V, U_L, U_V, eta, 0.0)
    
        solve_tank_dae!(tank)
    
        MW      = Mixture.MW(tank.vapour_phase)
        T_V_avg = mean(tank.data["T_V"], dims=1)[1, :]
        BOG     = tank.data["BOG"] .* MW .* 60
        Time    = tank.data["Time"] ./ 3600.0
        x_comp  = tank.data["x"]
        y_comp  = tank.data["y"]
    
        return Time, T_V_avg, BOG, x_comp, y_comp
    end
    
    function loss_calibration(p, sample_data)
        U_L = p[1]
        U_V = p[2]
        eta = p[3]
        Time_b, T_avg_b, BOG_b, tank, init_st = sample_data
    
        Time, T_V_avg, BOG, _, _ = simulate_LNG_tank(U_L, U_V, eta, tank, init_st)
    
        itp_T   = linear_interpolation(Time, T_V_avg, extrapolation_bc = Line())
        itp_BOG = linear_interpolation(Time, BOG,     extrapolation_bc = Line())
    
        rT = 0.95 * (T_avg_b .- itp_T.(Time_b))   ./ T_scale
        rB = 0.05 * (BOG_b   .- itp_BOG.(Time_b)) ./ BOG_scale
    
        return mean(abs2, vcat(rT, rB))
    end
    
    function calibrate_params(sample_data, p0_rand, lb, ub)
        # Using Nelder-Mead for speed, with random initial points for global exploration
        loss_fn = p -> begin
            # Apply large penalty if parameter bounds are exceeded
            if any(p .< lb) || any(p .> ub)
                return 1e6 + sum((p .- p0_rand).^2)
            end
            return loss_calibration(p, sample_data)
        end
        res = optimize(loss_fn, p0_rand, NelderMead(), Optim.Options(iterations = 50, f_reltol = 1e-4))
        return Optim.minimizer(res)
    end
    
    lb_p = [1, 0.1, 0.6]
    ub_p = [3, 1.0, 0.99]
end

N_sample = 1000
println("Iniciando muestreo de incertidumbre (eta libre) en paralelo con $(nworkers()) workers...")

# SharedArrays to store results natively avoiding pmap communication overhead
UL_mc       = SharedArray{Float64}(N_sample)
UV_mc       = SharedArray{Float64}(N_sample)
eta_mc      = SharedArray{Float64}(N_sample)
pred_T_mc   = SharedArray{Float64}(N_sample, n_data)
pred_BOG_mc = SharedArray{Float64}(N_sample, n_data)
pred_x1_mc  = SharedArray{Float64}(N_sample, n_data)
pred_x2_mc  = SharedArray{Float64}(N_sample, n_data)
pred_y1_mc  = SharedArray{Float64}(N_sample, n_data)
pred_y2_mc  = SharedArray{Float64}(N_sample, n_data)
time_mc     = SharedArray{Float64}(N_sample)

total_time = @elapsed begin
    @sync @distributed for i in 1:N_sample
        t0 = time()
        local_tank = deepcopy(tanque)
        local_init = deepcopy(init_state)

        idx        = rand(1:n_data, n_data)
        sample_data = (Time_exp[idx], T_avg_exp[idx], BOG_exp[idx], local_tank, local_init)

        # Randomize initial guess within bounds
        p0_rand = lb_p .+ rand(3) .* (ub_p .- lb_p)
        p_opt = calibrate_params(sample_data, p0_rand, lb_p, ub_p)
        u_opt = p_opt[1]
        U_V_i = p_opt[2]
        eta_i = p_opt[3]
        
        Time_opt, T_opt, BOG_opt, x_opt, y_opt = simulate_LNG_tank(u_opt, U_V_i, eta_i, local_tank, local_init)
        itp_T   = linear_interpolation(Time_opt, T_opt,   extrapolation_bc = Line())
        itp_BOG = linear_interpolation(Time_opt, BOG_opt, extrapolation_bc = Line())
        itp_x1  = linear_interpolation(Time_opt, x_opt[1, :], extrapolation_bc = Line())
        itp_x2  = linear_interpolation(Time_opt, x_opt[2, :], extrapolation_bc = Line())
        itp_y1  = linear_interpolation(Time_opt, y_opt[1, :], extrapolation_bc = Line())
        itp_y2  = linear_interpolation(Time_opt, y_opt[2, :], extrapolation_bc = Line())
        
        UL_mc[i]  = u_opt
        UV_mc[i]  = U_V_i
        eta_mc[i] = eta_i
        
        pred_T_mc[i, :]   = itp_T.(Time_exp)
        pred_BOG_mc[i, :] = itp_BOG.(Time_exp)
        pred_x1_mc[i, :]  = itp_x1.(Time_exp)
        pred_x2_mc[i, :]  = itp_x2.(Time_exp)
        pred_y1_mc[i, :]  = itp_y1.(Time_exp)
        pred_y2_mc[i, :]  = itp_y2.(Time_exp)
        
        t1 = time()
        time_mc[i] = t1 - t0

        println("Worker $(myid()) completed sample $i in $(round(t1-t0, digits=2))s: U_L = $(round(u_opt, sigdigits=4)), U_V = $(round(U_V_i, sigdigits=4)), eta = $(round(eta_i, sigdigits=4))")
    end
end

println("Muestreo finalizado.")

df_params = DataFrame(u_L = UL_mc, u_V = UV_mc, eta = eta_mc)
CSV.write("paper/LNG/optim_params_bootstrapping.csv", df_params)

T_media   = mean(pred_T_mc, dims=1)[:]
T_IC_inf  = [percentile(pred_T_mc[:, j], 2.5)  for j in 1:n_data]
T_IC_sup  = [percentile(pred_T_mc[:, j], 97.5) for j in 1:n_data]

BOG_media  = mean(pred_BOG_mc, dims=1)[:]
BOG_IC_inf = [percentile(pred_BOG_mc[:, j], 2.5)  for j in 1:n_data]
BOG_IC_sup = [percentile(pred_BOG_mc[:, j], 97.5) for j in 1:n_data]

x1_media   = mean(pred_x1_mc, dims=1)[:]
x1_IC_inf  = [percentile(pred_x1_mc[:, j], 2.5)  for j in 1:n_data]
x1_IC_sup  = [percentile(pred_x1_mc[:, j], 97.5) for j in 1:n_data]

x2_media   = mean(pred_x2_mc, dims=1)[:]
x2_IC_inf  = [percentile(pred_x2_mc[:, j], 2.5)  for j in 1:n_data]
x2_IC_sup  = [percentile(pred_x2_mc[:, j], 97.5) for j in 1:n_data]

y1_media   = mean(pred_y1_mc, dims=1)[:]
y1_IC_inf  = [percentile(pred_y1_mc[:, j], 2.5)  for j in 1:n_data]
y1_IC_sup  = [percentile(pred_y1_mc[:, j], 97.5) for j in 1:n_data]

y2_media   = mean(pred_y2_mc, dims=1)[:]
y2_IC_inf  = [percentile(pred_y2_mc[:, j], 2.5)  for j in 1:n_data]
y2_IC_sup  = [percentile(pred_y2_mc[:, j], 97.5) for j in 1:n_data]

df_preds = DataFrame(
    Time      = Time_exp,
    T_mean    = T_media, T_IC_inf = T_IC_inf, T_IC_sup = T_IC_sup,
    BOG_mean  = BOG_media, BOG_IC_inf = BOG_IC_inf, BOG_IC_sup = BOG_IC_sup,
    x1_mean   = x1_media, x1_IC_inf = x1_IC_inf, x1_IC_sup = x1_IC_sup,
    x2_mean   = x2_media, x2_IC_inf = x2_IC_inf, x2_IC_sup = x2_IC_sup,
    y1_mean   = y1_media, y1_IC_inf = y1_IC_inf, y1_IC_sup = y1_IC_sup,
    y2_mean   = y2_media, y2_IC_inf = y2_IC_inf, y2_IC_sup = y2_IC_sup
)
CSV.write("paper/LNG/predictions_ci_95.csv", df_preds)

println("\n--- Parámetros (Bootstrapping, N = $N_sample) ---")
println("  U_L = $(round(mean(UL_mc), sigdigits=4)) ± $(round(std(UL_mc), sigdigits=3))  (calibrado)")
println("  IC 95 % U_L = [$(round(percentile(UL_mc, 2.5), sigdigits=4)), $(round(percentile(UL_mc, 97.5), sigdigits=4))]")
println("  U_V = $(round(mean(UV_mc), sigdigits=4)) ± $(round(std(UV_mc), sigdigits=3))  (calibrado)")
println("  IC 95 % U_V = [$(round(percentile(UV_mc, 2.5), sigdigits=4)), $(round(percentile(UV_mc, 97.5), sigdigits=4))]")
println("  eta = $(round(mean(eta_mc), sigdigits=4)) ± $(round(std(eta_mc), sigdigits=3))  (calibrado)")
println("  IC 95 % eta = [$(round(percentile(eta_mc, 2.5), sigdigits=4)), $(round(percentile(eta_mc, 97.5), sigdigits=4))]")

println("\n--- Tiempos de ejecución ---")
println("  Tiempo total $(N_sample) muestras: $(round(total_time, digits=2)) segundos ($(round(total_time/60, digits=2)) minutos)")
println("  Tiempo promedio por corrida: $(round(mean(time_mc), digits=2)) segundos")

println("\nDatos guardados.")
