using Dates
t0 = time()
using Cryoevap
println("import Cryoevap elapsed: $(round(time() - t0, digits=3)) s")

for i in 1:1000

    println("----- Simulation $i -----")


    # Initialize a tank
    t0 = time()
    tanque = init_tank("RFCC");
    println("init_tank elapsed: $(round(time() - t0, digits=3)) s")


    # General conditions
    P_0       = 3*101325.0 # Pa
    V         = tanque.V
    LF        = 0.8
    t_final   = 3600.0*24*7  # in seconds
    time_step = 3600.0

    # Mesh
    n_l = 50 # number of nodes in the liquid phase
    n_v = 50 # number of nodes in the vapor phase
    algorithm = "trapezoidal" # integration algorithm: "trapezoidal" or "spline"

    # Cryogenic fluid
    Cryogen = "LAES"

    # Thermodynamic properties
    EOS = ["PengRobinson", "PengRobinson"] # Liquid and vapour EOS
    const_thermophysical = true # use constant thermophysical properties

    # Close tank
    open_tank = false

    # Set the simulation properties
    t0 = time()
    set_simulation_properties!(tanque, t_final, time_step, P_0, n_l, n_v, algorithm, LF, Cryogen, EOS, const_thermophysical, open_tank);
    println("set_simulation_properties! elapsed: $(round(time() - t0, digits=3)) s")

    # Thermophysical properties
    U_L     = 0.0220
    U_V     = 0.0220
    U_bot   = U_L
    U_roof  = U_V
    eta     = 0.9
    Q_slab  = 0.0

    t0 = time()
    set_heat_transfer_params!(tanque, U_L, U_V, U_bot, U_roof, eta, Q_slab);
    println("set_heat_transfer_params! elapsed: $(round(time() - t0, digits=3)) s")

    tanque.boundary_roof = "Neumann";
    tanque.boundary_bot  = "Neumann";

    # Define the DAE system
    tanque.liquid_dae = liquid_model_1D;
    tanque.vapour_dae = vapour_model_1D;
    tanque.dae_system = dae_nonisobaric;

    # Solve the DAE system
    t0 = time()
    solve_tank_dae!(tanque)
    println("solve_tank_dae! elapsed: $(round(time() - t0, digits=3)) s")

    # Eliminate the tanque variable
    tanque = nothing

    # # # Plot results
    # t0 = time()
    # plot_mix(tanque);
    # plot_TV(tanque, "d"); # available time options: "s", "h" and "d"
    # plot_TL(tanque, "d"); # available time options: "s", "h" and "d"
    # println("plot_mix elapsed: $(round(time() - t0, digits=3)) s")
end
