using Pkg
Pkg.activate(".")
using Cryoevap

# Create docs/assets if it doesn't exist
isdir("docs/assets") || mkdir("docs/assets")

println("Running Case 1: Pure Fluid, Isobaric...")
tank1 = init_tank("RFCC")
set_simulation_properties!(tank1, 3600.0, 10.0, 101325.0, 100, 10, "trapezoidal", 0.9, "Nitrogen", ["PengRobinson", "PengRobinson"], true, true)
tank1 = set_heat_transfer_params!(tank1, 0.022, 0.018, 0.022, 0.018, 0.9, 0.0)
tank1.boundary_roof = "Neumann"
tank1.boundary_bot = "Neumann"
solve_tank_dae!(tank1; autodiff = false)

fig_TL = plot_TL(tank1)
fig_TL.savefig("docs/assets/case1_TL.png")
fig_BOG = plot_BOG(tank1)
fig_BOG.savefig("docs/assets/case1_BOG.png")

println("Running Case 2: Mixture, Non-Isobaric...")
tank2 = init_tank("Kang")
set_simulation_properties!(tank2, 86400.0, 60.0, 110000.0, 500, 50, "trapezoidal", 0.9, "MJ1", ["PengRobinson", "PengRobinson"], true, false)
tank2 = set_heat_transfer_params!(tank2, 0.015, 0.010, 0.015, 0.010, 0.9, 0.0)
tank2.boundary_roof = "Dirichlet"
tank2.boundary_bot = "Neumann"
solve_tank_dae!(tank2; autodiff = false)

fig_P = plot_P(tank2)
fig_P.savefig("docs/assets/case2_P.png")
fig_mix = plot_mix(tank2)
fig_mix.savefig("docs/assets/case2_mix.png")

println("Plots generated successfully in docs/assets/")
