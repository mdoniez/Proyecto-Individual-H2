using Test
using Cryoevap
using Statistics: mean

# -----------------------------------------------------------------------------
# Equilibrium correlation for ortho-para hydrogen (Meagher 2009 / Jiao et al. 2024)
# Range of validity: 15 K to 280 K
# -----------------------------------------------------------------------------
function x_para_eq(T)
    return 0.1 / (exp(-175.0 / T) + 0.1) - 7.06e-9 * T^3 + 3.42e-6 * T^2 - 6.2e-5 * T - 0.00227
end

function x_ortho_eq(T)
    return 1.0 - x_para_eq(T)
end

# -----------------------------------------------------------------------------
# Helper function to configure and initialize an H2 tank
# -----------------------------------------------------------------------------
function setup_h2_tank(;
    cryogen::String = "H2_ortho_para",
    k_op::Float64 = 0.0,
    x0 = nothing,
    t_final::Float64 = 3600.0,
    time_step::Float64 = 60.0,
    n_L::Int = 50,
    n_V::Int = 50,
    adiabatic::Bool = false
)
    tanque = init_tank("H2_Appel")
    set_simulation_properties!(
        tanque,
        t_final,
        time_step,
        882000.0,
        n_L,
        n_V,
        "trapezoidal",
        0.95,
        cryogen,
        ["PengRobinson", "PengRobinson"],
        true,
        false
    )

    tanque.boundary_roof = "Robin"
    tanque.boundary_bot  = "Robin"

    if adiabatic
        tanque = set_heat_transfer_params!(tanque, 0.0, 0.0, 0.0, 0.0, tanque.eta, 0.0)
    end

    # Set reaction kinetic constant if property exists in Tank
    if hasproperty(tanque, :k_op)
        tanque.k_op = k_op
    end

    # Override initial composition if provided
    if x0 !== nothing
        tanque.liquid_phase.x .= x0
        tanque.vapour_phase.x .= x0
    end

    return tanque
end

# =============================================================================
# Test Suite: Ortho-Para Hydrogen Autoconversion
# =============================================================================

@testset "Ortho-Para Hydrogen Verification Suite" begin

    @testset "1. Regresion / Limite de consistencia (k_op == 0.0)" begin
        # Simulate pure Hydrogen vs binary H2_ortho_para with zero kinetics
        t_pure = setup_h2_tank(cryogen = "Hydrogen", t_final = 3600.0, time_step = 60.0)
        solve_tank_dae!(t_pure)

        t_op = setup_h2_tank(cryogen = "H2_ortho_para", k_op = 0.0, t_final = 3600.0, time_step = 60.0)
        solve_tank_dae!(t_op)

        # State trajectories must match with rtol < 1e-8
        @test isapprox(t_op.data["P"], t_pure.data["P"]; rtol = 1e-8)
        @test isapprox(t_op.data["V_L"], t_pure.data["V_L"]; rtol = 1e-8)
        @test isapprox(t_op.data["rho_L"], t_pure.data["rho_L"]; rtol = 1e-8)
        # dB_L is recovered from the DFBDF interpolant derivative du[5] under reltol=1e-6, abstol=1e-6
        @test isapprox(t_op.data["dB_L"], t_pure.data["dB_L"]; rtol = 1e-5)

        # Composition must remain constant over time
        @test all(isapprox.(t_op.data["x"][1, :], t_op.data["x"][1, 1]; atol = 1e-10))
        @test all(isapprox.(t_op.data["x"][2, :], t_op.data["x"][2, 1]; atol = 1e-10))
    end

    @testset "2. Conservacion molar y cierre de fracciones (k_op = 1e-5)" begin
        t_op = setup_h2_tank(cryogen = "H2_ortho_para", k_op = 1e-5, t_final = 3600.0, time_step = 60.0)
        solve_tank_dae!(t_op)

        # Total molar balance in closed tank: N_tot(t) = rho_L(t)*V_L(t) + rho_V(t)*V_V(t)
        N_tot = t_op.data["rho_L"] .* t_op.data["V_L"] .+ t_op.data["rho_V"] .* t_op.data["V_V"]
        rel_err_N = maximum(abs.(N_tot .- N_tot[1]) ./ N_tot[1])
        @test rel_err_N < 1e-4

        # Closure of mole fractions: sum(x) == 1 and sum(y) == 1
        sum_x = t_op.data["x"][1, :] .+ t_op.data["x"][2, :]
        sum_y = t_op.data["y"][1, :] .+ t_op.data["y"][2, :]
        @test all(isapprox.(sum_x, 1.0; atol = 1e-8))
        @test all(isapprox.(sum_y, 1.0; atol = 1e-8))
    end

    @testset "3. Direccion cinetica y equilibrio" begin
        # Subcase 3a: Kinetic conversion towards equilibrium from normal-H2 (x0 = [0.75, 0.25])
        t_sub3a = setup_h2_tank(
            cryogen = "H2_ortho_para",
            k_op = 1e-4,
            x0 = [0.75, 0.25],
            t_final = 3600.0,
            time_step = 60.0
        )
        solve_tank_dae!(t_sub3a)

        x_para = t_sub3a.data["x"][1, :]
        # Monotonically increasing para fraction
        @test all(diff(x_para) .>= -1e-12)
        @test x_para[end] > x_para[1]

        # Must not exceed thermodynamic equilibrium
        T_L_avg = vec(mean(t_sub3a.data["T_L"], dims = 1))
        x_para_eq_series = x_para_eq.(T_L_avg)
        @test all(x_para .<= x_para_eq_series .+ 1e-6)

        # Subcase 3b: Starting at equilibrium composition with adiabatic tank
        # Initialize an initial tank to inspect initial liquid temperature T0
        t_init = setup_h2_tank(cryogen = "H2_ortho_para", adiabatic = true)
        T0 = mean(t_init.liquid_phase.T)
        xp0 = x_para_eq(T0)
        x_eq = [xp0, 1.0 - xp0]

        # Run with kinetics k_op = 1e-4 vs reference with k_op = 0.0
        t_eq_rxn = setup_h2_tank(
            cryogen = "H2_ortho_para",
            k_op = 1e-4,
            x0 = x_eq,
            t_final = 3600.0,
            time_step = 60.0,
            adiabatic = true
        )
        solve_tank_dae!(t_eq_rxn)

        t_eq_ref = setup_h2_tank(
            cryogen = "H2_ortho_para",
            k_op = 0.0,
            x0 = x_eq,
            t_final = 3600.0,
            time_step = 60.0,
            adiabatic = true
        )
        solve_tank_dae!(t_eq_ref)

        # When starting at equilibrium in an adiabatic tank, no spurious pressure or composition generation
        @test isapprox(t_eq_rxn.data["P"], t_eq_ref.data["P"]; rtol = 1e-8)
        @test isapprox(t_eq_rxn.data["x"], t_eq_ref.data["x"]; atol = 1e-8)
    end

    @testset "4. Efecto termodinamico en autopresurizacion (r_conv > 0 y r_conv < 0)" begin
        # General test: check pressure and temperature response against equilibrium direction
        for (x0_sample, k_op_val) in (([0.75, 0.25], 1e-4), ([0.99, 0.01], 1e-5))
            t_norxn = setup_h2_tank(
                cryogen = "H2_ortho_para",
                k_op = 0.0,
                x0 = x0_sample,
                t_final = 3600.0,
                time_step = 60.0
            )
            solve_tank_dae!(t_norxn)

            t_rxn = setup_h2_tank(
                cryogen = "H2_ortho_para",
                k_op = k_op_val,
                x0 = x0_sample,
                t_final = 3600.0,
                time_step = 60.0
            )
            solve_tank_dae!(t_rxn)

            T0 = mean(t_norxn.data["T_L"][:, 1])
            r_dir = x0_sample[2] - x_ortho_eq(T0)

            if r_dir > 0
                # Exothermic (ortho -> para): pressure and liquid temperature must increase
                @test t_rxn.data["P"][end] > t_norxn.data["P"][end]
                @test mean(t_rxn.data["T_L"][:, end]) > mean(t_norxn.data["T_L"][:, end])
            else
                # Endothermic (para -> ortho): pressure and liquid temperature must decrease
                @test t_rxn.data["P"][end] < t_norxn.data["P"][end]
                @test mean(t_rxn.data["T_L"][:, end]) < mean(t_norxn.data["T_L"][:, end])
            end
        end
    end

    @testset "5. Compatibilidad con ForwardDiff" begin
        t_fd = setup_h2_tank(
            cryogen = "H2_ortho_para",
            k_op = 3.2e-6,
            t_final = 1800.0,
            time_step = 60.0
        )
        solve_tank_dae!(t_fd)

        # Sensitivity of pressure with respect to k_op (verifies Dual type promotion, no MethodError)
        sens = sensitivity_variable(t_fd, "P", "k_op")

        @test !isempty(sens.dvar)
        @test all(isfinite.(sens.dvar))
        @test isfinite(sens.mean)
        @test any(!iszero, sens.dvar)
    end

end
