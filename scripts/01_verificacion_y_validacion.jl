"""
01_verificacion_y_validacion.jl

Script de verificación numérica y validación experimental para Cryoevap.jl
con modelo de autoconversión orto-para de hidrógeno líquido (LH2):

1. Independencia de malla 1D (n_z ∈ {50, 100, 200}) y cierre molar global hasta
   el límite físico bifásico (t_final = 7.60e5 s ≈ 8.80 días, previo a V_V → 0
   por expansión térmica en t ≈ 7.78e5 s) sobre el tanque H2_Appel con k_op = 3.2e-6 s⁻¹.
2. Validación cruzada contra literatura con k_op = 0.0:
   - NASA K-Site (Van Dresar et al., 1992)
   - Wolf et al. (2025/2026), Data Set A y Data Set B

Salidas:
- results/tabla_malla_y_conservacion.csv
- results/tabla_validacion_experimental.csv
- figs/fig_validacion_experimental.png
"""

ENV["MPLBACKEND"] = "Agg"

using Cryoevap
using CSV
using DataFrames
using Statistics: mean
using Printf
using PyPlot

# Asegurar directorios de salida
const RESULTS_DIR = joinpath(@__DIR__, "..", "results")
const FIGS_DIR    = joinpath(@__DIR__, "..", "figs")
mkpath(RESULTS_DIR)
mkpath(FIGS_DIR)

# =============================================================================
# Funciones auxiliares
# =============================================================================

"""
Configura e inicializa el tanque H2_Appel para el estudio de independencia de
malla 1D y conservación molar global.
"""
function setup_h2_appel(;
    n_z::Int,
    k_op::Float64 = 3.2e-6,
    x0::Vector{Float64} = [0.99, 0.01],
    LF_0::Float64 = 0.95,
    P_0::Float64 = 882_000.0,
    t_final::Float64 = 1.728e6,
    time_step::Float64 = 3600.0
)
    tanque = init_tank("H2_Appel")
    set_simulation_properties!(
        tanque,
        t_final,
        time_step,
        P_0,
        n_z,
        n_z,
        "trapezoidal",
        LF_0,
        "H2_ortho_para",
        ["PengRobinson", "PengRobinson"],
        true,
        false
    )

    tanque.boundary_roof = "Robin"
    tanque.boundary_bot  = "Robin"

    tanque = set_ortho_para_params!(tanque, k_op)

    tanque.liquid_phase.x .= x0
    tanque.vapour_phase.x .= x0

    return tanque
end

"""
Construye un tanque cilíndrico vertical equivalente en Cryoevap.jl para
validación contra literatura (k_op = 0.0), ajustando el coeficiente global U
de modo que el ingreso térmico total inicial iguale Q_dot_target [W].
"""
function setup_equivalent_tank(;
    name::String,
    V::Float64,
    D::Float64,
    H::Float64,
    P_0::Float64,
    LF_0::Float64,
    Q_dot_target::Float64,
    t_final::Float64,
    time_step::Float64 = 300.0,
    n_z::Int = 100,
    T_air::Float64 = 298.15
)
    A_T   = pi * (D / 2.0)^2
    A_cyl = pi * D * H + 2.0 * A_T

    tanque = Tank(
        name   = name,
        d_i    = D,
        d_o    = D,
        V      = V,
        H      = H,
        A_T    = A_T,
        U_L    = 0.0,
        U_V    = 0.0,
        U_bot  = 0.0,
        U_roof = 0.0,
        LF_0   = LF_0,
        P0     = P_0,
        Q_slab = 0.0,
        T_air  = T_air
    )

    set_simulation_properties!(
        tanque,
        t_final,
        time_step,
        P_0,
        n_z,
        n_z,
        "trapezoidal",
        LF_0,
        "H2_ortho_para",
        ["PengRobinson", "PengRobinson"],
        true,
        false
    )

    tanque.boundary_roof = "Robin"
    tanque.boundary_bot  = "Robin"
    tanque = set_ortho_para_params!(tanque, 0.0)

    T0 = mean(tanque.liquid_phase.T)
    U_eff = Q_dot_target / (A_cyl * (T_air - T0))
    tanque = set_heat_transfer_params!(tanque, U_eff, U_eff, U_eff, U_eff, tanque.eta, 0.0)

    return tanque, A_cyl, U_eff
end

# =============================================================================
# 1. Independencia de malla 1D y cierre molar en horizonte largo (límite bifásico)
# =============================================================================
println("======================================================================")
println("1. Estudio de independencia de malla 1D y conservación molar (8.8 días)")
println("======================================================================")

const MESH_SIZES = [50, 100, 200]
const T_FINAL_MESH = 7.60e5  # ~8.80 días [s] (previo a llenado total V_V -> 0 en ~7.78e5 s)

mesh_raw = Dict{Int, NamedTuple}()

for n_z in MESH_SIZES
    @printf("  Ejecutando H2_Appel con n_z = %d ... ", n_z)
    t_elapsed = @elapsed begin
        tanque = setup_h2_appel(n_z = n_z, t_final = T_FINAL_MESH, time_step = 4000.0)
        solve_tank_dae!(tanque)

        P_series    = tanque.data["P"]
        dB_L_series = tanque.data["dB_L"]
        x_para      = tanque.data["x"][1, :]
        V_V_series  = tanque.data["V_V"]
        N_tot       = tanque.data["rho_L"] .* tanque.data["V_L"] .+ tanque.data["rho_V"] .* V_V_series

        err_molar_max_rel = maximum(abs.(N_tot .- N_tot[1]) ./ N_tot[1])

        dB_L_finitos = filter(isfinite, dB_L_series)

        mesh_raw[n_z] = (
            P_final_Pa        = P_series[end],
            dB_L_final_mol_s  = dB_L_series[end],
            dB_L_media_mol_s  = isempty(dB_L_finitos) ? NaN : mean(dB_L_finitos),
            x_para_final      = x_para[end],
            V_V_final_m3      = V_V_series[end],
            N_tot_0_mol       = N_tot[1],
            err_molar_max_rel = err_molar_max_rel
        )
    end
    @printf("listo (%.2f s) | P_f = %.2f Pa | dB_L_f = %.6e mol/s | x_p_f = %.6f | V_V_f = %.4f m³ | err_N = %.4e\n",
            t_elapsed,
            mesh_raw[n_z].P_final_Pa,
            mesh_raw[n_z].dB_L_final_mol_s,
            mesh_raw[n_z].x_para_final,
            mesh_raw[n_z].V_V_final_m3,
            mesh_raw[n_z].err_molar_max_rel)
end

ref = mesh_raw[200]

df_malla = DataFrame(
    n_z                         = Int[],
    t_final_s                   = Float64[],
    P_final_Pa                  = Float64[],
    dB_L_final_mol_s            = Float64[],
    dB_L_media_mol_s            = Float64[],
    x_para_final                = Float64[],
    V_V_final_m3                = Float64[],
    diff_P_pct                  = Float64[],
    diff_dB_L_final_pct         = Float64[],
    diff_x_para_pct             = Float64[],
    err_molar_max_rel           = Float64[],
    err_molar_max_pct           = Float64[],
    cumple_malla_lt_1pct        = Bool[],
    cumple_conservacion_lt_1pct = Bool[]
)

for n_z in MESH_SIZES
    r = mesh_raw[n_z]
    diff_P    = 100.0 * abs(r.P_final_Pa - ref.P_final_Pa) / abs(ref.P_final_Pa)
    diff_dB_L = 100.0 * abs(r.dB_L_final_mol_s - ref.dB_L_final_mol_s) / abs(ref.dB_L_final_mol_s)
    diff_xp   = 100.0 * abs(r.x_para_final - ref.x_para_final) / abs(ref.x_para_final)
    err_pct   = 100.0 * r.err_molar_max_rel

    cumple_malla = max(diff_P, diff_dB_L, diff_xp) < 1.0
    cumple_cons  = err_pct < 1.0

    push!(df_malla, (
        n_z,
        T_FINAL_MESH,
        r.P_final_Pa,
        r.dB_L_final_mol_s,
        r.dB_L_media_mol_s,
        r.x_para_final,
        r.V_V_final_m3,
        diff_P,
        diff_dB_L,
        diff_xp,
        r.err_molar_max_rel,
        err_pct,
        cumple_malla,
        cumple_cons
    ))
end

malla_csv_path = joinpath(RESULTS_DIR, "tabla_malla_y_conservacion.csv")
CSV.write(malla_csv_path, df_malla)
println("\nTabla guardada en: ", malla_csv_path)
println(df_malla)

# =============================================================================
# 2. Validación cruzada contra literatura (k_op = 0.0)
# =============================================================================
println("\n======================================================================")
println("2. Validación cruzada contra literatura (k_op = 0.0)")
println("======================================================================")

df_val = DataFrame(
    benchmark        = String[],
    caso             = String[],
    V_m3             = Float64[],
    A_ref_m2         = Float64[],
    A_cyl_m2         = Float64[],
    P0_Pa            = Float64[],
    LF_0             = Float64[],
    q_flux_W_m2      = Float64[],
    Q_dot_W          = Float64[],
    t_final_s        = Float64[],
    P_final_sim_Pa   = Float64[],
    dP_dt_sim_Pa_s   = Float64[],
    dP_dt_sim_kPa_h  = Float64[],
    dP_dt_ref_kPa_h  = Union{Float64, Missing}[],
    nota_referencia  = String[]
)

# -----------------------------------------------------------------------------
# 2a. NASA K-Site (Van Dresar et al., 1992)
# -----------------------------------------------------------------------------
# Geometría equivalente: cilindro de área mínima (D = H) con igual volumen V = 4.89 m³
# y U escalado para conservar exactamente Q_dot = q'' * 14.0 m².
const V_KSITE = 4.89
const A_KSITE = 14.0
const D_KSITE = (4.0 * V_KSITE / pi)^(1 / 3)
const H_KSITE = D_KSITE
const P0_KSITE = 103_000.0
const T_FINAL_KSITE = 36_000.0  # 10 h

const KSITE_LFS = [0.29, 0.49, 0.835]
const KSITE_QS  = [0.35, 2.0, 3.5]

ksite_results = Dict{Tuple{Float64, Float64}, Float64}()  # (LF_0, q'') => dP/dt [kPa/h]

println("\n--- 2a. NASA K-Site (Van Dresar et al., 1992) ---")
for LF_0 in KSITE_LFS
    for q_flux in KSITE_QS
        Q_dot = q_flux * A_KSITE
        caso = @sprintf("LF=%.3f_q=%.2f", LF_0, q_flux)
        @printf("  NASA K-Site %s (Q=%.2f W) ... ", caso, Q_dot)

        tanque, A_cyl, _ = setup_equivalent_tank(
            name = "K-Site_" * caso,
            V = V_KSITE,
            D = D_KSITE,
            H = H_KSITE,
            P_0 = P0_KSITE,
            LF_0 = LF_0,
            Q_dot_target = Q_dot,
            t_final = T_FINAL_KSITE,
            time_step = 300.0,
            n_z = 100
        )
        solve_tank_dae!(tanque)

        t_vec = collect(tanque.data["Time"])
        P_vec = tanque.data["P"]
        dP_dt_Pa_s  = (P_vec[end] - P_vec[1]) / (t_vec[end] - t_vec[1])
        dP_dt_kPa_h = dP_dt_Pa_s * 3.6
        ksite_results[(LF_0, q_flux)] = dP_dt_kPa_h

        @printf("P_f = %.1f Pa | dP/dt = %.4f kPa/h\n", P_vec[end], dP_dt_kPa_h)

        push!(df_val, (
            "NASA K-Site",
            caso,
            V_KSITE,
            A_KSITE,
            A_cyl,
            P0_KSITE,
            LF_0,
            q_flux,
            Q_dot,
            T_FINAL_KSITE,
            P_vec[end],
            dP_dt_Pa_s,
            dP_dt_kPa_h,
            missing,
            "Rango exp. Van Dresar (1992): 0.223 - 8.210 kPa/h"
        ))
    end
end

# -----------------------------------------------------------------------------
# 2b. Wolf et al. (2025/2026)
# -----------------------------------------------------------------------------
const V_WOLF    = 56.54
const D_WOLF    = 2.5
const H_WOLF    = 11.52
const Q_WOLF    = 636.5

wolf_cases = [
    (
        caso = "Data Set A",
        LF_0 = 0.575,
        P_0 = 235_400.0,
        P_exp_f = 452_500.0,
        t_final = 50_700.0,
        dP_dt_exp_kPa_h = (452_500.0 - 235_400.0) / 50_700.0 * 3.6,
        dP_dt_neq_kPa_h = 16.82
    ),
    (
        caso = "Data Set B",
        LF_0 = 0.40,
        P_0 = 218_000.0,
        P_exp_f = 383_600.0,
        t_final = 71_100.0,
        dP_dt_exp_kPa_h = (383_600.0 - 218_000.0) / 71_100.0 * 3.6,
        dP_dt_neq_kPa_h = 11.26
    )
]

wolf_trajectories = Dict{String, NamedTuple}()

println("\n--- 2b. Wolf et al. (2025/2026) ---")
for wc in wolf_cases
    @printf("  Wolf %s (LF=%.3f, P0=%.0f Pa, t=%.0f s) ... ", wc.caso, wc.LF_0, wc.P_0, wc.t_final)

    tanque, A_cyl, _ = setup_equivalent_tank(
        name = "Wolf_" * replace(wc.caso, " " => "_"),
        V = V_WOLF,
        D = D_WOLF,
        H = H_WOLF,
        P_0 = wc.P_0,
        LF_0 = wc.LF_0,
        Q_dot_target = Q_WOLF,
        t_final = wc.t_final,
        time_step = 300.0,
        n_z = 100
    )
    solve_tank_dae!(tanque)

    t_vec = collect(tanque.data["Time"])
    P_vec = tanque.data["P"]
    dP_dt_Pa_s  = (P_vec[end] - P_vec[1]) / (t_vec[end] - t_vec[1])
    dP_dt_kPa_h = dP_dt_Pa_s * 3.6
    q_flux_wolf = Q_WOLF / A_cyl

    wolf_trajectories[wc.caso] = (
        t_h = t_vec ./ 3600.0,
        P_kPa = P_vec ./ 1000.0,
        P0_kPa = wc.P_0 / 1000.0,
        P_exp_f_kPa = wc.P_exp_f / 1000.0,
        t_f_h = wc.t_final / 3600.0,
        dP_dt_sim_kPa_h = dP_dt_kPa_h,
        dP_dt_exp_kPa_h = wc.dP_dt_exp_kPa_h,
        dP_dt_neq_kPa_h = wc.dP_dt_neq_kPa_h
    )

    @printf("P_f = %.1f Pa (exp: %.1f Pa) | dP/dt = %.2f kPa/h (exp: %.2f, NEQ: %.2f kPa/h)\n",
            P_vec[end], wc.P_exp_f, dP_dt_kPa_h, wc.dP_dt_exp_kPa_h, wc.dP_dt_neq_kPa_h)

    push!(df_val, (
        "Wolf et al. (2025/2026)",
        wc.caso,
        V_WOLF,
        A_cyl,
        A_cyl,
        wc.P_0,
        wc.LF_0,
        q_flux_wolf,
        Q_WOLF,
        wc.t_final,
        P_vec[end],
        dP_dt_Pa_s,
        dP_dt_kPa_h,
        wc.dP_dt_exp_kPa_h,
        @sprintf("Exp: P_f=%.1f kPa (%.2f kPa/h); NEQ lit.: %.2f kPa/h",
                 wc.P_exp_f / 1000.0, wc.dP_dt_exp_kPa_h, wc.dP_dt_neq_kPa_h)
    ))
end

val_csv_path = joinpath(RESULTS_DIR, "tabla_validacion_experimental.csv")
CSV.write(val_csv_path, df_val)
println("\nTabla guardada en: ", val_csv_path)
println(df_val[:, [:benchmark, :caso, :LF_0, :q_flux_W_m2, :dP_dt_sim_kPa_h, :dP_dt_ref_kPa_h]])

# =============================================================================
# 3. Figura de validación experimental (PyPlot / Plots_module.jl)
# =============================================================================
fig, axes = PyPlot.subplots(1, 2, figsize = (12.5, 5.2), dpi = 300)

# Panel A: NASA K-Site — Tasa de autopresurización vs flujo térmico
ax1 = axes[1]
colors_lf = ["#1f77b4", "#ff7f0e", "#2ca02c"]
markers_lf = ["o", "s", "^"]

ax1.axhspan(0.223, 8.210, color = "#d9d9d9", alpha = 0.45,
            label = "Rango experimental NASA K-Site (0,223–8,210 kPa/h)")

for (idx, LF_0) in enumerate(KSITE_LFS)
    rates = [ksite_results[(LF_0, q)] for q in KSITE_QS]
    ax1.plot(
        KSITE_QS, rates,
        marker = markers_lf[idx], linewidth = 2.2, markersize = 7,
        color = colors_lf[idx],
        label = @sprintf("Simulación Cryoevap (LF₀ = %.1f %%)", 100 * LF_0)
    )
end

ax1.set_title("A) NASA K-Site (Van Dresar et al., 1992)", fontsize = 11, fontweight = "bold")
ax1.set_xlabel("Flujo de calor superficial q'' (W/m²)", fontsize = 10)
ax1.set_ylabel("Tasa de autopresurización dP/dt (kPa/h)", fontsize = 10)
ax1.grid(true, linestyle = "--", alpha = 0.4)
ax1.legend(loc = "upper left", fontsize = 8.5, frameon = true)

# Panel B: Wolf et al. (2025/2026) — Evolución de presión P(t)
ax2 = axes[2]
wolf_colors = Dict("Data Set A" => "#1f77b4", "Data Set B" => "#d62728")

for caso in ["Data Set A", "Data Set B"]
    tr = wolf_trajectories[caso]
    c = wolf_colors[caso]
    ax2.plot(
        tr.t_h, tr.P_kPa,
        linewidth = 2.4, color = c,
        label = @sprintf("Simulación %s (dP/dt = %.2f kPa/h)", caso, tr.dP_dt_sim_kPa_h)
    )
    ax2.plot(
        [0.0, tr.t_f_h], [tr.P0_kPa, tr.P_exp_f_kPa],
        linestyle = "--", marker = "o", markersize = 6, linewidth = 1.6, color = c, alpha = 0.85,
        label = @sprintf("Experimental %s (dP/dt = %.2f kPa/h)", caso, tr.dP_dt_exp_kPa_h)
    )
end

ax2.set_title("B) Wolf et al. (2025/2026) — Evolución de presión", fontsize = 11, fontweight = "bold")
ax2.set_xlabel("Tiempo t (h)", fontsize = 10)
ax2.set_ylabel("Presión P (kPa)", fontsize = 10)
ax2.grid(true, linestyle = "--", alpha = 0.4)
ax2.legend(loc = "upper left", fontsize = 8.5, frameon = true)

PyPlot.tight_layout()
fig_path = joinpath(FIGS_DIR, "fig_validacion_experimental.png")
PyPlot.savefig(fig_path, dpi = 300, bbox_inches = "tight")
PyPlot.close(fig)
println("\nFigura guardada en: ", fig_path)
println("Verificación y validación completadas.")
