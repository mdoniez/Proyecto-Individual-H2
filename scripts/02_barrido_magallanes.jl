"""
02_barrido_magallanes.jl

Barrido paramétrico, análisis de holding time, sensibilidad exacta con ForwardDiff
y generación de figuras finales para el caso de exportación marítima de LH2 desde
Magallanes (24 días = 2.0736e6 s) usando la malla óptima verificada (n_z = 100).

Salidas:
- results/tabla_resultados_magallanes.csv
- results/sensibilidad_forwarddiff.csv
- figs/fig1_principal_holding_time.png
- figs/fig2_evolucion_composicion_y_T.png
- figs/fig3_sensibilidad_llenado_U.png
"""

ENV["MPLBACKEND"] = "Agg"

using Cryoevap
using CSV
using DataFrames
using Statistics: mean
using Printf
using PyPlot

# Directorios de salida
const RESULTS_DIR = joinpath(@__DIR__, "..", "results")
const FIGS_DIR    = joinpath(@__DIR__, "..", "figs")
mkpath(RESULTS_DIR)
mkpath(FIGS_DIR)

# Constantes físicas y operativas
const M_H2           = 0.00201588   # Masa molar H2 [kg/mol]
const P0_NOMINAL     = 101_325.0    # Presión inicial [Pa]
const T_FINAL_24D    = 2.0736e6     # 24 días [s] (Magallanes -> Yokohama/Busan)
const T_ROTTERDAM_D  = 18.5         # Travesía Magallanes -> Rotterdam [días]
const T_YOKOHAMA_D   = 24.0         # Travesía Magallanes -> Yokohama/Busan [días]
const TIME_STEP_SAVE = 3600.0       # Paso de guardado [s] (1 h)
const N_Z_OPT        = 100          # Malla óptima verificada en 01_verificacion_y_validacion.jl

# Geometrías de tanques
const V_COMERCIAL    = 40_000.0     # Volumen tanque comercial [m³]
const D_COMERCIAL    = 32.0         # Diámetro equivalente [m]
const H_COMERCIAL    = 49.74        # Altura equivalente [m]

const V_TIPOC        = 1250.0       # Volumen referencia Tipo C (Suiso Frontier) [m³]
const D_TIPOC        = 9.27         # Diámetro equivalente (L/D = 2) [m]
const H_TIPOC        = 18.54        # Altura equivalente [m]

"""
Correlación de equilibrio de fracción molar de para-H2 (Meagher 2009 / Jiao et al. 2024).
"""
function x_para_eq_corr(T::Float64)
    return 0.1 / (exp(-175.0 / T) + 0.1) - 7.06e-9 * T^3 + 3.42e-6 * T^2 - 6.2e-5 * T - 0.00227
end

# =============================================================================
# 1. Función auxiliar de Holding Time (t_hold)
# =============================================================================

"""
    calcular_holding_time(tank::Tank, P_mawp::Float64)

Calcula mediante interpolación lineal el instante exacto en que `tank.data["P"]`
alcanza `P_mawp` [Pa]. Si la presión no alcanza `P_mawp` dentro del horizonte de
simulación, reporta `alcanza_mawp = false` y `t_hold_str = "> t_final d"`.

Retorna un `NamedTuple` con:
- `alcanza_mawp::Bool`
- `t_hold_s::Float64` (`NaN` si no alcanza `P_mawp`)
- `t_hold_h::Float64` (`NaN` si no alcanza `P_mawp`)
- `t_hold_d::Float64` (`NaN` si no alcanza `P_mawp`)
- `t_hold_str::String`
- `delta_P_Pa::Float64`
- `delta_P_kPa::Float64`
- `dP_dt_kPa_dia::Float64`
- `B_L_acum_mol::Float64`
- `B_L_acum_kg::Float64`
"""
function calcular_holding_time(tank::Tank, P_mawp::Float64)
    t_vec = collect(tank.data["Time"])
    P_vec = tank.data["P"]
    B_L   = tank.data["B_L"]

    t_span_d      = (t_vec[end] - t_vec[1]) / 86400.0
    delta_P_Pa    = P_vec[end] - P_vec[1]
    delta_P_kPa   = delta_P_Pa / 1000.0
    dP_dt_kPa_dia = delta_P_kPa / t_span_d
    B_L_acum_mol  = B_L[end] - B_L[1]
    B_L_acum_kg   = B_L_acum_mol * M_H2

    idx = findfirst(>=(P_mawp), P_vec)
    if idx === nothing
        return (
            alcanza_mawp  = false,
            t_hold_s      = NaN,
            t_hold_h      = NaN,
            t_hold_d      = NaN,
            t_hold_str    = @sprintf("> %.2f d", t_vec[end] / 86400.0),
            delta_P_Pa    = delta_P_Pa,
            delta_P_kPa   = delta_P_kPa,
            dP_dt_kPa_dia = dP_dt_kPa_dia,
            B_L_acum_mol  = B_L_acum_mol,
            B_L_acum_kg   = B_L_acum_kg
        )
    elseif idx == 1
        t_hold_s = t_vec[1]
    else
        P1, P2 = P_vec[idx - 1], P_vec[idx]
        t1, t2 = t_vec[idx - 1], t_vec[idx]
        frac   = (P_mawp - P1) / (P2 - P1)
        t_hold_s = t1 + frac * (t2 - t1)
    end

    t_hold_h = t_hold_s / 3600.0
    t_hold_d = t_hold_s / 86400.0

    return (
        alcanza_mawp  = true,
        t_hold_s      = t_hold_s,
        t_hold_h      = t_hold_h,
        t_hold_d      = t_hold_d,
        t_hold_str    = @sprintf("%.2f d (%.1f h)", t_hold_d, t_hold_h),
        delta_P_Pa    = delta_P_Pa,
        delta_P_kPa   = delta_P_kPa,
        dP_dt_kPa_dia = dP_dt_kPa_dia,
        B_L_acum_mol  = B_L_acum_mol,
        B_L_acum_kg   = B_L_acum_kg
    )
end

# =============================================================================
# Constructor y caché de simulaciones
# =============================================================================

"""
Envoltorio seguro de `dae_nonisobaric` que devuelve `NaN` en el residuo si el
integrador prueba un estado fuera de dominio (`P <= 0`, `V_L <= 0` o `V_V <= 0`),
evitando `DomainError` en `antoine` y preservando compatibilidad con `ForwardDiff.Dual`.
"""
function dae_nonisobaric_guarded(residual, du, u, p, t)
    if u[6] <= zero(u[6]) || u[1] <= zero(u[1]) || u[2] <= zero(u[2])
        fill!(residual, convert(eltype(residual), NaN))
        return nothing
    end
    return dae_nonisobaric(residual, du, u, p, t)
end

"""
Configura e inicializa un tanque cilíndrico vertical de LH2 para la ruta Magallanes.
"""
function build_magallanes_tank(;
    name::String,
    V::Float64,
    D::Float64,
    H::Float64,
    P_0::Float64 = P0_NOMINAL,
    LF_0::Float64 = 0.95,
    U::Float64 = 0.010,
    T_air::Float64 = 298.15,
    k_op::Float64 = 3.2e-6,
    x_p0::Float64 = 0.99,
    t_final::Float64 = T_FINAL_24D,
    time_step::Float64 = TIME_STEP_SAVE,
    n_z::Int = N_Z_OPT
)
    A_T = pi * (D / 2.0)^2

    tanque = Tank(
        name   = name,
        d_i    = D,
        d_o    = D,
        V      = V,
        H      = H,
        A_T    = A_T,
        U_L    = U,
        U_V    = U,
        U_bot  = U,
        U_roof = U,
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
    tanque.dae_system    = dae_nonisobaric_guarded
    tanque = set_ortho_para_params!(tanque, k_op)

    x0 = [x_p0, 1.0 - x_p0]
    tanque.liquid_phase.x .= x0
    tanque.vapour_phase.x .= x0

    return tanque
end

"""
Reconstruye `tank.data` directamente desde `tank.sol` únicamente sobre el
intervalo válido `0.0:tank.time_step:tank.sol.t[end]` cuando `save_results!`
falló por extrapolación posterior a un aborto por llenado total (`V_V -> 0`).
"""
function extract_valid_data_from_sol!(tank::Tank)
    t_max    = tank.sol.t[end]
    t_export = collect(0.0:tank.time_step:t_max)
    if isempty(t_export)
        t_export = [0.0]
    end
    sol_mat      = tank.sol(t_export)
    n_L          = tank.mesh_L.n_z
    n_V          = tank.mesh_V.n_z
    n_components = length(tank.liquid_phase.comp_ids)

    tank.data = Dict(
        "Time"  => t_export,
        "V_L"   => sol_mat[1, :],
        "V_V"   => sol_mat[2, :],
        "rho_L" => sol_mat[3, :],
        "rho_V" => sol_mat[4, :],
        "B_L"   => sol_mat[5, :],
        "P"     => sol_mat[6, :],
        "B"     => zeros(length(t_export)),
        "x"     => sol_mat[7 : 6 + n_components, :],
        "y"     => sol_mat[7 + n_components : 6 + 2 * n_components, :],
        "T_L"   => sol_mat[7 + 2 * n_components : 6 + 2 * n_components + n_L, :],
        "T_V"   => sol_mat[7 + 2 * n_components + n_L : 6 + 2 * n_components + n_L + n_V, :],
        "z_L"   => tank.mesh_L.z_grid .* sol_mat[1, :]' ./ tank.A_T,
        "z_V"   => tank.mesh_V.z_grid .* sol_mat[2, :]' ./ tank.A_T,
        "BOG"   => zeros(length(t_export)),
        "dB_L"  => zeros(length(t_export))
    )
    return nothing
end

"""
Trunca `tank.data` al dominio físicamente válido (`t <= tank.sol.t[end]`,
`P > 0`, `V_V > 0`) para evitar extrapolación polinómica si el tanque alcanza
llenado total (`V_V -> 0`) antes de `t_final`.
"""
function truncate_to_valid!(tank::Tank)
    t_vec   = collect(tank.data["Time"])
    P_vec   = tank.data["P"]
    V_V_vec = tank.data["V_V"]
    t_max   = tank.sol.t[end]

    # Detener antes del colapso de cámara de vapor (V_V < 0.2% de V) para evitar
    # el artefacto de extrapolación/singularidad 1/L_dry² en el último paso.
    V_V_min = 0.002 * tank.V
    idx_first_bad = findfirst(i -> t_vec[i] > t_max + 1e-6 || P_vec[i] <= 0.0 || V_V_vec[i] <= V_V_min, eachindex(t_vec))
    idx_end = idx_first_bad === nothing ? length(t_vec) : max(1, idx_first_bad - 1)
    idx_valid = collect(1:idx_end)

    if length(idx_valid) < length(t_vec)
        new_data = Dict{String, Any}()
        for (k, v) in tank.data
            if v isa AbstractMatrix
                new_data[k] = v[:, idx_valid]
            elseif v isa AbstractVector
                new_data[k] = collect(v)[idx_valid]
            else
                new_data[k] = v
            end
        end
        tank.data = new_data
    end

    t_valido_d = tank.data["Time"][end] / 86400.0
    completo   = (t_valido_d >= tank.time_simulation / 86400.0 - 0.1)
    return (completo = completo, t_valido_d = t_valido_d)
end

const SIM_CACHE = Dict{Tuple{String, Float64, Float64, Float64, Float64, Float64}, Tuple{Tank, Bool, Float64}}()

"""
Obtiene o ejecuta una simulación de tanque desde la caché para evitar duplicar
corridas idénticas entre barridos y figuras.
"""
function run_or_get_sim(;
    tipo_tanque::String,
    LF_0::Float64,
    U::Float64,
    T_air::Float64,
    k_op::Float64,
    x_p0::Float64
)
    x_key = k_op == 0.0 ? 0.99 : x_p0
    key = (tipo_tanque, LF_0, U, T_air, k_op, x_key)
    if haskey(SIM_CACHE, key)
        return SIM_CACHE[key]
    end

    V, D, H = tipo_tanque == "Comercial_40000m3" ?
        (V_COMERCIAL, D_COMERCIAL, H_COMERCIAL) :
        (V_TIPOC, D_TIPOC, H_TIPOC)

    @printf("  Simulando %-17s | LF0=%.2f | U=%.4f | Tair=%.2f K | k_op=%.1e | xp0=%.3f ... ",
            tipo_tanque, LF_0, U, T_air, k_op, x_p0)
    dt_cpu = @elapsed begin
        tanque = build_magallanes_tank(
            name  = @sprintf("%s_LF%.2f_U%.4f_T%.1f_k%.1e_xp%.3f", tipo_tanque, LF_0, U, T_air, k_op, x_p0),
            V     = V,
            D     = D,
            H     = H,
            LF_0  = LF_0,
            U     = U,
            T_air = T_air,
            k_op  = k_op,
            x_p0  = x_p0
        )
        try
            solve_tank_dae!(tanque; autodiff = true)
        catch e
            if tanque.sol !== nothing && !isempty(tanque.sol.t)
                extract_valid_data_from_sol!(tanque)
            else
                rethrow(e)
            end
        end
        info = truncate_to_valid!(tanque)
        SIM_CACHE[key] = (tanque, info.completo, info.t_valido_d)
    end
    t_res, completo, t_val_d = SIM_CACHE[key]
    estado_txt = completo ? "OK (24.0 d)" : @sprintf("V_V->0 en %.2f d", t_val_d)
    @printf("listo (%.1f s) | %s | Pf=%.2f kPa | xpf=%.5f\n",
            dt_cpu, estado_txt, t_res.data["P"][end] / 1000.0, t_res.data["x"][1, end])
    flush(stdout)
    return SIM_CACHE[key]
end

# =============================================================================
# 2. Matriz paramétrica — Ruta Magallanes (24 días)
# =============================================================================
println("=========================================================================")
println("1. Ejecutando matriz paramétrica — Ruta Magallanes (24 días, n_z = 100)")
println("=========================================================================")

# Definir todos los escenarios a evaluar y tabular
scenarios = NamedTuple[]

# 2A. Efecto cinético y de pureza inicial (Comercial 40 000 m³, LF0=0.95, U=0.010, Tair=298.15 K)
for k_op in [0.0, 3.2e-6, 1.0e-5]
    for x_p0 in [0.95, 0.98, 0.99, 0.995]
        push!(scenarios, (
            grupo       = "Barrido_Cinetica_Pureza",
            tipo_tanque = "Comercial_40000m3",
            V_m3        = V_COMERCIAL,
            LF_0        = 0.95,
            U_W_m2K     = 0.010,
            T_air_K     = 298.15,
            k_op_s_1    = k_op,
            x_p0        = x_p0,
            mawp_ref_Pa = 150_000.0
        ))
    end
end

# 2B. Efecto de llenado LF0 ∈ {0.90, 0.95, 0.98} (xp0=0.99, U=0.010, Tair=298.15 K)
for LF_0 in [0.90, 0.95, 0.98]
    for k_op in [0.0, 3.2e-6]
        push!(scenarios, (
            grupo       = "Barrido_Llenado",
            tipo_tanque = "Comercial_40000m3",
            V_m3        = V_COMERCIAL,
            LF_0        = LF_0,
            U_W_m2K     = 0.010,
            T_air_K     = 298.15,
            k_op_s_1    = k_op,
            x_p0        = 0.99,
            mawp_ref_Pa = 150_000.0
        ))
    end
end

# 2C. Efecto de aislación U ∈ {0.0043, 0.010, 0.0189} (xp0=0.99, LF0=0.95, Tair=298.15 K)
for U in [0.0043, 0.010, 0.0189]
    for k_op in [0.0, 3.2e-6]
        push!(scenarios, (
            grupo       = "Barrido_Aislacion",
            tipo_tanque = "Comercial_40000m3",
            V_m3        = V_COMERCIAL,
            LF_0        = 0.95,
            U_W_m2K     = U,
            T_air_K     = 298.15,
            k_op_s_1    = k_op,
            x_p0        = 0.99,
            mawp_ref_Pa = 150_000.0
        ))
    end
end

# 2D. Contraste térmico ambiental: Magallanes (279.7 K) vs Media (298.15 K) vs Límite IGC (318.15 K)
for T_air in [279.7, 298.15, 318.15]
    for k_op in [0.0, 3.2e-6]
        push!(scenarios, (
            grupo       = "Contraste_Termico",
            tipo_tanque = "Comercial_40000m3",
            V_m3        = V_COMERCIAL,
            LF_0        = 0.95,
            U_W_m2K     = 0.010,
            T_air_K     = T_air,
            k_op_s_1    = k_op,
            x_p0        = 0.99,
            mawp_ref_Pa = 150_000.0
        ))
    end
end

# 2E. Comparación con tanque presurizado Tipo C (Suiso Frontier: V=1250 m³, MAWP=501 325 Pa)
for (k_op, x_p0) in [(0.0, 0.99), (3.2e-6, 0.99), (3.2e-6, 0.95)]
    push!(scenarios, (
        grupo       = "Comparacion_TipoC",
        tipo_tanque = "TipoC_1250m3",
        V_m3        = V_TIPOC,
        LF_0        = 0.95,
        U_W_m2K     = 0.010,
        T_air_K     = 298.15,
        k_op_s_1    = k_op,
        x_p0        = x_p0,
        mawp_ref_Pa = 501_325.0
    ))
end

# Ejecutar todas las simulaciones y construir DataFrame
df_res = DataFrame(
    grupo                    = String[],
    tipo_tanque              = String[],
    V_m3                     = Float64[],
    LF_0                     = Float64[],
    U_W_m2K                  = Float64[],
    T_air_K                  = Float64[],
    k_op_s_1                 = Float64[],
    x_p0                     = Float64[],
    t_valido_d               = Float64[],
    estado_sim               = String[],
    P_final_kPa              = Float64[],
    delta_P_kPa              = Float64[],
    dP_dt_kPa_dia            = Float64[],
    x_para_final             = Float64[],
    T_L_media_final_K        = Float64[],
    B_L_acum_mol             = Float64[],
    B_L_acum_kg              = Float64[],
    t_hold_125kPa_d          = Union{Float64, Missing}[],
    t_hold_150kPa_d          = Union{Float64, Missing}[],
    t_hold_150kPa_str        = String[],
    t_hold_200kPa_d          = Union{Float64, Missing}[],
    t_hold_200kPa_str        = String[],
    t_hold_mawp_ref_str      = String[],
    diff_P_final_vs_pas_pct  = Float64[],
    diff_dP_vs_pas_pct       = Float64[],
    diff_thold150_vs_pas_pct = Union{Float64, Missing}[]
)

for sc in scenarios
    tanque, completo, t_val_d = run_or_get_sim(
        tipo_tanque = sc.tipo_tanque,
        LF_0        = sc.LF_0,
        U           = sc.U_W_m2K,
        T_air       = sc.T_air_K,
        k_op        = sc.k_op_s_1,
        x_p0        = sc.x_p0
    )
    tanque_pas, _, _ = run_or_get_sim(
        tipo_tanque = sc.tipo_tanque,
        LF_0        = sc.LF_0,
        U           = sc.U_W_m2K,
        T_air       = sc.T_air_K,
        k_op        = 0.0,
        x_p0        = sc.x_p0
    )

    ht125 = calcular_holding_time(tanque, 125_000.0)
    ht150 = calcular_holding_time(tanque, 150_000.0)
    ht200 = calcular_holding_time(tanque, 200_000.0)
    htref = calcular_holding_time(tanque, sc.mawp_ref_Pa)

    ht150_pas = calcular_holding_time(tanque_pas, 150_000.0)

    P_f_kPa     = tanque.data["P"][end] / 1000.0
    P_f_pas_kPa = tanque_pas.data["P"][end] / 1000.0
    dP_kPa      = ht150.delta_P_kPa
    dP_pas_kPa  = ht150_pas.delta_P_kPa

    diff_P_pct  = 100.0 * (P_f_kPa - P_f_pas_kPa) / P_f_pas_kPa
    diff_dP_pct = 100.0 * (dP_kPa - dP_pas_kPa) / dP_pas_kPa
    diff_th150  = (ht150.alcanza_mawp && ht150_pas.alcanza_mawp) ?
        100.0 * (ht150.t_hold_d - ht150_pas.t_hold_d) / ht150_pas.t_hold_d :
        missing

    x_p_final   = sc.k_op_s_1 == 0.0 ? sc.x_p0 : tanque.data["x"][1, end]
    T_L_f_media = mean(tanque.data["T_L"][:, end])
    estado_sim  = completo ? "Completo (24 d)" : @sprintf("Llenado total (V_V->0) en %.2f d", t_val_d)

    push!(df_res, (
        sc.grupo,
        sc.tipo_tanque,
        sc.V_m3,
        sc.LF_0,
        sc.U_W_m2K,
        sc.T_air_K,
        sc.k_op_s_1,
        sc.x_p0,
        t_val_d,
        estado_sim,
        P_f_kPa,
        dP_kPa,
        ht150.dP_dt_kPa_dia,
        x_p_final,
        T_L_f_media,
        ht150.B_L_acum_mol,
        ht150.B_L_acum_kg,
        ht125.alcanza_mawp ? ht125.t_hold_d : missing,
        ht150.alcanza_mawp ? ht150.t_hold_d : missing,
        ht150.t_hold_str,
        ht200.alcanza_mawp ? ht200.t_hold_d : missing,
        ht200.t_hold_str,
        htref.t_hold_str,
        diff_P_pct,
        diff_dP_pct,
        diff_th150
    ))
end

res_csv_path = joinpath(RESULTS_DIR, "tabla_resultados_magallanes.csv")
CSV.write(res_csv_path, df_res)
println("\nTabla de resultados guardada en: ", res_csv_path)

# =============================================================================
# 3. Análisis de sensibilidad exacta con ForwardDiff
# =============================================================================
println("\n=========================================================================")
println("2. Análisis de sensibilidad exacta ForwardDiff (escenario nominal Magallanes)")
println("=========================================================================")

tanque_nom, _, _ = run_or_get_sim(
    tipo_tanque = "Comercial_40000m3",
    LF_0        = 0.95,
    U           = 0.010,
    T_air       = 298.15,
    k_op        = 3.2e-6,
    x_p0        = 0.99
)

print("  Calculando ∂P/∂k_op con ForwardDiff ... ")
t_fd1 = @elapsed sens_kop = sensitivity_variable(tanque_nom, "P", "k_op")
@printf("listo (%.1f s) | media = %.4e Pa·s | final = %.4e Pa·s\n",
        t_fd1, sens_kop.mean, sens_kop.dvar[end])

print("  Calculando ∂P/∂U_L  con ForwardDiff ... ")
t_fd2 = @elapsed sens_UL  = sensitivity_variable(tanque_nom, "P", "U_L")
@printf("listo (%.1f s) | media = %.4e Pa·m²·K/W | final = %.4e Pa·m²·K/W\n",
        t_fd2, sens_UL.mean, sens_UL.dvar[end])

df_sens = DataFrame(
    tiempo_s                 = sens_kop.Time,
    tiempo_d                 = sens_kop.Time ./ 86400.0,
    P_Pa                     = tanque_nom.data["P"],
    dP_dk_op_Pa_s            = sens_kop.dvar,
    dP_dU_L_Pa_m2_K_W        = sens_UL.dvar,
    sens_norm_k_op_Pa        = 3.2e-6 .* sens_kop.dvar,
    sens_norm_U_L_Pa         = 0.010  .* sens_UL.dvar
)

sens_csv_path = joinpath(RESULTS_DIR, "sensibilidad_forwarddiff.csv")
CSV.write(sens_csv_path, df_sens)
println("Tabla de sensibilidad guardada en: ", sens_csv_path)

# =============================================================================
# 4. Generación de figuras finales (PyPlot / Plots_module.jl)
# =============================================================================
println("\n=========================================================================")
println("3. Generando figuras finales en figs/")
println("=========================================================================")

_td(tk::Tank) = collect(tk.data["Time"]) ./ 86400.0

# -----------------------------------------------------------------------------
# Figura 1: Principal — Presión P(t) y Holding Time (Ruta Magallanes)
# -----------------------------------------------------------------------------
fig1, ax = PyPlot.subplots(figsize = (9.8, 5.8), dpi = 300)

t_pas,  ok_pas,  _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 0.0,    x_p0 = 0.99)
t_xp99, ok_xp99, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.99)
t_xp98, ok_xp98, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.98)
t_xp95, ok_xp95, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.95)

# Banda MAWP 150-200 kPa
ax.axhspan(150.0, 200.0, color = "#fde0dd", alpha = 0.45, label = "Rango MAWP comercial (150–200 kPa)")
ax.axhline(150.0, color = "#cb181d", linestyle = "--", linewidth = 1.2)
ax.axhline(200.0, color = "#67000d", linestyle = ":",  linewidth = 1.2)

# Líneas verticales de travesía
ax.axvline(T_ROTTERDAM_D, color = "#525252", linestyle = "-.", linewidth = 1.3, label = "Travesía Rotterdam (18,5 días)")
ax.axvline(T_YOKOHAMA_D,  color = "#252525", linestyle = ":",  linewidth = 1.5, label = "Travesía Yokohama/Busan (24,0 días)")

curvas_fig1 = [
    (t_pas,  ok_pas,  "Pasivo (k_op = 0)",                               "#1f77b4", "--", 2.4),
    (t_xp99, ok_xp99, "Autoconversión x_p,0 = 0,99 (k_op = 3,2e-6 s⁻¹)", "#2ca02c", "-",  2.4),
    (t_xp98, ok_xp98, "Autoconversión x_p,0 = 0,98 (k_op = 3,2e-6 s⁻¹)", "#ff7f0e", "-",  2.4),
    (t_xp95, ok_xp95, "Autoconversión x_p,0 = 0,95 (k_op = 3,2e-6 s⁻¹)", "#d62728", "-",  2.6)
]

for (tk, ok_flag, lbl, col, ls, lw) in curvas_fig1
    td = _td(tk)
    P_kPa = tk.data["P"] ./ 1000.0
    ht150 = calcular_holding_time(tk, 150_000.0)
    lbl_full = ht150.alcanza_mawp ? @sprintf("%s | t_hold(150)=%.1f d", lbl, ht150.t_hold_d) :
                                    @sprintf("%s | t_hold(150)>%.1f d", lbl, td[end])
    ax.plot(td, P_kPa, color = col, linestyle = ls, linewidth = lw, label = lbl_full)
    if ht150.alcanza_mawp
        ax.scatter([ht150.t_hold_d], [150.0], color = col, zorder = 5, s = 42, edgecolor = "black", linewidth = 0.7)
    end
    if !ok_flag
        ax.scatter([td[end]], [P_kPa[end]], color = col, marker = "X", zorder = 6, s = 70, edgecolor = "black", linewidth = 0.7)
    end
end

ax.set_title("Autopresurización y Holding Time en exportación marítima de LH₂ desde Magallanes\n(V = 40 000 m³, LF₀ = 95 %, U = 0,010 W/(m²·K), T_air = 298,15 K)", fontsize = 11, fontweight = "bold")
ax.set_xlabel("Tiempo de travesía t (días)", fontsize = 10)
ax.set_ylabel("Presión absoluta del tanque P (kPa)", fontsize = 10)
ax.set_xlim(0.0, 24.5)
ax.set_ylim(95.0, 520.0)
ax.grid(true, linestyle = "--", alpha = 0.4)
ax.legend(loc = "upper right", fontsize = 8.0, frameon = true)

PyPlot.tight_layout()
fig1_path = joinpath(FIGS_DIR, "fig1_principal_holding_time.png")
PyPlot.savefig(fig1_path, dpi = 300, bbox_inches = "tight")
PyPlot.close(fig1)
println("  Guardada: ", fig1_path)

# -----------------------------------------------------------------------------
# Figura 2: Evolución de x_para(t) y perfiles verticales de temperatura T_L(z)
# -----------------------------------------------------------------------------
fig2, axes2 = PyPlot.subplots(1, 2, figsize = (12.8, 5.3), dpi = 300)

# Panel A: Evolución de x_para(t)
ax2a = axes2[1]
t_xp995,   _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.995)
t_xp95_hi, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 1.0e-5, x_p0 = 0.95)
t_xp99_hi, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 298.15, k_op = 1.0e-5, x_p0 = 0.99)

T_L_avg_nom = vec(mean(t_xp99.data["T_L"], dims = 1))
x_eq_series = x_para_eq_corr.(T_L_avg_nom)

ax2a.plot(_td(t_xp99),    x_eq_series,                color = "black",   linestyle = ":",  linewidth = 2.0, label = "Equilibrio x_para,eq(T_L)")
ax2a.plot(_td(t_xp995),   t_xp995.data["x"][1, :],    color = "#9467bd", linewidth = 2.2, label = "x_p,0 = 0,995 (k_op = 3,2e-6 s⁻¹)")
ax2a.plot(_td(t_xp99),    t_xp99.data["x"][1, :],     color = "#2ca02c", linewidth = 2.2, label = "x_p,0 = 0,990 (k_op = 3,2e-6 s⁻¹)")
ax2a.plot(_td(t_xp98),    t_xp98.data["x"][1, :],     color = "#ff7f0e", linewidth = 2.2, label = "x_p,0 = 0,980 (k_op = 3,2e-6 s⁻¹)")
ax2a.plot(_td(t_xp95),    t_xp95.data["x"][1, :],     color = "#d62728", linewidth = 2.2, label = "x_p,0 = 0,950 (k_op = 3,2e-6 s⁻¹)")
ax2a.plot(_td(t_xp95_hi), t_xp95_hi.data["x"][1, :],  color = "#d62728", linestyle = "--", linewidth = 1.8, label = "x_p,0 = 0,950 (k_op = 1,0e-5 s⁻¹)")
ax2a.plot(_td(t_xp99_hi), t_xp99_hi.data["x"][1, :],  color = "#2ca02c", linestyle = "--", linewidth = 1.8, label = "x_p,0 = 0,990 (k_op = 1,0e-5 s⁻¹)")

ax2a.set_title("A) Evolución de la fracción molar de para-H₂", fontsize = 11, fontweight = "bold")
ax2a.set_xlabel("Tiempo t (días)", fontsize = 10)
ax2a.set_ylabel("Fracción molar x_para (-)", fontsize = 10)
ax2a.set_xlim(0.0, 24.0)
ax2a.grid(true, linestyle = "--", alpha = 0.4)
ax2a.legend(loc = "lower right", fontsize = 8.0, frameon = true)

# Panel B: Perfiles verticales T_L(z)
ax2b = axes2[2]
td_pas  = _td(t_pas)
td_xp99 = _td(t_xp99)
td_xp95 = _td(t_xp95)

idx_pas_12  = argmin(abs.(td_pas .- 12.0))
idx_pas_end = length(td_pas)
idx_99_end  = length(td_xp99)
idx_95_end  = length(td_xp95)

ax2b.plot(t_pas.data["T_L"][:, 1],          t_pas.data["z_L"][:, 1],          color = "black",   linestyle = ":",  linewidth = 2.0, label = "t = 0 d (inicial)")
ax2b.plot(t_pas.data["T_L"][:, idx_pas_12], t_pas.data["z_L"][:, idx_pas_12], color = "#1f77b4", linestyle = "--", linewidth = 1.8, label = "Pasivo (k_op = 0) — t = 12 d")
ax2b.plot(t_pas.data["T_L"][:, idx_pas_end],t_pas.data["z_L"][:, idx_pas_end],color = "#1f77b4", linestyle = "-",  linewidth = 2.4, label = @sprintf("Pasivo (k_op = 0) — t = %.1f d", td_pas[end]))
ax2b.plot(t_xp99.data["T_L"][:, idx_99_end],t_xp99.data["z_L"][:, idx_99_end],color = "#2ca02c", linestyle = "-",  linewidth = 2.4, label = @sprintf("x_p,0 = 0,99 (k_op = 3,2e-6) — t = %.1f d", td_xp99[end]))
ax2b.plot(t_xp98.data["T_L"][:, end],       t_xp98.data["z_L"][:, end],       color = "#ff7f0e", linestyle = "-",  linewidth = 2.2, label = @sprintf("x_p,0 = 0,98 (k_op = 3,2e-6) — t = %.1f d", _td(t_xp98)[end]))
ax2b.plot(t_xp95.data["T_L"][:, idx_95_end],t_xp95.data["z_L"][:, idx_95_end],color = "#d62728", linestyle = "-",  linewidth = 2.4, label = @sprintf("x_p,0 = 0,95 (k_op = 3,2e-6) — t = %.1f d", td_xp95[end]))

ax2b.set_title("B) Perfiles verticales de temperatura líquida T_L(z)", fontsize = 11, fontweight = "bold")
ax2b.set_xlabel("Temperatura del líquido T_L (K)", fontsize = 10)
ax2b.set_ylabel("Altura axial en fase líquida z (m)", fontsize = 10)
ax2b.grid(true, linestyle = "--", alpha = 0.4)
ax2b.legend(loc = "lower right", fontsize = 8.0, frameon = true)

PyPlot.tight_layout()
fig2_path = joinpath(FIGS_DIR, "fig2_evolucion_composicion_y_T.png")
PyPlot.savefig(fig2_path, dpi = 300, bbox_inches = "tight")
PyPlot.close(fig2)
println("  Guardada: ", fig2_path)

# -----------------------------------------------------------------------------
# Figura 3: Impacto de LF0 (IGC 98%), aislación U y sensibilidad ∂P/∂k_op
# -----------------------------------------------------------------------------
fig3, axes3 = PyPlot.subplots(1, 3, figsize = (15.8, 5.0), dpi = 300)

# Panel A: Efecto de llenado LF0 ∈ {0.90, 0.95, 0.98}
ax3a = axes3[1]
lf_styles = [(0.90, "#1f77b4"), (0.95, "#2ca02c"), (0.98, "#d62728")]
for (lf, col) in lf_styles
    tk_r, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = lf, U = 0.010, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.99)
    tk_p, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = lf, U = 0.010, T_air = 298.15, k_op = 0.0,    x_p0 = 0.99)
    ax3a.plot(_td(tk_r), tk_r.data["P"] ./ 1000.0, color = col, linewidth = 2.3,
              label = @sprintf("LF₀ = %.0f %% (k_op = 3,2e-6)", 100 * lf))
    ax3a.plot(_td(tk_p), tk_p.data["P"] ./ 1000.0, color = col, linestyle = "--", linewidth = 1.4, alpha = 0.75,
              label = @sprintf("LF₀ = %.0f %% (pasivo)", 100 * lf))
end
ax3a.axhline(150.0, color = "#636363", linestyle = ":", linewidth = 1.2)
ax3a.set_title("A) Efecto del llenado inicial (límite IGC 98 %)", fontsize = 10.5, fontweight = "bold")
ax3a.set_xlabel("Tiempo t (días)", fontsize = 9.5)
ax3a.set_ylabel("Presión P (kPa)", fontsize = 9.5)
ax3a.set_xlim(0.0, 24.0)
ax3a.grid(true, linestyle = "--", alpha = 0.4)
ax3a.legend(loc = "upper left", fontsize = 7.6, frameon = true)

# Panel B: Efecto de aislación U y temperatura ambiente T_air
ax3b = axes3[2]
u_styles = [(0.0043, "#1f77b4", "U = 0,0043 W/(m²·K)"),
            (0.0100, "#2ca02c", "U = 0,0100 W/(m²·K)"),
            (0.0189, "#d62728", "U = 0,0189 W/(m²·K)")]
for (u_val, col, lbl) in u_styles
    tk_u, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = u_val, T_air = 298.15, k_op = 3.2e-6, x_p0 = 0.99)
    ax3b.plot(_td(tk_u), tk_u.data["P"] ./ 1000.0, color = col, linewidth = 2.3, label = lbl)
end
tk_mag, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 279.7,  k_op = 3.2e-6, x_p0 = 0.99)
tk_igc, _, _ = run_or_get_sim(tipo_tanque = "Comercial_40000m3", LF_0 = 0.95, U = 0.010, T_air = 318.15, k_op = 3.2e-6, x_p0 = 0.99)
ax3b.plot(_td(tk_mag), tk_mag.data["P"] ./ 1000.0, color = "#17becf", linestyle = "--", linewidth = 1.8, label = "T_air = 279,7 K (Magallanes)")
ax3b.plot(_td(tk_igc), tk_igc.data["P"] ./ 1000.0, color = "#ff7f0e", linestyle = "--", linewidth = 1.8, label = "T_air = 318,15 K (IGC)")
ax3b.axhline(150.0, color = "#636363", linestyle = ":", linewidth = 1.2)

ax3b.set_title("B) Aislación U y ambiente (x_p,0 = 0,99)", fontsize = 10.5, fontweight = "bold")
ax3b.set_xlabel("Tiempo t (días)", fontsize = 9.5)
ax3b.set_ylabel("Presión P (kPa)", fontsize = 9.5)
ax3b.set_xlim(0.0, 24.0)
ax3b.grid(true, linestyle = "--", alpha = 0.4)
ax3b.legend(loc = "upper left", fontsize = 7.6, frameon = true)

# Panel C: Sensibilidad exacta ForwardDiff ∂P/∂k_op y comparación normalizada
ax3c = axes3[3]
ax3c.plot(df_sens.tiempo_d, df_sens.dP_dk_op_Pa_s ./ 1e9, color = "#9467bd", linewidth = 2.4,
          label = "∂P/∂k_op (GPa·s)")
ax3c.set_title("C) Sensibilidad ForwardDiff ∂P/∂k_op", fontsize = 10.5, fontweight = "bold")
ax3c.set_xlabel("Tiempo t (días)", fontsize = 9.5)
ax3c.set_ylabel("∂P/∂k_op (×10⁹ Pa·s)", fontsize = 9.5, color = "#9467bd")
ax3c.tick_params(axis = "y", labelcolor = "#9467bd")
ax3c.set_xlim(0.0, 24.0)
ax3c.grid(true, linestyle = "--", alpha = 0.4)

ax3c_r = ax3c.twinx()
ax3c_r.plot(df_sens.tiempo_d, df_sens.sens_norm_k_op_Pa ./ 1000.0, color = "#2ca02c", linestyle = "--", linewidth = 1.8,
            label = "k_op · ∂P/∂k_op (kPa)")
ax3c_r.plot(df_sens.tiempo_d, df_sens.sens_norm_U_L_Pa ./ 1000.0, color = "#d62728", linestyle = "-.", linewidth = 1.8,
            label = "U_L · ∂P/∂U_L (kPa)")
ax3c_r.set_ylabel("Sensibilidad normalizada θ·∂P/∂θ (kPa)", fontsize = 9.5)

lines1, labels1 = ax3c.get_legend_handles_labels()
lines2, labels2 = ax3c_r.get_legend_handles_labels()
ax3c.legend(vcat(lines1, lines2), vcat(labels1, labels2), loc = "upper left", fontsize = 7.6, frameon = true)

PyPlot.tight_layout()
fig3_path = joinpath(FIGS_DIR, "fig3_sensibilidad_llenado_U.png")
PyPlot.savefig(fig3_path, dpi = 300, bbox_inches = "tight")
PyPlot.close(fig3)
println("  Guardada: ", fig3_path)

# =============================================================================
# 5. Resumen tabular por consola
# =============================================================================
println("\n=========================================================================")
println("RESUMEN DE RESULTADOS — RUTA MAGALLANES")
println("=========================================================================")
println(df_res[:, [:grupo, :tipo_tanque, :LF_0, :U_W_m2K, :T_air_K, :k_op_s_1, :x_p0, :t_valido_d, :P_final_kPa, :dP_dt_kPa_dia, :t_hold_150kPa_str, :diff_dP_vs_pas_pct]])
println("\nBarrido Magallanes completado.")
