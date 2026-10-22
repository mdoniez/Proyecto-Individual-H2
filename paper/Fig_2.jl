ENV["KMP_DUPLICATE_LIB_OK"] = "TRUE"   # let matplotlib (Conda) and Julia OpenMP coexist

using CSV
using DataFrames
using Statistics
import PyPlot
const plt = PyPlot

# --- Academic style (Computer-Modern-like, no LaTeX required) ---
plt.matplotlib.rcParams["font.family"]      = "serif"
plt.matplotlib.rcParams["mathtext.fontset"] = "cm"
plt.matplotlib.rcParams["font.size"]        = 12

# n evenly-spaced colours from the inferno colormap
inferno(n) = (cmap = plt.get_cmap("inferno"); [cmap((i - 1) / (n - 1)) for i in 1:n])

# Panel label ("a)", "b)", ...) in axes-fraction coordinates
panel_label(ax, label; x = 0.04, y = 0.94) =
    ax.text(x, y, label, transform = ax.transAxes, ha = "left", va = "top", fontsize = 12, color = "black")

# --- File paths ---
folder_path    = dirname(@__FILE__)
exp_temp_file  = joinpath(folder_path, "Kang/LF_80/Kang_LF_80_liq_temp_exp.csv")
exp_press_file = joinpath(folder_path, "Kang/LF_80/Kang_LF_80_exp.csv")
model_file     = joinpath(folder_path, "Kang/LF_80/Kang_simulation_LF80.csv")

# Vapour experimental profiles at several times
exp_vap_times = [0, 1200, 2400, 3600, 4800, 5220]
exp_vap_files = [joinpath(folder_path, "Kang/LF_80/Kang_LF_80_T_V_T_$(t).csv") for t in exp_vap_times]
exp_vap_dfs   = [CSV.read(f, DataFrame) for f in exp_vap_files]

# Liquid experimental temperature profiles
exp_temp_df = CSV.read(exp_temp_file, DataFrame)
z_exp     = exp_temp_df[:, 1]
temps_exp = Matrix(exp_temp_df[:, 2:end])   # each column is a time
times_exp = names(exp_temp_df)[2:end]

# Model data
model_df = CSV.read(model_file, DataFrame)
uniq_t   = unique(model_df.Time)

# Experimental pressure
exp_press_df = CSV.read(exp_press_file, DataFrame)
t_exp_p = exp_press_df[:, 1]
P_exp_p = exp_press_df[:, 2]

# Model pressure (one entry per time: take Node 1)
model_node1 = filter(row -> row.Node == 1, model_df)
t_model = model_node1.Time
P_model = model_node1.Pressure

target_times = parse.(Float64, times_exp)
colors = inferno(length(target_times) + 1)

function lininterp(x::AbstractVector, y::AbstractVector, xi::Real)
    xi <= x[1] && return y[1]
    xi >= x[end] && return y[end]
    j = searchsortedfirst(x, xi)
    x0, x1 = x[j - 1], x[j]
    y0, y1 = y[j - 1], y[j]
    y0 + (y1 - y0) * (xi - x0) / (x1 - x0)
end

function mean_rel_dev(exp_vals::AbstractVector, mod_vals::AbstractVector)
    mean(abs.((mod_vals .- exp_vals) ./ exp_vals))
end

function mean_rel_dev_profile(exp_x::AbstractVector, exp_y::AbstractVector, mod_x::AbstractVector, mod_y::AbstractVector)
    p = sortperm(mod_x)
    mx = mod_x[p]
    my = mod_y[p]
    mod_interp = [lininterp(mx, my, x) for x in exp_x]
    mean_rel_dev(exp_y, mod_interp)
end

mean_rel_TL = 0.0
for (i, t_target) in enumerate(target_times)
    global mean_rel_TL
    t_closest = uniq_t[argmin(abs.(uniq_t .- t_target))]
    sdf = sort(filter(row -> row.Time == t_closest, model_df), :H_L)
    mean_rel_TL = max(mean_rel_TL, mean_rel_dev_profile(z_exp .* 100, temps_exp[:, i], sdf.H_L .* 100, sdf.T_L))
end

mean_rel_TV = 0.0
for (i, t_target) in enumerate(exp_vap_times)
    global mean_rel_TV
    df_vap = exp_vap_dfs[i]
    t_closest = uniq_t[argmin(abs.(uniq_t .- t_target))]
    sdf_vap = filter(row -> row.Time == t_closest, model_df)
    mean_rel_TV = max(mean_rel_TV, mean_rel_dev_profile(df_vap[:, 1] .* 100, df_vap[:, 2], sdf_vap.H_V .* 100, sdf_vap.T_V))
end

P_model_at_exp = [lininterp(t_model, P_model./1000, t) for t in t_exp_p]
mean_rel_P = mean_rel_dev(P_exp_p./1000, P_model_at_exp)

println("Mean relative absolute deviation T_L: ", mean_rel_TL*100)
println("Mean relative absolute deviation T_V: ", mean_rel_TV*100)
println("Mean relative absolute deviation pressure: ", mean_rel_P*100)

# ============================ FIGURE ============================
fig = plt.figure(figsize = (14, 4.5))

# --- a) Pressure (time series) ---
ax1 = plt.subplot(1, 3, 1)
ax1.plot(t_model, P_model ./ 1000, lw = 2, color = colors[2], label = "Model")
ax1.scatter(t_exp_p, P_exp_p ./ 1000, s = 22, color = colors[5], edgecolors = colors[5], label = "Experiment")
ax1.set_xlabel("Time (s)"); ax1.set_ylabel("Pressure (kPa)")
ax1.legend(loc = "lower right")
panel_label(ax1, "a)")

# --- b) Liquid temperature profile (spatial) ---
ax2 = plt.subplot(1, 3, 2)
for (i, t_target) in enumerate(target_times)
    t_closest = uniq_t[argmin(abs.(uniq_t .- t_target))]
    sdf = sort(filter(row -> row.Time == t_closest, model_df), :H_L)
    ax2.scatter(temps_exp[:, i], z_exp .* 100, s = 22, color = colors[i], edgecolors = colors[i])
    ax2.plot(sdf.T_L, sdf.H_L .* 100, lw = 2, color = colors[i])
end
ax2.set_xlabel("Temperature (K)"); ax2.set_ylabel("Liquid height (cm)")
ax2.set_xlim(74, 105); ax2.set_ylim(0, 65)
panel_label(ax2, "b)")

# --- c) Vapour temperature profile (spatial) + shared legend ---
ax3 = plt.subplot(1, 3, 3)
for (i, t_target) in enumerate(exp_vap_times)
    df_vap = exp_vap_dfs[i]
    ax3.scatter(df_vap[:, 2], df_vap[:, 1] .* 100, s = 22, color = colors[i], edgecolors = colors[i],
                label = "Exp. $(Int(t_target))s")
    t_closest = uniq_t[argmin(abs.(uniq_t .- t_target))]
    sdf_vap   = filter(row -> row.Time == t_closest, model_df)
    if i == 1   # clip the first model curve to the experimental height
        max_h  = maximum(df_vap[:, 1]) * 100
        sdf_vap = filter(row -> row.H_V * 100 <= max_h, sdf_vap)
    end
    ax3.plot(sdf_vap.T_V, sdf_vap.H_V .* 100, lw = 2, color = colors[i],
             label = "Mod. $(Int(round(t_closest)))s")
end
ax3.set_xlabel("Temperature (K)"); ax3.set_ylabel("Vapour height (cm)")
ax3.set_xlim(75, 140); ax3.set_ylim(0, 15); ax3.set_yticks(collect(0:2.5:15))
ax3.legend(loc = "center left", bbox_to_anchor = (1.0, 0.5), ncol = 1, fontsize = 9)
panel_label(ax3, "c)")

fig.tight_layout()

# --- Save ---
figs_dir = joinpath(folder_path, "Figs")
isdir(figs_dir) || mkpath(figs_dir)
fig.savefig(joinpath(figs_dir, "Fig_2.pdf"), dpi = 600, bbox_inches = "tight")
fig.savefig(joinpath(figs_dir, "Fig_2.svg"), bbox_inches = "tight")
plt.close()
