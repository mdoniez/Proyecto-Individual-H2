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

inferno(n) = (cmap = plt.get_cmap("inferno"); [cmap((i - 1) / (n - 1)) for i in 1:n])
colors = inferno(6)

panel_label(ax, label; x = 0.04, y = 0.94) =
    ax.text(x, y, label, transform = ax.transAxes, ha = "left", va = "top", fontsize = 12, color = "black")

# --- Experimental data ---
data_exp  = CSV.read("paper/LNG/data_exp.csv", DataFrame)
init_time = 31
Time_exp  = data_exp[init_time:end, 1] .- data_exp[1, 1]
BOG_exp   = data_exp[init_time:end, :BOG]
T_mat     = Matrix(data_exp[init_time:end, 5:9]) .+ 273.15
T_avg_exp = vec(mean(T_mat, dims = 2))

# --- Model data (bootstrapping mean + 95% CI) ---
pred_df  = CSV.read("paper/LNG/predictions_ci_95.csv", DataFrame)
t_model  = pred_df.Time
T_mean   = pred_df.T_mean
T_inf    = pred_df.T_IC_inf
T_sup    = pred_df.T_IC_sup
BOG_mean = pred_df.BOG_mean
BOG_inf  = pred_df.BOG_IC_inf
BOG_sup  = pred_df.BOG_IC_sup

# ============================ FIGURE ============================
fig = plt.figure(figsize = (10, 4))

# --- a) Temperature ---
ax1 = plt.subplot(1, 2, 1)
ax1.scatter(Time_exp, T_avg_exp, s = 14, color = colors[5], edgecolors = colors[5], label = "Experimental data")
ax1.plot(t_model, T_mean, lw = 2, color = colors[2], label = "Model prediction")
ax1.fill_between(t_model, T_inf, T_sup, alpha = 0.3, color = colors[2], linewidth = 0, edgecolor = "none", label = "Confidence interval (95%)")
ax1.set_xlabel("Time (h)"); ax1.set_ylabel("Temperature (K)")
ax1.set_xlim(1.0, 40.0); ax1.set_ylim(115.0, 120.0)
ax1.grid(true, color = "0.9", linewidth = 0.5)
panel_label(ax1, "a)")

# --- b) BOG ---
ax2 = plt.subplot(1, 2, 2)
ax2.scatter(Time_exp, BOG_exp, s = 14, color = colors[5], edgecolors = colors[5], label = "Experimental data")
ax2.plot(t_model, BOG_mean, lw = 2, color = colors[2], label = "Model prediction")
ax2.fill_between(t_model, BOG_inf, BOG_sup, alpha = 0.3, color = colors[2], linewidth = 0, edgecolor = "none", label = "Confidence interval (95%)")
ax2.set_xlabel("Time (h)"); ax2.set_ylabel("BOG rate (g/min)")
ax2.set_xlim(1.0, 40.0); ax2.set_ylim(0.1, 0.4)
ax2.grid(true, color = "0.9", linewidth = 0.5)

# --- Single shared legend below the subplots, centered between panels ---
handles1, labels1 = ax1.get_legend_handles_labels()
handles2, labels2 = ax2.get_legend_handles_labels()
handles = vcat(handles1, handles2)
labels = vcat(labels1, labels2)
# remove duplicate labels while preserving order
seen = Dict{String,Bool}()
u_handles = []
u_labels = String[]
for (h,l) in zip(handles, labels)
    if !haskey(seen, l)
        push!(u_handles, h)
        push!(u_labels, l)
        seen[l] = true
    end
end
fig.legend(u_handles, u_labels, loc = "lower center", bbox_to_anchor = (0.5, -0.08), ncol = length(u_handles), frameon = false)
panel_label(ax2, "b)")

fig.tight_layout()

# --- Print mean absolute relative deviations ---
mard_T = mean(abs.(T_mean[1:length(T_avg_exp)] .- T_avg_exp) ./ T_avg_exp) * 100
mard_BOG = mean(abs.(BOG_mean[1:length(BOG_exp)] .- BOG_exp) ./ BOG_exp) * 100
println("Mean Absolute Relative Deviation (MARD):")
println("  Temperature: $mard_T %")
println("  BOG rate: $mard_BOG %")

# --- Save ---
figs_dir = "paper/Figs"
isdir(figs_dir) || mkpath(figs_dir)
fig.savefig(joinpath(figs_dir, "Fig_4.pdf"), dpi = 300, bbox_inches = "tight")
fig.savefig(joinpath(figs_dir, "Fig_4.svg"), bbox_inches = "tight")
plt.close()
