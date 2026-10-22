ENV["KMP_DUPLICATE_LIB_OK"] = "TRUE"
using CSV
using DataFrames
using Statistics
import PyPlot
const plt = PyPlot

# --- Academic style ---
plt.matplotlib.rcParams["font.family"]      = "serif"
plt.matplotlib.rcParams["mathtext.fontset"] = "cm"
plt.matplotlib.rcParams["font.size"]        = 12

inferno(n) = (cmap = plt.get_cmap("inferno"); [cmap((i - 1) / (n - 1)) for i in 1:n])
colors = inferno(9)

panel_label(ax, label; x = 0.04, y = 0.94) =
    ax.text(x, y, label, transform = ax.transAxes, ha = "left", va = "top", fontsize = 12, color = "black")

# --- Load experimental data ---
data_exp_T = CSV.read("paper/LAES/Temperature_data.csv", DataFrame)
conc_exp   = CSV.read("paper/LAES/Concentration_data.csv", DataFrame)

H_L_exp_14 = dropmissing(data_exp_T, :H_L_14)[!, :H_L_14]
T_L_exp_14 = dropmissing(data_exp_T, :T_L_14)[!, :T_L_14]
H_V_exp_14 = dropmissing(data_exp_T, :H_V_14)[!, :H_V_14]
T_V_exp_14 = dropmissing(data_exp_T, :T_V_14)[!, :T_V_14]

# calc error bars for conc
# concentration matrix has O2_1 for t=0 and O2_2 for t=14
t_exp_conc = [0.0, 14.0]
avg_exp_conc = [13.627, 13.891]

H_L_exp_0 = dropmissing(data_exp_T, :H_L_0)[!, :H_L_0]
T_L_exp_0 = dropmissing(data_exp_T, :T_L_0)[!, :T_L_0]
H_V_exp_0 = dropmissing(data_exp_T, :H_V_0)[!, :H_V_0]
T_V_exp_0 = dropmissing(data_exp_T, :T_V_0)[!, :T_V_0]

# We calculate std from the raw points
# At t=0
p1_t0 = conc_exp.O2_1[1]
p2_t0 = conc_exp.O2_1[2]
p3_t0 = conc_exp.O2_1[3]
std_t0 = std(skipmissing([p1_t0, p2_t0, p3_t0]))

# At t=14
p1_t14 = conc_exp.O2_2[1]
p2_t14 = conc_exp.O2_2[2]
p3_t14 = conc_exp.O2_2[3]
std_t14 = std(skipmissing([p1_t14, p2_t14, p3_t14]))

std_exp_conc = [std_t0, std_t14]

# --- Load simulation profiles ---
df_TL_sim = CSV.read("paper/LAES/simulated_T_L_14.csv", DataFrame)
df_TV_sim = CSV.read("paper/LAES/simulated_T_V_14.csv", DataFrame)
df_TL_0_sim = CSV.read("paper/LAES/simulated_T_L_0.csv", DataFrame)
df_TV_0_sim = CSV.read("paper/LAES/simulated_T_V_0.csv", DataFrame)
df_conc_sim = CSV.read("paper/LAES/simulated_x_O2.csv", DataFrame)

# Load correlation and sensitivity
df_corr = CSV.read("paper/LAES/correlation_matrix.csv", DataFrame)
df_sens = CSV.read("paper/LAES/average_sensitivity.csv", DataFrame)

fig = plt.figure(figsize = (16, 5))
label_size = 12
# --- a) Temperature ---
ax1 = plt.subplot(1, 3, 1)
ax1.scatter(T_L_exp_0, H_L_exp_0, s = 30, color = colors[4], label = "Experiment, 0 min")
ax1.scatter(T_V_exp_0, H_V_exp_0, s = 30, color = colors[4])
ax1.scatter(T_L_exp_14, H_L_exp_14, s = 30, color = colors[7], label = "Experiment, 14 min")
ax1.scatter(T_V_exp_14, H_V_exp_14, s = 30, color = colors[7])
ax1.plot(df_TL_0_sim.T_L, df_TL_0_sim.Height, lw = 2, color = colors[1], ls="--", label = "Model, 0 min")
ax1.plot(df_TV_0_sim.T_V, df_TV_0_sim.Height, lw = 2, color = colors[1], ls="--")
ax1.plot(df_TL_sim.T_L, df_TL_sim.Height, lw = 2, color = colors[3], label = "Model, 14 min")
ax1.plot(df_TV_sim.T_V, df_TV_sim.Height, lw = 2, color = colors[3])

ax1.set_xlabel("Temperature (K)", fontsize = label_size); ax1.set_ylabel("Height (cm)", fontsize = label_size)
ax1.set_xlim(78, 120)
ax1.set_ylim(0, 80)
ax1.legend(loc = "lower right", fontsize = 10, frameon = true, ncol = 2)
panel_label(ax1, "a)")

# --- b) Correlation Matrix ---
ax2 = plt.subplot(1, 3, 2)
corr_mat = Matrix(df_corr[!, 1:3])
params = [raw"$U_L$", raw"$U_V$", raw"$\eta_w$"]
cax_im = ax2.matshow(corr_mat, cmap="RdBu_r", vmin=-1, vmax=1)

ax2.set_xticks(0:2)
ax2.set_yticks(0:2)
ax2.set_xticklabels(params, fontsize = label_size)
ax2.set_yticklabels(params, fontsize = label_size)
ax2.xaxis.set_ticks_position("bottom")

for i in 1:3
    for j in 1:3
        txt_color = i == j ? "white" : "black"
        ax2.text(j-1, i-1, round(corr_mat[i, j], digits=2), ha="center", va="center", color=txt_color, fontsize=12)
    end
end
panel_label(ax2, "b)", x = -0.15, y = 0.945)

# --- c) Sensitivities ---
ax3 = plt.subplot(1, 3, 3)
ax3.bar(params, df_sens.Sensitivity, color=colors[7])
ax3.set_xlabel("Parameters", fontsize = label_size)
ax3.set_ylabel("Average Absolute Sensitivity", fontsize = label_size)
panel_label(ax3, "c)")

# Espaciado simétrico entre los 3 paneles (reemplaza tight_layout)
fig.subplots_adjust(left=0.05, right=0.97, wspace=0.2)

# Colorbar del mismo alto que la matriz, calculada a partir de la posición final de ax2
# pos2 = ax2.get_position()
# cbar_width = 0.015
# cbar_pad   = 0.21
# cbar_ax = fig.add_axes([pos2.x1 + cbar_pad, pos2.y0, cbar_width, pos2.height])
# fig.colorbar(cax_im, cax=cbar_ax)

# --- Save ---
figs_dir = "paper/Figs"
isdir(figs_dir) || mkpath(figs_dir)
fig.savefig(joinpath(figs_dir, "Fig_3.pdf"), dpi = 300, bbox_inches = "tight")
fig.savefig(joinpath(figs_dir, "Fig_3.svg"), bbox_inches = "tight")
plt.close()
println("Plot successfully saved to $(joinpath(figs_dir, "Fig_3.pdf"))")