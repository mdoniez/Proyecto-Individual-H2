ENV["KMP_DUPLICATE_LIB_OK"] = "TRUE"   # let matplotlib (Conda) and Julia OpenMP coexist

using CSV
using DataFrames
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

# --- Model data ---
pred_df = CSV.read("paper/LNG/predictions_ci_95.csv", DataFrame)
t_model = pred_df.Time

# ============================ FIGURE ============================
# Create a 1x2 plot
nrows = 1
ncols = 2
fig, axs = plt.subplots(nrows, ncols, figsize = (4.2 * ncols, 3.2 * nrows), squeeze = false)

components = [1, 2]
comp_names = ["Methane", "Ethane"]

for (i, comp) in enumerate(components)
    ax = axs[1, i]

    x_mean = Symbol("x$(comp)_mean")
    x_inf  = Symbol("x$(comp)_IC_inf")
    x_sup  = Symbol("x$(comp)_IC_sup")
    
    y_mean = Symbol("y$(comp)_mean")
    y_inf  = Symbol("y$(comp)_IC_inf")
    y_sup  = Symbol("y$(comp)_IC_sup")

    # Liquid
    ax.plot(t_model, pred_df[!, x_mean] .* 100, lw = 2, color = colors[2], label = "Liquid phase")

    # Vapour
    ax.plot(t_model, pred_df[!, y_mean] .* 100, lw = 2, color = colors[5], label = "Vapour phase")

    ax.set_xlabel("Time (h)")
    ax.set_ylabel("$(comp_names[i]) composition (%)")
    
    # We purposefully do not use a strict ylim here to allow dynamic scaling
    ax.grid(true, color = "0.9", linewidth = 0.5)
    panel_label(ax, "$(Char('a' + i - 1)))")
end

# shared legend
handles, labels = axs[1, 1].get_legend_handles_labels()
fig.legend(handles, labels, loc = "lower center", bbox_to_anchor = (0.5, -0.03), ncol = 2, frameon = false)

fig.tight_layout(rect = (0, 0.05, 1, 1))

# --- Save ---
fig.savefig("paper/Figs/Fig_SM1.pdf", dpi = 300, bbox_inches = "tight")
fig.savefig("paper/Figs/Fig_SM1.svg", bbox_inches = "tight")
plt.close()
