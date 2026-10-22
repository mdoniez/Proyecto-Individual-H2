import PyPlot: figure, plot, subplot, xlabel, ylabel, title, legend, tight_layout

# Time axis in the requested unit ("h" hours, "s" seconds, "d" days)
function _time_axis(tank, unit)
    t = tank.data["Time"]
    unit == "h" && return t ./ 3600
    unit == "s" && return t
    unit == "d" && return t ./ 86400
    error("Unsupported time unit. Use \"h\", \"s\", or \"d\".")
end

"""
Plots the liquid and vapour volumes and densities over time.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_volume(tank, unit = "h")
    time = _time_axis(tank, unit)
    fig  = figure(figsize = (9, 7))

    panels = (("V_L",   "Liquid Volume",  "Volume (m³)"),
              ("V_V",   "Vapour Volume",  "Volume (m³)"),
              ("rho_L", "Liquid Density", "Density (mol/m³)"),
              ("rho_V", "Vapour Density", "Density (mol/m³)"))

    for (i, (key, ttl, ylab)) in enumerate(panels)
        subplot(2, 2, i)
        plot(time, tank.data[key], linewidth = 3)
        xlabel("Time ($unit)"); ylabel(ylab); title(ttl)
    end

    tight_layout()
    return fig
end

"""
Plots the system pressure and liquid evaporation rate over time.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_P(tank, unit = "h")
    time = _time_axis(tank, unit)
    fig  = figure(figsize = (9, 4))

    subplot(1, 2, 1)
    plot(time, tank.data["P"] ./ 1000, linewidth = 3)
    xlabel("Time ($unit)"); ylabel("Pressure (kPa)"); title("System Pressure")

    subplot(1, 2, 2)
    plot(time, tank.data["dB_L"], linewidth = 3)
    xlabel("Time ($unit)"); ylabel("Evaporation Rate (mol/s)"); title("Liquid Evaporation Rate")

    tight_layout()
    return fig
end

"""
Plots the liquid temperature profile at different time instants.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_TL(tank, unit = "h")
    time  = _time_axis(tank, unit)
    z_dim = tank.mesh_L.z_grid .* tank.data["V_L"]' ./ tank.A_T
    T_L   = tank.data["T_L"]

    fig  = figure()
    idxs = round.(Int, range(1, length(time), length = 6))
    for i in idxs
        plot(T_L[:, i], z_dim[:, i], linewidth = 2, label = "t=$(round(time[i]; digits=2))$unit")
    end
    xlabel("Temperature (K)"); ylabel("Liquid Height (m)"); title("Liquid Temperature Profile")
    legend()
    return fig
end

"""
Plots the vapour temperature profile at different time instants.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_TV(tank, unit = "h")
    time  = _time_axis(tank, unit)
    z_dim = tank.mesh_V.z_grid .* tank.data["V_V"]' ./ tank.A_T
    T_V   = tank.data["T_V"]

    fig  = figure()
    idxs = round.(Int, range(1, length(time), length = 6))
    for i in idxs
        plot(T_V[:, i], z_dim[:, i], linewidth = 2, label = "t=$(round(time[i]; digits=2))$unit")
    end
    xlabel("Temperature (K)"); ylabel("Height Above Interface (m)"); title("Vapour Temperature Profile")
    legend()
    return fig
end

"""
Plots the Boil-Off Gas (BOG) rate over time.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_BOG(tank, unit = "h")
    time = _time_axis(tank, unit)
    fig  = figure()
    plot(time, tank.data["BOG"], linewidth = 2)
    xlabel("Time ($unit)"); ylabel("BOG (mol/s)"); title("Boil-Off Gas Rate")
    return fig
end

"""
Plots the vapour temperature profile at different time instants using dimensionless height.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_TV_adim(tank, unit = "h")
    time     = _time_axis(tank, unit)
    z_V_adim = tank.mesh_V.z_grid
    T_V      = tank.data["T_V"]

    fig  = figure()
    idxs = round.(Int, range(1, length(time), length = 6))
    for i in idxs
        plot(T_V[:, i], z_V_adim, linewidth = 2, label = "t=$(round(time[i]; digits=2))$unit")
    end
    xlabel("Temperature (K)"); ylabel("Dimensionless Vapour Height (-)"); title("Vapour Temperature Profile")
    legend()
    return fig
end

"""
Plots the molar fractions of components in liquid and vapour phases over time.
------
# Inputs:
- tank: Tank object containing simulation data.
- unit: Time unit for the x-axis ("h" for hours, "s" for seconds, "d" for days).
------
# Return:
- The matplotlib figure.
"""
function plot_mix(tank, unit = "h")
    time  = _time_axis(tank, unit)
    nc    = length(tank.liquid_phase.comp_ids)
    ncols = min(nc, 3)
    nrows = ceil(Int, nc / ncols)
    X = tank.data["x"]
    Y = tank.data["y"]

    fig = figure(figsize = (3 * ncols, 4 * nrows))
    for i in 1:nc
        subplot(nrows, ncols, i)
        plot(time, X[i, :], linewidth = 2, label = "Liquid")
        plot(time, Y[i, :], linewidth = 2, label = "Vapour")
        title(tank.comp_names[i]); legend(loc = "best")

        col = (i - 1) % ncols + 1
        row = ceil(Int, i / ncols)
        col == 1     && ylabel("Mole Fraction (-)")
        row == nrows && xlabel("Time ($unit)")
    end

    tight_layout()
    return fig
end
