import ForwardDiff: derivative
import Statistics: mean

# Parameters that can be differentiated against
const _SENS_PARAMS = (:U_L, :U_V, :U_bot, :U_roof, :eta, :k_op)

# Validate a parameter name (string or symbol) and return it as a Symbol
function _param_symbol(param)
    s = Symbol(param)
    s in _SENS_PARAMS || error("Parameter \"$param\" not supported. Use one of $(_SENS_PARAMS).")
    return s
end

# Linear interpolation of a series y over the grid xs, evaluated at xq (y may be dual)
function _interp(xs, ys, xq)
    n = length(xs)
    i = xq <= xs[1] ? 1 : xq >= xs[n] ? n - 1 : searchsortedlast(xs, xq)
    w = (xq - xs[i]) / (xs[i+1] - xs[i])
    return ys[i] + w * (ys[i+1] - ys[i])
end

# Reset the tank phases to the initial (t = 0) state stored in tank.data so it can be re-solved
function _reset_to_initial!(t::Tank)
    d = t.data
    P = d["P"][1]
    t.liquid_phase = Mixture.update_mixture!(t.liquid_phase, d["T_L"][:, 1], d["V_L"][1], P, d["x"][:, 1])
    t.vapour_phase = Mixture.update_mixture!(t.vapour_phase, d["T_V"][:, 1], d["V_V"][1], P, d["y"][:, 1])
    return t
end

# Re-run the simulation on a copy of `tank` with one parameter set to θ (which may be a dual number)
function _resolve(tank::Tank, param::Symbol, θ)
    t = _reset_to_initial!(deepcopy(tank))
    t = rebuild_tank(t, typeof(θ); (param => θ,)...)
    solve_tank_dae!(t; autodiff = true)
    return t
end

# Per-time series of a named variable. "T_V_avg"/"T_L_avg" use the spatial average; a
# field passed directly ("T_V", "T_L") is also spatially averaged; vectors are returned as is.
function _series(t::Tank, variable::AbstractString)
    variable == "T_V_avg" && return vec(mean(t.data["T_V"], dims = 1))
    variable == "T_L_avg" && return vec(mean(t.data["T_L"], dims = 1))
    a = t.data[variable]
    return ndims(a) == 2 ? vec(mean(a, dims = 1)) : a
end

"""
Sensitivity of the boil-off rate (BOG) to a heat-transfer parameter at a given time.
The simulation is re-run differentiating with respect to `param` with ForwardDiff.
------
# Inputs
- tank: a solved Tank (must already contain `tank.data`).
- time: time at which to evaluate, in the units of `tank.data["Time"]`.
- param: one of "U_L", "U_V", "U_bot", "U_roof", "eta".
------
# Return
- d(BOG)/d(param) at `time` (a scalar).
"""
function sensitivity_BOR(tank::Tank, time::Real, param)
    p  = _param_symbol(param)
    θ0 = getfield(tank, p)
    function bog(θ)
        t = _resolve(tank, p, θ)
        return _interp(collect(t.data["Time"]), t.data["BOG"], time)
    end
    return derivative(bog, θ0)
end

"""
Time-resolved sensitivity of a state variable to a parameter over the whole simulation.
The simulation is re-run differentiating with respect to `param` with ForwardDiff.
------
# Inputs
- tank: a solved Tank.
- variable: a per-time quantity, e.g. "V_L", "V_V", "rho_V", "P", "BOG", "B_L",
  "T_V_avg", "T_L_avg", or a field ("T_V", "T_L") whose spatial average is used.
- param: one of "U_L", "U_V", "U_bot", "U_roof", "eta".
------
# Return
- NamedTuple `(Time, dvar, mean)`:
    * Time : the saved time grid,
    * dvar : d(variable)/d(param) at each time (same length as Time),
    * mean : the time-average of that derivative (the mean impact of the parameter).
"""
function sensitivity_variable(tank::Tank, variable, param)
    p    = _param_symbol(param)
    θ0   = getfield(tank, p)
    dvar = derivative(θ -> _series(_resolve(tank, p, θ), variable), θ0)
    return (Time = collect(tank.data["Time"]), dvar = dvar, mean = mean(dvar))
end
