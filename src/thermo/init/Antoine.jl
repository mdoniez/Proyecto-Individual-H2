"""
Calculates the saturation temperature of a substance using the Antoine equation.
--------
# Inputs
- `pol`: A tuple containing the Antoine equation coefficients `(A, B, C)`.
- `P`: The pressure in Pascals at which to calculate the saturation temperature.
--------
# Return
- `T_sat::Float64`: The calculated saturation temperature in Kelvin.
"""
function antoine(pol::Vector, P)
    A, B, C = pol;
    T       = B / (A - log10(P*1e-5)) - C;
    return T
end
"""
Calculates the saturation pressure of a substance using the Antoine equation.
--------
# Inputs
- `pol`: A tuple containing the Antoine equation coefficients `(A, B, C)`.
- `T`: The temperature in Kelvin at which to calculate the saturation pressure.
--------
# Return
- `P_sat::Float64`: The calculated saturation pressure in Pascals.
"""
function antoine_P(pol::Vector, T)
    A, B, C = pol;
    P       = 1e5 * (10.0^(A - B / (T + C)));
    return P
end


