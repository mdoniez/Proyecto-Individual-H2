import CSV
import DataFrames: DataFrame
import Interpolations: interpolate, scale, extrapolate, BSpline, Cubic, Line, OnGrid, Flat

"""
Initialize the (revised) Klosek-McKinley liquid-density auxiliaries from the tables in
`Parameters_PR/`. Optional developer resource: it is not included in the Cryoevap module.
Usage: `include("src/thermo/EOS/PR/init_KM.jl"); V_KM, K1, K2 = init_KM()`.
------------
# Return
- `V_KM::Function`: `V_KM(compound::String, T)` pure-component molar volume polynomial
  (cubic in T, coefficients from `V_KM.csv`, same units as the table).
- `K1::Function`: `K1(MW, T)` bicubic interpolant of the correction factor in `KM_K1.csv`.
- `K2::Function`: `K2(MW, T)` bicubic interpolant of the correction factor in `KM_K2.csv`.
Inputs outside the tabulated range (MW = 16-25 g/mol, T = 90-135 K) are clamped to the edge.
"""
function init_KM()
    dir = joinpath(@__DIR__, "Parameters_PR")

    # Pure-component molar volume polynomials: V = x3*T^3 + x2*T^2 + x1*T + x0
    df_V   = CSV.read(joinpath(dir, "V_KM.csv"), DataFrame)
    coeffs = Dict(String(strip(row[1])) => Float64[row[2], row[3], row[4], row[5]] for row in eachrow(df_V))

    function V_KM(compound::String, T)
        haskey(coeffs, compound) || error("Compound $compound not found in V_KM.csv")
        c = coeffs[compound]
        return c[1] * T^3 + c[2] * T^2 + c[3] * T + c[4]
    end

    # Correction factors tabulated on a (MW x T) grid: first row = T, first column = MW
    function load_surface(file)
        M  = CSV.File(joinpath(dir, file); header = false) |> DataFrame |> Matrix
        T  = Float64.(M[1, 2:end])
        MW = Float64.(M[2:end, 1])
        K  = Float64.(M[2:end, 2:end])

        # Uniform grids are required by the cubic B-spline interpolant
        MW_range = range(MW[1], MW[end], length = length(MW))
        T_range  = range(T[1],  T[end],  length = length(T))
        (MW ≈ collect(MW_range) && T ≈ collect(T_range)) || error("$file must be tabulated on a uniform grid")

        itp = interpolate(K, BSpline(Cubic(Line(OnGrid()))))
        return extrapolate(scale(itp, MW_range, T_range), Flat())
    end

    K1surf = load_surface("KM_K1.csv")
    K2surf = load_surface("KM_K2.csv")

    return V_KM, (mw, t) -> K1surf(mw, t), (mw, t) -> K2surf(mw, t)
end
