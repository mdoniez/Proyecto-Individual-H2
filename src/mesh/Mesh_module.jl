module Mesh_module

import QuadGK: quadgk
import Interpolations: cubic_spline_interpolation

export Mesh1D, fdnu_coeff, field_average, Mesh

"""
Struct to hold 1D mesh information, finite difference matrices and the field-average
integration method ("trapezoidal" or "spline").
"""
struct Mesh
    n_z::Int
    z_grid::Vector{Float64}
    D1::Matrix{Float64}
    D2::Matrix{Float64}
    int_algorithm::String
end

"""
Compute finite difference coefficients for a given stencil.
-------
# Inputs
- a1: Coefficient for the first point in the stencil.
- a2: Coefficient for the second point in the stencil.
- a3: Coefficient for the third point in the stencil.
- order: Order of the finite difference scheme (1 or 2).
-------
# Return
- vector of coefficients [c1, c2, c3].
"""
function fdnu_coeff(a1, a2, a3, order::Int)
    if order == 1
        c1 = - (a2 + a3) / ((a1 - a2)*(a1 - a3))
        c2 = - (a1 + a3) / ((a2 - a1)*(a2 - a3))
        c3 = - (a1 + a2) / ((a3 - a1)*(a3 - a2))
    elseif order == 2
        c1 = 2.0 / ((a1 - a2)*(a1 - a3))
        c2 = 2.0 / ((a2 - a1)*(a2 - a3))
        c3 = 2.0 / ((a3 - a1)*(a3 - a2))
    else
        error("Order $order not supported. Use 1 or 2.")
    end
    return [c1, c2, c3]
end

"""
Create a 1D mesh with finite difference operators.
-------
# Inputs
- n_z: Number of grid points (default: 100).
- int_algorithm: Field-average integration method, "trapezoidal" (fast, low order)
  or "spline" (cubic spline, higher order). Both are autodiff-compatible.
-------
# Return
- Mesh struct containing grid and finite difference matrices.
"""
function Mesh1D(n_z::Int = 100; int_algorithm::String = "trapezoidal")
    z_grid = range(0, 1, length=n_z) |> collect
    D1 = zeros(n_z, 3)
    D2 = zeros(n_z, 3)
    dz = diff(z_grid)

    for i in 2:n_z
        if i < n_z
            a1 = -dz[i-1];               a2 = 0.0;         a3 = dz[i];
        else
            a1 = -dz[end-2] - dz[end-1]; a2 = -dz[end-1];  a3 = 0.0;
        end
        D1[i, :] = fdnu_coeff(a1, a2, a3, 1)
        D2[i, :] = fdnu_coeff(a1, a2, a3, 2)
    end

    # First node (z=0)
    D1[1, :] = [-1.5, 2.0, -0.5]  # One-sided 2nd order forward difference
    D2[1, :] = [1.0, -2.0, 1.0]   # One-sided 2nd order second derivative

    return Mesh(n_z, z_grid, D1, D2, int_algorithm)
end

"""
Compute the average of a field F over the mesh using the mesh's integration method.
-------
# Inputs
- mesh: Mesh struct containing the grid and integration method.
- F: Vector of field values at each grid point.
-------
# Return
- Average value of the field over the mesh.
"""
function field_average(mesh::Mesh, F)
    length(F) == 1 && return F[1]
    a, b = mesh.z_grid[1], mesh.z_grid[end]

    if mesh.int_algorithm == "trapezoidal"
        return trapz(mesh.z_grid, F) / (b - a)
    elseif mesh.int_algorithm == "spline"
        grid = range(a, b, length = length(F))
        spl  = cubic_spline_interpolation(grid, F)
        return quadgk(z -> spl(z), a, b)[1] / (b - a)
    else
        error("Integration method $(mesh.int_algorithm) not supported. Use \"trapezoidal\" or \"spline\".")
    end
end

"""
Integral of y with respect to x using the trapezoidal rule.
"""
function trapz(x, y)
    s = zero(eltype(y))
    for i in 1:length(x)-1
        s += (x[i+1] - x[i]) * (y[i+1] + y[i]) / 2
    end
    return s
end

end # module
