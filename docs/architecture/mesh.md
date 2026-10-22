# Mesh

The mesh layer (`src/mesh/Mesh_module.jl`) provides a **finite-difference, node-based** spatial discretization of the tank along the vertical (z) axis, used independently for the liquid and vapour phases. There are no cells, faces, `dz` arrays or `n_cells` fields — that vocabulary belongs to a finite-volume scheme, which this is not.

## Types

### `Mesh`

The mesh type is `struct Mesh`, defined in the `Mesh_module` submodule.

- **Fields:**
    - `n_z::Int` — number of nodes.
    - `z_grid::Vector{Float64}` — uniform node coordinates on the dimensionless domain `[0, 1]`.
    - `D1::Matrix{Float64}` — `n_z × 3` finite-difference stencil for the first derivative with respect to the dimensionless coordinate.
    - `D2::Matrix{Float64}` — `n_z × 3` stencil for the second derivative.
    - `int_algorithm::String` — the quadrature rule used by `field_average`.

!!! note
    `Mesh1D` is a **constructor function** that returns a `Mesh`, not a separate type.

## Functions

### `Mesh1D`

```julia
Mesh1D(n_z::Int = 100; int_algorithm::String = "trapezoidal") -> Mesh
```

Builds a uniform node grid on `[0, 1]` and the associated `D1`/`D2` stencils.

- **Arguments:**
    - `n_z::Int` — number of nodes. Default: `100`.
    - `int_algorithm::String` — `"trapezoidal"` or `"spline"`, used by `field_average`. Default: `"trapezoidal"`.
- **Returns:** a `Mesh`.
- **Stencil rows:**
    - Interior row `i` applies to `F[i-1:i+1]`.
    - Row 1 is a fixed one-sided stencil `[-1.5, 2.0, -0.5]` for `D1` (and `[1, -2, 1]` for `D2`).
    - Row `n_z` comes from `fdnu_coeff` with a backward stencil.
- **Units:** the coordinate is dimensionless. Physical derivatives require dividing by the phase height `L` (`L_wet` or `L_dry`), and by `L²` for the second derivative:

```julia
dFdz = (1 / L) * sum(mesh.D1[i, :] .* F[i-1:i+1])
```

### `field_average`

```julia
field_average(mesh::Mesh, F) -> scalar
```

Returns the spatial mean of a nodal field `F` over the dimensionless domain `[0, 1]` — not a node-to-face or face-to-node interpolation.

- **Arguments:**
    - `mesh::Mesh` — the mesh (first argument).
    - `F` — the nodal field to average.
- **Returns:** `F[1]` if `length(F) == 1`; otherwise the trapezoidal-rule average (`"trapezoidal"`), or a cubic spline integrated with `QuadGK` (`"spline"`), according to `mesh.int_algorithm`.
- **Errors:** any other `int_algorithm` value raises an error at this call.

### `fdnu_coeff`

```julia
fdnu_coeff(a1, a2, a3, order)
```

Computes finite-difference stencil coefficients from the relative positions `a1, a2, a3` of the three stencil points, for `order` 1 or 2 (any other `order` errors). Not re-exported; call it as `Cryoevap.Mesh_module.fdnu_coeff`.

## See also

- [Initialization](init_tank.md)
- [API Reference](../api.md)
