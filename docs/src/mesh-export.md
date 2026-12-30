<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Surface meshes and interchange

Extract a periodic surface, test its topology and geometry, and choose a file format that preserves the coordinates, normals and physical fields you need.

## Store points and cells

The unstructured representation of [Schroeder2000](@cite) separates geometry from incidence. Supply a matrix with three rows, one column per vertex, and an upward third coordinate. Store one-based vertex numbers consecutively in `connectivity`. Each entry of `offsets` is the cumulative length through that cell. A pair of triangles has offsets `[3,6]`. The five cell kinds are `:vertex`, `:line`, `:triangle`, `:quad` and `:tetra`.

See [sec-mesh-contract](@manual) for the translation between in-memory and file indices. The accessor `cell_vertices` returns a view. Copy it before changing a face for an experiment.

```@docs
ManifoldMesh
n_vertices
n_cells
cell_vertices
```

## Close the correct seam

The trajectory coordinates in [Dankowicz2013](@cite) drift by ``\rho`` turns over a return. For a collocated [torus](invariant-tori.md), undo this drift before joining the two edges of the rectangle.

```math
K(a,2\pi\tau)=u(a-2\pi\rho\tau,\tau).
```

The grid contains each angle once. A direct flow solution already uses rectangular angles. A map circle alone supplies only one angular coordinate. Pass a projection from one state to three coordinates when the state dimension differs from three. A projection can introduce intersections even when the original torus is embedded. See [prop-mesh-seam](@manual). Choose `faces=:triangle` or `faces=:quad`. The `fields` dictionary accepts scalar functions of the original state or vertex arrays with the first angle varying fastest. The mesh includes outward unit `normals`.

For other surfaces pass one triangle or quadrilateral per column. The option `orient_outward=true` requires a closed orientable surface. A zero or cancelling sum of incident area vectors prevents normalisation.

```@docs
surface_mesh
torus_mesh
vertex_normals
```

## Check the topology before interpreting the volume

A closed triangular torus sampled on ``n_a`` by ``n_b`` nodes has ``V=n_a n_b`` vertices, ``3V`` edges and ``2V`` triangles. The Euler characteristic of a connected orientable surface of genus ``g`` with ``b`` boundary loops is

```math
\chi=V-E+F=2-2g-b.
```

Use `mesh_diagnostics` to check vertex links as well as edge counts. Two closed shells can share a single vertex without sharing an edge. Both `mesh_volume` and automatic outward orientation reject this pinch. The test in [thm-mesh-link](@manual) explains why. The field `orientable` tests the supplied winding. The field `can_orient` asks if reversing some faces could restore it.

Inspect `degenerate_cells`, `normal_consistency` and `self_intersections` separately. A skipped intersection check returns `nothing`. An empty list records the result of a numerical contact test. For a tetrahedral complex the surface tests apply to its boundary. The list `pinched_vertices` uses original vertex numbers. The entries `metadata[:skin_vertex_map]` and `metadata[:skin_face_map]` identify original vertices and parent cells for the boundary. The local face number is opposite the local vertex of that number.

```@docs
boundary_edges
euler_characteristic
mesh_diagnostics
```

## Measure the projected region

Area has units of length squared and signed volume has units of length cubed when all three coordinates are lengths. Face reversal changes the sign of volume. Each closed shell uses its own local origin. Preserve inward winding on cavity walls to subtract their volume. An open shell has no enclosed volume. For a closed surface with intersections the signed sum may include cancellations. See [prop-mesh-measures](@manual) for the formulas and [thm-mesh-rate](@manual) for a refinement test on a circular torus.

```@docs
mesh_area
mesh_volume
```

## Preserve fields when saving

The ASCII profiles in [sec-mesh-contract](@manual) follow the WaterWaveBase schemas. Supply a stream or a path. A path write replaces its destination only after writing the temporary file successfully. The profiles preserve `Float32` and `Float64`. Converting `Double64` or `BigFloat` requires `allow_lossy=true`. The readers expect these profiles and reject unsupported structures. Keep units and projection parameters with the data separately.

| Format | Vertex indices | Normals and scalar fields |
| --- | --- | --- |
| PLY | Zero based | Supply normals. Optional vertex fields are `phi`, `speed`, `curvature` and `pressure`. |
| OBJ | One based | Match position and normal indices. Omit scalar fields. |
| VTU | Zero based | Request `include_normals=true` for normals. Use named point and cell scalars. |

The function `write_vtu` accepts point scalars `elevation`, `potential`, `pressure` and `bathymetry`, and cell scalars `depth`, `vorticity`, `level` and `block_id`. The schema reserves `velocity` for a vector. A single scalar cannot represent it. See the [round-trip example](tutorial-torus-stability-mesh.md) for a check of all three formats.

```@docs
write_ply
read_ply
write_obj
read_obj
write_vtu
read_vtu
```
