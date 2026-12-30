<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Following a two-parameter solution sheet

Follow a family through a fold, distinguish states with the same controls and extract a curve at a prescribed wave steepness.

Try the [worked examples](tutorial-atlas-waves.md) first. The unit sphere has one connected surface, yet projecting onto two coordinates hides the distinction between its hemispheres. The atlas follows the full state. See [atlas2d](@manual) for the geometry.

## Choose the unknowns and the domain

Pack the state and the final scalar parameter as `[x; p]`. A regular two-dimensional sheet in ``\mathbb{R}^n`` needs ``n-2`` independent scalar equations, including any fixed monitor equations. An active monitor measures an output. It can restrict the region of interest without adding an equality, following [Dankowicz2013](@cite).

Pass a residual `(x,p) -> vector` or a `ZeroProblem` from `WaveContinuation`. For a state of length `n` and a residual of length `m`, return the pair `(Jx,Jp)`. The state Jacobian is an `m×n` matrix and the parameter column is a vector of length `m`. The residual constructor also accepts an `m×1` matrix for `Jp`. Choose compatible units or scale each coordinate by its characteristic size before measuring distances. See [sec-atlas-lift](@manual).

A box accepts positive indices into the packed point, the parameter name, active monitor names or scalar functions of the packed point. An index outside the packed point raises `ArgumentError`. Each interval contributes the lower then the upper inward distance. A negative value marks a violated bound. The algorithm's `domain_box` replaces the problem box when supplied.

```@docs
AbstractManifoldAlgorithm
AbstractManifoldAtlas
ManifoldProblem
DomainBox
boundary_distances
in_domain
```

## Lift a step and transport a frame

The columns of ``Q_i`` span the nullspace of the full Jacobian and satisfy ``Q_i^T W Q_i=I``. The lift holds tangent coordinates fixed while correcting the normal displacement. A rank loss at the seed prevents the construction. Reject a trial with `converged == false` before using its tangent.

A dense bordered solve reuses one factorization for the transported columns. The elimination of [Govaerts1991](@cite) and the multiple-border treatment in [Govaerts2000](@cite) motivate this choice. For large corrections the iterative method of [Saad1986](@cite) can use Jacobian actions. Initial frame construction still requires a Jacobian.

Supply a reference frame to remove arbitrary rotations. See [rem-allgower-procrustes](@manual) for the factor order when applying [Allgower2003](@cite). The principal angles are in radians. The centre curvature proposes a radius, and individual lifts test the proposal. See [prop-atlas-radius](@manual) for the extra hypothesis needed for a uniform bound.

```@docs
ManifoldChart
compute_tangent_frame
transport_tangent_frame
principal_angles
chart_lift
chart_curvature
chart_radius_proposal
```

## Start a frontier and cut a polygon

Choose an enclosing square. Every corner of an inscribed square lies on the working circle and offers no step beyond it. See [prop-enclosing-cube](@manual).

For a neighbouring centre projected to ``d`` in the current tangent plane, keep

```math
d^T s \leqslant \frac{\lVert d\rVert^2+R_i^2-R_j^2}{2}.
```

The ordered cut of [Sutherland1974](@cite) preserves the boundary order. The returned polygon owns its vertices even when the cut removes nothing. A positive support identifies a neighbouring chart, a negative one a physical boundary and zero an artificial wall. Each outgoing edge starts at the vertex with the same index. A neighbour cut needs a strictly positive right-hand side. A physical boundary may pass through the centre. See [rem-henderson-bisector](@manual) for the sign when both sites have nonzero coordinates.

```@docs
PolygonCell
init_enclosing_polygon
clip_polygon
```

## Follow one connected component

Start with a regular seed in the domain. The covering of [HENDERSON2002](@cite) is described by Henderson in [Krauskopf2007](@cite). Here each accepted neighbour also passes two lift comparisons in full state space. To find a disconnected component, start again on that component.

The status `:exhausted` means that no sampled frontier remains. The status `:domain_boundary` records a completed search with boundary contact. Inspect `metadata[:boundary_hits]` for crossings. A result with `:max_charts` retains a frontier in `metadata[:frontier]`. Inspect `unresolved` for `:failed` and check scaling, rank and the radius limits before retrying. Exhaustion alone cannot exclude a missed component.

Query overlaps with `chart_neighbors`. A query with `locate_chart` returns `nothing` if no tested inverse agrees with the supplied point.

```@docs
Atlas2D
ManifoldAtlas2D
continue_manifold
chart_neighbors
locate_chart
```

## Turn the cover into a surface

Use `mode=:primal` for a subdivision through shared edges and corners. Choose `mode=:dual` for a coarser mesh joining centres on a closed sheet. The latter requires `:exhausted`. Check `metadata[:skipped]`, `metadata[:boundary_facets]` and `metadata[:nonmanifold_facets]` before interpreting an area. See [sec-atlas-mesh](@manual) and the [mesh diagnostics](mesh-export.md).

A projection receives the full packed point and must return three coordinates. The default takes the first three. Recover the original columns from `metadata[:full_points]`. A field such as `vertex_fields=Dict(:height => last)` is evaluated on those columns.

[The sphere's equator lies inside the projected torus centres. The area error can stay flat while curvature limits the working radius. The dotted line shows a quadratic reference slope.](@drawing:atlas_sphere_torus)

```@docs
atlas_mesh
```

## Separate a level curve from a fold

A level curve holds one scalar fixed. Pass a function of the packed state, a coordinate index or a monitor name. Each chain in `polylines` contains packed points. The default zero tolerance scales with the largest absolute difference from the level at the vertices. Set `atol` to a finite nonnegative value to impose an absolute floor in the same units as the observable. When every vertex matches the level, all triangles are flat and no curve is returned. Inspect `metadata[:junctions]` and `metadata[:flat_triangles]`. Refining crossings improves their positions, but a small loop wholly inside a triangle can go undetected.

A fold concerns a pair of observables. Pass a map to two controls and optionally a two-row `obs_jacobian`. The default map is `problem.observable` when it has two outputs. Inspect `curves`, `cusps` and `metadata[:rank_zero]`, then compare with a finer atlas. See [sec-atlas-fold](@manual) for the nondegeneracy tests and [sec-atlas-capillary](@manual) for the fixed-steepness curve of [Crapper1957](@cite).

[The marked point on the cubic represents three states. The capillary profiles plot depth in wavelength units, with larger depths higher on the page. The steepest profile lies outside the continuation box.](@drawing:atlas_waves_folds)

```@docs
extract_levelset
extract_fold_curves
```
