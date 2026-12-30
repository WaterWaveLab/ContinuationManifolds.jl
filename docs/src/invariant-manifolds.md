<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Global two-dimensional invariant manifolds

Follow a surface away from an equilibrium or a periodic orbit, measure intrinsic distance along it and locate a crossing or a grazing contact with a section.

Use an autonomous field `f(x,p)` and supply `jacobian(x,p)` when available. Choose state units before computing distances. The solvers use the Euclidean norm of the supplied coordinates. See [invariant-manifolds](@manual) for the derivations and the [global surfaces tutorial](tutorial-global-manifolds.md) for runnable examples.

## Choose a launch curve

Set `side=:unstable` for forward growth or `side=:stable` for backward growth. Pass the same choice to the launch and growth calls. An equilibrium needs exactly two real dimensions on that side and no centre direction. The circle uses an orthonormal basis. The ellipse of Krauskopf and Osinga in [Krauskopf2007](@cite) uses independent real eigenlines scaled by inverse speed. For a strongly nonnormal linearization choose `mode=:lyapunov`. See [thm-outgoing-ellipse](@manual) for its outward crossing property.

At a cycle, select one real transverse Floquet line on the requested side. The launch parameter is physical time along the core, while an equilibrium launch uses radians. A negative multiplier makes the offset change sign after one turn. The curve then closes after two turns as described in [prop-cycle-seam](@manual). Evaluate a launch `c` at `c(t)` and its derivative at `c.deriv_fn(t)`. Its `radius` sets the scale. Check `min_distance` and `max_distance` for the actual offset range, sampled in the periodic case.

```@docs
AbstractInvariantManifold
LaunchCurve
equilibrium_launch_curve
cycle_launch_curve
```

## Follow trajectories to a prescribed event

Choose `mode=:fixed_time` for elapsed time, `:fixed_arclength` for length travelled along each orbit or `:section` for an endpoint on `section(x)=0`. In the last case `target` estimates the initial time and the selected hit can be a later return. The family uses the unit interval with positive physical duration ``H`` as an auxiliary unknown. For growth sign ``s=\pm 1`` the length constraint of Krauskopf and Osinga in [Krauskopf2007](@cite) reads

```math
u'(\tau)=sHf(u(\tau),p),  L=H\int_0^1\lVert f(u(\tau),p)\rVert d\tau .
```

Uniform sampling corrects at prescribed launch parameters. Choose `sampling=:arclength` to keep the continuation steps as the family folds. This choice concerns spacing along the solution family and is independent of the physical length constraint. Inspect `converged`, `launch_params`, `flight_times`, `arclengths` and the columns of `endpoints`. A failed initial solve or a tangent section hit raises an error. A later failed correction can leave a partial family.

```@docs
OrbitManifoldFamily
continue_orbit_manifold
```

## Grow rings at nearly equal intrinsic distances

For the shortest distance across the surface, use the geodesic level sets of [Krauskopf2003](@cite). Each new vertex solves an orbit problem with a normal plane and a prescribed chord length. The ring field `parents` stores one-based positions of geometric footpoints. The field `launch_coords` stores the starts of the arriving orbits, which can be far away on a rotating surface.

[The left panel compares equal time, equal orbit length and equal intrinsic distance from a common launch circle for the field (x, 2y, −z). The right panel shows the rate of change of squared radius in each launch coordinate system under nonnormal shear. The flow crosses the Euclidean circle inward at some angles and the Lyapunov ellipse outward at every angle.](@drawing:invman_geodesic)

Set `alpha_max` in radians and `delta_alpha_max` in units of step times angle. Use `delta_min` and `delta_max` to control spacing along the front. The first ring retains the launch points, including their unequal distances on an ellipse. The field `radius` starts at the launch scale and accumulates normal chord lengths. Check radial steps, edge lengths, launch radius and collocation resolution independently. See [thm-geodesic-ring](@manual) for the local approximation and its limits.

A result with `status=:complete` reached the requested radius. The value `:unresolved` signals that twelve doublings could not resolve the initial edges or core sag. The value `:step_limit` leaves the accepted rings available for inspection. With `strict=false` a solved ring at the step floor may exceed a turn limit and produce `:relaxed`. Inspect `metadata[:rejections]` and the starting ring indices in `metadata[:fronts]`. A cycle can have two separate fronts.

```@docs
KrauskopfOsingaAlgorithm
GeodesicRing
GeodesicManifold
grow_geodesic_manifold
```

## Inspect the triangulation

A geodesic surface includes its core. A mesh of continued trajectories covers only the sampled orbit segments. The latter closes across the launch seam only for a complete uniform family with at least three samples. A projection can select three coordinates, apply a matrix or map each point. Use the unprojected geometry to assess intersections. See [prop-ring-topology](@manual) for the edge counts that distinguish a disk, a cylinder and a Möbius band.

```@docs
manifold_mesh
```

## Locate sections and grazing contacts

For a regular scalar section ``g=0``, pass `f` and `p` to recover forward-time normal velocities. The zero tolerance scales with the maximum absolute section sample. Use `atol` to set an absolute floor in section units. An identically zero sample cannot distinguish a curve. The field `segments` indexes columns of `points`. An entry of `grazing` marks a small velocity at an edge hit. Refinement bisects bracketed mesh edges and can miss interior contacts. The section continuation approach of [England2005](@cite) provides a way to follow individual hits.

To locate a tangency, supply the launch, `g` and its gradient `dg`. The solver frees the launch parameter and time, imposing both a hit and zero normal velocity. Check `converged`, `quadratic` and `second_derivative`. A fold also requires variation across the family as proved in [prop-grazing-fold](@manual).

```@docs
section_intersection
detect_grazing_tangency
```
