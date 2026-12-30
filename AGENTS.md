<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Guide for software agents using ContinuationManifolds.jl

This guide explains how an autonomous software agent builds, continues, verifies, and exports multi-dimensional solution manifolds, global two-dimensional invariant surfaces, high-order Fourier–Taylor bundle charts, and quasi-periodic invariant tori using `ContinuationManifolds.jl` without relying on visual plots. Every routine returns structured named results, checks dimensional and topological validity explicitly, and preserves the element type of the supplied state and parameters (`Float32`, `Float64`, `Double64`, and `BigFloat`).

## Scope boundary and dependencies

Use `ContinuationManifolds.jl` strictly for computational differential geometry of multi-dimensional implicit solution manifolds (`k ⩾ 2`), global two-dimensional invariant manifolds of equilibria and periodic orbits, local Taylor and Fourier–Taylor manifold parameterizations with chart-coupled connecting orbits, quasi-periodic invariant tori and Arnol'd resonance tongues with normal-bundle stability diagnostics, and certified `PLY`/`OBJ`/`VTU` surface-mesh interchange. Core runtime dependencies are `WaterWaveBase`, `WaveContinuation`, `WaveOrbits`, `AbstractFFTs`, `FFTW`, and `LinearAlgebra`. One-parameter curve continuation lives in `WaveContinuation`, one-parameter differential orbits live in `WaveOrbits`, and linear spectral PDE stability lives in `WaveStability`.

## Choosing the right engine

Select the geometric tool matching the mathematical object before writing code:

1. **Two-parameter or `k`-parameter solution sheets (`Φ(u) = 0`, `k ⩾ 2`)**: wrap the problem in `ManifoldProblem` with optional `DomainBox` bounds and call `continue_manifold(prob, x0, p0, Atlas2D(...))` or `AtlasKD(k; ...)`. Always initialize with an enclosing polygon or cube (`init_enclosing_polygon`, `init_enclosing_cube`); never use an inscribed cube, whose vertices lie on the working sphere and produce an empty frontier. Extract surfaces with `atlas_mesh`, contours with `extract_levelset`, and folds or cusps with `extract_fold_curves`.
2. **Global two-dimensional stable and unstable manifolds (`W^s`, `W^u`)**: build a `LaunchCurve` with `equilibrium_launch_curve` (`mode = :circle`, `:ellipse`, or `:lyapunov` for nonnormal matrices) or `cycle_launch_curve` (handling orientable and twisted Möbius double covers automatically). Use `continue_orbit_manifold` for equal-time, equal-arclength, or Poincaré-section ribbons, and `grow_geodesic_manifold` with `KrauskopfOsingaAlgorithm` for nearly equidistant geodesic level sets.
3. **High-order local invariant manifolds and connecting orbits**: use `parameterize_equilibrium_manifold` (and `verify_chart_contraction` for quantitative error-radius checks) at hyperbolic equilibria, and `floquet_normal_form` followed by `parameterize_periodic_manifold` at hyperbolic periodic orbits. Check `invariance_defect` and couple outgoing and incoming charts directly with `solve_manifold_connection`.
4. **Quasi-periodic invariant tori, Arnol'd tongues, and normal stability**: use `TorusCollocationProblem` with odd `n_angles = 2M + 1` (`solve_torus_collocation`, `continue_torus_collocation`, `neimark_sacker_torus_seed`, `torus_atlas_problem`), or direct spectral `MapTorusProblem` / `FlowTorusProblem` (`solve_map_torus`, `solve_flow_torus`, `torus_spectral_diagnostics`). When rotation locks at rational `p / q`, switch to `ArnoldTongueProblem` (`solve_resonant_cycle`, `locate_resonance_fold`, `continue_arnold_tongue`). Assess normal dynamics with `torus_stability`, `torus_lyapunov_exponents`, and `reduce_torus_bundle`, never inferring reducibility from a circular transfer spectrum alone.
5. **Surface topology certification and mesh export**: convert results to `ManifoldMesh` via `atlas_mesh`, `manifold_mesh`, or `torus_mesh`, verify `mesh_diagnostics(mesh)` (Euler characteristic, boundary loops, nonmanifold edges, pinched vertices, self-intersections), and export with `write_ply`, `write_obj`, or `write_vtu`.

```julia
using ContinuationManifolds

prob, x0, p0 = sphere_manifold_problem(2)
atl = continue_manifold(prob, x0, p0, Atlas2D(; radius = 0.35, max_charts = 300))
mesh = atlas_mesh(atl)
diag = mesh_diagnostics(mesh)
@assert atl.status == :exhausted && diag.euler_characteristic == 2 && diag.n_boundary_edges == 0
```

## Diagnostic checklist

Always verify `atl.status` and `isempty(atl.unresolved)` on atlases, verify `diag.n_nonmanifold_edges == 0` and `diag.n_pinched_vertices == 0` before exporting a surface, verify `sol.converged` and `sol.residual_norm` on tori and connecting orbits, confirm `reducible == :reduced` before reading constant normal multipliers from a bundle reduction, and check `invariance_defect` before using a truncated Fourier–Taylor chart as a connecting-orbit shell. For complete assertion-checked workflows, read `docs/build/llms.txt`, `docs/build/*.md`, or run the five tutorials under `docs/examples/`.
