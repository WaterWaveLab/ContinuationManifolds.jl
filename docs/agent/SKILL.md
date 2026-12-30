---
name: continuation-manifolds
description: Compute multi-dimensional solution manifolds (Atlas2D and AtlasKD), global two-dimensional invariant manifolds, equilibrium and periodic-orbit Fourier–Taylor parameterizations, chart-coupled connecting orbits, quasi-periodic invariant tori with Arnol'd tongues and normal stability, and PLY/OBJ/VTU meshes in Julia with ContinuationManifolds.
---
<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Compute continuation manifolds, invariant surfaces, and invariant tori

Use Julia 1.10 or later with `ContinuationManifolds` installed (see [README.md](../../README.md)). Consult the [built plain-text reading list](../build/llms.txt), the [built Markdown tutorials](../build/tutorial-atlas-waves.md), the [worked programs](../examples), the [numerical checks](../../VALIDATION.md), and the [mathematical manual](../manual/manual.typ) (or the online pages at `https://waterwavelab.org/docs/ContinuationManifolds/`).

## Multi-dimensional solution manifolds (`Atlas2D` and `AtlasKD`)

Define a `ManifoldProblem` with intrinsic dimension `k ⩾ 2` and optional `DomainBox`, then run `continue_manifold(prob, x0, p0, Atlas2D(...))` or `AtlasKD(k; ...)`. Extract a `ManifoldMesh` via `atlas_mesh`, oriented level curves via `extract_levelset`, and fold or cusp curves via `extract_fold_curves`. Use `crapper_sheet_problem` and `kawahara_wilton_problem` as nonlinear water-wave benchmarks.

## Global two-dimensional invariant manifolds and Fourier–Taylor charts

Seed an equilibrium or periodic orbit with `equilibrium_launch_curve` (`:circle`, `:ellipse`, or `:lyapunov`) or `cycle_launch_curve` (orientable or Möbius double cover), continue ribbons via `continue_orbit_manifold`, or march geodesic rings via `grow_geodesic_manifold`. Compute local charts with `parameterize_equilibrium_manifold` (certified via `verify_chart_contraction`) or `floquet_normal_form` plus `parameterize_periodic_manifold`, verify `invariance_defect`, and couple outgoing and incoming shells with `solve_manifold_connection`.

## Quasi-periodic invariant tori, Arnol'd tongues, and mesh interchange

Solve two-tori with odd-grid `TorusCollocationProblem` (`solve_torus_collocation`, `continue_torus_collocation`, `neimark_sacker_torus_seed`) or direct spectral `MapTorusProblem` / `FlowTorusProblem` (`solve_map_torus`, `solve_flow_torus`, `torus_spectral_diagnostics`). Trace locked `p:q` tongues via `ArnoldTongueProblem` (`locate_resonance_fold`, `continue_arnold_tongue`). Check stability via `torus_stability`, `torus_lyapunov_exponents`, and `reduce_torus_bundle`, verify geometry with `mesh_diagnostics`, and export with `write_ply`, `write_obj`, and `write_vtu`.
