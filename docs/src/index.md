<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ContinuationManifolds.jl

Compute multi-dimensional implicit solution manifolds, global two-dimensional invariant manifolds, high-order Fourier–Taylor parameterizations of equilibria and periodic orbits, quasi-periodic invariant tori with Arnol'd resonance tongues, and certified surface meshes in generic precision.

When two or more physical parameters vary together, or when the object of interest is an entire two-dimensional separatrix or quasi-periodic invariant torus, one-dimensional curve tracing is no longer enough. The library `ContinuationManifolds` sits in Layer 3 of the WaterWaveLab suite directly above `WaterWaveBase`, `WaveContinuation`, and `WaveOrbits`, providing clean-room, arbitrary-precision computational differential geometry for nonlinear waves and dynamical systems.

## Install

Use Julia 1.10 or later. Run these lines once in Julia to create a shared environment for the examples. Skip any registry you have already added.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("manifolds"; shared = true)
Pkg.add(["ContinuationManifolds", "WaveContinuation", "WaveOrbits", "DoubleFloats"])
```

Start the examples with `julia --project=@manifolds`. The library builds directly on `WaveContinuation` for bordered solvers and `WaveOrbits` for orbit-segment boundary-value problems, and preserves `Float32`, `Float64`, `Double64`, and `BigFloat` precision throughout.

## First two-parameter manifold

Trace a two-parameter sheet of exact deep-water capillary waves from [Crapper1957](@cite) with [`Atlas2D`](@ref) and [`continue_manifold`](@ref), extract a conforming triangulated surface with [`atlas_mesh`](@ref), and check its topology with [`mesh_diagnostics`](@ref).

[first](@example)

See [quickstart](@manual) for the mathematical setup and [overview](@manual) for the full roadmap of the manual.

## Choose a tutorial

Every tutorial is a standalone five-act Julia script under `docs/examples/` verifying hand predictions, controlled breakdowns, principled recoveries, and physical water-wave or dynamical applications.

[Left: clipped polygonal chart atlas covering the Whitney folded cubic sheet through its fold curve and cusp. Right: meridian rings and outer seam of an unsheared quasi-periodic two-torus mesh.](@drawing:hero_manifolds)

Start by tracing [two-parameter wave sheets, folds, and three-dimensional atlases](tutorial-atlas-waves.md) on spheres, Whitney cusps, deep-water capillary waves, and resonant Kawahara Wilton ripples. Next, grow [global two-dimensional invariant manifolds](tutorial-global-manifolds.md) on rotating paraboloids, the Lorenz saddle, Poincaré sections, and twisted Möbius cycle bundles. Then construct [Floquet normal forms, Fourier–Taylor charts, and connecting orbits](tutorial-floquet-parameterization.md) with rigorous contraction bounds and exact heteroclinic flights. Follow with [quasi-periodic invariant tori and Arnol'd tongues](tutorial-invariant-tori.md) across Neimark–Sacker births, interval-certified resonance folds, and crossing or bichromatic water-wave tori. Conclude with [normal-bundle stability, reducibility, and surface-mesh interchange](tutorial-torus-stability-mesh.md) across standard-map strip breakdown, non-reducible rotation cocycles, and PLY, OBJ, and VTU export. See [tutorials](@manual) for the complete sequence.

## Find a solver

Use [two-dimensional solution manifolds (`Atlas2D`)](atlas2d.md) for clipped polygonal atlases, Procrustes frame transport, bordered lifts, level sets, and fold curves, and [higher-dimensional polytope atlases (`AtlasKD`)](atlaskd.md) for general enclosing `k`-cubes, nonsimple edge clipping, and three-manifolds. Use [global two-dimensional invariant manifolds](invariant-manifolds.md) for Lyapunov launch ellipses, orbit-segment continuation, Krauskopf–Osinga geodesic rings, and Poincaré sections. Use [Fourier–Taylor parameterizations and connections](parameterization.md) for equilibrium and double-cover periodic charts, rigorous contraction radii, and chart-coupled connecting orbits. Use [quasi-periodic invariant tori and Arnol'd tongues](invariant-tori.md) for odd-grid multi-segment collocation, direct spectral invariance, resonance folds, and normal-bundle reducibility, and [surface meshes and interchange](mesh-export.md) for `ManifoldMesh` topology certification and `WaterWaveBase`-compliant PLY, OBJ, and VTU writers and readers.

## Formulations at a glance

The [model catalogue](models.md) states every governing system, symbol table, invariant, exact benchmark, and verified primary source. See [models](@manual) for the full derivations.

[models](@models)

## Shared notation

Dimensionless benchmarks carry unit `1`, and every solver preserves dimensional units whenever physical equations and metric weights are passed.

[manifolds](@notation)

## Julia help

```@docs
ContinuationManifolds.ContinuationManifolds
```
