<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ContinuationManifolds.jl

Computational differential geometry of multi-dimensional implicit solution manifolds (`k ⩾ 2`), global two-dimensional invariant manifolds via orbit-segment continuation and geodesic level sets, high-order equilibrium and periodic-orbit Fourier–Taylor parameterizations via Floquet normal forms, chart-coupled connecting orbits, quasi-periodic invariant tori with Arnol'd resonance tongues and normal-bundle stability, and `WaterWaveBase`-compliant surface-mesh interchange in Julia.

## Purpose and scope

One-dimensional path following traces curves `s ↦ (u(s), p(s))` through parameter space, whereas multi-parameter wave sheets, two-dimensional phase-space separatrices, periodic-orbit invariant bundles, and quasi-periodic wave tori require computational differential geometry. The library `ContinuationManifolds.jl` sits in Layer 3 of the WaterWaveLab Julia ecosystem directly above `WaterWaveBase.jl`, `WaveContinuation.jl`, and `WaveOrbits.jl`, preserving generic floating-point precision (`Float32`, `Float64`, `Double64`, and `BigFloat`) across four clean-room pure-Julia geometric engines:

- **Two- and `k`-dimensional solution-manifold atlases (`Atlas2D` and `AtlasKD`)**: orthogonal tangent frames with corrected Procrustes alignment (Allgower and Georg 2003, p. 236), multi-column bordered lifts via `BEMBordered` and `KrylovBordered` (Govaerts 2000; Saad and Schultz 1986), enclosing polygons and `k`-cubes with Sutherland–Hodgman and rank-based polytope clipping (Dankowicz and Schilder 2013, Part III; Henderson in Krauskopf et al. 2007, Chapter 3; Sutherland and Hodgman 1974), monitor domain boxes, primal and dual simplicial meshing, level sets, fold and cusp curves, and two-parameter deep-water capillary and resonant Kawahara Wilton-ripple wave sheets (Crapper 1957; Kawahara 1972; Creedon 2026).
- **Global two-dimensional invariant manifolds (`KrauskopfOsingaAlgorithm`)**: equilibrium circle, speed-scaled ellipse, and guaranteed-outgoing Lyapunov launch curves, orientable and double-cover Möbius periodic-orbit bundles, fixed-time, fixed-arclength, and Poincaré-section orbit-segment continuation via `WaveOrbits.jl`, geodesic level-set marching with adaptive curvature and tangential spacing control, section intersections, and quadratic grazing tangencies (Krauskopf and Osinga 2003; Krauskopf et al. 2005, 2007; England, Krauskopf, and Osinga 2005, 2007).
- **Fourier–Taylor invariant-manifold parameterizations and connecting orbits**: equilibrium Taylor charts with corrected homological sign, internal resonances, Jordan blocks, and quantitative contraction radius certification (Cabré, Fontich, and de la Llave 2003, 2005; van den Berg, Mireles James, and Reinhardt 2016; Reinhardt and Mireles James 2019); double-cover Floquet normal forms and periodic-orbit Fourier–Taylor charts with resonance compatibility handling (Castelli, Lessard, and Mireles James 2015); and chart-coupled cycle-to-cycle and equilibrium-to-cycle connecting orbits via `WaveOrbits` collocation.
- **Quasi-periodic invariant tori, Arnol'd tongues, normal stability, and surface-mesh interchange**: odd-grid exact Fourier translation matrices, multi-segment Fourier–collocation torus continuation and Neimark–Sacker startup (Dankowicz and Schilder 2013, Section 9.2; Schilder, Osinga, and Vogt 2005; Schilder and Peckham 2007), direct spectral map and flow torus solvers with analytic strip-width diagnostics (Haro and de la Llave 2006; Huguet, de la Llave, and Sire 2012; Gramstad and Trulsen 2011; Baldi et al. 2018), bordered Arnol'd tongue fold continuation (Kuznetsov 2023), discrete transfer spectra, QR Lyapunov exponents, and iterative bundle reduction distinguishing reducible from non-reducible cocycles (Jorba 2001), plus certified `ManifoldMesh` extraction and pure-Julia `PLY`, `OBJ`, and `VTU` v2.2 writers and readers (Schroeder, Avila, and Hoffman 2000).

## Installation

Use Julia 1.10 or later. Run this command once from any folder to add the WaterWaveLab Julia registry and install `ContinuationManifolds`.

```sh
julia --project=@manifolds -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add("ContinuationManifolds")'
```

Start Julia with `julia --project=@manifolds`. The [manual](https://waterwavelab.org/docs/ContinuationManifolds/manual.pdf) proves every algorithm, literature correction, and benchmark, and the [online pages](https://waterwavelab.org/docs/ContinuationManifolds/) provide searchable documentation, plain-text copies for AI agents, an eight-formulation model catalogue, and five progressive five-act illustrated and animated tutorials.

## Quick start

Cover the two-parameter exact deep-water capillary wave sheet of Crapper (1957) with `Atlas2D`, extract its triangulated mesh, and check the surface topology.

```julia
using ContinuationManifolds

prob, x0, p0 = crapper_sheet_problem()
atl = continue_manifold(prob, x0, p0, Atlas2D(; radius = 0.08, max_charts = 180))
mesh = atlas_mesh(atl)
diag = mesh_diagnostics(mesh)
(status = atl.status, charts = length(atl.charts), chi = diag.euler_characteristic)
```

## Documentation, tutorials, and testing

The library ships synchronized human and agent documentation: a downloadable Typst mathematical manual (`docs/build/manual.pdf`, with complete proofs, twelve verified primary-literature corrections, and multi-precision benchmarks), searchable online web pages with plain-text copies (`docs/build/*.md`), an eight-formulation model catalogue (`docs/models.json`), an agent guide ([AGENTS.md](AGENTS.md)), a machine-readable overview ([llms.txt](llms.txt)), and five progressive five-act assertion-checked tutorials (`docs/examples/tut_atlas_waves.jl`, `tut_global_manifolds.jl`, `tut_floquet_parameterization.jl`, `tut_invariant_tori.jl`, and `tut_torus_stability_mesh.jl`). Run `make test` for the full verification suite, `make tutorials` to execute all five tutorials standalone, and `make measure docs check` to regenerate numerical tables, vector figures, synchronized animations, web pages, and the PDF manual.

## Licensing and support

The package is released under the GNU Affero General Public License v3.0 only ([LICENSE](LICENSE)), with an optional commercial licence available for closed-source distribution ([COMMERCIAL.md](COMMERCIAL.md)). Voluntary support options are described in [SUPPORT.md](SUPPORT.md), citation metadata live in [CITATION.cff](CITATION.cff), and validation evidence is summarised in [VALIDATION.md](VALIDATION.md).
