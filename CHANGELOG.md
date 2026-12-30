<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.0 - 2026-12-31

- Initial public release of `ContinuationManifolds.jl` under `AGPL-3.0-only` with an optional commercial licence through Eudaemonic Enterprises Inc.
- Added two- and `k`-dimensional implicit solution-manifold continuation (`Atlas2D` and `AtlasKD`) with corrected Procrustes frame alignment, multi-column `BEMBordered` and `KrylovBordered` chart lifts, enclosing polygon and polytope clipping, domain-box event handling, primal and dual simplicial meshing, level-set extraction, fold and cusp curve tracing, and two-parameter deep-water capillary and resonant Kawahara Wilton-ripple wave sheets.
- Added Krauskopf–Osinga global two-dimensional invariant manifolds for equilibria and orientable or Möbius periodic orbits via `WaveOrbits` orbit-segment continuation, geodesic level-set marching, Poincaré section intersections, and grazing-tangency detection.
- Added high-order equilibrium and periodic-orbit Fourier–Taylor manifold parameterizations via double-cover Floquet normal forms, multivariate Taylor-jet composition, internal resonance and Jordan-block handling, rigorous contraction-radius verification, and chart-coupled connecting-orbit boundary-value solvers.
- Added odd-grid multi-segment Fourier–collocation and direct spectral quasi-periodic invariant tori, Neimark–Sacker torus startup, bordered Arnol'd tongue fold continuation, normal-bundle transfer spectra, QR Lyapunov exponents, iterative bundle reduction, and `WaterWaveBase`-compliant `PLY`, `OBJ`, and `VTU` v2.2 mesh diagnostics, writers, and readers.
- Added synchronized two-form documentation: Typst mathematical manual with complete proofs and twelve verified primary-literature corrections, searchable online pages with plain-text copies, an eight-formulation model catalogue, and five progressive five-act illustrated and animated tutorials.
