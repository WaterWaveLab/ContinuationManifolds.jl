// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Multi-dimensional solution manifolds, invariant surfaces and quasi-periodic tori",
  opening: [
    Nonlinear wave families governed by two or more physical controls, global separatrices emerging from hyperbolic saddles and cycles, and quasi-periodic wave tori cannot be captured by one-dimensional path following alone. Below, `ContinuationManifolds` covers folded multi-parameter wave sheets with clipped tangential charts, marches geodesic rings across global invariant surfaces, parameterizes periodic-orbit bundles through Floquet normal forms, and tracks quasi-periodic tori and Arnol'd resonance tongues across arbitrary floating-point precision.

    #drawing("hero_manifolds", placement: none, width: 78%, caption: [Left: two-dimensional polygonal chart atlas covering the Whitney folded cubic sheet through its fold curve and cusp. Right: meridian rings and outer seam of an unsheared quasi-periodic two-torus mesh.]) <fig-hero_manifolds>

    Four mathematical pillars unify computational differential geometry in generic precision (`Float32`, `Float64`, `Double64`, and `BigFloat`): two- and $k$-dimensional solution-manifold atlases (`Atlas2D` and `AtlasKD`) with corrected Procrustes transport and power-diagram clipping; global two-dimensional invariant manifolds via orbit-segment continuation and Krauskopf--Osinga geodesic level sets; high-order equilibrium and periodic-orbit Fourier--Taylor parameterizations with exact rational contraction bounds, double-cover Floquet normal forms, and chart-coupled connecting orbits; and multi-segment collocation and direct spectral quasi-periodic invariant tori with Arnol'd tongue folds, normal-bundle reducibility diagnostics, and `WaterWaveBase`-compliant PLY, OBJ, and VTU mesh interchange.
  ],
  guide: [
    #v(1.5mm)
    Start with @overview for the shared notation, quick start, and formulation table; read @atlas2d through @mesh for complete derivations, proofs, and primary-literature corrections, @models for the eight-formulation catalogue, and @tutorials for five progressive five-act tutorials.
  ],
)

= Computational geometry of continuation manifolds <overview>

Moving from one active parameter to two or more active parameters transforms numerical continuation from ordered curve tracing into computational differential geometry on an implicit $k$-dimensional smooth manifold $cal(M)^k = { u in RR^n : Phi(u) = 0 }$. At the same time, understanding global phase-space transport around hyperbolic equilibria and periodic orbits demands two-dimensional global invariant manifolds, high-order analytic bundle parameterizations, and quasi-periodic invariant tori with their resonance tongues and normal stability. Built directly on `WaterWaveBase`, `WaveContinuation`, and `WaveOrbits`, the library `ContinuationManifolds` provides one coherent, clean-room, arbitrary-precision Julia architecture for all four geometric objects.

== First two-parameter wave sheet <quickstart>

Install Julia 1.10 or later, activate an environment containing `ContinuationManifolds`, and cover the two-parameter deep-water capillary wave sheet of @Crapper1957 with `Atlas2D`, checking its extracted surface mesh in one concise call.

#example("first")

Every numerical routine preserves the caller's floating-point type (`Float32`, `Float64`, `Double64`, or arbitrary-precision `BigFloat`), accumulates scaled inner products in at least `WaterWaveBase.accumulator_precision(T)`, and returns structured named values with explicit convergence, defect, and topological diagnostics.

== Promises and roadmap of this manual

This manual makes six explicit promises and keeps each one at its named chapter. First, @atlas2d derives two-dimensional tangential chart continuation, proves corrected orthogonal Procrustes frame alignment (correcting @Allgower2003, p. 236), proves why inscribed polygons cannot start frontier growth, derives Sutherland--Hodgman and power-diagram clipping (correcting Henderson in @Krauskopf2007, p. 91), extracts level sets and fold curves, and derives exact two-parameter pure-capillary and resonant Kawahara Wilton-ripple wave sheets (correcting @Crapper1957, p. 538, and @Creedon2026, Eq. 2). Second, @atlaskd develops general-$k$ enclosing polytope cells (correcting Henderson in @Krauskopf2007, pp. 80 and 102), proves the rank-$(k - 1)$ common-support edge characterization for nonsimple vertices, verifies the exact seven-vertex cut-cube volume $20 / 3$, covers the three-sphere $S^3 subset RR^4$, and benchmarks tangent frames, bordered lifts, Procrustes transport, and polytope cuts across `Float32`, `Float64`, `Double64`, and `BigFloat`. Third, @invariant-manifolds derives orbit-segment continuation and Krauskopf--Osinga geodesic level sets for equilibria and orientable or Möbius periodic orbits, proves positive definiteness of Lyapunov outgoing launch ellipses, and documents the Lorenz sign correction in the @ENGLAND2007 preprint. Fourth, @parameterization develops equilibrium and periodic-orbit Fourier--Taylor parameterizations via double-cover Floquet normal forms, corrects the homological sign in @VandenBerg2016, proves an exact rational contraction bound on $y = x^2 / (1 + x^2)$, proves an analytic counterexample to the necessity claim in Lemma 2.10 of the @Castelli2015a preprint, and derives chart-coupled connecting orbits with exact flight time $2 ln 3$. Fifth, @tori develops odd-grid multi-segment Fourier collocation and direct spectral invariance equations for quasi-periodic invariant tori (correcting @Dankowicz2013, Eq. 9.30, and @Krauskopf2007, Ch. 4), proves interval-certified $1 : 7$ resonance folds on the delayed logistic map of @Kuznetsov2023a, solves crossing gravity-wave envelope and linear bichromatic standing-wave tori from @Gramstad2011a and @Baldi2018, and proves non-reducibility of the planar rotation cocycle of @Jorba2001. Sixth, @mesh derives unsheared torus surface extraction, manifold topology certification, and PLY, OBJ, and VTU interchange, followed by the eight-formulation catalogue in @models and five progressive five-act tutorials in @tutorials.

== Shared notation

The table below fixes the shared symbols used across all chapters. Dimensionless quantities carry unit `1`, and every solver preserves physical units whenever dimensional equations and metric weights are supplied.

#notation(key: "manifolds")

== Formulations at a glance

Eight canonical geometric formulations organize `ContinuationManifolds`, spanning two- and $k$-dimensional solution atlases, global invariant surfaces, local equilibrium and periodic-orbit charts, multi-segment and spectral invariant tori, Arnol'd resonance tongues, normal stability, and surface-mesh interchange. Full symbol tables, invariants, exact benchmarks, and primary credits appear in @models.

#models()

#include "atlas2d.typ"
#include "atlaskd.typ"
#include "invariant_manifolds.typ"
#include "parameterization.typ"
#include "tori.typ"
#include "mesh.typ"
#include "models.typ"
#include "tutorials.typ"
#pagebreak()
= Julia names and sources
#reference()
#pagebreak()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
