# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ContinuationManifolds

Computational differential geometry of multi-dimensional implicit solution
manifolds (`k ⩾ 2`), global two-dimensional invariant manifolds via
orbit-segment continuation and geodesic level sets, high-order equilibrium and
periodic-orbit Fourier–Taylor manifold parameterizations via Floquet normal
forms, chart-coupled connecting orbits, quasi-periodic invariant tori with
Arnol'd resonance tongues and normal-bundle stability, and
`WaterWaveBase`-compliant surface-mesh export.

`ContinuationManifolds` builds on `WaterWaveBase`, `WaveContinuation`, and
`WaveOrbits` and supports generic floating-point arithmetic (`Float32`,
`Float64`, `Double64`, and `BigFloat`) across four geometric families:

- Multi-dimensional solution-manifold continuation (`Atlas2D` and `AtlasKD`)
  with orthogonal tangent frames, power-diagram half-space clipping, frontier
  queues, domain boxes, level-set and fold-curve extraction, and primal or
  dual simplicial meshing following [Dankowicz and Schilder (2013)](@cite:Dankowicz2013),
  Part III, and Henderson in [Krauskopf, Osinga and Galán-Vioque (2007)](@cite:Krauskopf2007),
  Chapter 3.
- Global two-dimensional invariant manifolds of equilibria and periodic orbits
  via orbit-segment continuation, geodesic level sets, and Poincaré section
  traces following Krauskopf and Osinga in
  [Krauskopf, Osinga and Galán-Vioque (2007)](@cite:Krauskopf2007), Chapter 4.
- High-order Taylor and Fourier–Taylor invariant-manifold parameterizations of
  equilibria and periodic orbits via Floquet normal forms, contraction checks
  (certified under exact branchless polynomial arithmetic and verified
  derivative bounds), and chart-coupled connecting orbits following
  [Cabré, Fontich and de la Llave (2005)](@cite:Cabre2005),
  [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), and
  [van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016).
- Quasi-periodic invariant tori by multi-segment Fourier collocation and direct
  spectral invariance equations, Neimark–Sacker torus startup, Arnol'd tongue
  fold continuation, normal-bundle transfer stability and reducibility, and
  `PLY`/`OBJ`/`VTU` mesh interchange following
  [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2,
  [Haro and de la Llave (2006)](@cite:Haro2006a), and
  [Schroeder, Avila and Hoffman (2000)](@cite:Schroeder2000).

```jldoctest
julia> using ContinuationManifolds

julia> m = ManifoldMesh([0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0], [1, 2, 3], [3], [:triangle]);

julia> (n_vertices(m), n_cells(m))
(3, 1)
```
"""
module ContinuationManifolds

using AbstractFFTs: fft, ifft
using FFTW: FFTW
using LinearAlgebra: Diagonal, I, Matrix, cross, det, dot,
                     eigen, issuccess, lu, norm, opnorm, qr, svd,
                     transpose
using WaterWaveBase: MESH_EXPORT_SCHEMA, VTU_SCHEMA, accumulator_precision,
                     is_supported_mesh_format, is_supported_vtu_cell,
                     unit_roundoff, vtu_cell_code
using WaveContinuation: AbstractBorderedSolver, AbstractContinuationMetric,
                        BEMBordered, ContinuationJet, DirectBordered,
                        EuclideanMetric, KrylovBordered, MonitorFunction, PALC,
                        WeightedMetric, ZeroProblem,
                        bordered_solve, continue_branch, evaluate_jacobian,
                        evaluate_jvp, evaluate_monitor_derivative,
                        evaluate_monitors, evaluate_residual,
                        evaluate_second_derivative, factorize_bordered,
                        jet_coeff, metric_dot, metric_norm, problem_dimension
using WaveOrbits: CollocationDiscretization,
                  HBMSolution, MultiSegmentProblem, OrbitBVPProblem,
                  OrbitSegment, PeriodicOrbit,
                  PeriodicOrbitProblem, SegmentSpec, asymptotic_eigenspace,
                  collocation_matrices,
                  continue_orbit,
                  evaluate_orbit, evaluate_orbit_derivative,
                  floquet_multipliers, gauss_legendre, hbm_evaluate,
                  lagrange_eval_matrix, mesh_base_grid,
                  monodromy_matrix, multisegment_jacobian,
                  multisegment_residual, n_intervals, pack_multisegment,
                  resample_segment, segment_l2_weights,
                  solve_orbit, unpack_multisegment

export AbstractManifoldAlgorithm, AbstractManifoldAtlas,
       AbstractInvariantManifold, AbstractManifoldChart,
       AbstractTorusProblem, AbstractTorusSolution,
       ManifoldMesh, n_vertices, n_cells, cell_vertices

include("types.jl")
include("atlas_core.jl")
include("atlas2d.jl")
include("atlaskd.jl")
include("invariant_manifolds.jl")
include("parameterization.jl")
include("tori.jl")
include("mesh.jl")

end
