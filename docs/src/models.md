<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Formulations and equations

Eight canonical geometric formulations organize `ContinuationManifolds`, each giving its exact equations, hypotheses, invariants, closed-form benchmarks, and primary literature sources.

Every model below shares one generic-precision Julia interface (`Float32`, `Float64`, `Double64`, and `BigFloat`) layered cleanly over `WaterWaveBase`, `WaveContinuation`, and `WaveOrbits`. Full derivations, proofs, and primary-literature errata appear in [models](@manual).

[atlas-2d](@model)

[atlas-kd](@model)

[orbit-manifold-geodesic](@model)

[equilibrium-parameterization](@model)

[periodic-floquet-chart](@model)

[torus-collocation](@model)

[torus-spectral-arnold](@model)

[torus-stability-mesh](@model)
