<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Invariant tori and resonance tongues

Compute a wave with two independent phases, follow its parameter dependence and decide when to switch from a rotating circle to a periodic orbit.

## Choose a representation

Use trajectory strips when a periodic orbit is available, a one-angle equation for a return map and a two-angle equation for a smooth flow. The [first tutorial](tutorial-invariant-tori.md) compares all three. The coordinate convention in [tori](@manual) uses radians for angles and unwrapped turns for the rotation ``\rho=\omega_1/\omega_2``. The return time is ``T=2\pi/\omega_2`` for positive ``\omega_2``. An integer added to the rotation leaves the endpoint shift unchanged but shears the surface between the ends.

```@docs
AbstractTorusProblem
AbstractTorusSolution
```

## Translate an odd angular grid

The translation used by [Dankowicz2013](@cite) evaluates the interpolating polynomial at ``\theta_j+2\pi\rho``. For ``N=2M+1`` points at ``\theta_j=2\pi j/N`` the sample matrix is

```math
F_{jl}(\rho) = \frac{1+2\sum_{k=1}^{M}\cos(k(\theta_j-\theta_l+2\pi\rho))}{N}.
```

A positive step of ``1/N`` reads the next sample. Store states in columns and multiply on the right by the transpose. Supply `rho` in turns. The derivative is taken with respect to that shift. See [thm-shift-unitary](@manual) for the group law and [rem-tori-nyquist](@manual) for the loss of the alternating mode when the `allow_even` option is true.

```@docs
fourier_shift_matrix
fourier_shift_derivative
```

## Correct and continue a strip of trajectories

The strip of [Dankowicz2013](@cite) follows the two phases along each trajectory. Integral phases fix the angular origins as in [Schilder2005](@cite). The two end sections obey

```math
\partial_{\tau}u=T f(u,p), \quad u(\theta,1)=u(\theta+2\pi\rho,0).
```

Supply one `OrbitSegment` per angle on the same mesh. Use `f(x,p)` for an autonomous field. A forced field `f(x,p,t)` receives physical time ``t_0+T\tau`` and has only one free phase. A fixed rotation makes the first control an unknown. Continuing at fixed rotation requires a second control, `extra_param`. With free rotation, `torus_atlas_problem` exposes a surface in two controls. See [thm-tori-count](@manual) for the count and [sec-tori-start](@manual) for the complex parent mode at a Neimark–Sacker bifurcation.

The default continuation direction comes from `alg.direction`. Pass `direction` to override it. In a large `Float32` system, the initial rank test can reject a regular tangent. The solver tries a row-scaled tangent before stopping. If the branch returns `:tangent_failed`, check equation scaling or repeat in `Float64`.

```@docs
TorusCollocationProblem
TorusCollocationSolution
solve_torus_collocation
neimark_sacker_torus_seed
TorusBranch
continue_torus_collocation
torus_atlas_problem
torus_surface_grid
```

## Solve directly in the angles

The parametrisation equations in [Haro2006a](@cite) and [Huguet2012](@cite) distinguish moving material from the coordinates used to label it. The map and flow forms are

```math
\begin{aligned}
P(K(\theta),p) &= K(\theta+2\pi\rho),\\
f(K,p) &= \omega_1\partial_a K+\omega_2\partial_b K.
\end{aligned}
```

Pass samples with state first and an odd number of points on each angular axis. Include the affine winding in a lifted circle. The periodic coefficients exclude it. Auxiliary rates enforce the chosen action levels during correction and must vanish for a physical solution. The sweep `continue_map_torus` stops at a failed correction. See [sec-tori-direct](@manual) for the linearisation.

Read `converged`, `residual_norm` and `unfolding` on the `FourierTorusSolution`. Call `torus_spectral_diagnostics(sol)` for `status`, `sobolev_tail`, `strip_widths`, `delta` and `sigma_min`. The last quantity measures immersion at the nodes. A scalar state with two angles always gives zero and `:unresolved`. A missing decay fit returns `NaN`. The bound in [prop-tori-tail](@manual) requires information beyond the sampled coefficients.

```@docs
MapTorusProblem
FlowTorusProblem
FourierTorusSolution
solve_map_torus
continue_map_torus
solve_flow_torus
torus_spectral_diagnostics
```

## Follow both edges of a resonance

A locked orbit repeats after ``q`` returns with ``p`` turns. The periodic families of [Schilder2007](@cite) project to resonance tongues in the control plane. Correct a primitive cycle, check its winding, and start a separate fold curve at each edge. For a planar orbit give a centre inside the orbit and ensure successive angular increments have magnitude below ``\pi``. A vertex or edge through the centre gives `winding=NaN` and `winding_ok=false`. For a scalar lift give its coordinate period. The slope means the derivative of the first control with respect to the second.

See [prop-tori-fold](@manual) for the null-vector equations and [thm-logistic-folds](@manual) for two local enclosures with an independent existence proof.

```@docs
ArnoldTongueProblem
solve_resonant_cycle
locate_resonance_fold
ResonanceFoldCurve
continue_arnold_tongue
```

## Separate normal growth from a constant frame

A normal perturbation experiences the local derivative and then a backward shift. The reduction in [Haro2006a](@cite) seeks an invertible frame satisfying

```math
A(\theta) B(\theta)=B(\theta+2\pi\rho)\Lambda.
```

Inspect the discarded high modes, the spread of growth estimates per unit time and the frame defect separately. For a flow, double `flow_steps` to check the integration error. The example of [Jorba2001](@cite) in [thm-tori-rotation](@manual) has neutral growth and no continuous reducing frame. A match to its samples assumes the underlying smooth rotation law and sets `metadata[:rotation_model_assumption]` on the reduction result. Pass `detect_rotation_model=false` to keep such a match unresolved. The flags `:unresolved` and `:not_attempted` distinguish an inconclusive calculation from a skipped reduction. A bifurcation candidate needs a crossing test along a branch. The [second tutorial](tutorial-torus-stability-mesh.md) also checks the [projected mesh](mesh-export.md).

```@docs
TorusStabilityResult
torus_stability
torus_transfer_matrix
torus_transfer_spectrum
torus_lyapunov_exponents
reduce_torus_bundle
detect_torus_bifurcation
```

## Select a benchmark

The coupled oscillators give two exact radial rates. The Langford field in [Dankowicz2013](@cite) supplies a reduced cycle. The circle lift and the delayed logistic map in [Kuznetsov2023a](@cite) separate scalar winding from planar winding. The standard map uses turns and the positive kick `y′ = y + κ sin(2πx)/(2π)` followed by `x′ = x + y′` as in the example discussed in [Huguet2012](@cite).

The uniform crossing envelopes of [Gramstad2011a](@cite) and the linear standing modes of [Baldi2018](@cite) test different wave models. See [sec-tori-waves](@manual) for the units, exact frequencies and limitations of both reductions.

```@docs
coupled_stuart_landau_torus
langford_torus_system
arnold_circle_map
delayed_logistic_map
standard_map
crossing_mnls_torus
bichromatic_gravity_wave_torus
```
