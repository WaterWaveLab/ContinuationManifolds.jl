<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Tutorial on Floquet charts and connecting orbits

Decide whether a local chart is accurate enough to supply the endpoints of a connecting orbit. Begin with a graph whose largest error can be found by hand. Then test what happens when a coefficient equation becomes singular and when a periodic fibre changes sign.

Run the five parts of `docs/examples/tut_floquet_parameterization.jl` in order with `ContinuationManifolds` and `WaveOrbits` available. All examples use dimensionless coordinates and radians. See [tutorial-floquet-parameterization](@manual) for the worked examples and the [reference page](parameterization.md) for the meanings of the returned fields.

## Compare an exact error with a rigorous bound

Predict the first two nonzero terms of ``h(x)=x^2/(1+x^2)``. Subtracting ``x^2-x^4`` leaves ``x^6/(1+x^2)``, increasing with positive ``x``. Its largest value on ``\lvert x\rvert\leqslant 1/4`` is ``1/4352``. Preserve the scale of the horizontal coordinate by disabling automatic rescaling.

An independent argument based on [VandenBerg2016](@cite) bounds the correction by ``1/3000``. The derivative estimate in `tp_bound` is proved in [prop-graph-bound](@manual). The final sign test uses the field ``(x,-y+3x^2)``. Its quadratic graph coefficient must be positive, as explained in [rem-vandenberg-sign](@manual).

[tut_floquet_parameterization-1](@example)

The negative margin places the image of the correction ball inside itself. This conclusion depends on the derivative estimate on the whole ball. A residual at the centre alone gives no such guarantee.

## Transfer an internal resonance to the reduced dynamics

Try to solve ``\dot{x}=-x`` and ``\dot{y}=-2y+x^2`` with linear internal dynamics. Twice the first rate equals the second. The quadratic coefficient equation then reads ``0=1``. The nonlinear internal field allowed by [Cabre2005](@cite) absorbs the unit forcing and the identity chart works.

At the positive equilibrium of [Lorenz1963](@cite), take the two expanding complex conjugate directions together. Compare a brief physical trajectory with the reduced flow mapped back through the chart.

[tut_floquet_parameterization-2](@example)

The two tests measure different quantities. The coefficient norm measures failure of the differential equation. The short flight also includes integration error and samples only a finite set of initial points.

## Separate a zero divisor from a genuine obstruction

The next cycle has two contracting rates, minus one and minus two. In the coordinates ``s=r-1/r`` and height ``z`` the equations are exactly linear. The resonance therefore has zero forcing. The analytic inverse is

```math
r(s)=\frac{s+\sqrt{s^2+4}}{2}.
```

Add ``(x^2+y^2-1)^2`` to the height equation. The cycle and first derivatives stay unchanged, but the new forcing starts with ``s^2``. Check that this case fails, restore the original field and measure the improvement with degree.

[tut_floquet_parameterization-3](@example)

The exact chart has zero defect despite the resonance. See [prop-castelli-counterexample](@manual) for the counterexample to the necessity claim in the preprint of [Castelli2015a](@cite). The finite series has a small measured residual. The flag `complete=false` warns that the nonpolynomial tail still needs a bound.

## Check the seam after one turn

Use the [twisted cycle](tutorial-global-manifolds.md) to test the real frame of [Castelli2015a](@cite). A full physical turn advances the angle on the double cover by ``\pi``. The fibre coordinate must then change sign. Test both the differential frame equation and the forbidden Fourier modes before comparing trajectories.

A second field reuses the unit orbit but changes its radial equation to ``\dot{r}=r(1-r^2)/2``. The coordinate ``s=1/r^2-1`` decays at unit rate. Choose a radial derivative of minus one half at the origin of the fibre and compare against ``1/\sqrt{1+s}``.

[tut_floquet_parameterization-4](@example)

The interior residual can be tiny while terms above the chosen degree remain visible. Compare the [defect measurements](@data:tut_param_defect) at fixed parameter scale before increasing the domain.

[The left panel follows the invariance defect as the chart degree increases. The right panel shows the connecting trajectory between the two periodic shells.](@drawing:tut_param_defect_connect)

[The frames follow chart refinement and the trajectory joining the outgoing and incoming shells.](@animation:tut_param_anim)

## Match two shells and test transversality

Fix the outgoing and incoming fibre radii. Solve for the two phases and a positive flight time using collocation. In the first system the height satisfies ``\dot{z}=z(1-z)``. The two shells correspond to heights one quarter and three quarters. Their separation in time is twice the natural logarithm of three. An independent integral for the logarithm of the cylindrical radius tests both endpoints.

In the second system the source is an equilibrium. Use its first real tangent column to convert physical polar angle to the coordinates of the chart. The section gap has four simple zeros. Recover each one, checking the time, the incoming phase and the smallest singular value of the matching derivative.

[tut_floquet_parameterization-5](@example)

The positive singular values describe these discretized problems in the chosen coordinates. See [prop-cycle-gap](@manual) and [prop-equilibrium-gap](@manual) for independent proofs of transversality in the two continuous systems. For a new field, vary both chart order and collocation resolution before trusting the inferred connection.
