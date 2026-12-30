<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# When should a rotating wave become a periodic orbit calculation?

Learn how to recognise frequency locking, change equations at a resonance and recover two wave frequencies without imposing spurious growth.

Run the five parts of `docs/examples/tut_invariant_tori.jl` in order in one Julia session. The [torus reference](invariant-tori.md) describes the inputs. See [tutorial-invariant-tori](@manual) for the same experiment in the manual.

## Predict the drift after one return

Imagine sampling two oscillators every time the second returns to its starting angle. On their common unit circles the angular speeds are ``\sqrt{2}-1`` and one radian per unit time. During ``2\pi`` time units the first oscillator advances by ``\sqrt{2}-1`` turns. Predict both numbers before correcting the trajectories.

[tut_invariant_tori-1](@example)

Each endpoint must match the shifted starting curve. Requiring every trajectory to close separately would impose a different motion. See [eq-tori-strip](@manual) for the boundary condition of [Dankowicz2013](@cite).

## Grow the missing circle

Start with only the second oscillator active. The first has radial equation ``\dot{r}=(s-r^2)r``. Its nonzero equilibrium radius is ``\sqrt{s}`` when ``s>0``. The linear oscillation appears as a complex multiplier pair on the unit circle at ``s=0``. The construction in [sec-tori-start](@manual) uses the corresponding modes to perturb the periodic orbit.

[tut_invariant_tori-2](@example)

The parent control is zero. The child starts at ``s=0.01``. Arclength steps need not be equal steps in the control, so compare each radius with the prediction at its own returned value of `s`.

[The new circle grows away from the periodic orbit. Trajectories on the strip identify endpoints at different angles.](@animation:tut_tori_anim)

## Tell a missing mode from a locked orbit

First try sixteen equispaced samples of an alternating cosine. A half-grid translation puts every sample at a zero. The explicit override lets you see why the default rejects that grid. See [rem-tori-nyquist](@manual).

Now change the dynamics. In the delayed logistic map of [Kuznetsov2023a](@cite), follow seven iterates through a locked state. A rigid advance by one seventh of a turn would fix every point of a smooth immersed circle after seven iterates. Differentiation along the circle would give a unit multiplier.

[tut_invariant_tori-3](@example)

The measured contraction excludes this parametrisation through the cycle. Increasing the number of angles repairs neither the physical locking nor the missing tangent multiplier. The odd-grid rule addresses only the sampling error.

## Continue the two fold boundaries

Follow periodic points as in [Schilder2007](@cite). With growth ``r`` and additive input ``e`` the map is

```math
P(x,y)=(r x(1-y)+e,x).
```

At zero input, perturb each enclosed fold centre, correct the cycle and its null vector, then continue towards positive input. The local slope means ``d r/d e``. Predict whether the interval between the folds widens.

[tut_invariant_tori-4](@example)

The lower value decreases and the upper value increases. The proof in [thm-logistic-folds](@manual) encloses both local folds. A short continuation does not establish a common tip or rule out additional branches.

[The two resonance boundaries meet the zero-input slice at distinct growth rates. The wave panels compare the frequencies and modes of the two physical examples.](@drawing:tut_tori_wave_tongues)

Inspect the [fold coordinates](@data:tut_tori_tongues) alongside the local slopes.

## Test both frequencies in wave variables

Use nondimensional unit gravity. The perpendicular, spatially uniform envelopes of [Gramstad2011a](@cite) have amplitudes ``s=1/25`` and ``2s``. Their coupling and positive phase rates are

```math
E=\frac{4\sqrt{2}-5}{14}, \quad
(\omega_1,\omega_2)=s^2(1+4E,4+E).
```

For the linear standing modes of [Baldi2018](@cite), the depth satisfies ``\tanh h=1/2``. The wavenumbers one and two give squared frequencies ``1/2`` and ``8/5``. Perturb both the samples and the frequencies before solving.

[tut_invariant_tori-5](@example)

The extra rates would inject or remove amplitude. Their small norms check that the recovered motion satisfies the unforced equations. The first example omits spatial modulation and the second omits nonlinear wave interactions. See [sec-tori-waves](@manual) for these assumptions and continue to [normal stability and surface meshes](tutorial-torus-stability-mesh.md).
