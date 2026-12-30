<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Can a neutral spectrum and a closed mesh be trusted?

Test whether perturbations admit a constant frame and whether a projected torus encloses the expected volume before sharing its mesh.

Run the five parts of `docs/examples/tut_torus_stability_mesh.jl` in order in a fresh Julia session or immediately after the [torus tutorial](tutorial-invariant-tori.md). The same experiment appears in [tutorial-torus-stability-mesh](@manual).

## Predict the growth from a change of scale

Suppose a normal displacement is multiplied at each step by

```math
A(\theta)=\mu\frac{B(\theta+2\pi\rho)}{B(\theta)}, \quad
B(\theta)=\exp(0.12\cos\theta).
```

Successive factors of ``B`` cancel except at the two ends. The bounded positive ratio leaves the long-time growth rate ``\log\mu`` per step. With ``\mu=0.8`` expect decay. Compare a transfer eigenvalue, a long product and the reducing frame of [Haro2006a](@cite).

[tut_torus_stability_mesh-1](@example)

The finite product still carries the endpoint ratio. The reduction defect in [sec-tori-normal](@manual) measures a different error, the mismatch in a one-step frame equation.

## Check the angular resolution before trusting a spectrum

Continue the standard map at the golden rotation ``(\sqrt{5}-1)/2`` in turns. The map in the earlier draft of [Huguet2012](@cite) adds a sinusoidal kick to the action before updating the angle. Subtract the winding before measuring Fourier decay. In an exponential range, a plot of log shell amplitude against mode number has slope ``-\delta``.

[tut_torus_stability_mesh-2](@example)

The fitted widths decrease and the weighted tail grows. The final correction meets its nodal residual tolerance, yet the tail warns us to refine. Repeat with a larger odd grid and compare the shared modes. A finite tail cannot locate the destruction of an invariant circle. See [prop-tori-tail](@manual).

[The golden-mean circle develops finer structure as the kick grows. Its Fourier content extends to higher modes.](@animation:tut_stability_anim)

Compare the two fit windows with the [standard-map decay data](@data:tut_standard_strip).

## Try to deduce reducibility from a circle of eigenvalues

Replace the scalar multiplier by a planar rotation through the current angle. Every product preserves lengths. The discrete transfer matrix is unitary because it composes pointwise rotations with an odd-grid translation. Would that suffice for a constant frame?

[tut_torus_stability_mesh-3](@example)

The example of [Jorba2001](@cite) rules it out. An eigenfunction would have Fourier coefficients of constant magnitude along all integers, so square summability forces it to vanish. See [thm-tori-rotation](@manual) for the contradiction. The diagnostic recognises this particular model. Failure of a general numerical reduction warrants only an inconclusive result.

## Compare physical contraction with geometric error

Remove both tangent directions of the coupled oscillators. Their normal rates per time unit are ``-3/2`` and ``-5/2``. Exponentiating over the return time ``2\pi`` gives the two positive factors in [eq-tori-rates](@manual).

Use the first phase as longitude and the second as the angle around a tube of radius one half. The major radius is two. Predict area ``4\pi^2`` and volume ``\pi^2`` in the chosen display units. The projected surface is a picture of the state, independent of the calculation of growth.

[tut_torus_stability_mesh-4](@example)

Read each error pair as relative area error followed by relative volume error. Doubling both grid sizes should divide each error by about four until the underlying orbit error matters. The derivation in [thm-mesh-rate](@manual) separates these effects.

[The angular decay fits and transfer spectra test the motion. The area and volume errors test refinement of the displayed surface.](@drawing:tut_stability_mesh_checks)

## Damage one triangle before exporting the surface

Reverse one face of a copy. Every edge still has two incident faces, yet each of the three shared edges now has inconsistent orientation. Check the original surface through the three ASCII formats described in [sec-mesh-contract](@manual).

[tut_torus_stability_mesh-5](@example)

The comparisons include coordinates, normals, cell kinds, vertex order and offsets. For a measured surface also record the coordinate units and vertical direction. Choose a format that carries each field in the [mesh reference](mesh-export.md). File fidelity alone says nothing about the physical validity of a projection.
