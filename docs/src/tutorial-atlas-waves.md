<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Following wave families through a fold

Decide whether two nearby computed states belong to the same sheet, then use that decision to follow capillary waves and resonant ripples.

Run `docs/examples/tut_atlas_waves.jl` in Julia with `ContinuationManifolds` available, or paste the five parts into one session in order. The first part defines the common helper `ta_cover`. See [tutorial-atlas-waves](@manual) for the examples together and [atlas2d](@manual) for the mathematics.

## Predict two measurements on a sphere

A unit sphere has area ``4\pi``. Its equator is one closed circle of length ``2\pi``. The Euler characteristic of a closed triangulation is two, even when the triangles are coarse. Which measurements should improve if the chart radius is halved?

Cover the sphere as in the continuation examples of [Dankowicz2013](@cite). Intersect the sheet with the plane of zero height. Sum the distances between consecutive points, counting the closing edge once.

[tut_atlas_waves-1](@example)

The area and length both approach their targets. The two resolutions give a useful check on this example. They do not establish an order of convergence. See [sec-atlas-tests](@manual) for the exact lift and the wrong square-root branch.

## Count solutions hidden in one projection

The Whitney cubic ``w^3+p_1 w+p_2=0`` is regular because the derivative with respect to ``p_2`` is one. The projection onto the two controls folds where ``3w^2+p_1=0``. The image of the fold is ``(-3w^2,2w^3)``. Its two arms meet in a cusp at the origin.

Extract the fold independently of this formula. Then slice the sheet at ``p_1=-1`` and use the sampled states to bracket the zeros of ``p_2=w-w^3``. Bisection on the exact graph refines the brackets. Check that every resulting state belongs to a chart.

[tut_atlas_waves-2](@example)

The three roots correspond to distinct points in the full space. A search keyed only by the two controls could retain just one. See [sec-atlas-fold](@manual) for the kernel derivative that distinguishes a cusp from a fold.

## Make two plausible choices fail

A chart searches from vertices strictly outside its working circle. Inscribe a square and all four vertices land exactly on the circle. Intersecting with more half-planes can only shrink that square. Compare the enclosing construction of Henderson in [Krauskopf2007](@cite) and [prop-enclosing-cube](@manual).

Next let ``z^2-\delta^2=0`` over the square of side two. The separation ``2\delta=0.002`` is far smaller than the chart radius 0.4. A distance test would merge the two planes. Start on each sign in turn and ask the inverse chart to recover a point on the other plane.

[tut_atlas_waves-3](@example)

Each mesh has the correct area and retains its original sign. The opposite point has zero tangent displacement, but its full coordinates disagree with the lift. See [sec-atlas-frontier](@manual).

## Test two physical predictions

First hold the crest-to-trough height divided by wavelength fixed. The pure capillary waves of [Crapper1957](@cite) then satisfy

```math
c^2\lambda=2\pi\tau\frac{1-A^2}{1+A^2}.
```

Choose units in which the surface tension divided by density and the reference wavelength are both one. The seed has ``A=0.2``, giving a predicted product of [crapperInvariant](@number). Follow the steepness contour from one wavelength bound to the other and compare the profile ordinates half a turn apart. The vertical coordinate increases downwards.

Next consider the periodic version of the dispersive equation of [Kawahara1972](@cite) in the scaling of [Creedon2026](@cite). At dispersion ``\beta=1/5`` the first and second harmonics share linear speed ``4/5``. With fundamental amplitude ``a=0.01`` the exact two-mode projection has ``b=\pm a/\sqrt{2}``. The omitted harmonics are ``ab`` and ``b^2/2``. Keep the same fundamental amplitude and dispersion when comparing the corrected eight-mode speeds.

[tut_atlas_waves-4](@example)

The two speeds in each row differ because the higher harmonics feed back into the retained ones. The tail checks the omitted equations separately. Use the [resonant-wave data](@data:tut_atlas_kawahara) to compare the branches. See [sec-atlas-capillary](@manual) and [sec-atlas-ripples](@manual) for the two derivations.

[The two arms of the projected fold meet at a cusp. The resonant wave comparison shows how the speed changes when additional Fourier modes are retained.](@drawing:tut_atlas_fold_waves)

[Each new cell changes its neighbours on the wavelength and speed plot. The cursor tracks the sum of tangent polygon areas, which can change as old cells are cut.](@animation:tut_atlas_anim)

## Decide which coordinates measure volume

Cut the cube ``[-1,1]^3`` at ``x+y+z=1``, keeping the origin. A tetrahedron of volume ``2^3/6`` disappears. Check all seven facets and compare the two planar cell descriptions on the original sphere before trying a higher dimension.

The unit three-sphere has intrinsic volume ``2\pi^2``. A projected picture loses a coordinate. Form a matrix ``E`` of three edges in four dimensions from each tetrahedron and sum ``\sqrt{\mathrm{det}(E^T E)}/6``. See [prop-cut-cube](@manual) and [sec-atlaskd-flags](@manual).

[tut_atlas_waves-5](@example)

The last measurement uses flat tetrahedra to approximate a curved object. For a new family, record the coordinate order, units and metric, inspect the stopping status and repeat with a smaller radius. For a Fourier model, increase the mode count separately. The [atlas reference](atlaskd.md) explains which diagnostics survive a projection.
