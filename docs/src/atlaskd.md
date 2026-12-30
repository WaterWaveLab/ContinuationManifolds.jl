<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Higher-dimensional atlases and wave benchmarks

Continue a solution family with three or more free coordinates, or compare two independent ways to store a planar cell.

The intrinsic dimension counts independent directions along the solution set. A three-sphere needs three tangent coordinates and four ambient coordinates. The [tutorial](tutorial-atlas-waves.md) measures its volume using all four. See [atlaskd](@manual) for the construction.

## Cut a convex cell

The spherical neighbourhood of a chart is trimmed by half-spaces ``A s \leqslant b``. Each vertex lists the row indices of all tight inequalities. Map these indices through `support_ids` for the physical or neighbouring boundaries. A repeated plane can add an incidence without adding a geometric face. The returned cell owns its vertices even if the cut leaves their positions unchanged.

The enclosing cube of Henderson in [Krauskopf2007](@cite) has ``2^k`` vertices and ``k 2^{k-1}`` edges. Set the half-width to one with `init_enclosing_cube(3,0.8)`. A cut with normal `ones(3)` and right-hand side `1.0` leaves seven vertices, twelve edges and seven facets. The three vertices on the new triangular facet each meet four planes.

Use [thm-polytope-edges](@manual) to decide adjacency at these vertices. See [rem-henderson-cube](@manual) for the signs and [prop-cut-cube](@manual) for the exact volume. The function `polytope_volume` measures the flat cell in two or three dimensions. It does not include the chart curvature or intersect the cell with a ball.

```@docs
PolytopeCell
init_enclosing_cube
clip_polytope
polytope_volume
```

## Choose the dimension and the budget

Use [the common continuation interface](atlas2d.md) with `AtlasKD(k)` and a problem of matching dimension. The square case `AtlasKD(2)` uses the same radial tests as `Atlas2D()`. Choose the initial radius in the scaled continuation metric and both angle limits in radians.

The limit `max_vertices` applies to each individual polytope, including the initial cube. The default of 4096 permits at most twelve initial dimensions. A cut can increase the count. Exceeding this budget raises an error, while exhausting `max_charts` can return a partial atlas. Reducing the radius can improve local accuracy while increasing the number of charts needed.

The mesh has triangles for ``k=2`` and tetrahedra for ``k=3``. Higher dimensions retain cells and adjacency. Use the full columns in `metadata[:full_points]` for the intrinsic volume in [sec-atlaskd-flags](@manual).

[The new facet connects three old corners. The volume errors on the right use four-dimensional edge vectors on the three-sphere. The dotted line gives a quadratic reference slope.](@drawing:atlaskd_polytope_s3)

```@docs
AtlasKD
ManifoldAtlasKD
```

## Compare precisions

Keep the scalar type consistent in the seed, tangent frame, residual and monitor values. The bordered systems of [Govaerts2000](@cite) have the same dimensions in each precision. Start at `(1,2,3)/√14` on the unit sphere and lift the step `(1/5,1/7)`. The table compares the sphere residual, the radial error, the frame defect after a rotation of 45 degrees and the absolute volume error for the cut cube above. A zero indicates agreement in the working precision. Compare the errors with the scale of the input and the requested tolerance. See [sec-atlaskd-precision](@manual).

[atlasPrecision](@table)

## Check a geometric prediction

Each constructor returns a named tuple starting with `problem`, `x0` and `p0`. The sphere also supplies the exact local `lift`. Translate its centre to test coverage away from the origin. The torus gives a parametrization and area. The pillow of [Dankowicz2013](@cite) has an isolated singular solution at the origin, so start on the outer sheet. The cubic gives an exact `fold` and a `cusp` for comparison with the numerical projection.

See [sec-atlas-tests](@manual) for the regularity tests and [sec-atlas-fold](@manual) for the cubic. These examples use dimensionless coordinates.

```@docs
sphere_manifold_problem
torus_manifold_problem
pillow_manifold_problem
folded_cubic_problem
```

## Follow exact capillary waves

The deep-water family of [Crapper1957](@cite) has no gravity. Pack speed, crest-to-trough height, shape parameter and wavelength in this order. The parameter `tau` is surface tension divided by density, with units of length cubed per time squared. The length `lambda0` sets the lower wavelength bound and defaults to one. The output of `crapper_profile` uses the same length unit and a downward vertical axis. Its last argument is the potential phase in turns.

The helper `exact(A,λ)` requires a finite positive wavelength and `0 ⩽ A < 1`. The default box keeps the shape parameter between 0.05 and 0.30. The ratio of height to wavelength fixes this parameter. Check that ``c^2\lambda`` stays constant when the wavelength changes. See [sec-atlas-capillary](@manual) for the derivation and [rem-crapper-contact](@manual) for the extremum at first contact.

```@docs
crapper_sheet_problem
crapper_profile
```

## Resolve a resonant second harmonic

Use the fifth-order dispersive model of [Kawahara1972](@cite) with the periodic normalization of [Creedon2026](@cite). The dimensionless state holds the mean, the first `N` cosine coefficients and the speed. Dispersion `beta` is the last packed coordinate. The active monitors `:a` and `:b` measure the first two cosine coefficients.

The exact two-mode solution requires both coefficients to be nonzero. At ``\beta=1/5`` their ratio is ``\pm 1/\sqrt{2}``. Pass `sign=-1` or `sign=1` to select a branch at positive fundamental amplitude. Compare `reference(a)` at the same amplitude and dispersion for increasing `N`. The vector `tail(u)` holds the omitted cosine coefficients of the residual through mode `2N`. A small tail at one resolution alone gives no error bound for the full wave.

See [sec-atlas-ripples](@manual) for the projection and [rem-creedon-frame](@manual) for the corrected nonlinear term in the moving frame.

```@docs
kawahara_wilton_problem
kawahara_two_mode_seed
```
