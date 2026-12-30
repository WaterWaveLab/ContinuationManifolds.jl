<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Tutorial on global invariant surfaces

Choose how far to follow a surface from a saddle. A particle carries a clock and travels a certain length, but a neighbour can reach the same point by a shorter path across the surface. The choice matters even on a flat plane.

Run the five parts of `docs/examples/tut_global_manifolds.jl` in order in one Julia session. All variables in these examples are dimensionless. The [reference page](invariant-manifolds.md) gives the stopping conditions and diagnostics. See [tutorial-global-manifolds](@manual) for the worked examples and [invariant-manifolds](@manual) for the proofs.

## Predict three different fronts

Start on a circle of radius ``\delta=1/2`` in the unstable plane of ``(\dot{x},\dot{y},\dot{z})=(x,2y,-z)``. After time `log(2)`, the two axes have grown by factors of two and four. Choose instead to travel length ``\delta``. The axial orbits are straight, so both finish at radius ``2\delta``. The orbit launched at forty-five degrees bends. Its endpoint must fall strictly inside that circle by the triangle inequality. The shortest paths on the plane are straight in every direction.

[tut_global_manifolds-1](@example)

The diagonal measurement distinguishes two fronts that agree at all four axial points. See [prop-three-fronts](@manual) for a proof that does not depend on the numerical discretization.

## Check intrinsic distance on a rotating surface

Increase the angular speed to ten. The unstable surface remains the paraboloid ``z=r^2``, where ``r`` is the cylindrical radius. Following [Krauskopf2003](@cite), grow successive rings by short chords normal to the previous ring. A meridian minimizes length because angular motion adds a nonnegative term to the squared speed. Integration gives the independent prediction

```math
\rho(r)=\frac{r\sqrt{1+4r^2}}{2}+\frac{\mathrm{asinh}(2r)}{4}.
```

Count triangle incidences to recover the Euler characteristic and count closed boundary curves separately. A disk has characteristic one and a single boundary. Check distance on every ring and height on the outer ring. The initial tangent circle lies at zero height and has a known height error of ``\delta^2``.

[tut_global_manifolds-2](@example)

Use the [paraboloid data](@data:tut_global_paraboloid) to compare the radius with the meridian integral. Reducing just the integration tolerance cannot remove the initial height error.

## Repair an inward crossing and locate a grazing contact

The planar part of `tg_shear` has two positive eigenvalues. At a point with ``y=-x`` its Euclidean squared radius still decreases. The launch in the Lyapunov metric of [thm-outgoing-ellipse](@manual) has positive derivative at every point. The code samples that derivative in the coordinates of each launch.

The second experiment uses radial flow and the section ``g(x,y)=y+(x-2)^2``. Along the positive horizontal axis the section function has a double zero at ``(2,0)``. A search for sign changes can step over it. Solve for both the hitting time and the launch angle, imposing zero normal velocity as in the tangency analysis of [England2005](@cite).

[tut_global_manifolds-3](@example)

The second time derivative equals eight, so the contact is quadratic. A crossing with a small but nonzero normal speed would give a poorly conditioned estimate of the hitting time.

## Test the stable surface of the Lorenz origin

Use the field of [Lorenz1963](@cite) with positive forcing in the second equation. See [rem-england-lorenz](@manual) for the sign check. Select the stable directions both when constructing the launch and when growing the rings. Backward time makes those directions expand.

The vertical axis is invariant and straight. Its points have intrinsic distance ``\lvert z\rvert`` from the origin. The symmetry ``(x,y,z)\to(-x,-y,z)`` preserves every distance ring. Match each reflected vertex to its nearest neighbour on the same ring, then intersect the mesh with the horizontal plane ``z=0.075``.

[tut_global_manifolds-4](@example)

The negative crossing rates refer to forward physical time. Each returned segment joins two intersections with triangle edges. The curve approximates the section of the surface at the chosen mesh resolution.

[The rotating paraboloid on the left tests distance against the exact meridian integral. The Lorenz rings on the right test vertical distance and reflection symmetry.](@drawing:tut_global_paraboloid_lorenz)

[Successive geodesic rings extend the surface. New vertices keep neighbouring points close as the circumference grows.](@animation:tut_global_anim)

## Determine how a periodic surface closes

Replace the equilibrium by a unit cycle. In the first field the normal line returns with its original orientation. In the second it turns through half a revolution during one period. The construction of [Krauskopf2003](@cite) uses both local sides, so a negative multiplier joins them into a single boundary curve. Check the offset from the core after one turn and the full launch after its covering period.

[tut_global_manifolds-5](@example)

Both surfaces have Euler characteristic zero. Their boundary counts distinguish a cylinder from a Möbius band. Continue with the [Floquet tutorial](tutorial-floquet-parameterization.md) to see the same change of sign in the Fourier coefficients of a local chart.
