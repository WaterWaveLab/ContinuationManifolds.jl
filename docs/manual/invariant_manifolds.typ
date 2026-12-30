// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#show heading.where(level: 1): set text(hyphenate: false)
#show heading.where(level: 1): set par(justify: false)

= Global two-dimensional invariant manifolds <invariant-manifolds>

A trajectory can travel a long way while moving only a little farther from a saddle. A measurement of travel time answers a question about the motion. A measurement of the shortest path across the invariant surface answers a question about its shape. The difference determines where a computed front ends, which part of a separatrix it resolves and even whether it reaches a given section.

Consider an autonomous field $dot(x)=f(x,p)$ in $RR^d$ with fixed parameters $p$. Suppress $p$ in formulas. Measure length in the Euclidean coordinates supplied to the solver, rescaling unlike physical units first. Write $s=+1$ for growth along the unstable surface and $s=-1$ for growth along the stable surface. The elapsed time $H$ is positive in both cases. Assume a smooth hyperbolic equilibrium with two real dimensions on the chosen side, or a regular periodic orbit with a simple tangent multiplier and one real transverse line on that side. The phase of the cycle supplies the second dimension.

== Three ways to stop <sec-three-fronts>

For an orbit segment let $L$ be its length. Let the core $B_0$ be the equilibrium or the entire cycle. For a point $r$ on the invariant surface $W$, define its intrinsic distance from the core by
$
  rho(r) = inf_gamma integral_0^1 norm(gamma'(v)) dif v,
  quad gamma(0) in B_0, quad gamma(1)=r, quad gamma([0,1]) subset.eq W .
$ <eq-surface-distance>
Take the infimum over piecewise smooth surface paths $gamma$. The choice of path is free even when the flow through $r$ is unique.

#proposition[
  Consider the field $(dot(x),dot(y),dot(z))=(x,2y,-z)$ and launch at radius $delta>0$ in the plane $z=0$. Equal time $H=ln 2$ gives an ellipse of semiaxes $2delta$ and $4delta$. Equal orbit length $L=delta$ gives radius $2delta$ on the axes and strictly less off the axes. Equal intrinsic distance $rho=2delta$ gives the full circle of that radius.
] <prop-three-fronts>

#proof[
  The forward solution in the plane is $(x_0 exp(t),y_0 exp(2t))$, which tends to zero in backward time. Any nonzero initial height grows without bound in backward time, so the plane is exactly the unstable manifold. Substitution of $t=ln 2$ gives the ellipse. Speed is positive and the length grows without bound, so the specified length is reached once on each orbit. On either axis the displacement is radial. Off the axes the velocity ratio $2y_0 exp(t)/x_0$ changes strictly with time. Equality between displacement and integrated speed would require the velocity to point along one fixed direction almost everywhere, by projection onto the displacement. The displacement is therefore shorter than $delta$ and the endpoint norm is less than $delta+delta$. Finally, the radial segment from the origin lies in the plane and attains the lower bound given by Euclidean distance.
]

The first experiment in @tutorial-global-manifolds samples the axes and a diagonal. Checking only the axes would miss the difference between the last two constructions. The continuation step along a family of orbit profiles measures yet another length, in the space of profiles and free parameters.

== Launching from an equilibrium <sec-surface-launch>

Let $A=D f(x_0)$ at a zero $x_0$. Select the invariant subspace on which $s A$ has eigenvalues of strictly positive real part. Write $B$ for an orthonormal real basis of that plane and $D=B^T s A B$. The columns of $B$ need only span the plane. A complex conjugate pair gives a real plane by taking the real and imaginary parts of one eigenvector and orthonormalizing. With $e(phi)=(cos phi,sin phi)^T$ the choice `mode=:circle` in `equilibrium_launch_curve` gives
$
  c(phi)=x_0+delta B e(phi).
$
In coordinates tangent to the surface, the normal graph of a twice differentiable manifold has zero value and derivative at its origin. Taylor's formula bounds the resulting normal launch error by a constant times $delta^2$ locally. This estimate alone gives no long-time accuracy bound.

For independent real unit eigenvectors $v_j$ of $A$ with rates $lambda_j$ on that side, Krauskopf and Osinga in @Krauskopf2007[pp. 134–135, (4.13)] use the scaling
$
  c(phi)=x_0+delta (
    v_1/abs(lambda_1) cos phi + v_2/abs(lambda_2) sin phi ).
$ <eq-speed-ellipse>
The choice `mode=:ellipse` makes the two axial speeds equal to $delta$ for the linear flow. At other phases the speeds depend on the angle between the eigenvectors. For a launch $x_0+delta C e(phi)$ the minimum and maximum distances are $delta$ times the extreme singular values of $C$, since $e$ runs over all unit vectors in the parameter plane.

Positive growth rates alone do not force outward motion across a circle. For $D=mat(1,9;0,2)$ the derivative of squared Euclidean radius at $(a,-a)$ is $-12a^2$. An ellipse adapted to $D$ restores transversality even for defective linear dynamics.

#theorem[
  Suppose the eigenvalues of $D$ have positive real parts. There is a unique matrix $G_0$ satisfying
  $
    D^T G_0 + G_0 D = I .
  $ <eq-outgoing-form>
  This matrix is symmetric positive definite. Every nonzero solution of $dot(u)=D u$ crosses the level curves of $u^T G_0 u$ outwards. The conclusion holds locally for an added remainder of order $norm(u)^2$.
] <thm-outgoing-ellipse>

#proof[
  The exponential of each Jordan block of $-t D$ is a decreasing exponential in modulus times a matrix polynomial in $t$, since the nilpotent part has a terminating exponential series. The spectral assumption therefore gives absolute convergence of
  $
    G_0 = integral_0^infinity exp(-t D^T) exp(-t D) dif t .
  $
  The integrand is symmetric. For $u != 0$ the quadratic form integrates $norm(exp(-t D)u)^2$, which is continuous and positive at zero. Its integral is strictly positive. Differentiating the matrix integrand gives $-D^T K(t)-K(t) D$, where $K(t)$ is that integrand. The endpoint values are $I$ and zero, giving @eq-outgoing-form. For the difference $X$ of two solutions, the derivative of $exp(-t D^T) X exp(-t D)$ vanishes. Its limit at infinity is zero, so its value $X$ at zero vanishes.

  Along the linear flow the derivative of the quadratic form is $u^T I u$. If the added vector has norm at most $C norm(u)^2$, its contribution in absolute value is at most $2 C norm(G_0) norm(u)^3$ in the induced matrix norm. The positive quadratic term dominates for all sufficiently small nonzero $u$.
]

Factor $G_0=R^T R$ with $R$ triangular and positive diagonal. The choice `mode=:lyapunov` uses $C=B R^(-1)$, which puts every launch at quadratic level $delta^2$. The result concerns that level. For a computation at fixed Euclidean distance the initial ring uses normalized directions instead. Check the radial speed there again. When accurate nonlinear launch data matter, use the local charts of @parameterization.

== Passing through the seam of a cycle <sec-surface-seam>

Along a periodic solution $gamma(t)$ of least period $P_0$, solve $dot(Phi)=D f(gamma(t)) Phi$ with $Phi(0)=I$. Let $M=Phi(P_0)$ be the monodromy. The construction follows the transport in @Castelli2015a[preprint, pp. 6–8]. Choose a real eigenvector $w$ with $M w=m w$, $m != 0$ and $abs(m) != 1$. Normalize it once at phase zero.

#proposition[
  Define $lambda=ln abs(m)/P_0$ and $v(t)=Phi(t)w exp(-lambda t)$. The offset satisfies
  $
    v(t+P_0)=op("sign")(m) v(t).
  $ <eq-surface-seam>
  A small two-sided strip has two boundary circles for $m>0$ and one for $m<0$.
] <prop-cycle-seam>

#proof[
  Periodicity of the coefficients and equality of the initial values give $Phi(t+P_0)=Phi(t) M$ by uniqueness. The multiplier of $v(t)$ after one turn is thus $m exp(-lambda P_0)=m/abs(m)$. The flow tangent is transported from an eigenvector of multiplier one. Invertibility of $Phi(t)$ preserves its independence from $v(t)$. The resulting rank two gives local strip coordinates near each point of the core. Compactness gives a single positive width for which these coordinates are injective modulo the seam. Indeed, if collisions persisted as the width tended to zero, a subsequence of the two phases would converge to phases of the same core point. Minimal period makes those phases equal modulo the seam, contradicting local injectivity there. In the rectangle of phase and offset, the right edge identifies with the left by $(P_0,u) equiv (0,op("sign")(m)u)$. The two long sides close separately for positive sign. For negative sign the end of each long side attaches to the start of the other, giving a single loop and reversing transverse orientation.
]

The call `cycle_launch_curve` takes a branch sign and returns $gamma(t) plus.minus delta v(t)$ with parameter period $P_0$ or $2P_0$. Its derivative is with respect to physical time. The first ring preserves the sampled offset, including its varying length. A phase-dependent normalization inside the variational equation would add a derivative of the scale. Check the frame residual and conditioning before using the line. An accurate seam alone cannot establish that it solves the variational equation.

The field `twisted_cycle_system` makes the transition visible. Put $dot(theta.alt)=1$, $w=(r-1,z)^T$ in cylindrical coordinates with $r>0$, and let $U$ rotate the plane through $theta.alt/2$. Write $J=mat(0,-1;1,0)$ and $D_"n"=op("diag")(-a,b)$ with $a,b>0$. The system
$
  dot(w)=(J/2+U D_"n" U^T) w
$
is single valued since both factors $U$ change sign together. Differentiating $w=U y$ gives $dot(y)=D_"n" y$. The transverse multipliers are $-exp(-2 pi a)$ and $-exp(2 pi b)$. Fixing $U=I$ and deleting $J/2$ gives the orientable comparison. The half-turn mechanism also appears in the example of @Krauskopf2003[Bristol preprint, p. 13, (4.5)].


== Continuing complete orbit segments <sec-orbit-segment>

The trajectory continuation method of Doedel, described in @KRAUSKOPF2005[preprint, pp. 16–19], treats the profile and its flight time as one solution. The formulation of Krauskopf and Osinga in @Krauskopf2007[chapter 4, (4.11)–(4.14)] and the segment solves of @ENGLAND2007[preprint, pp. 4–10] use a fixed interval. Introduce $tau in [0,1]$ by physical time $t=s H tau$. The chain rule gives
$
  u'(tau)=s H f(u(tau)), quad u(0)=c(a).
$ <eq-surface-flight>
The launch parameter $a$ is an angle at an equilibrium and a time at a cycle. Given $a$, the state has $d$ initial values and the scalar $H$ is free. The initial condition supplies $d$ equations. Close the problem with one scalar condition,
$
  H-H_"target" = 0, quad
  H integral_0^1 norm(f(u(tau))) dif tau - L = 0,
  quad "or" quad g(u(1))=0 .
$ <eq-surface-stops>
These choices fix time, length or a hit on a section. The length equation follows by integrating $norm(u')$ and using $abs(s)=1$. The integral cannot have a negative sign for stable growth. The section condition selects a local branch of hits, which need not be the first return.

The call `continue_orbit_manifold` passes @eq-surface-flight to `WaveOrbits` with segment period one. The first auxiliary value stores $H$. On each mesh interval the polynomial profile satisfies the differential equation at the collocation nodes. Continuity joins adjacent polynomials, and quadrature of $H norm(f)-L$ supplies the integral row when needed. Varying $a$ leaves one free direction. If $F(X)=0$ denotes the discrete equations in all unknowns, a unit tangent $T$ satisfies $D F(X) T=0$. With step $h$ the pseudo-arclength corrector adds
$
  chevron.l X_"new" - X - h T, T chevron.r = 0 .
$
This row fixes the displacement along the tangent even when the launch parameter has zero derivative. The option `sampling=:arclength` keeps these continued profiles. The default `:uniform` corrects at prescribed launch parameters using flight estimates from the branch. A stationary seed, nonpositive initial flight or unresolved initial correction cannot start a family. Inspect `converged` before interpreting a partial branch as a closed sweep.

== Growing a distance ring <sec-ring-step>

The geodesic method of @Krauskopf2003[Bristol preprint, pp. 6–9] replaces each long trajectory by a sequence of short boundary value problems. Consider a regular distance ring before a cut locus, where shortest paths can lose uniqueness. At a chosen point $r$ let $t$ be the unit tangent along the ring. Choose the outward unit vector $n$ in the tangent plane of the surface at $r$ perpendicular to $t$. The next point $b$ is constrained by
$
  chevron.l b-r,t chevron.r=0, quad
  norm(b-r)=Delta, quad chevron.l b-r,n chevron.r>0 .
$ <eq-ring-chord>
The orbit ending at $b$ can start far along the old ring from $r$, particularly near a rotating focus. The chord length $Delta$ estimates a local distance increment. The fronts and crossing rates in @fig-invman_geodesic illustrate why the stopping rule and the launch curve both matter.

#drawing("invman_geodesic", caption: [The left panel compares equal time, equal orbit length and equal intrinsic distance from a common launch circle for the field $(x, 2y, -z)$. The right panel shows the rate of change of squared radius in each launch coordinate system under nonnormal shear. The flow crosses the Euclidean circle inward at some angles and the Lyapunov ellipse outward at every angle.]) <fig-invman_geodesic>

#theorem[
  Suppose the surface and its distance function are twice continuously differentiable near $r$, with a minimizing unit-speed geodesic arriving at $r$ from the core. For the local outward intersection in @eq-ring-chord the intrinsic distance satisfies
  $
    rho(b)=rho(r)+Delta+O(Delta^2).
  $
  The estimate concerns a chord on the smooth surface with the exact ring tangent.
] <thm-geodesic-ring>

#proof[
  The distance difference between two points is bounded by the length of any surface path between them, by concatenating paths from the core. Taking a derivative along any unit tangent direction bounds the norm of the surface gradient by one. Every final subarc of a minimizing path increases distance by its length, since a shorter path to its starting point would shorten the whole path. The directional derivative along the arriving unit velocity is one. Equality in the gradient bound therefore identifies that velocity with the outward gradient $n$, perpendicular to the level tangent $t$.

  Represent the surface as a graph over its tangent plane at $r$. Its normal part $N$ vanishes there together with its first derivative. The plane condition forces the tangent displacement to be $a n$, and the outward condition selects $a>0$. Thus $b=r+a n+N(a n)$ with $norm(N(a n))=O(a^2)$. The squared chord length is $a^2+O(a^4)$ and has derivative $2a+O(a^3)$ because $D N(a n)=O(a)$. It increases for sufficiently small positive $a$ and gives a unique local solution with $a=Delta+O(Delta^3)$. Taylor expansion of the distance on the graph now gives $rho(b)=rho(r)+a+O(a^2)$.
]

The first ring is a geometric seed. Keep its actual launch points and project the offset from the core perpendicular to the launch tangent to obtain the initial outward direction. This preserves the ellipse chosen for a shear. The starting value of `radius` is the launch scale. On an ellipse the intrinsic distance from the core can vary along this ring, so the accumulated radii label successive advances without guaranteeing equal distances from the core.

For each subsequent numerical ring write the vertices as $P_j$ in cyclic order. At an old vertex use the incident forward differences $a=r-P_(j-1)$ and $b=P_(j+1)-r$. Normalize $a/norm(a)^2+b/norm(b)^2$ to obtain $t$. Project the previous radial chord perpendicular to $t$ and normalize it to estimate $n$. For a newly inserted parent use a local circular arc through neighbouring vertices when that arc is well defined, falling back to a chord for a degenerate fit. This reduces the inward displacement of a midpoint on a round front. The starting edge of the orbit itself stays straight.

For edge $j$ set $C_j (xi)=P_j+xi(P_(j+1)-P_j)$. For trajectories from this polygon impose @eq-surface-flight at the collocation nodes with the two unknowns $H,xi$ and the boundary rows
$
  u(0)=C_j (xi), quad
  chevron.l u(1)-r,t chevron.r=0, quad
  (norm(u(1)-r)^2-Delta^2)/(2Delta)=0 .
$ <eq-ring-boundary>
The last row has derivative of unit norm at the target. The predictor estimates $H$ by dividing $Delta$ by the positive outward speed sampled at $r+(Delta/2)n$. Backward transport of the predicted tip estimates the starting edge. A correction outside $0 lt.eq.slant xi lt.eq.slant 1$ restarts on a neighbouring edge. Accept only positive time and a positive outward projection. The field `parents` of `GeodesicRing` locates $r$ in the old cyclic ordering. The field `launch_coords` locates $C_j (xi)$ for a corrected orbit. Using the latter to connect consecutive rings could wind a triangle strip around the surface.

=== Radial and tangential resolution

For each corrected vertex measure the angle $alpha$ in radians between $n$ and the new outward chord. The two tests of @Krauskopf2003[Bristol preprint, (3.4)–(3.5)], related to the curve refinement of @Krauskopf1998[p. 408], require
$
  alpha<alpha_"max", quad Delta alpha < (Delta alpha)_"max".
$ <eq-ring-turn>
The first test limits turning. Against the exact normal of a smooth path with bounded curvature the chord makes an angle $O(Delta)$. Against the projected previous chord of length $h$, the angle is $O(h+Delta)$ plus the error in estimating the directions. On a unit circular meridian two consecutive chords turn through $arcsin(h/2)+arcsin(Delta/2)$. Halving only the new step leaves a positive limiting angle. With comparable steps and a normal error of order $Delta$, the product in the second test is of order $Delta^2$ and measures the scale of the transverse displacement.

The parameters are `alpha_max` and `delta_alpha_max`. A failed solve or failed test halves the trial step down to `min_step`. The next step may double up to `max_step` when both measured quantities lie below half their limits everywhere. Clip the last step to the remaining radius. At the step floor strict growth stops with `:step_limit`. With `strict=false` a solved ring that exceeds the turn limits can be retained with `:relaxed`.

Independently, compare adjacent endpoint spacings with $delta_F$ and $Delta_F$, set by `delta_min` and `delta_max`. Above the upper limit bisect the cyclic parent interval and solve @eq-ring-boundary anew. Below the lower limit the next vertex can be removed if the surviving gap respects the upper limit, the first vertex is preserved and at least four remain. The lower limit is a thinning criterion. The iteration can retain shorter edges. Before growth begins, the initial polygon must satisfy the upper edge limit and, for a periodic core, a bound on the sag of the core polygon. Failure after twelve doublings returns `:unresolved`. The value `:complete` records arrival at `max_radius` within the prescribed limits. Test the geometry again with smaller launch radius, tighter radial and tangential limits and finer collocation.

The convergence theorem in @Krauskopf2003[Bristol preprint, pp. 21–22] controls one direction of approximation under its hypotheses, with exact boundary solves. The authors state the converse coverage as a conjecture on p. 24 of that preprint. The local estimate in @thm-geodesic-ring supplies no guarantee that a finite mesh covers the entire smooth level or remains embedded beyond a cut locus.

=== Counting faces and boundary components

#proposition[
  Suppose the cyclic strips are nondegenerate, with the indicated seam identifications and no extra identifications. The fan and successive strips from an equilibrium form a disk of Euler characteristic one. The corresponding neighbourhood of a cycle has characteristic zero and has two boundary loops for a positive multiplier or one for a negative multiplier.
] <prop-ring-topology>

#proof[
  A triangle fan over $m$ vertices has $m+1$ vertices, $2m$ edges and $m$ faces, hence characteristic one and one free polygon. Between polygons of sizes $m$ and $n$, traverse the two lists in unwrapped parent order. Each advance consumes exactly one edge of one polygon, adds one triangle and replaces the current cross edge by the next one. The final cross edge coincides with the first. There are $m+n$ triangles and $m+n$ distinct cross edges. Appending the strip adds $n$ vertices, $n+(m+n)$ edges and $m+n$ faces. Its contribution to the Euler characteristic is zero. It replaces the old boundary by one new boundary.

  A core polygon has as many edges as vertices. In the positive case attach one strip on each side to the same core polygon. Each adds zero to the characteristic and leaves its own outer loop. In the negative case the inner walk traverses the core twice. The outer polygon has $2m$ vertices on the initial double cover. The $2m$ inner steps use the same $m$ already counted core edges twice, and the $4m$ cross edges remain distinct because their outer endpoints on the two halves differ. The additions are $2m$ vertices, $6m$ edges and $4m$ triangles. The single outer walk closes by @prop-cycle-seam. Further strips preserve these counts of boundary components.
]

The mesh returned by `manifold_mesh` retains local triangle order. The transverse coordinate of a Möbius band reverses along the core, so the band is intrinsically nonorientable. For an embedding in three-dimensional space this excludes a continuous global unit normal. In higher codimension a single normal field need not orient the surface. The tutorial counts edges incident to exactly one face, checks that each boundary vertex has degree two and follows each loop. These counts concern connectivity. Inspect the full state coordinates for self-intersections before relying on a projection.


== Section traces and grazing <sec-section-grazing>

Let $g=0$ be a regular section, so $D g != 0$ there. Define the forward normal velocity $ell(x)=D g(x)f(x)$. For a transverse hit $ell != 0$, a fixed-time variation $v$ changes the elapsed time $H$ by $-D g v/(s ell)$ because the variation $v+s f dif H$ must lie in the section. The corresponding signed physical time changes by $-D g v/ell$. The derivative of the hit point therefore acts by
$
  v -> v - f (D g v)/ell .
$
Its denominator explains the sensitivity near a grazing orbit. The section geometry is developed by Krauskopf and Osinga in @Krauskopf2007[chapter 4, pp. 119–128, including (4.2) and §4.2] and by @England2005[Bristol preprint, pp. 7–10].

The call `section_intersection` tests the unprojected vertices of each triangle. By default the zero tolerance scales with the largest absolute sampled section value. The optional `atol` gives a lower bound in section units. If every sample is zero the mesh cannot distinguish a section curve. An edge with opposite signs brackets a root. Interpolation followed by optional bisection refines that root on the straight edge. Neighbouring faces reuse shared hits. Two hits on a face give a segment. A tangency inside a face or two crossings on the same edge can escape detection. Supply the field to obtain forward rates and candidate indices in `grazing`. For a continuous hit use the section row of @eq-surface-stops. Check earlier intersections separately if a first return is required.

#proposition[
  Write $F(a,H)=g(phi_(s H) (c(a)))$ for the section value under the physical flow $phi$. Assume the section function is twice continuously differentiable near the contact. Suppose a smooth family has $F=0$, $ell=0$ at its endpoint $y$, and
  $
    D^2 g(y)[f(y), f(y)] + D g(y) D f(y) f(y) != 0 .
  $ <eq-grazing-second>
  The hit has quadratic time contact. If $F_a != 0$ there, the solution curve has a fold in launch parameter.
] <prop-grazing-fold>

#proof[
  Differentiation in $H$ gives $F_H=s ell(y)$ and $F_(H H)$ equal to the left side of @eq-grazing-second because $s^2=1$. Taylor expansion at fixed $a$ thus begins with a nonzero quadratic term. When $F_a != 0$, solve the hit equation locally for $a(H)$. One differentiation gives $a'=-F_H/F_a=0$ at contact. A second gives $a''=-F_(H H)/F_a != 0$, proving the fold.
]

The call `detect_grazing_tangency` frees both $a$ and $H$ and imposes $g=ell=0$. The field `quadratic` tests the time derivative criterion after convergence. Check $F_a$ separately. For $dot(x)=x$, $dot(y)=y$ launched from $(cos a,sin a)$ and $g=y+(x-2)^2$, the hit at $a=0$, $H=ln 2$ has $F_a=2$ and $F_(H H)=8$. Indeed $F=exp(H)sin a+(exp(H)cos a-2)^2$, so both values follow by differentiation.

== Independent distance checks <sec-surface-tests>

The test `rotating_paraboloid_system` has
$
  dot(x)=x-b y, quad dot(y)=b x+y, quad dot(z)=-z+3(x^2+y^2).
$
The cylindrical radius satisfies $dot(r)=r$ and the angle advances at rate $b$. The difference $z-r^2$ has derivative $-(z-r^2)$, so precisely the points on the paraboloid approach the origin in backward time. On this surface the squared line element is $(1+4r^2) (dif r)^2+r^2 (dif theta)^2$. Dropping angular motion bounds the length below by the absolute change of a primitive of $sqrt(1+4r^2)$. A monotone meridian attains that bound. The primitive vanishing at zero gives
$
  rho(r)=frac(r sqrt(1+4r^2),2) + frac(op("asinh")(2r),4) .
$ <eq-paraboloid-distance>
Differentiation recovers the integrand. The first tangent circle has height error $delta^2$. The tutorial compares the radius on every ring and height on the outer ring, where this initial error has decayed.

For the atmospheric model of @Lorenz1963[p. 135, (25)–(27)] use
$
  dot(x)=10(y-x), quad dot(y)=28x-y-x z, quad dot(z)=x y-(8z)/3 .
$ <eq-surface-lorenz>

#remark[
  The Bristol preprint of @ENGLAND2007[2006, p. 11, (8)] prints the forcing in the second equation with a negative sign. The term is $+28x$ in @eq-surface-lorenz, in agreement with Krauskopf and Osinga in @Krauskopf2007[chapter 4, (4.15)]. The determinant of the planar linearization at zero is $10(1-28)<0$. The negative forcing would give $10(1+28)>0$ with trace $-11$, eliminating the saddle. The vertical rate is exactly $-8/3$.
] <rem-england-lorenz>

The planar eigenvalues are $(-11 plus.minus sqrt(1201))/2$, from the trace and determinant. Together with the vertical rate this gives a two-dimensional stable manifold. The vertical line is invariant and converges to zero. Its straight segment attains the lower bound $abs(z)$ for length from the origin. The isometry $(x,y,z) -> (-x,-y,z)$ commutes with the field by substitution and fixes the origin. It preserves the stable manifold and the lengths of all paths on it, hence every intrinsic ring. These two tests in @tutorial-global-manifolds probe different directions of the computed surface before taking a section.
