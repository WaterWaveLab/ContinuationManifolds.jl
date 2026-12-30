// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Two-dimensional solution manifolds and fold sheets <atlas2d>

Can two waves have the same controls and still be different solutions?
A curve traced at one fixed wavelength can miss a second branch or turn
back at a fold. Allowing two controls to vary brings a surface into view.
We shall follow that surface in the space of states, then ask what a
particular pair of measurements can distinguish.

A sphere gives the first test. At a point above the equator the horizontal
coordinates also describe a point below it. At the equator the two answers
meet. A chart on the tangent plane can pass through this circle even though
the height has ceased to be a smooth function of the horizontal coordinates.

#drawing("atlas_sphere_torus", caption: [
  The sphere's equator lies inside the ring of projected torus centres
  on the left. The right panel compares relative area errors as the
  requested chart radius changes. A curvature limit can select the same
  working radius for several requests. The dotted line indicates a
  quadratic reference slope.
], placement: none) <fig-atlas_sphere_torus>

In @tutorial-atlas-waves the measured area of the unit sphere rises from
$12.50674$ to $12.55137$ when the chart radius falls from $1/4$ to $1/8$.
Both triangulations give Euler characteristic two. Geometry improves even
when the topology count stays fixed. We shall see which observations test
the local equations, which test the joining of charts and which test the
wave model itself.

== What can be predicted before continuation? <sec-atlas-tests>

Take a unit vector $u_i$ and two orthonormal columns $Q_i$ perpendicular
to it. The normal line over a tangent coordinate $s$ consists of the points
$z u_i + Q_i s$. Substitution into the sphere equation gives
$z^2 + norm(s)^2 = 1$. Continuity from $z=1$ selects the near lift
$
  X_i (s) = sqrt(1-norm(s)^2) u_i + Q_i s , quad norm(s) < 1 .
$ <eq-atlas-sphere>
The other root solves the same equations at the far side of the sphere.
An arbitrarily small residual therefore says nothing about the choice of
root. The departure from the tangent plane is
$norm(s)^2/(1+sqrt(1-norm(s)^2))$. The normals turn by
$theta = arcsin norm(s)$ and the chord inclination is $theta/2$, since
$(1-cos theta)/sin theta = tan(theta/2)$.

For the unit sphere the parametrization
$(sin v cos t,sin v sin t,cos v)$ has perpendicular coordinate derivatives
of lengths $sin v$ and one for $0 < v < pi$. Integrating over one turn and
over $v$ gives area $4 pi$. At fixed height $z$ the circular section has
radius $sqrt(1-z^2)$, giving length $2 pi$ at the equator. Translating the
sphere leaves these predictions unchanged. The shifted sphere of
@Dankowicz2013, pp. 351--352, is a useful test of premature stopping.

For a ring torus take major radius $A$ and minor radius $b$ with $A>b>0$.
The coordinates
$
  ((A+b cos v) cos t, (A+b cos v) sin t, b sin v)
$
give perpendicular derivatives of lengths $A+b cos v$ and $b$. Integration
over both turns gives $4 pi^2 A b$. The two equatorial radii are $A plus.minus b$.
A tetrahedron boundary models the topology of the sphere, with four vertices,
six edges and four faces. Identifying opposite sides of a rectangle models
the torus, with one vertex, two edges and one face. Subdivision leaves
$chi=V-E+F$ unchanged, since splitting an edge adds one vertex and one edge,
while dividing a face by a diagonal adds one edge and one face. The two
expected values are two and zero.

The pillow of @Dankowicz2013, pp. 362--363, tests a different hazard.
Its equation is $Phi(u)=sum_(j=1)^3 (u_j^4-u_j^2)=0$. On a ray $u=r d$
with $norm(d)=1$ the equation becomes $r^2 (r^2 sum_j d_j^4-1)=0$.
The outer sheet has $r=1/sqrt(sum_j d_j^4) gt.eq.slant 1$ and satisfies
$u dot nabla Phi=2 norm(u)^2>0$. The origin solves the equation but has
zero gradient and is isolated. It cannot seed a regular two-dimensional chart.

== Which coordinates survive a fold? <sec-atlas-lift>

The local construction follows Part III of @Dankowicz2013, especially
pp. 297--304, and the moving frames of @Rheinboldt1998, pp. 77--80.
Pack the state and final parameter as $u=(x,p) in RR^n$. Include fixed
monitor equations in the residual $Phi: RR^n -> RR^(n-k)$. Leave free
observables available to measure the answer. Suppose $Phi$ is twice
continuously differentiable and $J_i = D Phi(u_i)$ has rank $n-k$ at a
solution $u_i$. The implicit function theorem gives a regular local
$k$-manifold $cal(M)$, with tangent space $ker J_i$. Here $k=2$ until
we return to the general case in @atlaskd.

Choose a constant positive diagonal metric $W$. For dimensional quantities
a diagonal entry can be the reciprocal square of a characteristic scale,
so that $norm(v)_W^2 = v^T W v$ is dimensionless. Let $U$ have orthonormal
columns spanning $ker(J_i W^(-1/2))$. Then $Q_i=W^(-1/2) U$ satisfies
$J_i Q_i=0$ and $Q_i^T W Q_i=I_k$. Define $L_i=Q_i^T W$ and solve
$
  Phi(X_i (s))=0, quad L_i (X_i (s)-u_i)=s, quad X_i (0)=u_i .
$ <eq-atlas-lift>

#proposition[
  A unique local lift near $u_i$ satisfies @eq-atlas-lift. Its derivative
  at zero is $Q_i$. At a nearby lifted point $u$ its derivative uses the
  same bordered matrix as the correction.
] <prop-atlas-inverse>

#proof[
  Stack the rows to form $B_i (u)=mat(D Phi(u); L_i)$. If
  $B_i (u_i) v=0$, the first rows give $v=Q_i a$ for some $a$ and the
  last rows give $a=0$. The square matrix is invertible. The implicit
  function theorem applied to both equations gives the unique nearby lift.
  Invertibility persists on a neighbourhood by continuity. Differentiation
  with respect to $s$ gives
  $
    B_i (X_i (s)) D X_i (s)=mat(0; I_k).
  $ <eq-atlas-transport>
  At zero the columns of $Q_i$ solve this system, which proves the claim.
]

Start at $u_i+Q_i s$. A Newton correction $Delta u$ solves
$
  B_i (u) Delta u = mat(-Phi(u); s-L_i (u-u_i)).
$
Shorten the correction until the larger of the two residual norms decreases.
A displacement limit, when supplied, also bounds the distance from the
initial prediction. When the lift succeeds, solve @eq-atlas-transport with
one factorization and $k$ right-hand sides. Orthonormalize its columns in
the metric and align the result with the parent frame. This is the operation
behind `chart_lift` and `transport_tangent_frame`.

The last physical coordinates need not furnish a good algebraic border.
A column permutation chosen by pivoted orthogonal factorization of the
Jacobian gives blocks $B_i Pi = mat(A,B; C,D)$ with $A$ square and
nonsingular at full row rank. For a right-hand side $(f,g)$, eliminate the
first unknown $x$ from $A x+B y=f$. The second row becomes
$
  (D-C A^(-1) B)y=g-C A^(-1) f, quad x=A^(-1)(f-B y).
$
Each inverse denotes a solve. Undo the permutation on the solution.
The bordered elimination of @Govaerts1991, p. 473, and the multiple-border
form of @Govaerts2000, pp. 65--66, address the numerical sensitivity of
these operations. A direct solve with the whole matrix provides a comparison.
The iterative alternative uses the residual-minimizing method of @Saad1986,
p. 860. It acts on a vector by evaluating the Jacobian action and the
$k$ reference rows. A matrix-free correction still needs an initial frame.

== How should the frame turn? <sec-atlas-frame>

A rotation within a tangent plane can change both local coordinates.
A reflection can also reverse the orientation of a contour. Let $T$ be
the reference frame and $Q$ the new one, both orthonormal in $W$. Write
$
  T^* W Q=V_1 Sigma V_2^*, quad Sigma=op("diag")(sigma_1,dots,sigma_k),
$ <eq-atlas-svd>
where the singular values are nonnegative and decreasing. The star denotes
transpose for real matrices.

#proposition[
  Among orthogonal right factors $O$, the closest frame $Q O$ to $T$ in
  weighted Frobenius norm is given by $O=V_2 V_1^*$. The minimizer is
  unique if the overlap has full rank.
] <prop-atlas-procrustes>

#proof[
  Expand $norm(W^(1/2)(Q O-T))_F^2$ as
  $2k-2 op("tr")(T^* W Q O)$. Cyclic permutation under the trace reduces
  the quantity to maximize to $sum_j sigma_j Z_(j j)$ with
  $Z=V_2^* O V_1$. Every diagonal entry is at most one because each row
  is a unit vector. The choice $Z=I$ attains the upper bound
  $sum_j sigma_j$ and gives the asserted factor. When every singular value
  is positive, equality forces every diagonal entry to be one and the
  remaining entries in every row to vanish. The aligned overlap is then
  $V_1 Sigma V_1^*$, which is positive definite.
]

#remark[
  The moving-frame discussion on p. 236 of @Allgower2003 writes
  $V_1^* T^* Q V_2=Sigma$ in Euclidean coordinates but uses the right
  factor $V_1 V_2^*$. The factors must change places as in
  @prop-atlas-procrustes. For example let $Q=T R$, where $R$ rotates by
  $pi/4$. Take $V_1=R$ and $V_2=I$. The printed expression yields
  $T R^2$, a quarter turn within an unchanged plane. The minimizing
  expression yields $T$.
] <rem-allgower-procrustes>

For a right singular vector $v_j$, the projection of $Q v_j$ onto the old
plane has metric length $sigma_j$. Its orthogonal remainder
$(I-T T^* W) Q v_j$ has length $s_j$ with $s_j^2+sigma_j^2=1$.
The principal angle is $op("atan2")(s_j,sigma_j)$. Computing the remainder
directly avoids subtracting nearly equal numbers when the planes almost
agree. A near-right angle signals that the reference coordinates are
becoming singular.

== How far can a chart reach? <sec-atlas-radius>

Differentiate @eq-atlas-transport once more at zero. Writing $q_a$ for
column $a$ of $Q_i$, the entries $K_(a b)=partial_a partial_b X_i (0)$
solve
$
  B_i (u_i) K_(a b) = mat(-D^2 Phi(u_i)[q_a,q_b]; 0),
  quad kappa^2=sum_(a,b) norm(K_(a b))_W^2 .
$ <eq-atlas-hessian>
The lower rows place these entries in the metric normal space. The mixed
entries occur twice in the sum. For a unit vector $v$, Cauchy--Schwarz
bounds the norm of $sum_(a,b) v_a v_b K_(a b)$ by $kappa$ because
$sum_(a,b) v_a^2 v_b^2=1$.

A supplied second derivative or Taylor expansion gives the Hessian
actions. Otherwise use centred lifted chords. The axial numerator
$X_i (h e_a)-2 X_i (0)+X_i (-h e_a)$ divided by $h^2$ converges to
$K_(a a)$. For distinct indices take the four lifts at
$h (sigma e_a + tau e_b)$ with $sigma,tau in { -1,1 }$. Multiply each by
$sigma tau$, sum and divide by $4 h^2$. The constant, linear and pure
quadratic terms cancel. The mixed term contributes $4 h^2 K_(a b)$ before
division. Small $h$ also magnifies lift errors by a factor of order $h^(-2)$.

#proposition[
  Suppose the lift is twice continuously differentiable on a ball and
  $norm(D^2 X_i (y)[v,v])_W lt.eq.slant K$ there for every unit $v$.
  Every step in this ball satisfies
  $
    norm(X_i (s)-u_i-Q_i s)_W lt.eq.slant K norm(s)^2 / 2 .
  $ <eq-atlas-radius>
] <prop-atlas-radius>

#proof[
  Apply the fundamental theorem of calculus twice to $g(t)=X_i (t s)$.
  The difference $g(1)-g(0)-g'(0)$ equals
  $integral_0^1 (1-t) D^2 X_i (t s)[s,s] dif t$.
  The segment lies in the ball. Bilinearity bounds the norm of the
  integrand by $(1-t) K norm(s)^2$, including at $s=0$. Its integral is
  $K norm(s)^2/2$. Substituting the initial derivative from
  @prop-atlas-inverse gives @eq-atlas-radius.
]

A departure tolerance $epsilon$ permits $H lt.eq.slant sqrt(2 epsilon/K)$
when $K>0$. The distinction between $K$ and the centre estimate $kappa$
matters. On the unit sphere the lift in @eq-atlas-sphere has a bounded
Hessian at the centre but its radial derivative diverges at the rim.

The chord makes an angle $alpha$ with the original plane. Its tangential
length is $norm(s)$ by @eq-atlas-lift, so
$tan alpha lt.eq.slant K norm(s)/2$. For unit vectors $v,w$ the polarization
identity writes the mixed second derivative as one quarter of the difference
of the diagonal actions on $v+w$ and $v-w$. The sum of their squared lengths
is four. Thus the same bound $K$ holds for mixed actions. Integrating along
the ray gives $norm((D X_i (s)-Q_i) v)_W lt.eq.slant K norm(s)$.
The derivative difference is normal to the old plane by
@eq-atlas-transport, and the projected derivative has unit length.
Taking the largest inclination therefore bounds $tan theta$ by $K norm(s)$.

The radius proposal uses the three restrictions together. For safety
factor $sigma$, radius ratio $eta$, and maximum angles $theta_m,alpha_m$,
the unclipped estimate when $kappa>0$ is
$
  R = eta sigma min(sqrt((2 epsilon)/kappa),
    (tan theta_m)/kappa, (2 tan alpha_m)/kappa).
$
The trial scale is $H=R/eta$. For zero curvature the maximum radius supplies
the cap. The lower and upper radius limits and the growth cap of five
quarters of the parent radius constrain the proposal. The comparison with
the measured departure and the two measured angles still decides each step.
The Hessian construction in Henderson's chapter of @Krauskopf2007,
pp. 101--102, motivates this local estimate.

== Where does the next chart belong? <sec-atlas-frontier>

The multiple-parameter continuation of @HENDERSON2002 is described by
Henderson in the chapter _Higher-Dimensional Continuation_ of @Krauskopf2007,
pp. 109--110. The key observation is that a finite set of vertices can
tell us whether a local search still has room to grow. Maintain a bounded
convex polytope $P_i$ around zero in tangent coordinates, separately from
the ball of radius $R_i$. A vertex $v$ with $norm(v)>R_i$ proposes
$s=R_i v/norm(v)$. Convexity puts the whole radial segment into $P_i$.

#proposition[
  A polytope inscribed in the working ball cannot initiate growth by the
  exterior-vertex rule, even after further cuts. An initial cube
  $[-L,L]^k$ with $L>R_i$ admits a step in every vertex direction.
] <prop-enclosing-cube>

#proof[
  Every convex combination of vertices in the closed ball has norm at
  most $R_i$ by the triangle inequality. Intersecting their convex hull
  with a half-space preserves containment in the ball. In particular,
  corners with coordinates $plus.minus R_i/sqrt(k)$ have norm exactly
  $R_i$ and none qualifies. In the enclosing cube all corners have norm
  $sqrt(k)L>R_i$. Each proposed radial point has coordinates of magnitude
  $R_i/sqrt(k)<L$ and hence lies strictly inside the cube.
]

In the plane `init_enclosing_polygon` uses $L=5R_i/4$ by default.
For a regular polygon of $m$ sides, a right triangle from the centre to
a vertex and the midpoint of the adjacent side gives circumradius
$L/cos(pi/m)$ at fixed inradius $L$. For the square take $R_i=1$ and
place four equally weighted neighbours at distance $5/4$ along the axes.
The four cuts fall at $plus.minus 5/8$. The remaining corners have norm
$5 sqrt(2)/8<1$, so this chart can retire.

=== The power of a site decides the cut <sec-atlas-power>

In one common tangent plane assign a point $s$ to the site $s_i$ when
its power $norm(s-s_i)^2-R_i^2$ is smallest. Expand the squares and cancel
$norm(s)^2$. The common boundary with site $s_j$ lies in the line
$
  2 (s_j-s_i) dot s = R_i^2-R_j^2-norm(s_i)^2+norm(s_j)^2 .
$ <eq-atlas-plane>
The side of the smaller power for $i$ has the left side no larger than
the right. In chart $i$ take $s_i=0$ and $d=L_i (u_j-u_i)$. The retained
half-plane is
$
  d^T s lt.eq.slant b_(i j), quad
  b_(i j)=(norm(d)^2+R_i^2-R_j^2)/2 .
$ <eq-atlas-cut>
The reverse cut uses the projection of $u_i-u_j$ in chart $j$.
Curvature can make the two projected lengths different.

#remark[
  The general plane below the diagram on p. 91 of Henderson's chapter in
  @Krauskopf2007 has a plus sign before $norm(s_i)^2$. The minus sign
  in @eq-atlas-plane is essential. Equal radii at sites one and three on
  a line must bisect the segment at two, while the printed sum gives
  $5/2$. The subsequent formula along the segment has the correct sign.
  Setting the first site to zero conceals the discrepancy.
] <rem-henderson-bisector>

Check centre slack before clipping. With $R_i=1$, $R_j=6/5$ and
$norm(d)=1/2$, the ratio of radii is below $sqrt(2)$, yet
$b_(i j)=-19/200$. Shrinking the larger neighbour and rebuilding its cuts
can recover positive slack. In a common plane the sufficient condition
$R_j^2 lt.eq.slant R_i^2+(4 norm(d)/5)^2$ gives
$b_(i j) gt.eq.slant 9 norm(d)^2/50>0$ for distinct sites. Using the
smaller of the two projected lengths makes the same margin available
in either direction after enforcing both radius bounds.

=== Cut the boundary in order

Use the single-plane cut of @Sutherland1974 and the polygon
ordering of @Dankowicz2013, pp. 354--357. Put $g(v)=a^T v-b$ and
keep $g lt.eq.slant 0$. Along an oriented edge $x -> y$ the affine function
has value $(1-t) g(x)+t g(y)$. For opposite signs its unique zero gives
$
  z=x+g(x)/(g(x)-g(y)) (y-x).
$
If both endpoints lie inside, emit $y$. On exit emit $z$ and on entry
emit $z$ followed by $y$. An edge entirely outside contributes nothing.
These four cases exhaust the possible intersections of an interval with
a half-line. The closing edge completes the traversal. Coalesce repeated
endpoints, include every tight plane in the vertex labels and check the
signed area. An outgoing edge keeps its old support unless it lies on the
new cut. Intersecting each boundary segment with the working circle also
locates the endpoints of exposed arcs.

=== Test overlap in the full space

For neighbours with working radii $R_i,R_j$, put
$Delta=u_j-u_i$, $s=L_i Delta$ and $t=-L_j Delta$. The two projected
lengths must be positive and smaller than $R_i+R_j$. Check the two normal
departures and test a point in the proposed overlap. With
$gamma=R_i/(R_i+R_j)$ form
$
  u=X_i (gamma s), quad v=X_j (L_j (u-u_j)).
$
Require that the second coordinate stays inside the tested radius and
that $v$ agrees with $u$ in the full metric. Check the return coordinate
and repeat in the other direction from $(1-gamma)t$. Only then form
reciprocal cuts. Coincidence at one point alone would not establish the
validity of a whole intersection.

The planes $z^2=delta^2$ explain this precaution. Two points with the
same horizontal coordinates on opposite planes are only $2 delta$ apart.
The near lift from either plane keeps its original sign. Lifting the
projection of a point on the opposite plane thus returns the wrong height.
A slight horizontal offset leaves this disagreement unchanged. The two
components require separate seeds.

A physical limit can cut across several charts. For a monitored quantity
$g$ keep both inward slacks $g(u)-ell$ and $h-g(u)$. When a trial leaves
the box, bracket the change of sign along the lifted ray and refine the
crossing. The local tangent to the boundary there comes from differentiating
$g compose X_i$. Its straight cut guides the next steps. The mesh will
impose the original nonlinear equality again. The monitor formulation
follows @Dankowicz2013, pp. 367--379.

#block(inset: 8pt, fill: rgb("f1f5f6"), width: 100%)[
  *One step of the frontier.* Choose the largest available ratio
  $norm(v)/R_i$ among current cells. Lift the radial trial. On a failed
  correction or an excessive angle or departure, halve the radius and
  rebuild the affected cells. Resolve a boundary crossing before adding
  a centre. For an admissible new centre, verify the overlaps, cut both
  cells of every accepted pair and reconsider the changed frontiers.
]

A search can end by exhausting the tested directions, by closing on a
boundary, by reaching a chart budget or by leaving unresolved directions.
Inspect the status and the unresolved set. A finite search from one seed
cannot certify that all components have been found.

== How can neighbouring triangles share the same edge? <sec-atlas-mesh>

Two tangent pictures of a curved edge need not coincide. To give their
triangles common vertices, solve the equal-power equations on the manifold
itself. Define the ambient power
$P_j (u)=norm(u-u_j)_W^2-R_j^2$. For a common site pair the equality
$P_i (u)=P_j (u)$ reduces by expansion to
$
  (u_j-u_i)^T W (u-u_i)
  = (norm(u_j-u_i)_W^2+R_i^2-R_j^2)/2 .
$ <eq-atlas-ambient>
The centre separation here is the full metric distance. Using its
projection from @eq-atlas-cut would place the two sides on different
surfaces.

On a regular two-dimensional sheet take two independent equalities in
addition to $Phi(u)=0$. Each can be a site equality or an active physical
bound. Start the solve from a tangent corner. Discard candidates outside
the domain or beaten in power by a competing chart on this sheet. Check
the inverse lifts of all tied charts. Match the tight labels and the
full coordinates before assigning a common vertex. A single set of labels
can have more than one solution. If the opposite end of a shared edge
is missing, test extra incident sites and bounds with the same equations.

For the primal mesh order each cell's corners in its tangent plane.
Project a shared midpoint back to the manifold subject to its edge
constraint. Join each endpoint to that midpoint and an interior point of
the cell. Each pair of neighbouring cells therefore uses identical
subsegments on the interface. In a convex flat cell these triangles
partition the cell by radial sectors. For curved cells this remains a
geometric approximation. Check orientation, missing facets and intersections
after lifting and again after projection.

For a closed sheet the dual construction joins the three centres tied
at an ordinary restricted power vertex. If more centres tie, sort their
directions about the vertex and triangulate the polygon from the smallest
site index. The picture in Henderson's discussion of restricted diagrams
in @Krauskopf2007, pp. 91--93, explains this duality. A chart adjacent to
a physical boundary can lack a dual neighbour, so use the primal surface
for bounded sheets.

== Which contours are folds? <sec-atlas-fold>

For a scalar observable $g$ and target $l$ set $f(u)=g(u)-l$. Opposite
signs at the endpoints $x,y$ of a mesh edge give a first fraction
$f(x)/(f(x)-f(y))$. Correct to the sheet, retain a bracket and use
bisection whenever interpolation leaves the bracket or stalls. Shared
edge indices give one crossing to both triangles. Join the two crossings
of each regular triangle with increasing $g$ on the left. Record a flat
triangle, a junction or an isolated contact separately. An entire small
loop or a tangency between samples can escape this test.

A change of units should preserve the contour. Let $M$ be the largest
value of $abs(f)$ at the vertices and $epsilon$ the atlas tolerance.
The test treats $abs(f) lt.eq.slant max(delta,16 epsilon M)$ as zero.
The absolute tolerance $delta$ is `atol` in observable units and defaults
to zero. When all samples vanish, every triangle is flat and there is
no distinguished curve.

For a pair of controls $p(u)$ the relevant scalar is instead
$
  C(u)=D p(u) Q(u), quad f(u)=det C(u).
$ <eq-atlas-fold>
Changing the oriented orthonormal frame multiplies $C$ on the right by
a rotation of determinant one. A reflection would reverse the sign. Use
a consistent local orientation for the search. On a nonorientable sheet
one can still identify the zero set using overlapping local orientations.

At rank one choose a nonzero row $(a,b)$ of $C$ and continue the direction
$V=Q(-b,a)^T/sqrt(a^2+b^2)$ smoothly along the patch, keeping the selected
row. On $f=0$ it spans the kernel of the control map restricted to the
sheet. Write $V f$ for the directional derivative and $V^2 f=V(V f)$
for the repeated derivative, including the variation of the field.

#proposition[
  Assume a smooth rank-one critical point with $dif f != 0$ on the
  sheet. A nonzero $V f$ gives an ordinary fold. When $V f=0$ and
  $V^2 f != 0$ the critical image has an ordinary cusp.
] <prop-atlas-cusp>

#proof[
  Take the first local coordinate $r$ to be the control with nonzero
  differential. In a complementary coordinate $t$ the map is
  $(r,t) -> (r,h(r,t))$. Its determinant is $h_t$ up to a smooth nonzero
  factor and the chosen field is a nonzero multiple of $partial_t$.
  At a critical point $h_t=0$. If $h_(t t)!=0$, the critical set is a
  graph $t=t_0 (r)$. Taylor expansion about that graph gives
  $h(r,t)-h(r,t_0 (r))=(t-t_0 (r))^2 b(r,t)$, with $b$ smooth and
  nonzero nearby. Absorbing $sqrt(abs(b))$ in the second coordinate
  gives the two local sides of a fold.

  In the other case the hypotheses give $h_(t t)=0$,
  $h_(t t t)!=0$ and $h_(r t)!=0$. Write the critical curve as $r=r(t)$.
  Differentiating $h_t (r(t),t)=0$ gives $r'=0$ and
  $r''=-h_(t t t)/h_(r t)!=0$ at the point. Its image $gamma$ has
  $gamma'=r'(1,h_r)$. Consequently $gamma'=0$ and
  $det(gamma'',gamma''')=2(r'')^2 h_(r t)!=0$ there. The independent
  quadratic and cubic terms give a semicubical cusp.
]

For the Whitney surface write $p_2=-w^3-p_1 w$. In coordinates $(w,p_1)$
the determinant of the projection to $(p_1,p_2)$ is $3 w^2+p_1$.
Its zero set has image $(-3 w^2,2 w^3)$, its derivative along the kernel
is $6 w$ and its next derivative is six. The origin is thus a cusp.
At $p_1=-1$ and $p_2=0$ the equation factors as $w(w-1)(w+1)=0$.
All three solutions are regular states of the sheet.

#drawing("atlas_waves_folds", caption: [
  The marked control pair in panel (a) represents three states of the
  cubic. Panel (b) shows exact capillary profiles. Its axes
  $(x/lambda,y/lambda)$ are $(X/lambda,Y/lambda)$ in @eq-atlas-profile,
  where $Y$ measures depth. The plot places larger depths higher on the
  page. The profile at $A=0.42$ lies outside the continuation range.
], placement: none) <fig-atlas_waves_folds>

The numerical search refines $f=V f=0$ in chart coordinates and checks
the rank, the gradient of $f$ and the second kernel derivative.
A rank-zero map is recorded separately. Small derivatives call for
repetition at finer resolution or higher precision.

== What stays fixed when a capillary wave changes scale? <sec-atlas-capillary>

For the deep-water wave of @Crapper1957, pp. 533 and 537--538, surface
tension is the only restoring force. The fluid is inviscid, incompressible
and irrotational. Work in the frame moving with the wave and use Crapper's
axes, horizontal to the left and vertical downwards. Let $tau$ be surface
tension divided by density, $lambda$ the wavelength, $k_0=2 pi/lambda$
the wave number and $c>0$ the speed at depth. The pressure jump divided
by density is $tau kappa_s$ with signed curvature positive towards the
fluid. The boundary conditions require a streamline and the balance
$
  tau kappa_s + q^2/2 = c^2/2 ,
$ <eq-atlas-balance>
where $q$ is the local speed. Here $tau$ has units of length cubed per
time squared. Both terms in the balance have units of speed squared.

=== Verify the free boundary

Write $w=phi+op("i") psi$ for the complex potential, with $psi=0$ on the
surface and $psi>0$ in the fluid. Set $z=X+op("i") Y$ and
$t=k_0 w/c$. With a real shape parameter $0<A<1$, put
$zeta=A exp(op("i") t)$. In these variables Crapper's map is
$
  k_0 z = t + (4 op("i") zeta)/(1+zeta),
  quad frac(dif (k_0 z),dif t)
       = 1 - (4 zeta)/(1+zeta)^2
       = ((1-zeta)/(1+zeta))^2 .
$ <eq-atlas-map>
The derivative follows from $dif zeta/dif t=op("i") zeta$. The perturbation
decays as $psi$ increases. Translation by $2 pi$ in $t$ adds exactly one
wavelength to $z$. The surface is a streamline by construction.

For the continuation range $0<A lt.eq.slant 3/10$, the map is one-to-one
on the closed upper half-plane. Indeed the real and imaginary parts of
$(1-zeta)/(1+zeta)$ are proportional to $1-abs(zeta)^2$ and
$-2 op("Im") zeta$, with a common positive denominator. The former
exceeds the absolute value of the latter because $1-A^2>2A$. Its square
has positive real part. The difference quotient of the map between any
two points is the integral of that derivative on the straight segment,
parametrized over the unit interval. Its positive real part prevents two
distinct points from having the same image. The inverse potential is
analytic in the fluid, so its real part is harmonic.

On real $t$ define $D_+=1+A^2+2 A cos t$ and $D_-=1+A^2-2 A cos t$.
The modulus of the derivative in @eq-atlas-map is $D_-/D_+$.
Hence $q=c D_+/D_-$ and the arclength derivative is
$dif l/dif t=D_-/(k_0 D_+)$. The turning angle $theta$ of the tangent
satisfies
$
  frac(dif theta,dif t)
   = op("Im") ((-4 op("i") zeta)/(1-zeta^2))
   = (-4 A(1-A^2) cos t)/(D_+ D_-) .
$
The first equality differentiates the argument of the complex derivative.
The second uses $abs(1-zeta^2)^2=D_+ D_-$. Dividing by the arclength
derivative gives $kappa_s=-4 k_0 A(1-A^2) cos t / D_-^2$.

Multiply @eq-atlas-balance by $2 D_-^2$. The difference
$D_+^2-D_-^2=8 A(1+A^2) cos t$ makes the coefficient of $cos t$ vanish
exactly when
$
  c^2 = (2 pi tau)/lambda (1-A^2)/(1+A^2) .
$ <eq-atlas-speed>
The limit as $A$ tends to zero gives the linear capillary speed.

=== Recover the two observables

On the surface set $alpha=t/(2 pi)$, measured in turns of the potential.
Taking real and imaginary parts of @eq-atlas-map gives
$
  X/lambda = alpha-(2A sin t)/(pi D_+), quad
  Y/lambda = 2/pi-(2(1+A cos t))/(pi D_+).
$ <eq-atlas-profile>
The derivative of $Y/lambda$ with respect to $cos t$ is
$2 A (1-A^2)/(pi D_+^2)>0$. The deepest point is at $alpha=0$ and
the crest is at $alpha=1/2$. Subtracting the ordinates gives
$
  h/lambda = (4 A)/(pi (1-A^2)), quad
  c^2 lambda = (2 pi tau)/sqrt(1+(pi h/(2 lambda))^2) .
$ <eq-atlas-height>
The second identity follows by expanding
$(1-A^2)^2+4 A^2=(1+A^2)^2$ in @eq-atlas-speed. It predicts the invariant
measured in @tutorial-atlas-waves. In the chosen units, $tau=1$ and
$A=1/5$ give $c^2 lambda = 24 pi/13$, about #number("crapperInvariant").

The unknowns of `crapper_sheet_problem` are $(c,h,A,lambda)$.
The reference wavelength `lambda0` is $lambda_0=1$ in the chosen units.
Use the squared-speed equation and the height ratio as two residuals.
Their Jacobian in $(c,h)$ has determinant $2c/lambda>0$. The positive
sheet is therefore regular throughout the rectangle
$1/20 lt.eq.slant A lt.eq.slant 3/10$,
$lambda_0 lt.eq.slant lambda lt.eq.slant 2 lambda_0$.
The seed is $(A,lambda)=(1/5,3 lambda_0/2)$. The two algebraic residuals
test continuation on an exact family. A spatial approximation of the
whole free boundary would need additional checks.

#remark[
  On p. 538 of @Crapper1957 the extremum after the smaller-root formula
  must be a maximum. Indeed setting $X=0$ away from $t=0$ in
  @eq-atlas-profile gives $A^2-2 A f(t)+1=0$ with
  $f(t)=2 sin(t)/t-cos t$. For $f>1$ the smaller root
  $A=1/(f+sqrt(f^2-1))$ decreases strictly with $f$, whereas
  $h/lambda$ increases strictly with $A$. The first symmetric contact
  therefore requires the largest admissible $f$.
] <rem-crapper-contact>

== What survives a harmonic resonance? <sec-atlas-ripples>

A small higher harmonic may change the measured speed even when the
retained equations have vanishing residual. The fifth-order dispersion
of @Kawahara1972, pp. 260--261, gives a model in which to measure that
effect. Use the periodic scaling of @Creedon2026, pp. 1--2 and 4, with
even real profiles. We shall distinguish a solution of two projected
mode equations and a mean equation from a solution of the full
travelling-wave equation.

=== Move with the wave

In laboratory coordinates write the evolution as
$
  U_t = alpha U_(x x x)+beta_0 U_(x x x x x)+sigma partial_x (U^2).
$
Writing $U(x,t)=v(x-c_0 t,t)$ contributes $c_0 v_x$ on the right of
the equation for $v_t$. For a stationary profile integration in the
moving coordinate gives
$c_0 v+alpha v''+beta_0 v''''+sigma v^2=I$.
Choose the family with $I=0$. This choice does not impose zero mean.
For wave number $k_0>0$ set $x=k_0 (x_"lab"-c_0 t)$ and
$v=(alpha k_0^2/sigma) u(x)$, with $alpha sigma != 0$. Division by
$alpha^2 k_0^4/sigma$ gives
$
  c u + u'' + beta u'''' + u^2 = 0,
  quad c=c_0/(alpha k_0^2), quad beta=(k_0^2 beta_0)/alpha .
$ <eq-atlas-kawahara>
The symbols $c,beta$ now denote dimensionless quantities and the period
is $2 pi$.

#remark[
  The second numbered equation on p. 2 of @Creedon2026 prints
  $sigma partial_x (sigma^2)$ in the moving frame. The chain rule above
  leaves $sigma partial_x (v^2)$, since only the time derivative changes.
  Differentiating the integrated equation on that page gives the same
  nonlinear term.
] <rem-creedon-frame>

=== Keep the mean and the two resonant harmonics

Set $u_N (x)=m+sum_(j=1)^N q_j cos(j x)$ and write $q_0=m$.
The complex Fourier coefficients are $U_0=m$,
$U_(plus.minus j)=q_j/2$ for $1 lt.eq.slant j lt.eq.slant N$ and
zero outside this band. Multiplication adds Fourier indices. Converting
the resulting complex coefficients back to cosines yields
$
  F_j=(c-j^2+beta j^4) q_j
   +(2-delta_(j 0)) sum_(l=-N)^N U_l U_(j-l), quad 0 lt.eq.slant j lt.eq.slant N .
$ <eq-atlas-spectral>
The Kronecker factor leaves the mean unchanged and combines the two
equal nonzero-frequency coefficients. The remaining product coefficients
from $N+1$ to $2N$ give an independent residual tail. There are $N+1$
retained equations in $N+3$ unknowns, including speed and dispersion.

For a linear mode $j$, the multiplier vanishes at $c=j^2-beta j^4$.
Equating the speeds for modes one and two gives $beta=1/5$ and $c=4/5$.
The zero profile there has two vanishing multipliers. Its columns for
speed and dispersion are zero as well, so it is a singular seed.

Put $a=q_1$ and $b=q_2$. With $N=2$ the identity
$2 cos x cos(2x)=cos x+cos(3x)$ and the two cosine squares give
$
  c m+m^2+(a^2+b^2)/2 &= 0, \
  a(c-1+beta+2m+b) &= 0, \
  b(c-4+16 beta+2m)+a^2/2 &= 0.
$ <eq-atlas-two-mode>
For $a b != 0$ divide the last two equations by their leading amplitudes
and subtract. Write $S=a^2+b^2$ and $L=1-beta-b$. Then
$
  beta=(3+b-a^2/(2b))/15, quad c+2m=L .
$
Four times the first residual is $(c+2m)^2+2S-c^2$. The positive-speed
solution therefore has
$
  c=sqrt(L^2+2S), quad m=(L-c)/2=-S/(L+c).
$ <eq-atlas-seed>
The last form avoids subtraction for positive $L$. The elimination uses
nonzero divisors $a,b,15$ and a simple root with derivative $2c>0$.
It thus gives a smooth sheet in $(a,b)$. At $beta=1/5$ the two ratios
are $b/a=plus.minus 1/sqrt(2)$. The missing cosine coefficients are
$a b$ at mode three and $b^2/2$ at mode four. Neither vanishes for these
nonzero ripples.

=== Pass from the projection to small periodic waves

The preceding slopes have a meaning for the differential equation itself.
The following local argument also explains why the two nonzero branches
provide much better seeds than the resonant zero solution.

#proposition[
  Fix a finite nonzero ratio $t_0$. Near $(a,t)=(0,t_0)$ there is a
  smooth family of even solutions of @eq-atlas-kawahara with first
  two coefficients $a$ and $a t$. At fixed $beta=1/5$ there are local
  branches with $b/a -> plus.minus 1/sqrt(2)$ and
  $(c-4/5)/a -> minus.plus 1/sqrt(2)$ as $a -> 0$.
] <prop-atlas-resonance>

#proof[
  Write $V=cos x+t cos(2x)$,
  $u=a V+a^2 w$, $c=4/5+a gamma$ and $beta=1/5+a delta$.
  Let $w$ belong to the even periodic Sobolev space $H^4$ and be
  orthogonal to the two resonant cosines. Set
  $L_0=4/5+partial_x^2+partial_x^4/5$ and $B=gamma+delta partial_x^4$.
  Since $L_0 V=0$, division of the residual by $a^2$ gives
  $
    L_0 w+B V+V^2 + a(B w+2 V w)+a^2 w^2=0 .
  $
  This expression extends to $a=0$. Indeed the Fourier coefficients of
  an $H^4$ function are absolutely summable by Cauchy--Schwarz with
  weights $(1+j^2)^2$, since $sum_j (1+j^2)^(-4)$ converges. The
  supremum norm is thus bounded by a constant times the $H^4$ norm.
  Products map continuously into $L^2$, so the displayed map into
  even $L^2$ is polynomial in its variables.

  Let $P_perp$ remove the two resonant modes. At zero amplitude the
  two cosine components and their complement reduce to
  $
    gamma+delta=-t, quad t gamma+16t delta=-1/2,
    quad L_0 w=-P_perp (V^2).
  $
  The two-by-two determinant is $15t$. On the complement the Fourier
  multiplier $(j^2-1)(j^2-4)/5$ never vanishes, even at zero frequency.
  Its ratio in absolute value to $(1+j^2)^2$ tends to $1/5$ and is bounded
  below away from zero on the remaining finite set. Division therefore
  maps the complementary $L^2$ space boundedly into $H^4$. These two
  blocks form the derivative in $(gamma,delta,w)$ at zero amplitude.
  Both are invertible, so the implicit function theorem gives the
  family near every such $t_0$. For $a != 0$ the coordinates $(a,a t)$
  are independent, with Jacobian determinant $a$.

  On the resonant slice require $delta=0$. Subtracting the two scalar
  equations after division of the second by $t$ gives
  $delta(0,t)=(t-1/(2t))/15$. Its derivative
  $(1+1/(2t^2))/15$ is positive at both zeros. The scalar implicit
  function theorem continues each zero to $t(a)$. There
  $gamma(0,t)=-t$, giving both speed limits.
]

These limits agree with the two fundamental resonant branches described
by @Creedon2026, p. 4. The local argument gives no uniform amplitude
interval. At a fixed small $a$ and $beta=1/5$, `kawahara_wilton_problem`
starts with @eq-atlas-seed, appends zero higher coefficients and corrects
the mean, the remaining harmonics and the speed. It then frees both
amplitudes for continuation. Compare matched solutions at two, four and
eight modes and inspect the omitted tail. At a fixed mode count vary
the chart radius separately. These tests distinguish spectral truncation
from errors in the geometry of the computed sheet.
