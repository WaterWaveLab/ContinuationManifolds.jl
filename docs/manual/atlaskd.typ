// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Higher-dimensional polytope atlases <atlaskd>

A triangular cut can change a cube without adding a single vertex.
Slice $[-1,1]^3$ by $x+y+z=1$, keeping the origin. Three old corners
already lie on the plane. Each now belongs to four faces. A rule that
expects exactly three faces at a corner would discard the very points
that determine the new boundary.

This small experiment decides how to carry the construction of @atlas2d
into higher dimensions. The chart equations, frame transport and overlap
tests stay the same. The change lies in representing a cell and following
its edges as successive cuts alter the boundary.

#drawing("atlaskd_polytope_s3", caption: [
  The triangular facet on the left joins three existing cube vertices.
  The right panel compares the tetrahedral volume of the three-sphere
  with $2 pi^2$, using all four ambient coordinates. The dotted line
  shows a quadratic dependence on chart radius for comparison.
], placement: none) <fig-atlaskd_polytope_s3>

== What information specifies a cell? <sec-atlaskd-cell>

Henderson's account of convex cells in @Krauskopf2007, pp. 79--86,
supplies the two complementary descriptions. In a $k$-dimensional
tangent space, $k gt.eq.slant 2$, write
$
  P={s in RR^k : A s lt.eq.slant b}, quad
  C=P ∩ {s : norm(s) lt.eq.slant R}.
$ <eq-atlaskd-cell>
The rows of $A$ are outward normals $a_j^T$. Store the vertices $V$ of
the bounded polytope $P$ and, for each one, its tight rows
$I(v)={j : a_j^T v=b_j}$. The spherical part of the chart belongs to
$C$. Keeping the outer vertices of $P$ makes the frontier test in
@prop-enclosing-cube possible. The row numbers in $I(v)$ refer to
inequalities. Each row also has a separate label for the site or
physical bound that supplied it.

Start with $L>R$ and $P=[-L,L]^k$. For each coordinate the two rows are
$e_j^T s lt.eq.slant L$ and $-e_j^T s lt.eq.slant L$. At a vertex each
coordinate is fixed independently at one of its two endpoints. Indeed a
free coordinate would permit a displacement of either sign and hence
a nontrivial segment through that point. Conversely fixing every coordinate
leaves only one point. There are $2^k$ vertices and precisely $k$ choices
of one coordinate to vary at each. Counting both ends gives $k 2^(k-1)$
edges. With $k=2$ this is exactly the enclosing square of @sec-atlas-frontier.

#remark[
  The lower rows on p. 80 of Henderson's chapter in @Krauskopf2007
  are printed in homogeneous coordinates as
  $(-e_j,+1) dot (v,1) lt.eq.slant 0$. Together with $v_j lt.eq.slant 1$
  they would force $v_j=1$. The unit cube needs the row $(-e_j,-1)$.

  On p. 102 the barycentric sums for a face of dimension $n$ have
  respective upper limits $n+k$ and $n-k$. Such a simplex has exactly
  $n+1$ vertices. Both sums must run from zero to $n$, giving
  $F(sum_(j=0)^n alpha_j v_j)=0$ and $sum_(j=0)^n alpha_j=1$.
  A point in the face also requires $alpha_j gt.eq.slant 0$ for every
  $j$. The ambient dimension changes the length of each vertex vector,
  while the face dimension fixes the number of weights.
] <rem-henderson-cube>

== Which pairs of vertices form edges? <sec-atlaskd-edges>

A vertex is called simple in dimension $k$ if it lies on exactly $k$
distinct facets. At a nonsimple vertex extra planes can be tight.
Repeating the same cut can even supply two copies of one plane.
Counting rows then overestimates the number of independent constraints.

#theorem[
  Let $P$ be a bounded full-dimensional convex polytope in $RR^k$.
  Two distinct vertices $v,w$ are joined by an edge precisely when
  $
    op("rank") A_J = k-1, quad J=I(v) ∩ I(w).
  $ <eq-atlaskd-edge>
  The matrix $A_J$ contains the common tight rows, including any
  redundant ones.
] <thm-polytope-edges>

#proof[
  Put $m=(v+w)/2$. Every row slack at $m$ is the mean of two
  nonnegative endpoint slacks. It vanishes exactly for rows in $J$.
  Thus $m$ belongs to the face
  $F={s in P : A_J s=b_J}$, together with both endpoints.
  To see that this set is a face, observe that an interior point of a
  segment in $P$ can have zero slack only if both endpoints have zero
  slack in every one of those rows.

  All other rows have strictly positive slack at $m$. There are finitely
  many, so displacements in $ker A_J$ of sufficiently small norm preserve
  every one of those inequalities. More explicitly, each nonzero row
  outside $J$ permits a displacement of norm less than
  $(b_j-a_j^T m)/norm(a_j)$. Take the smallest such radius, or any
  positive radius when no such row remains. Hence $F$ contains a relative
  neighbourhood of $m$ in $m+ker A_J$ and lies in that same affine space.
  Its dimension is $k-op("rank") A_J$.

  If this dimension is one, boundedness and convexity make $F$ a closed
  segment. The two distinct vertices in it must be the two endpoints,
  so the segment is an edge. Conversely suppose $[v,w]$ is an edge.
  For each direction $d in ker A_J$ both $m+epsilon d$ and $m-epsilon d$
  belong to $P$ for small positive $epsilon$. Their midpoint belongs to
  the edge, which is a face. Both points must therefore lie on that edge.
  Every such direction is parallel to $w-v$, and $w-v$ itself belongs
  to the kernel. The kernel has dimension one, giving the required rank.
]

=== Update the vertices after a cut

Intersect $P$ with $a^T s lt.eq.slant b_*$ and suppose the intersection
has nonempty interior. Retain all old feasible vertices, including those
on the cutting plane. For each edge $[v,w]$ whose endpoint slacks have
strictly opposite signs, insert
$
  v + (b_*-a^T v)/(a^T (w-v)) (w-v).
$ <eq-atlaskd-intersection>
An endpoint already on the plane belongs to the retained list. An entire
edge on the plane contributes no further point.

To prove completeness, take a new vertex $x$ and consider the old tight
rows there. Their common nullspace has positive dimension, since otherwise
they determine $x$ uniquely and it was already a vertex. The cutting plane
must be tight, since a strict inequality leaves a short segment through $x$
in every old null direction. If two or more independent directions remain,
one nonzero combination is parallel to the cutting plane. A short segment
in this direction would survive, contradicting extremality. Thus the old
face has dimension one by the same slack argument as in
@thm-polytope-edges. The new vertex is its transverse intersection with
the plane, which is @eq-atlaskd-intersection. Conversely such a crossing
adds one independent equation to the $k-1$ independent edge rows, fixing
a single feasible point. It is extreme because any segment through it
would have to satisfy all $k$ equalities.

Merge coincident intersections, recompute the tight rows at every vertex,
then recover the edges by @thm-polytope-edges. In floating-point arithmetic
normalize each plane before comparing slacks with a tolerance scaled by
the half-width. Resolve near-dependent rows by a rank test and repeat
delicate cuts at higher precision. The budget `max_vertices` applies to
each cell. Even before clipping, the default budget of 4096 is filled
by a cube in twelve dimensions.

== What does the seven-vertex cube measure? <sec-atlaskd-cut>

#proposition[
  The part of $[-1,1]^3$ with $x+y+z lt.eq.slant 1$ has seven vertices,
  twelve edges, seven facets and volume $20/3$.
] <prop-cut-cube>

#proof[
  Only $(1,1,1)$ violates the inequality. Its three neighbours
  $(-1,1,1)$, $(1,-1,1)$ and $(1,1,-1)$ lie on the cutting plane.
  No edge crosses the plane strictly. The preceding construction thus
  leaves seven vertices. The three edges incident to the removed corner
  disappear and three new edges join its neighbours pairwise. Each is a
  diagonal of an old square, so none was an old edge. This leaves
  $12-3+3=12$ edges. Three old squares remain whole, three become
  triangles and the new triangular facet brings the total to seven.

  The removed tetrahedron has three perpendicular legs of length two
  meeting at the deleted corner. Its volume is the product of these
  lengths divided by six. Subtraction from the cube yields
  $8-2^3/6=20/3$. The independent count $7-12+7=2$ checks the boundary.
]

For a cell containing the origin, triangulate each flat facet from one
of its vertices and join the triangles to the origin. Almost every ray
from an interior origin meets the boundary at one point in the interior
of one triangle. The resulting tetrahedra cover the cell with disjoint
interiors. A facet on a plane through the origin contributes zero volume,
as follows also by moving the apex to the boundary by continuity.
A triangle with columns $a,b,c$ contributes $abs(det[a,b,c])/6$.
Coincident facets count once. In the plane the corresponding sum is
one half the absolute value of the cyclic sum of oriented vertex
determinants. This is the flat volume returned by `polytope_volume`,
before intersection with the ball in @eq-atlaskd-cell.

== How do the cells fill a three-sphere? <sec-atlaskd-flags>

A complete flag in a three-dimensional cell is a chain of incident faces
$
  "vertex" subset "edge" subset "facet" subset "cell".
$
Choose one point in the relative interior of every face, shared whenever
two cells meet there. The mean of the vertices of a convex face is one
choice. A supporting inequality strict at even one vertex is strict at
that mean, so it lies in the relative interior. Each flag gives a
tetrahedron with these four points as vertices.

#proposition[
  In a convex flat polytope these flag simplices form a subdivision.
  An uncut three-cube contributes 48 tetrahedra.
] <prop-atlaskd-flags>

#proof[
  A segment splits at its interior point into its two vertex flags.
  Suppose the claim holds for dimension $d-1$. Subdivide each facet of a
  $d$-cell by that rule. Shared lower faces agree because they have the
  same chosen points. Join every facet simplex to the cell's interior
  point. Every ray from that point hits the boundary in exactly one point
  by boundedness and convexity. This gives coverage, and two cones can
  meet away from their apex only over the intersection of their bases.
  Their interiors are therefore disjoint and their intersection is a
  common face. Each cone appends the whole cell to one facet flag.
  The induction proves the claim. The cube has six facets, four edges
  per facet and two choices of endpoint, hence $6 dot 4 dot 2=48$ flags.
]

For a curved atlas first solve @eq-atlas-ambient on the manifold.
Correct the common edge and facet points subject to their shared
constraints. Use each point once in the vertex list and reuse its
index on both sides. The flat proof explains how the faces fit together.
A highly distorted lift can still invert a simplex, so inspect the
orientation and count the incident tetrahedra on every triangular face.
The closed dual connects four centres at an ordinary common power
vertex. At a higher tie triangulate the convex hull in one tangent
space, joining the least-indexed site to triangulated facets opposite it.

On $S^3 subset RR^4$ take $Phi(u)=u^T u-1$ and start at $(1,0,0,0)$.
The tangent space is the three-dimensional orthogonal complement of
$u$. The proof of @eq-atlas-sphere applies with three tangent columns.
The two conditions $norm(s)<1$ and positive normal component still select
the near root. Use `AtlasKD(3)` with working radius $0.4$ and
`adapt_radius=false` in @tutorial-atlas-waves. The cover closes with
208 charts and no exposed directions. The primal mesh has 30,672
tetrahedra, no unpaired facets and Euler characteristic zero. These are
numerical checks on the sampled cover.

The exact comparison comes from $u=(cos t,sin t thin omega)$ with
$omega in S^2$ and $0 lt.eq.slant t lt.eq.slant pi$. The $t$ derivative
has length one and is orthogonal to the two angular derivatives, each
scaled by $sin t$ from the unit two-sphere. Thus the intrinsic volume is
$
  op("vol")(S^3)=4 pi integral_0^pi sin^2 t dif t
    = 4 pi [t/2-sin(2t)/4]_0^pi = 2 pi^2 .
$ <eq-atlaskd-s3>

For each tetrahedron take the three edges from one corner as the columns
of a four-by-three matrix $E$. Write $E=Q R$ with orthonormal columns
in $Q$ and a triangular matrix $R$. The parallelepiped in this subspace
has volume $abs(det R)$ and $det(E^T E)=(det R)^2$. The flat tetrahedron
therefore contributes $sqrt(det(E^T E))/6$. Use `metadata[:full_points]`
for this calculation. The primal sum gives $19.2330$, about $2.6%$ below
@eq-atlaskd-s3. The dual sum on 1,278 tetrahedra gives $17.2969$.
The three displayed coordinates can identify points
on opposite sides of the sphere. For a non-Euclidean constant metric,
replace $E^T E$ by $E^T W E$, since the scaled edges are $W^(1/2) E$.

== When does increasing precision help? <sec-atlaskd-precision>

The same bordered equations serve `Float32`, `Float64`, `Double64` and
`BigFloat`. The cost of one frame includes a factorization and one solve
per tangent column for the direct bordered method of @Govaerts2000.
The iterative alternative of @Saad1986 instead applies the bordered
operator on each Krylov step. The number of such steps depends on the
operator and the stopping criterion.

Start on the unit two-sphere at $u_0=(1,2,3)^T/sqrt(14)$ and lift the
tangent step $s=(1/5,1/7)^T$. For the computed point $u$ the table gives
the residual $abs(u^T u-1)$ and the radial error $abs(norm(u)-1)$.
Rotate the starting frame by $pi/4$ to obtain $Q_r$, then transport
this frame at the same point $u_0$. For the aligned frame $Q_b$ the
third error is the largest absolute entry of $Q_b^T Q_r-I$.

The radius $4/5$ gives the cube $[-1,1]^3$. Cut it by
$x + y + z lt.eq.slant 1$ and compare its volume with $20/3$ from
@prop-cut-cube. The step and this reference volume require rounding
in binary arithmetic. A zero in the table means that the two computed
values agree at the working precision.

#numbers-table("atlasPrecision")

For a separate check of roundoff, fix the centre and tangent
step on the unit sphere and compare the corrected point with
@eq-atlas-sphere. Use the same input type for the point, the frame and
the step. A useful choice in two tangent dimensions is $(1/5,1/10)$,
well inside the unit disk. Compare the residual, the error in the
tangent conditions and the distance to the near root. The latter will
also expose a correction that has crossed to the opposite side.

For that step at the first coordinate pole, both the bordered elimination
and the Krylov correction took two, three, five and six Newton iterations
in the order `Float32`, `Float64`, `Double64` and 256-bit `BigFloat`. The
distances to the analytic lift evaluated in the same arithmetic were
$0.5$, $7$, $0.125$ and $0.5$ times the spacing above one, respectively.
These measurements compare two evaluations at one point. They cannot
rank the two methods by cost on a large system.

An error that decreases with the unit roundoff at a fixed step indicates
sensitivity to arithmetic. If the lift is accurate but the volume remains
low, reduce the chart radius and resolve the mesh again. Increasing
precision alone cannot remove the difference between curved patches
and their flat tetrahedra. The same distinction matters for waves, where
the Fourier truncation in @eq-atlas-spectral adds a third source of error.
