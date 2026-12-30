// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Surface extraction, topology certification, and interchange <mesh>

A torus in four state variables has no intrinsic three-dimensional
enclosed volume. To measure one, first specify what is being displayed.
For the two unit oscillators of @eq-tori-rates, use the first phase as
longitude and the second as the angle around a tube. The projection
$
  (x_1,y_1,x_2,y_2) mapsto
  ((R+r x_2)x_1,(R+r x_2)y_1,r y_2), quad R>r>0
$ <eq-mesh-projection>
makes a circular torus. With $R=2$ and $r=1/2$, the exact area is
$4 pi^2$ and the volume is $pi^2$. These numbers test the reconstruction
of the surface. The normal rates of the oscillators do not depend on
either radius.

#drawing("mesh_convergence", caption: [Refinement of the projected circular torus. Doubling both angular counts reduces the leading relative errors in area and volume by a factor of four. The two constants differ because the triangle areas and the enclosed volume depend differently on the polygonal rings.], placement: none) <fig-mesh_convergence>

Three questions arise in order. Do the identified edges really describe
a torus? Does its projection give a regular surface without unwanted
intersections? Which of the coordinates, normals and physical fields
can a reader reconstruct from the chosen format? The first question
admits a combinatorial answer. The second depends on the geometry,
and the third on the interchange convention.

== Unwind the return before joining the edges <sec-mesh-seam>

#proposition[
  For a periodic initial angle and the sheared endpoint relation of
  @eq-tori-strip, the rectangular parametrisation is
  $
    K(a,2 pi tau)=u(a-2 pi rho tau,tau).
  $ <eq-mesh-unshear>
  Its two pairs of opposite edges agree. A direct Fourier flow
  solution in the two original angles already has this form.
] <prop-mesh-seam>
#proof[
  The trajectory starting at $theta$ arrives at $a=theta+2 pi rho tau$.
  Solving for its starting angle gives @eq-mesh-unshear. Adding
  $2 pi$ to $a$ adds a period to that angle. At $tau=1$ the value is
  $u(a-2 pi rho,1)=u(a,0)$ by the endpoint equation. These are
  exactly the two edge identifications. If the field is smooth and
  either autonomous or periodic in the prescribed clock, the field
  values also match there. Differentiating the endpoint relation
  matches the angular derivatives, and the chain rule then matches
  the time derivatives of the rectangular coordinates.
]

Evaluate the time polynomials before angular interpolation. At time
$tau$ the angular shift is $-rho tau$ turns, with the unwrapped rotation.
On the original odd grid the endpoint discrepancy before unshearing is
$X_1-X_0 F(rho)^top$. Its exact vanishing implies closure of the whole
angular interpolant by @thm-shift-unitary. The numerical test compares
this discrepancy with the correction residual and a rounding tolerance.
It is possible to close the wrong surface by joining equal trajectory
indices without compensating for the drift.

Use $n_a,n_b gt.eq.slant 3$ distinct samples on the two circles.
Store $a$ fastest, with vertex number
$
  I(i,j)=1+(i op("mod") n_a)+n_a (j op("mod") n_b).
$
For each pair of consecutive indices take the corners $A,B,C,D$ in
the order $(i,j),(i+1,j),(i+1,j+1),(i,j+1)$. Keep the quadrilateral
or split it into $A B C$ and $A C D$. There is no duplicate last
row or column. A single invariant circle of a map has no second
coordinate to interpolate. For higher-dimensional states give
`torus_mesh` a function of the state with three output coordinates.
For a forced system the forcing phase must be represented if the state
alone does not distinguish the points to be drawn.

== Count edges and examine each vertex <sec-mesh-topology>

#proposition[
  Write $m=n_a n_b$. The periodic quadrilateral grid has counts
  $(V,E,F)=(m,2m,m)$. With a diagonal in every cell they become
  $(m,3m,2m)$. In both cases the Euler characteristic is zero.
] <prop-mesh-grid>
#proof[
  Each index pair gives one vertex, one face, one forward horizontal
  edge and one forward vertical edge. At least three samples in each
  direction ensure that no forward edge is counted again in reverse.
  Each new diagonal joins vertices differing in both coordinates,
  so it is distinct from every old edge. The same count assumption
  makes each diagonal unique. It contributes one edge and splits one
  face into two. Substituting each triple into $V-E+F$ gives zero.
  Identifying opposite sides of the rectangle independently gives
  the product of the two angular circles, hence the torus.
]

Each oriented face contributes its directed edges. A single occurrence
is a boundary edge, a pair must have opposite directions for compatible
winding, and more than two occurrences violate the surface condition.
The function `boundary_edges` returns the start, end and incident cell
of every single occurrence. For consistent manifold boundaries each
arrival has exactly one outgoing edge. Walking until the starting
vertex occurs again gives a loop.

#theorem[
  In a finite polygonal surface complex with distinct corners per face
  and faces meeting along common cells, form the link of a vertex by
  taking one node per incident edge and joining consecutive edges at
  every face corner. An interior manifold vertex has a single cycle
  as its link. A boundary manifold vertex has a single path. Conversely
  either link gives the stated local surface. Isolated vertices fail
  both tests.
] <thm-mesh-link>
#proof[
  Cut a small corner from every incident polygon by joining points
  near the vertex on its two adjacent edges. Each cut contributes one
  interval to the link. The removed corner is the cone from the vertex
  to that interval. Gluing the corners along their common edges gives
  precisely the cone on the link. A cycle can be placed on a circle,
  so its cone is a disk. A path can be placed on a semicircle, so
  its cone is a half-disk with the vertex on the diameter.

  Conversely, a surface cannot have a link node of degree above two,
  since the corresponding open edge would have more than two incident
  sheets. Each link node has degree at least one when its edge belongs
  to a face. A disconnected link would disconnect every sufficiently
  small corner neighbourhood with its vertex removed, which neither
  a disk nor a half-disk does. A finite connected graph with degrees
  one or two is exhausted by walking from an endpoint until the other
  endpoint, or, in the absence of endpoints, by returning to the
  starting node. The former has two boundary rays and the latter
  none. An empty link supplies no two-dimensional neighbourhood.
]

Two tetrahedral shells sharing only a vertex pass the edge count.
At their common vertex the two disjoint triangular links expose the
pinch. By contrast, reversing one triangle of a closed triangulation
leaves all links intact and creates three winding conflicts. To test
whether the surface can be oriented, assign each face a binary choice
of reversal. Equal directions on a shared edge require opposite choices
and opposite directions require equal choices. Propagate from one face
in each component. A contradictory revisit rules out any solution since
the initial choice determines all others up to simultaneous reversal.
If no contradiction arises every shared edge has compatible winding.
The field `can_orient` records this possibility, while `orientable`
also requires the supplied winding to be consistent.

#proposition[
  A connected orientable surface of genus $g$ with $b$ boundary circles
  has $chi=V-E+F=2-2g-b$. For $c$ components replace two by $2c$ and
  sum the genera and the numbers of boundary circles.
] <prop-mesh-euler>
#proof[
  Subdividing an edge adds one vertex and one edge. Drawing a diagonal
  in a face adds one edge and one face. Coning a polygon with $k$
  sides to a new interior vertex adds one vertex and $k$ edges and
  increases the face count by $k-1$. All three operations preserve
  the alternating sum. More generally, a disk subdivided into polygonal
  faces has sum one. To see it, include the exterior face in the
  plane and delete edges on cycles one by one. Each separates two
  faces, because a simple planar cycle has two sides. Deleting it
  keeps the graph connected and decreases both the edge and face
  counts by one. The remaining tree has one fewer edge than vertices,
  by successive leaf removal, and one exterior face. The sum including
  that face is two, giving one for the disk. This also proves that
  replacing a disk face by any compatible subdivision preserves the
  sum, since its boundary has equally many edges and vertices.

  A sphere has sum two by removing an open face and applying the disk
  count. For a handle remove the interiors of two disjoint disks,
  decreasing the sum by two. Join their boundaries by a cylinder.
  The cylinder with $k$ sides has $2k$ vertices, $3k$ edges and
  $k$ faces, hence sum zero. Subdivide the seams to match as necessary.
  In gluing two complexes we count the common vertices and edges
  twice before identification, so we subtract the sum of each seam
  circle, which is zero. Each of the $g$ handles thus costs two.
  Removing another $b$ open disks costs one each. This gives the
  formula for a sphere with $g$ handles and $b$ holes, and disjoint
  components contribute additively.
]

Use this formula only after checking links and orientation. For a
tetrahedral complex the alternating sum includes every distinct facet
once, including internal facets, and subtracts the number of tetrahedra.
A single solid tetrahedron has $4-6+4-1=1$, whereas its boundary has
$4-6+4=2$. The genus and surface tests in `mesh_diagnostics` for a
tetrahedral mesh concern its exposed facets. The list `pinched_vertices`
uses the original vertex numbers even when interior vertices are
absent from the boundary. The map `metadata[:skin_vertex_map]` gives
the original number of each boundary vertex. For each boundary face,
`metadata[:skin_face_map]` gives its parent tetrahedron and local face
number. Local face $j$ lies opposite local vertex $j$.

== What area and volume measure <sec-mesh-geometry>

#proposition[
  For an oriented triangle with positions $a,b,c$ let
  $n_f=(b-a) times (c-a)$. Its area is $norm(n_f)/2$. For a closed
  consistently oriented triangle surface enclosing a region once, the
  signed volume with arbitrary origin $o$ is
  $
    V_s=1/6 sum_f (a-o) dot ((b-o) times (c-o)).
  $ <eq-mesh-volume>
  Outward orientation gives positive volume.
] <prop-mesh-measures>
#proof[
  The affine triangle map $a+s(b-a)+t(c-a)$ has constant oriented
  area vector $n_f$ on the reference triangle of area one half.
  For volume use the vector field $(x-o)/3$, whose divergence is one.
  On each face its normal component is constant since both edge
  vectors are perpendicular to $n_f$. The divergence formula gives
  flux $(a-o) dot n_f /6$ through the face. Expanding the cross
  product cancels the terms containing two factors $a-o$, leaving
  @eq-mesh-volume. A translation of the origin adds a constant vector
  field with zero total flux. Reversing every face changes the sign
  of every term.
]

Choose a separate origin on each shell connected by shared edges.
This keeps coordinate differences small when the shells are far apart.
The calculation forms the scalar triple products in the accumulation
precision and retains the sign of each shell. A cavity therefore
subtracts its volume if its faces point into the cavity. Automatic
outward orientation treats each shell as a separate solid. Both
orientation and enclosed volume require a single cycle in every
vertex link.

For a tetrahedron the signed volume is the determinant of the three
edges from the first vertex divided by six. The reference simplex
has volume one sixth by integrating $1-x-y$ over the unit triangle.
The affine map from the unit simplex multiplies its volume by the
absolute determinant, with sign given by orientation. Shared interior
faces of consistently oriented tetrahedra cancel in the boundary sum.
A quadrilateral uses the two triangles on its first diagonal. For
nonplanar corners the other diagonal can give a different area.

At a vertex sum $n_f$ over the incident triangles and divide by the
length of the sum. This gives an area-weighted normal. A collapsed
triangle, an isolated vertex or cancellation of incident normals
prevents a trustworthy direction. The outward option propagates
winding and selects positive volume independently on each closed
component. For a cavity the sign of its shell relative to the material
must be specified separately.

Closure alone cannot rule out crossings. The intersection test first
discards pairs with disjoint coordinate boxes, then tests segments
against triangle planes and clips to the face half-planes. A shared
edge or vertex alone is allowed. Overlap beyond it is a fault.
The coordinate tolerance is $64 epsilon$ times the largest axis span,
where $epsilon$ is the floating-point spacing above one. Near contact
deserves a precision and resolution study. The incidence counts use exact integers. The intersection and normal
tests are numerical.
With `check_intersections=false` the intersection result is `nothing`.

== An exact refinement test <sec-mesh-rate>

Write $X(a,b)=((R+r cos b) cos a,(R+r cos b) sin a,r sin b)$ for
@eq-mesh-projection on the two unit circles. Its tangent vectors are
orthogonal and have lengths $R+r cos b$ and $r$. Integrating their
product over both angles gives area $A=4 pi^2 R r$. A meridian disk
of radius $r$ sweeps the solid torus. In cylindrical coordinates
the volume factor is distance to the axis. Its mean over this disk
is $R$ by reflection in the vertical diameter. Hence
$V_s=2 pi R dot pi r^2$.

#theorem[
  Sample this exact parametrisation on uniform grids with steps
  $h=2 pi/n_a$ and $k=2 pi/n_b$. Split each cell as above and use
  outward orientation. For $s(t)=sin(t)/t$, the discrete area $A_h$
  and signed volume $V_h$ satisfy
  $
    V_h/V_s &= s(h) s(k), \
    A_h/A &= 1-(5h^2+2k^2)/48 + O((h^2+k^2)^2).
  $ <eq-mesh-rate>
  In particular both relative errors are of second order as the
  two steps tend to zero.
] <thm-mesh-rate>
#proof[
  Set $b_j=j k$, $beta_j=b_j+k/2$, $p_j=R+r cos b_j$ and
  $z_j=r sin b_j$. In one longitude sector the two chords at levels
  $j,j+1$ are parallel, of lengths $2p_j sin(h/2)$ and
  $2p_(j+1) sin(h/2)$. Their midpoints lie on the bisecting meridian.
  Their separation perpendicular to the chords is
  $
    sqrt(cos^2(h/2)(p_(j+1)-p_j)^2+(z_(j+1)-z_j)^2)
    =2r sin(k/2) sqrt(1-sin^2(h/2) sin^2 beta_j).
  $
  This follows by taking the cosine and sine differences about
  $beta_j$. Each face is a planar trapezoid, so either diagonal gives
  the mean chord length times this separation. Summing the $n_a$
  identical sectors and dividing by the smooth area gives the exact
  ratio
  $
    A_h/A = s(h/2) s(k/2) 1/n_b sum_(j=0)^(n_b-1)
    w_j sqrt(1-sin^2(h/2) sin^2 beta_j),
  $ <eq-mesh-area-ratio>
  with $w_j=1+(r/R) cos(k/2) cos beta_j$. The weights are positive
  and have mean one. For $n_b gt.eq.slant 4$ the means of the first
  three nonconstant harmonics vanish by geometric summation. Writing
  $sin^2 beta=(1-cos(2 beta))/2$ and multiplying by $cos beta$ shows
  that the mean of $w_j sin^2 beta_j$ is one half. Taylor expansion
  of the square root gives a weighted mean of $1-h^2/16+O(h^4)$
  uniformly in $k$, since the weights are bounded by two. Multiplying
  by $1-(h^2+k^2)/24+O((h^2+k^2)^2)$ from the two sine factors
  proves the area expansion.

  For volume take the field $(x/2,y/2,0)$ of unit divergence.
  Rotate one sector so that its bisector lies on the first axis.
  Along a meridian edge interpolate $p(t)$ and $z(t)$ linearly
  between successive levels. The trapezoid has parametrisation
  $
    Y(v,t)=(p(t) cos(h/2),v p(t) sin(h/2),z(t)),
    quad -1 lt.eq.slant v lt.eq.slant 1, quad 0 lt.eq.slant t lt.eq.slant 1 .
  $
  Its oriented area vector $Y_v times Y_t$ has horizontal components
  $(p sin(h/2) z',0)$. Taking the dot product with the field and
  integrating over $v$ gives $p^2 sin(h) z'/2$. Summing the sectors
  and meridian edges gives
  $
    V_h=(n_a sin h)/2 integral_(partial D) p^2 dif z ,
  $
  where $D$ is the counterclockwise regular meridian polygon.
  The planar divergence of $(p^2,0)$ is $2p$, so this boundary
  integral equals $2 integral_D p dif p dif z$. The polygon centroid
  is $(R,0)$ since its rotation symmetry fixes only that point.
  Its area is $n_b r^2 sin(k)/2$ by adding central triangles.
  Substitution and division by $2 pi^2 R r^2$ prove the volume
  identity. Expanding $s(h)s(k)$ gives
  $1-(h^2+k^2)/6+O((h^2+k^2)^2)$.
]

A general smooth periodic parametrisation gives the same orders under
regular refinement. The constants need not be those of @eq-mesh-rate.

#proposition[
  Suppose $X$ is a twice continuously differentiable periodic embedding
  with $norm(X_a times X_b)$ bounded away from zero. Interpolate its
  exact values by continuous affine triangles on a periodic parameter
  grid of maximum diameter $h$ with angles bounded away from zero.
  Then the errors in total area and oriented volume are $O(h^2)$.
] <prop-mesh-smooth>
#proof[
  Write $e=X_h-X$ for the interpolation error. On a triangle of
  diameter $d$ subtract the first Taylor polynomial at one vertex.
  The three remainder values are $O(d^2)$ by bounded second derivatives.
  Their affine interpolant is a convex combination of these values
  and the gradients of the barycentric coordinates are reciprocal
  altitudes, hence $O(1/d)$ by the angle bound. The exact remainder
  and its gradient are $O(d^2)$ and $O(d)$. Thus
  $norm(e)_infinity=O(h^2)$ and $norm(nabla e)_infinity=O(h)$
  on the separate triangles.

  Both integrands $norm(X_a times X_b)$ and
  $X dot (X_a times X_b)/3$ are smooth functions of the position
  and its two first derivatives in a neighbourhood of the exact
  values. For area the positive lower bound keeps this neighbourhood
  away from zero cross products. For sufficiently small $h$ a first
  Taylor expansion has integrated remainder $O(h^2)$ by the preceding
  bounds and the fixed parameter area. The linear terms have the form
  $C dot e+C_a^* dot e_a+C_b^* dot e_b$ with bounded continuously
  differentiable coefficients evaluated on $X$. Integrate the last
  two terms by parts on each parameter triangle. Edge contributions
  cancel by continuity of $e$ and the coefficients and by opposite
  boundary normals, including across both periodic seams. The remaining
  integral is bounded by a constant times $norm(e)_infinity$, giving
  the stated order.
]

If the points themselves come from approximate trajectories, this last
argument compares the triangular interpolant with the sampled smooth
surface only to the extent that the position and derivative bounds
hold. Refine the orbit and angle discretisations independently of the
display grid. The measured errors in @tutorial-torus-stability-mesh
use the corrected oscillator solution.

== Sending a surface to another reader <sec-mesh-contract>

The unstructured data model illustrated in @Schroeder2000 separates
points, cells and associated values. The following conventions specify
the ASCII profiles of `WaterWaveBase` used here. Both `MESH_EXPORT_SCHEMA`
and `VTU_SCHEMA` have interchange version `1.0.0`. The VTK XML version
is a separate number. All profiles take the third coordinate upward.

The columns of `points` are finite triples. The array `connectivity`
concatenates one-based vertex numbers in local order. The entries of
`offsets` are cumulative end positions and `kinds` fixes each cell
arity. A point or cell scalar has exactly one entry per corresponding
object. For example the triangles $(1,2,3)$ and $(1,3,4)$ have offsets
$(3,6)$ in memory and on disk in VTU. Their VTU vertex numbers are
$(0,1,2,0,2,3)$. Subtracting one from the offsets too would give the
wrong cell lengths.

Use a single `Float32` or `Float64` storage type for all real arrays.
The writers reject wider types unless `allow_lossy=true` permits
conversion to `Float64`. Check that the conversion preserves geometric
separation at the required scale. A path write uses a temporary file
in the destination directory and renames it only after a successful
write and close. A stream receives the data directly. None of the
three profiles carries arbitrary metadata, coordinate units or the
physical definition of a projection.

=== Positions and unit normals in PLY and OBJ

The mesh schema `waterwavelab-mesh` requires positions and unit
normals. Use triangles or quadrilaterals with distinct corners.
Open patches can be exchanged, but only a separate closure and
orientation check warrants interpreting a signed volume.

The PLY header begins with `ply` and `format ascii 1.0`. An authorship
comment precedes the vertex count. Declare `x y z nx ny nz` in this
order, all `float` or all `double`. Extra scalar vertex properties
may be `phi`, `speed`, `curvature` or `pressure`. The writer sorts
their names. After the face count declare
`property list uchar int vertex_indices` and close with `end_header`.
Each vertex row follows the property order. Each face starts with
three or four and then lists zero-based signed 32-bit indices.
The first example triangle is therefore `3 0 1 2`. Cell fields are
outside this profile.

The OBJ writer gives authorship and precision in comments. It writes
all `v` triples, all `vn` triples and then `f` records. A face entry
pairs a positive one-based position index with the same normal index.
The first example is `f 1//1 2//2 3//3`. The precision comment
`# precision Float32` selects single precision. The default is double
precision. Conflicting declarations are rejected. Scalar fields,
independent normal indices, textures and materials are outside this profile.

=== A VTK XML unstructured grid

The `waterwavelab-vtu` profile writes a `.vtu` file with an XML
declaration, an authorship comment and a `VTKFile` element of type
`UnstructuredGrid`, version `2.2`, with `LittleEndian` byte order.
One `UnstructuredGrid` contains one `Piece` with `NumberOfPoints`
and `NumberOfCells`. Inside it the order is `PointData`, `CellData`,
`Points` and `Cells`. Put each inline ASCII `DataArray` on one line
with a name, type and component count. The required arrays are

#block[
  #set table(inset: 5pt)
  #table(columns: (auto,auto,1fr),align:left,
    table.header([Name],[Type],[Contents]),
    [`points`],[Real],[Three coordinates per point in vertex order.],
    [`connectivity`],[`Int64`],[Zero-based point indices, concatenated by cell.],
    [`offsets`],[`Int64`],[Cumulative ends, one per cell.],
    [`types`],[`UInt8`],[One VTK type code per cell.],
  )
]

The common cell subset is vertex, line, triangle, quadrilateral and
tetrahedron, with respective codes $1,3,5,9,10$ and arities $1,2,3,4,4$.
The wider VTK catalogue in `VTU_SCHEMA` also names higher-order cells.
They cannot be represented by the five cell kinds of `ManifoldMesh`.
The writer rejects collapsed triangles, folded quadrilaterals and
tetrahedra of nonpositive orientation.

Point scalars are `elevation`, `potential`, `pressure` and `bathymetry`.
The schema name `velocity` denotes a vector and cannot be supplied
as one scalar. Cell scalars are `depth`, `vorticity`, `level` and
`block_id`. Passing `include_normals=true` writes the three-component
point array `Normals` and selects it as the active normals. The default
omits it. The reader checks the tuple counts, field names, real types,
offsets and connectivity. It expects the single inline piece described
here. A round trip should compare the point coordinates, normals when
requested, incidence, cell kinds and every retained field separately.
