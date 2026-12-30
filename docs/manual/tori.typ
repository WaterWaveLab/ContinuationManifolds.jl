// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Quasi-periodic invariant tori and resonance tongues <tori>

Watch a wave each time a chosen clock completes a revolution. If the other
clock advances by an irrational number of turns, the successive observations
fill a curve. If it locks at one turn in seven returns, the same experiment
can show only seven points. Does a smooth curve still carry the observed
motion as a rigid rotation?

A local measurement can decide against it. A rotation by one seventh of a
turn returns every point after seven steps. Differentiating along a regular
curve would therefore give a unit multiplier. In the delayed logistic map
at growth $2.177$ the attracting seven-cycle in @tutorial-invariant-tori
has both multipliers inside the circle of radius $0.8$. We therefore follow seven points and seek the parameters at
which this cycle coalesces with another one.

#drawing("tori_tongues", caption: [The left panel follows the two fold boundaries of the period-seven resonance in the delayed logistic map. The diamonds at $e=0$ mark the certified enclosures of @thm-logistic-folds. The remaining points come from numerical continuation. The right panel shows the birth of a torus at a Neimark–Sacker bifurcation. The collocation radii follow the exact law $sqrt(s)$.], placement: none) <fig-tori_tongues>

The distinction matters for waves too. Two crossing wave trains can each
return to a given phase without ever returning together. We first compute
the surface swept out by the two phases, then ask what persists at a
resonance. The last question concerns the fate of a displacement away from
the surface.

== A return with angular drift <sec-tori-strip>

Measure both angles $a,b$ in radians modulo $2 pi$. Choose the second
frequency $omega_2>0$ as the clock and let
$T=2 pi/omega_2$, $rho=omega_1/omega_2$ and $alpha=2 pi rho$.
The rotation $rho$ counts turns per return. For a differentiable periodic
immersion $K$ and the autonomous field $f$ with control $p$, differentiating
$K(a+omega_1 t,b+omega_2 t)$ gives the transport equation
$
  omega_1 K_a + omega_2 K_b = f(K,p).
$ <eq-tori-transport>
Conversely the chain rule shows that this parametrised path solves the
field equation at every initial phase. The discretisation in
@Schilder2005 uses integral phase conditions. The construction
in @Dankowicz2013 follows the characteristics. Set
$u(theta,tau)=K(theta+alpha tau,2 pi tau)$. Then
$
  u_tau = T f(u,p), quad
  u(theta,1)=u(theta+alpha,0), quad 0 lt.eq.slant tau lt.eq.slant 1.
$ <eq-tori-strip>
Indeed $alpha=T omega_1$ and $2 pi=T omega_2$, and periodicity removes
the second angle at the endpoint. In a periodically forced field use
$f(u,p,t_0+T tau)$ with a prescribed origin and forcing period. The
surface then lives in state space together with the forcing phase.

One can check every sign on a pair of coupled Stuart--Landau oscillators.
Let $z_j=r_j exp(i theta_j)$ for $j=1,2$, set $ell=3-j$, and take
$
  dot(z)_j = (1-r_j^2 + c (1-r_ell^2)+i omega_j) z_j .
$
On the unit circles the amplitudes are constant and the phases advance
uniformly. The embedding is $K(a,b)=(exp(i a),exp(i b))$. With
$omega_1=sqrt(2)-1$ and $omega_2=1$ the return time is $2 pi$ and
the drift is $sqrt(2)-1$ turns. Writing $r_j=1+eta_j$ gives linear
radial terms $-2 eta_j-2c eta_ell$. The eigenvectors $(1,-1)$ and
$(1,1)$ describe radial displacements that are opposite and equal,
respectively. For $c=1/4$ their rates and return factors are
$
  (nu_1,nu_2)=(-3/2,-5/2), quad
  (exp(T nu_1),exp(T nu_2))=(exp(-3 pi),exp(-5 pi)).
$ <eq-tori-rates>
Both angular displacements remain neutral. Counting them as normal
perturbations would conceal the attraction.

== Translate the samples without damping <sec-tori-shift>

Take $N=2 M+1$ samples at $theta_j=2 pi j/N$, starting at $j=0$.
The Fourier boundary construction of @Schilder2007
and the strip in @Dankowicz2013 use a real rotation of coefficient pairs.
Here $F(rho)$ acts directly on samples. For one scalar column its entries are
$
  F_(j ell) (rho) =
  (1+2 sum_(k=1)^M cos(k(theta_j-theta_ell+2 pi rho)))/N .
$ <eq-tori-shift>
A state matrix $X$ with one sample per column therefore advances to
$X F(rho)^top$. Translation by $1/N$ reads the next column.

#theorem[
  The odd-grid translation is real orthogonal, hence unitary over the
  complex numbers. It satisfies $F(0)=I$, $F(rho)^top=F(-rho)$ and
  $F(rho)F(s)=F(rho+s)$. For the sample derivative $D_theta$ of the
  trigonometric interpolant its first two derivatives in turns are
  $F'=2 pi D_theta F$ and $F''=(2 pi D_theta)^2 F$.
] <thm-shift-unitary>
#proof[
  Form $Q_(j k)=exp(i k theta_j)/sqrt(N)$ for $-M lt.eq.slant k
  lt.eq.slant M$. Two equal columns have inner product one. For different
  columns the frequency difference is nonzero with magnitude below $N$.
  The geometric sum has ratio distinct from one and numerator zero, so
  the columns are orthogonal. The square matrix $Q$ is unitary.
  Multiplying $Q op("diag")(exp(i k alpha)) Q^*$ and pairing opposite
  frequencies gives @eq-tori-shift. The diagonal factors have modulus
  one, multiply by adding shifts and are all one at zero. Taking the
  adjoint reverses the shift, and the entries are real. Finally
  $D_theta=Q op("diag")(i k) Q^*$ since each column interpolates one
  Fourier harmonic. Each differentiation in turns multiplies the
  corresponding diagonal entry by $2 pi i k$, proving both identities.
]

#remark[
  On an even grid the sampled wave $cos(N theta/2)$ is $(-1)^j$,
  whereas the paired sine vanishes. Projecting the shifted cosine back
  to the grid multiplies this vector by $cos(pi N rho)$. Two shifts
  of $1/(2N)$ therefore give zero. One shift of $1/N$ gives the
  negative of the original vector. This loss of the group law is the
  reason for rejecting even grids in the solve. The explicit option
  `allow_even=true` exposes the projected cosine for comparison.
] <rem-tori-nyquist>

#remark[
  The polynomial in the chapter by Krauskopf and Osinga in
  @Krauskopf2007[chapter 4, just after formula 4.24]
  needs $sin(k theta)$ and $cos(k theta)$ in its sum. The printed
  arguments omit the mode index. Repeating the first harmonic would
  give at most three independent columns, including the constant,
  whereas the basis in @thm-shift-unitary has rank $2 M+1$.
] <rem-tori-harmonics>

== A square correction and a family of solutions <sec-tori-phases>

Use $L$ common time intervals with lengths $h_i$ in normalised time.
Each segment interpolates a degree $m$ polynomial on each interval,
sharing endpoints. Let $U_(j i ell)$ be its nodal states, $l_ell$ the
local cardinal polynomials on the unit interval and $c_s$ the $m$
interior Gauss points. Write $H_(s ell)=l_ell (c_s)$,
$D_(s ell)=l'_ell (c_s)$ and $Y_(j i s)=sum_ell H_(s ell) U_(j i ell)$.
The derivative of local time contributes $1/h_i$. With $X_j$ and $Z_j$
the first and last states, the equations are
$
  sum_ell D_(s ell) U_(j i ell)/h_i - T_j f(Y_(j i s),p) &= 0, \
  Z_j - sum_ell F_(j ell) (rho) X_ell &= 0 .
$ <eq-tori-collocation>
For autonomous motion impose $T_j-T_0=0$ for every $j>0$. For a clocked
field evaluate the extra time argument at the physical Gauss time and
set every duration to the given period. The local state derivative in
column $ell$ is $(D_(s ell)/h_i) I-T_j H_(s ell) f_x$. The free duration
column is $-f$. The rotation column of the endpoint equations is
$-sum_ell F'_(j ell) (rho) X_ell$. These expressions follow by holding
the independent nodal values fixed in each partial derivative.

A shift of either origin changes the coordinates of the same autonomous
torus. Freeze a reference $u^0$ and its rotation $rho^0$ during correction.
The inverse change of variables in @eq-tori-strip gives its rectangular
phase tangents
$
  g_1=partial_theta u^0, quad
  g_2=(partial_tau u^0)/(2 pi)-rho^0 g_1.
$
Set the inner products of the displacement with these tangents to zero,
$
  P_i=1/N sum_(j=0)^(N-1) integral_0^1
  g_i (theta_j,tau)^top (u_j (tau)-u_j^0 (tau)) dif tau=0 .
$ <eq-tori-phases>
For prescribed forcing retain only $P_1$. A variation replaces the
parenthesised displacement by the variation itself. No derivative of the
reference appears. Each product has degree at most $2m$ per interval,
so $m+1$ Gauss nodes integrate it exactly. To see this, divide the
product by the degree $m+1$ orthogonal nodal polynomial. The quotient
has degree at most $m-1$, hence the multiple has zero integral and
vanishes at the nodes. The remainder has degree at most $m$ and its
interpolation gives the quadrature sum. Orthogonalising and normalising
independent rows leaves their common zero set unchanged.

#theorem[
  Suppose that the correction rows have full rank after the stated
  phase conditions and there are $k$ adjustable physical controls.
  A free rotation gives local dimension $k$. Fixing the rotation
  gives local dimension $k-1$ when $k gt.eq.slant 1$. Both conclusions
  apply with either a free autonomous period or a prescribed clock.
] <thm-tori-count>
#proof[
  For state dimension $d$ there are $S=d N (L m+1)$ state values.
  The $d N L m$ interior equations and $d N$ endpoint equations
  already give $S$ rows. Let $q$ be one for a free rotation and zero
  otherwise. The autonomous case adds $N+q+k$ unknowns and
  $(N-1)+2$ rows. A forced problem adds $q+k$ unknowns and one row.
  In each subtraction the excess is $k+q-1$. Full row rank lets us
  solve locally for as many variables as there are rows, leaving that
  many free coordinates.
]

The phase reference is refreshed after each accepted step. A tangent
constraint as in @Keller1986 selects the next point on a curve.
The call `continue_torus_collocation` inherits `alg.direction` unless
the caller supplies `direction`. In a large `Float32` system the rank
threshold in `PALC` can reject a regular initial tangent. The solver
then tries a tangent from the row-scaled Jacobian and checks its residual.
If the branch stops with `:tangent_failed`, check equation scaling or
repeat in `Float64`.
With two controls and free rotation the second control is appended to
the strip state and the first is external. The resulting two-dimensional
family is the input to `torus_atlas_problem`. Additional first integrals,
dependent tangents and resonances can invalidate the rank assumption.

#remark[
  The starting points in the Langford example of
  @Dankowicz2013[formula 9.30] lie at time zero. Their first-coordinate
  difference is $v_1 (phi_1,0)-v_1 (phi_2,0)$ up to an overall sign.
  The printed $v_1 (0,phi_1)-v_1 (0,phi_2)$ varies time instead of the
  starting angle. The companion condition is $v_2 (phi_1,0)=0$.
  The integral phases in @eq-tori-phases avoid point selection.
] <rem-tori-starting-angle>

For the symmetric Langford field in that example, write $x+i y=r exp(i a)$.
Multiplication of the horizontal equation by $exp(-i a)$ separates
$dot(r)=r(z-0.7)$ and $dot(a)=Omega$. The vertical component is
$dot(z)=0.6+z-z^3/3-r^2(1+b z)$. A periodic motion of $(r,z)$ of period
$P$ gives a second clock. Taking the horizontal revolution as the return
gives $T=2 pi/Omega$ and $rho=T/P$. The additional term $epsilon z x^3$
in `langford_torus_system` destroys this separation when nonzero.

== From a periodic orbit to a torus <sec-tori-start>

Let $x_0 (t)$ be a periodic solution of period $T_0$. The variational
matrix satisfies $dot(X)=f_x (x_0,p_0)X$ and $X(0)=I$. At a
Neimark--Sacker crossing, discard the real flow tangent of an autonomous
orbit and take a simple pair $exp(plus.minus i alpha_0)$ on the unit circle.
For $X(T_0)v=exp(i alpha_0)v$ define
$
  V(theta,tau)=op("Re")(exp(i theta) X(T_0 tau)v).
$
The variational equation gives $partial_tau V=T_0 f_x V$. At the far
endpoint $V(theta,1)=V(theta+alpha_0,0)$ by the eigenvector equation.
Thus $x_0 (T_0 tau)+epsilon V$ satisfies the linearised strip equations,
with drift $alpha_0/(2 pi)$ turns. At the parent parameters the field
remainder is of order $epsilon^2$ for a twice continuously differentiable
field. The seed normalises the mode before scaling and uses the positive
argument member of the pair. Reversing the circle orientation would
reverse the sign of the rotation.

The return-map hypotheses in @Kuznetsov2023a require a
transverse modulus crossing, exclusion of resonances of orders one
through four and a nonzero radial cubic coefficient on the centre
manifold. Selecting a pair numerically does not establish these
hypotheses. In the example of @tutorial-invariant-tori the uncoupled
equations are
$
  dot(z)_1=(s-abs(z_1)^2+i Omega_1) z_1, quad
  dot(z)_2=(1-abs(z_2)^2+i) z_2 .
$
On the periodic orbit $z_1=0$, $z_2=exp(i t)$ the first multiplier
has modulus $exp(2 pi s)$, whose derivative at zero is $2 pi$.
The irrational frequency $Omega_1=sqrt(2)-1$ excludes the resonances. The radial
equation $dot(r)=s r-r^3$ gives the positive equilibrium $sqrt(s)$
for $s>0$, with derivative $-2s$. At $s=0$ the exact return is
$r/sqrt(1+4 pi r^2)=r-2 pi r^3+O(r^5)$ by separation of variables.
This proves supercritical birth and supplies an independent radius
for each point of the continued branch.

== Periodic motion inside a tongue <sec-tori-folds>

A return map $P$ can be given directly or obtained by sampling a forced
flow once per forcing cycle. Fix coprime integers $p,q$ with $q>0$ and
controls $beta=(beta_1,beta_2)$. The periodic families in @Schilder2007
are described by the cyclic equations
$
  G_j (z,beta)=P(z_j,beta)-z_(j+1)=0, quad z_q=z_0.
$ <eq-tori-cycle>
For a scalar lift with coordinate period $H$ take $z_q=z_0+p H$.
For a planar cycle count signed angle increments around a prescribed
centre, requiring each increment to lie strictly between $-pi$ and $pi$.
A vertex at the centre or an edge through it leaves the winding
undefined. The solver returns `NaN` for the winding and rejects the cycle.
If a single step could wind farther, the polygon alone cannot determine
the lift. Check every proper divisor of $q$ for an earlier return.

The homogeneous linearisation gives $v_(j+1)=P_z (z_j,beta)v_j$ and
$v_q=v_0$. Thus the cyclic Jacobian has a kernel precisely when the
ordered product of derivatives has a unit eigenvalue. The forward
recursion uniquely reconstructs the kernel vector from its first block.
For an immersed rigid circle of rotation $p/q$, differentiating
$P^q (K(theta))=K(theta)$ gives exactly such a vector at every point.
A locked attracting cycle can fail this test even if a surrounding
invariant curve survives.

#proposition[
  Let $G$ be a twice continuously differentiable square return residual.
  At a zero let $J=G_z$ have one-dimensional right and left kernels
  spanned by $v,w$. Assume $c^top v=1$,
  $w^top G_(beta_1) != 0$ and $w^top G_(z z)[v,v] != 0$.
  Then the cycle has a simple fold in $beta_1$ with $beta_2$ fixed.
  The equations
  $
    G=0, quad J v=0, quad c^top v=1
  $ <eq-tori-border>
  define a regular curve with slope
  $dif beta_1/dif beta_2=-(w^top G_(beta_2))/(w^top G_(beta_1))$.
] <prop-tori-fold>
#proof[
  Fix the second control. In the null equations of the bordered
  derivative write the increments as $h,k,t$ for state, null vector
  and first control. Multiplying $J h+G_(beta_1)t=0$ by $w^top$ gives
  $t=0$, so $h=a v$. The second row becomes
  $J k+a G_(z z)[v,v]=0$. Left multiplication gives $a=0$, and then
  $k$ is a multiple of $v$. The last row $c^top k=0$ forces $k=0$.
  The square derivative is invertible. Local implicit solution with
  $beta_2$ free gives a curve, and multiplication of its differentiated
  first row by $w^top$ gives the slope.

  To see the turn itself, append $c^top (z-z_*)=s$ to $G=0$ at fixed
  $beta_2$, with $z_*$ the fold state. The same first and last row
  argument gives an invertible derivative in $z,beta_1$. At zero the
  derivatives are $z'=v$ and $beta_1'=0$. The second differentiation
  gives $beta_1''=-w^top G_(z z)[v,v]/(w^top G_(beta_1))$, which is
  nonzero. This yields a strict local extremum with two nearby solutions
  on one side and none on the other.
]

For a scalar check use $P(theta)=theta+a+epsilon cos theta$. A fixed
lift of zero rotation requires $a=-epsilon cos theta$. For
$0<epsilon<1$ the map is increasing and the range is
$[-epsilon,epsilon]$. The endpoints have zero first derivative and
nonzero second derivative of $a$ with respect to $theta$. These are
the two simplest test folds for `arnold_circle_map`.

=== Two local folds with exact decimal enclosures <sec-tori-enclosures>

The delayed logistic example in @Kuznetsov2023a has a particularly useful
slice. Use the additive perturbation $e$ and growth $r$ in
$
  P(x,y)=(r x(1-y)+e,x).
$ <eq-tori-logistic>
At $e=0$ the nonzero fixed point is $(1-1/r,1-1/r)$. Its derivative
has trace one and determinant $r-1$. At $r=2$ the characteristic
polynomial is $lambda^2-lambda+1$, giving angle $pi/3$.
The period-seven cycles below occur farther along the family.

#remark[
  The backward reference in @Kuznetsov2023a[example 7.2, fourth edition]
  points to example 4.2. The delayed logistic map occurs in example 4.3,
  with the map displayed under the number 4.30. The zero-input case
  of @eq-tori-logistic uses that map.
] <rem-tori-logistic>

#theorem[
  On the slice $e=0$ there is a primitive cycle of winding one at a
  simple fold in each of the following two closed cubes in $(x,y,r)$.
  Their common maximum-norm radius is $10^(-25)$. Each cube contains
  exactly one such zero with this choice of starting point. The table
  gives exact terminating decimals for the centres.
  #block[
    #set text(size: 9pt)
    #set table(inset: 4pt)
    #table(columns: (auto,auto,auto),align: (left,right,right),
      table.header([Coordinate],[Lower fold],[Upper fold]),
      [$x$],[`0.901860718642724633660817104498`],[`0.872678215190844326755718374576`],
      [$y$],[`0.723862509213932161472808541046`],[`0.572542454768548677961767238088`],
      [$r$],[`2.176398114442170257708135884717`],[`2.200660929288445412778029424575`],
    )
  ]
  The respective slopes $dif r/dif e$ lie strictly in
  $
    &(-0.547347325540212,-0.547347325540211), \
    &(0.284112609079064,0.284112609079065).
  $
] <thm-logistic-folds>

#proof[
  *One return and its derivatives.* Write $z_0=(x,y)$, $A_0=I_2$.
  For $j=0,dots,6$ put $u=r(1-y_j)$ and $v=-r x_j$. Use the old
  entries on every right-hand side of
  $
    x_(j+1) &= u x_j+e, & y_(j+1) &= x_j, \
    A_(j+1)^(1) &= u A_j^(1)+v A_j^(2), & A_(j+1)^(2) &= A_j^(1).
  $
  The raised indices denote rows. The chain rule gives
  $A_7=partial_(z_0) P^7$. Use $A=A_7$, $G=z_7-z_0$ and form
  $
    B=(G_1,G_2,(A_(11)-1)(A_(22)-1)-A_(12) A_(21))^top.
  $
  Its third entry is $det G_(z_0)$. Let $J$ now denote the first
  three columns of $D_(x,y,r,e) B$ and $b$ its fourth column.

  *Outward arithmetic.* Two independent computer calculations verified
  the finite bounds below using exact integer interval arithmetic at
  scale $S=10^60$. Store an interval as two integers $[l,u]$
  in units of $1/S$. All input decimals and both cube endpoints are
  integral in these units. Add lower endpoints and upper endpoints
  separately. Negation sends $[l,u]$ to $[-u,-l]$. To multiply
  $[l,u]$ by $[a,b]$ form $W={l a,l b,u a,u b}$ and return
  $
    [floor((min W)/S),ceil((max W)/S)].
  $
  A bilinear function attains its rectangular extrema at corners,
  and the two roundings are outwards. Induction therefore encloses
  each expression. Carry four derivative intervals with each value,
  initially the corresponding unit vector for $x,y,r,e$ and zeros
  for constants. For each product $a b$ carry
  $(partial_i a)b+a(partial_i b)$ componentwise and add derivatives
  on addition. This encloses the full derivative even though the
  input interval of $e$ has both endpoints zero.

  *Preconditioned bounds.* For each tabulated centre $c$ take
  $h=10^(-25)$, $X=c+[-h,h]^3$ and $C=10^(-6) M$ with the
  corresponding integer matrix
  $
    M_"low" &= mat(296387,-29661,11159;1034002,-2253181,-88987;1349082,-150743,0), \
    M_"up" &= mat(288235,213160,44782;223295,840946,64211;1703770,-1572784,0).
  $
  Expansion gives respective determinants $31766005125872011$ and
  $-27461163858753560$ for these integer matrices. Evaluate the
  recurrence once on the singleton $c$ and once on $X$. In the
  following bounds take the maximum absolute endpoint of each entry
  before summing along a row. Write $Y=norm(C B(c))_infinity$,
  $Z=norm(I-C J(X))_infinity$ and $D=det J(X)$. The resulting strict
  bounds are
  $
    Y_"low", Y_"up" &< 5 dot 10^(-31), \
    Z_"low" &< 1.2 dot 10^(-5), & 31 &< D_"low" < 32, \
    Z_"up" &< 4.5 dot 10^(-5), & -37 &< D_"up" < -36.
  $
  For an interval inequality both endpoints satisfy the stated bounds.
  To reproduce the determinants for $D$ and for the slope below,
  use columns $a,b,c$ and sum
  $a_i (b_j c_k-b_k c_j)$ over the three cyclic permutations of
  $(1,2,3)$ with the indicated order of products.

  *Existence and uniqueness.* Take $H(t)=t-C B(t)$ on either cube,
  still with $e=0$. Integration along the line between two points
  bounds their image distance by $Z$ times their distance. Every image
  lies within $Y+Z h<h$ of the centre. Starting at $c$, successive
  differences are bounded by $Y Z^j$ at step $j+1$. Their sum converges
  and the limit belongs to the closed cube. Continuity makes it a
  fixed point. Two fixed points would have distance at most $Z$ times
  itself, so they coincide. Invertibility of $C$ identifies the fixed
  point with a zero of $B$.

  *Period and winding.* Retain the first seven points of the interval
  recurrence on each cube. With $d_j=(r x_j-r+1,r y_j-r+1)$ the same
  endpoint rules give
  $
    x_0-max_(1 lt.eq.slant j lt.eq.slant 6) x_j &> 0.05, \
    det(d_j,d_((j+1) op("mod") 7)) &> 0.21.
  $
  The coordinate signs in order are
  $(+,+),(+,+),(-,+),(-,-),(-,-),(-,-),(+,-)$.
  The initial strict maximum excludes an earlier return. The vectors
  are positive multiples of displacements from the nonzero fixed
  point. Positive determinants force positive principal increments
  less than $pi$. Within any listed quadrant those increments are
  less than a quarter turn. Each change of quadrant crosses the
  following axis once, including closure from the fourth to the first.
  There are exactly four such crossings and hence one full turn.

  *Simplicity and curvature.* The interval rows give
  $0.10<op("tr") A-1<0.11$. Since $det(A-I)=0$, the second multiplier
  lies strictly between these bounds. The kernel of $G_(z_0)$
  therefore has dimension one. The first two rows of the invertible
  matrix $J$ are independent, so $G_r$ lies outside the range of
  $G_(z_0)$. Let $v,w$ be right and left null vectors of $G_(z_0)$.
  The first two rows annihilate $(v,0)$. The last row cannot annihilate it. For a rank-one two by two matrix the adjugate
  is nonzero and its columns and rows belong to the right and left
  kernels, by multiplication on either side. Thus it is $a v w^top$
  for some nonzero $a$. Differentiating the two products in the
  determinant gives $dif det L=op("tr")(op("adj")(L) dif L)$.
  Applied to $L=G_(z_0)$ in direction $v$, this is
  $a w^top G_(z_0 z_0)[v,v] != 0$. Both fold conditions of
  @prop-tori-fold follow.

  *Slope.* Invertibility of $J$ gives a differentiable local fold
  as $e$ varies. Differentiating $B=0$ yields
  $J (x',y',r')^top=-b$. Form $N$ by taking the determinant of $J$
  with the third column replaced by $-b$. Determinant multilinearity
  gives $r'=N/D$. For the two decimal endpoints $l,u$ in the statement,
  direct interval multiplication gives $N-l D>0$ and $N-u D<0$ for
  the lower cube and the reverse strict signs for the upper cube.
  These tests can use the integers $10^15 l$ and $10^15 u$ against
  $10^15 N$. The known signs of $D$ prove the asserted enclosures.
]

The width between these local folds initially increases with positive
input. The two boxes leave open whether these curves meet at a common
resonance tip and whether other cycles coexist.

== Solve for the embedding directly <sec-tori-direct>

When the phases are smooth one can keep all samples on a periodic
rectangle. The work of Àlex Haro and Rafael de la Llave treats graphs over a
prescribed base rotation. The hypotheses in @Haro2006 concern that
graph setting. In a prescribed graph the base
angle is part of the given dynamics and need not supply a phase freedom.
For an unknown embedded circle or two-frequency flow we use the
parametrisation equations studied in @Huguet2012. Write
$K_+(theta)=K(theta+alpha)$. With the control suppressed the residuals
and their first variations are
$
  R_"map" &= P(K)-K_+, \
  delta R_"map" &= P_x (K) H-H_+-2 pi K'_+ delta rho, \
  R_"flow" &= f(K)-omega_1 K_a-omega_2 K_b, \
  delta R_"flow" &= f_x (K) H-omega_1 H_a-omega_2 H_b
                -K_a delta omega_1-K_b delta omega_2 .
$ <eq-tori-direct>
Here $H$ varies the embedding. The shift term follows by differentiating
the argument as well as the function, and the two frequency columns
come from the product rule. Use @thm-shift-unitary for differentiation
on each odd angular axis. A frozen inner product against each independent
reference tangent fixes the free origins. Solve the linearised equations
with right-hand side $-R$, including the phase rows. Halve a proposed
step until the maximum absolute residual decreases. A deficient system
needs an additional constraint or a change of unknowns.

For a map whose lifted state gains $W$ in one revolution, write
$K(theta)=W theta/(2 pi)+v(theta)$. Only $v$ is periodic. Substitution
gives the residual
$
  P(K(theta))-W(theta/(2 pi)+rho)-v(theta+alpha).
$
The translated affine part contributes $-W$ to the rotation column.
Wrapping a coordinate before the transform introduces a jump. In
the standard map of Chirikov, with the convention of the earlier
draft associated with @Huguet2012, the action and angle in turns obey
$
  y^+=y+kappa sin(2 pi x)/(2 pi), quad x^+=x+y^+.
$
For $kappa=0$ the embedding $(theta/(2 pi),rho)$ has $W=(1,0)^top$.
The choice $rho=(sqrt(5)-1)/2$ fixes the golden rotation throughout
the sweep in @tutorial-torus-stability-mesh.

A prescribed action can select one member of a continuum of solutions.
For a vector of actions $I$ use its angular mean
$chevron.l I(K) chevron.r=I_*$ and add columns $U(K) lambda$ to the field.
The corresponding variations are the mean of $I_x (K)H$ and
$U_x (K)[H]lambda + U(K) delta lambda$. These extra columns let the
correction leave the physical family temporarily. Both the residual
and $lambda$ must be small on return. In the standard map a constant
translation of the action tests solvability at the chosen rotation.
The construction does not transfer the normally hyperbolic graph
existence result of @Haro2006 to a system with neutral tangents.

=== Resolution and the missing tail <sec-tori-tail>

A nodal product can send high harmonics into the retained band.
For a polynomial of degree $r$ in periodic samples of bandwidth $M$,
every product frequency has magnitude at most $r M$ by addition of
indices. Aliasing into a retained mode requires a nonzero difference
divisible by the sample count. The difference is at most $(r+1) M$,
so a padded count strictly above this value excludes such contamination.
Apply the argument to each axis. No finite padding gives this general
guarantee for a nonpolynomial field.

Let $c_k$ be the Fourier coefficients of the periodic part, normalised
by the number of nodes. A shell groups modes of equal maximum index.
For half-bandwidths $M_j$ let $D$ contain retained modes with
$abs(k_j)>floor(2 M_j/3)$ for at least one $j$. The measurements are
$
  E_n^2 &= sum_(norm(k)_infinity=n) norm(c_k)^2, \
  H_s^2 &= sum_(k in D) (1+norm(k)_2^2)^s norm(c_k)^2, \
  A_sigma &= sum_k exp(sigma norm(k)_1) norm(c_k).
$ <eq-tori-tail>
The last sum runs over the retained band. Its restriction to $D$
is the analytic tail of the interpolant. For $M=max_j M_j$ fit
$log E_n$ against $n$ over two windows, from $floor(M/4)$ through
$floor(2 M/3)$ and from $floor(M/2)$ through $M$, starting no
lower than one. Discard shells at or below $32 epsilon max_n E_n$
with $epsilon$ the spacing above one. A fit needs three surviving
shells. The negatives of the slopes estimate strip widths in radians.
The Euclidean norm of the shell amplitudes is
$norm(E)_2 = sqrt(sum_(n=0)^M E_n^2)$, including the mean.
The resolution test requires convergence, minimum sampled tangent
singular value above $sqrt(epsilon)$ and
$H_s lt.eq.slant sqrt(epsilon) max(1,norm(E)_2)$.
A scalar state cannot carry two independent tangents, so its two-angle
immersion minimum is zero even if the residual vanishes.
Inspect both fits and refine each axis separately.

#proposition[
  Suppose an independent estimate bounds the full weighted sum
  $sum_k exp(sigma norm(k)_1) norm(c_k)$ by $B$, with $sigma>0$.
  The maximum error of truncation to $norm(k)_infinity lt.eq.slant M$
  is at most $B exp(-sigma(M+1))$.
] <prop-tori-tail>
#proof[
  Every discarded index has $norm(k)_1 gt.eq.slant M+1$. Each complex
  harmonic has modulus one on the real torus. The triangle inequality
  bounds the pointwise error by the sum of discarded norms. Insert
  $exp(-sigma norm(k)_1) exp(sigma norm(k)_1)$ in every summand and
  bound the first factor by $exp(-sigma(M+1))$. The remaining
  nonnegative sum is at most $B$, independently of angle.
]

The nodal residual by itself gives no such $B$. Adding
$a(cos((k+N)theta)-cos(k theta))$ leaves every sample unchanged on
the $N$-point grid, for arbitrary $a$. A small tail near the end of a
finite array is evidence to compare across grids. It cannot establish
a critical parameter for destruction of a circle.

== Two water-wave tori with independent frequency predictions <sec-tori-waves>

=== Crossing deep-water trains

Set gravity and the two perpendicular carrier wavenumber magnitudes to
one. The linear frequencies are one and the sum and difference wave
vectors have length $sqrt(2)$, hence frequency $2^(1/4)$. In the
canonical envelope equations of @Gramstad2011a[formulas 10a, 27 and A1a]
choose zero mean current and spatially uniform envelopes. All spatial
derivatives vanish. With zero scalar product of the carrier vectors,
the cross coefficient reduces to
$
  E=1/4 (-11+5+16/(4-sqrt(2)))=(4 sqrt(2)-5)/14 .
$
Indeed multiplying by the conjugate of the denominator gives
$16/(4-sqrt(2))=8(4+sqrt(2))/7$. The remaining equations are
$
  dot(A)=-i(abs(A)^2+E abs(B)^2)A, quad
  dot(B)=-i(abs(B)^2+E abs(A)^2)B .
$ <eq-tori-cross>
The real parts of $overline(A) dot(A)$ and $overline(B) dot(B)$
vanish. The squared amplitudes are therefore conserved. Choosing
$s=1/25$, $K=(s exp(-i a),2s exp(-i b))$ gives
$
  (omega_1,omega_2)=s^2(1+4E,4+E).
$
Each differentiation of the corresponding envelope with respect to
its angle contributes $-i$ times that envelope, proving @eq-tori-transport.
If the ratio were rational, the relation $(4-rho)E=4 rho-1$ would
make $E$ rational because $rho=4$ cannot satisfy it. The two envelope
phases are thus independent even though the linear carriers have equal
frequency. The amplitudes are canonical envelopes, and reconstruction
of a surface elevation also needs the carriers. The calculation says
nothing about spatial sideband stability.

=== Two finite-depth standing modes

Take the linear equations in @Baldi2018[formulas 1.18 and 1.19] with
unit gravity, spatial period $2 pi$ and depth $h$ such that
$tanh h=1/2$. For a surface potential proportional to $cos(j x)$,
the harmonic extension has vertical factor
$cosh(j(z+h))/cosh(j h)$. Its bed derivative vanishes, its surface
value is one and its surface derivative is $j tanh(j h)$.
Thus the flat-surface operator $G_0$ has this eigenvalue. With
$theta_j=omega_j t+theta_j^0$, take
$
  eta(x,t)&=sum_(j=1)^2 a_j cos(theta_j) cos(j x), \
  psi(x,t)&=-sum_(j=1)^2 a_j/omega_j sin(theta_j) cos(j x).
$ <eq-tori-standing>
Differentiation gives $psi_t=-eta$. In $eta_t=G_0 psi$ the factors
agree when $omega_j^2=j tanh(j h)$. The double-angle identity gives
$tanh(2h)=2(1/2)/(1+1/4)=4/5$, hence
$
  omega_1^2=1/2, quad omega_2^2=8/5, quad rho=sqrt(5)/4 .
$
The action levels are $eta_j^2+omega_j^2 psi_j^2=a_j^2$ for the
cosine coefficients. In both wave examples the two unfolding columns
scale the two real coordinate pairs separately. The exact solutions
need neither growth rate. This standing-wave result is linear.
The nonlinear existence theorem in @Baldi2018 selects admissible
depths and does not assert persistence at this particular depth.

== Normal motion and the meaning of a spectral circle <sec-tori-normal>

A shift of the initial angle moves a point along its torus. For a
return map, differentiating the invariance equation transports the
circle tangent to the next circle tangent. An autonomous flow at fixed
return time also transports the field vector, by differentiating the
flow identity in its starting time. Remove both directions for that
flow and only the circle tangent for a map sampled at a prescribed
forcing time. If $Q(theta)$ is an orthonormal basis for the complement
and $L(theta)$ the return derivative, the normal quotient matrix is
$
  A(theta)=Q(theta+alpha)^top L(theta) Q(theta).
$
Indeed an added tangent at the input maps to a tangent and its final
projection vanishes. Check tangent rank and the size of that projected
tangent residual. For trajectory strips each derivative comes from
one variational return. For direct flows integrate the variation
along the interpolated embedding and refine the time step separately.

The transfer operator studied in @Haro2006a acts on a displacement
field at its *arrival* angle. For equally spaced samples this gives
$
  (cal(T) v)(theta) &= A(theta-alpha) v(theta-alpha), \
  cal(T)_N &= (F(-rho) ⊗ I) op("diag")(A_0,dots,A_(N-1)).
$ <eq-tori-transfer>
Here the circled product denotes a Kronecker product with the fibre
identity. The minus sign reads the departure angle. A periodic frame
reduces the dynamics to a constant matrix $Lambda$ if
$
  A(theta) B(theta)=B(theta+alpha) Lambda .
$ <eq-tori-reduce>
If $Lambda w=mu w$, substitution shows that
$exp(i k theta) B(theta) w$ is a transfer eigenfunction with
eigenvalue $mu exp(-i k alpha)$. Thus one multiplier produces many
spectral points. Inspect the Fourier tails of eigenvectors before
identifying copies.

For diagonal $Lambda$ denote its entries by $mu_i$ and write
$B_+=B(theta+alpha)$. Define
$S=B_+^(-1) A B-Lambda$. Using $Q$ now for a square correction,
replace $B$ by $B(I+Q)$ and $Lambda$
by $Lambda+Delta$. Premultiplying the new defect by $B_+^(-1)$
gives $S+Lambda Q-Q_+ Lambda-Delta$ plus the products $S Q-Q_+ Delta$.
Dropping these products yields the correction of
@Haro2006a[algorithm 3.9]. In each harmonic it reads
$
  (mu_i-exp(i k alpha) mu_j) hat(Q)_(i j) (k)
  =-hat(S)_(i j) (k)+Delta_(i j) delta_(k 0).
$
Set the mean diagonal of $Q$ to zero and take the diagonal correction
from the corresponding means of $S$. Small divisors, rank loss or a
large residual can leave the result unresolved. A small sampled
defect must still be tested away from the nodes.

Growth can also be measured without solving for a constant frame.
Factor $A(theta_j) U_j=U_(j+1) R_j$ with orthogonal $U_j$ and
upper triangular $R_j$, advancing the angle by $alpha$. Multiplication
cancels intermediate orthogonal changes of basis. Each diagonal product
of triangular factors accumulates the corresponding logarithms
$log abs(R_(j,i i))$. Divide their sums by elapsed time after a
transient. The spread of block estimates measures variation over the
sampled trajectory. A radius near one warrants a crossing test.
With no reducing frame, its phase alone cannot identify a fold or a
doubling.

#drawing("tori_stability_strip", caption: [The left panel shows the decay of the Fourier modes of the golden-mean invariant circle of the standard map for four kick strengths. The right panel plots the transfer eigenvalue modulus $abs(lambda)$ on a logarithmic scale against the phase $arg(lambda)/pi$. The contracting Stuart–Landau torus has $log_10 abs(lambda)<0$, while Jorba’s nonreducible rotation has $log_10 abs(lambda)=0$ on the unit circle.], placement: none) <fig-tori_stability_strip>

#theorem[
  For the cocycle $A(theta)=op("Rot")(theta)$ over an irrational
  rotation, all odd-grid transfer eigenvalues have modulus one and
  both growth rates vanish. No continuous invertible periodic frame
  reduces this cocycle to a constant matrix.
] <thm-tori-rotation>
#proof[
  Consider the example in @Jorba2001[proposition 5.1]. Each planar
  factor is orthogonal, so every finite product preserves lengths.
  Both singular values are one and the logarithmic growth rates are
  zero. The block diagonal matrix in @eq-tori-transfer is orthogonal.
  The other factor is orthogonal by @thm-shift-unitary, proving
  the finite spectral assertion.

  On square-integrable periodic vector functions, translation preserves
  the integral of the squared norm, as does multiplication by the
  rotations. An eigenfunction would have eigenvalue $lambda$ with
  $abs(lambda)=1$. A constant complex change of basis diagonalises
  the rotations into $exp(i s theta)$ with $s=plus.minus 1$. In either
  component the equation $A(theta) v(theta)=lambda v(theta+alpha)$
  gives, by comparing Fourier coefficients,
  $
    c_(k-s)=lambda exp(i k alpha) c_k .
  $
  The coefficients have equal modulus along all the integers.
  Square summability forces that modulus to be zero in both components.
  Completeness of the Fourier basis then gives the zero function.
  If a continuous reducing frame existed, applying it to a nonzero
  complex eigenvector of its constant matrix would give a nonzero
  continuous eigenfunction. This contradicts the preceding conclusion.
]

The flag `:nonreducible` assumes that the sampled rotations come
from this smooth rotation law. Two different smooth cocycles can
agree on a finite grid. The result records the assumption in
`metadata[:rotation_model_assumption]`. With `detect_rotation_model=false`
the same samples give `:unresolved`, as do failed corrections.
The comparison in @tutorial-torus-stability-mesh
pairs this example with a scalar cocycle that does admit a frame.
For $A(theta)=mu B(theta+alpha)/B(theta)$ with positive continuous
$B$, the product over $n$ steps is $mu^n B(theta+n alpha)/B(theta)$.
Compactness bounds the ratio above and away from zero. Dividing its
logarithm by $n$ leaves growth $log abs(mu)$ per return for nonzero $mu$.
