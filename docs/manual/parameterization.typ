// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#show heading.where(level: 1): set text(hyphenate: false)
#show heading.where(level: 1): set par(justify: false)

= Fourier--Taylor manifold parameterizations and connecting orbits <parameterization>

How far from a saddle can one trust a local chart of a separatrix? An approximate tangent plane gives the correct direction at the saddle. A polynomial chart can also follow its curvature. To place the ends of a connecting trajectory on that chart, one needs to know the size of the domain, the dynamics there and the accuracy of the two boundary values.

The parameterization method of @Cabre2003 and @Cabre2005 determines both an embedding and the motion in its coordinates. We first derive the coefficient equations, then examine a singular equation that still has an analytic solution. An exact error estimate and two transverse connections in @tutorial-floquet-parameterization provide independent tests. Throughout, time is physical and forward on both stable and unstable charts. We keep the parameters of the autonomous field fixed and write $f(x)$ for $f(x,p)$.

== Conjugating the flow at an equilibrium <sec-equilibrium-chart>

Let $x_0$ be a hyperbolic zero of $f$, let $A=D f(x_0)$ and select $m$ directions on the same side of the imaginary axis. For a finite Taylor calculation through degree $N$, assume continuous derivatives through that degree for the field and the expansions used below. For convergent infinite series assume analyticity on the indicated domains. Write $phi_t$ for the physical flow and $psi_t$ for the flow of a reduced field $h$ on the parameter domain. We seek a map $W$ of rank $m$ near zero with $W(0)=x_0$ and
$
  W(psi_t (sigma))=phi_t (W(sigma)).
$ <eq-chart-conjugacy>
Differentiating at zero time gives
$
  D W(sigma) h(sigma)=f(W(sigma)).
$ <eq-equilibrium-invariance>
Conversely, along a reduced solution the left side of @eq-chart-conjugacy solves the physical equation by the chain rule. Its initial value is $W(sigma)$, so uniqueness proves the identity while the reduced solution remains in the domain. If that solution tends to zero in forward or backward time, continuity places its image on the stable or unstable set, respectively. For maps the conjugacy involves compositions and products of multipliers. The flow equation leads to sums of rates.

=== Solving by total degree

Take $h(sigma)=Lambda sigma$ with $Lambda=op("diag")(lambda_1,dots.h,lambda_m)$ initially. Use ordinary coefficients without factorial weights. For $alpha$ a vector of nonnegative integers write
$
  abs(alpha)=sum_j alpha_j, quad
  sigma^alpha=product_j sigma_j^(alpha_j), quad
  nu_alpha=sum_j alpha_j lambda_j .
$
In $W=sum_alpha w_alpha sigma^alpha$, prescribe $w_0=x_0$ and $w_(e_j)=v_j$ with $A v_j=lambda_j v_j$. The length of each eigenvector fixes the scale of a coordinate. Define $W_(<n)$ by retaining degrees less than $n$. The bracket $[sigma^alpha]$ denotes coefficient extraction.

#proposition[
  For $n=abs(alpha) gt.eq.slant 2$ the equation at degree $n$ with linear internal dynamics is
  $
    (nu_alpha I-A) w_alpha=b_alpha,
    quad b_alpha=[sigma^alpha] f(W_(<n)).
  $ <eq-equilibrium-shift>
  A nonsingular shift fixes this coefficient uniquely.
] <prop-equilibrium-shift>

#proof[
  The directional derivative of a monomial along $Lambda sigma$ is $nu_alpha sigma^alpha$. Write $W=x_0+u$ and expand $f(x_0+u)=A u+N(u)$ with $N$ starting in degree two. Every monomial of $N$ containing a degree $n$ term of $u$ contains at least one other factor of positive degree. Its degree therefore exceeds $n$. The only unknown contribution at $alpha$ on the field side is $A w_alpha$. Equating coefficients gives @eq-equilibrium-shift and inversion gives uniqueness.
]

The table `MultiIndexTable` enumerates powers up to total degree $N$. Adding one slack exponent to make the total exactly $N$ gives $binom(N+m,m)$ choices by placing $m$ separators among $N+m$ positions. Each product coefficient sums over ordered pairs $beta+gamma=alpha$. The same convolution principle underlies the Fourier products in @Reinhardt2019[preprint, pp. 11–12]. For the field in @eq-surface-lorenz the nonlinear contributions at degrees above one come from the products $-x z$ and $x y$.

#remark[
  With the forcing defined in @VandenBerg2016[p. 1064, (19)–(20)], the shift multiplying the unknown in the printed formulas (17) and (29) on pp. 1063 and 1066 must be $nu_alpha I-A$. The displayed reverse shift changes the sign of the solution when the forcing is kept fixed. In the bordered equation below the column multiplying the internal coefficient stays positive. For $dot(x)=x$ and $dot(y)=-y+3x^2$, set $x=sigma$ and $y=c sigma^2$. Differentiation gives $2c=-c+3$, hence $c=1$. The reverse shift would give $c=-1$ and fail the differential equation.
] <rem-vandenberg-sign>

For a conjugate pair use $(sigma_1,sigma_2)=(u+i v,u-i v)$ with real $u,v$ and conjugate linear columns. The first two real derivatives are $2 op("Re") v_1$ and $-2 op("Im") v_1$. The coefficient conjugate to $w_alpha$ has the paired exponents interchanged. Conjugation of a polynomial therefore acts on both the coefficients and those exponents. Choose conjugate normalizations for the paired equations, including any free kernel coefficients. Pairing each term with its conjugate proves reality on this slice. The Lorenz equilibria away from zero are $(plus.minus sqrt(72),plus.minus sqrt(72),27)$ with equal signs, obtained by setting $y=x$, $z=27$ and $x^2=72$. At either one, expansion of $3 det(lambda I-A)$ gives $3lambda^3+41lambda^2+304lambda+4320$. Its derivative has negative discriminant and positive leading coefficient. The polynomial is negative at $-14$ and positive at $-41/3$, so the real root is less than $-41/3$. Since the sum of all roots is $-41/3$, the remaining conjugate pair has positive real part. The tutorial uses the real slice of this expanding pair.

=== Resonances and Jordan chains <sec-chart-resonances>

If $nu_beta=lambda_j$ at degree at least two, the shift is singular. The equation $L w=b$ has a solution precisely when every left null vector annihilates $b$, since the range of a matrix is the orthogonal complement of the kernel of its adjoint. For a simple internal resonance let $L=nu_beta I-A$, choose a left null vector $ell$ with $ell^* v_j != 0$ and add $tau e_j sigma^beta$ to $h$. The new term in $D W h$ at that power is $v_j tau$. Impose
$
  L w_beta+v_j tau=b_beta, quad ell^* w_beta=0,
  quad tau=(ell^* b_beta)/(ell^* v_j).
$ <eq-chart-border>
Projection by $ell^*$ proves the last equality. The right side $b_beta-v_j tau$ is now in the range. Solutions differ by a multiple of $v_j$, which the second row fixes uniquely. For instance $dot(x)=-x$, $dot(y)=-2y+x^2$ yields the inconsistent equation $0=1$ with linear dynamics. The identity chart with the unit quadratic term in the reduced field solves the full problem.

All selected real parts have the same strict sign. Consequently $beta_j=0$, since removing one copy of $lambda_j$ from a resonant sum containing it would leave a nonempty sum of real parts equal to zero. At a subsequent power $alpha$, differentiation of $w_gamma sigma^gamma$ in coordinate $j$ and multiplication by $tau sigma^beta$ contributes only if $gamma=alpha+e_j-beta$. Subtract
$
  tau (alpha_j+1) w_(alpha+e_j-beta)
$
from the forcing, interpreting a negative index as zero. The coefficient has lower total degree. A resonance with an unselected direction needs its own range test. An internal term can only supply columns in the selected space, as in the distinction between internal and external resonances in @Cabre2005[author version, p. 6].

For a real Jordan chain $(A-lambda I)v_b=v_a$, $(A-lambda I)v_a=0$, the first-order identity $A D W(0)=D W(0) D h(0)$ requires the additional term $e_a sigma_b$ in $h$. The same differentiation with $beta=e_b$ subtracts $(alpha_a+1)w_(alpha+e_a-e_b)$ at fixed total degree. Solve in increasing order of $alpha_b$ because the required index has one fewer copy of $b$. The procedure covers a resolved two-vector chain. A defective resonant block can require other normalization conditions.

For any nonsingular diagonal scale $S$ use $W(S sigma)$ and $S^(-1) h(S sigma)$. Substitution into @eq-equilibrium-invariance proves the transformation. Each chart coefficient gains a factor $product_j S_(j j)^(alpha_j)$ and the reduced component $j$ also loses a factor $S_(j j)$. The call `parameterize_equilibrium_manifold` can shrink all scales to reduce the high-degree coefficients. Compare errors at fixed physical points. With `auto_rescale=false` the prescribed scales remain fixed.


== A frame along a periodic orbit <sec-floquet-frame>

Use the periodic orbit $gamma$, least period $P_0$, variational matrix $Phi$ and monodromy $M$ from @sec-surface-seam. Assume $M$ is diagonalizable, with simple tangent multiplier one and all other multipliers off the unit circle. For the real line convention of @Castelli2015a[preprint, pp. 6–8] put $q=2$ if any real multiplier is negative and $q=1$ otherwise. Let $theta=omega t$, $omega=2pi/(q P_0)$, and set $A(theta)=D f(gamma(theta/omega))$. Denote the frame $Q_F$ and constant matrix $R_F$ of the shared notation by $Q$ and $R$ in this chapter.

For a real multiplier $m_j$, take $mu_j=ln abs(m_j)/P_0$ and $epsilon_j=op("sign")(m_j)$. For a complex conjugate pair take conjugate logarithms divided by $P_0$ and $epsilon_j=1$. Choose the branch consistently as the parameters vary. With $V$ the eigenvector matrix, define
$
  R=V op("diag")(mu_j) V^(-1), quad
  Q(omega t)=Phi(t) exp(-t R).
$
The factor $epsilon_j$ gives $m_j=epsilon_j exp(P_0 mu_j)$, hence $exp(q P_0 R)=M^q$. The identity $Phi(t+q P_0)=Phi(t) M^q$ now proves $Q(theta+2pi)=Q(theta)$ and $Q(0)=I$. Differentiating the product in physical time gives
$
  omega Q'(theta)=A(theta) Q(theta)-Q(theta) R .
$ <eq-periodic-frame>
The conjugate columns combine to give a real matrix on the real slice. The tangent column comes from $f(gamma(t))$ because its derivative is $D f(gamma(t)) f(gamma(t))$. Its rate is zero. A real scalar logarithm of a negative multiplier is impossible on one turn, since the exponential of any real number is positive. Squaring all multipliers would lose the one-turn signs.

The call `floquet_normal_form` takes a `WaveOrbits` periodic orbit or harmonic solution. It estimates the one-turn multipliers by periodic QR and refines transverse frame columns on an odd Fourier grid. For a column $v=Q V_j$ the equation is $omega v'+mu_j v=A v$. Its discrete Fourier equations have diagonal derivative $i k omega$ and convolution by the modes of $A$. For a simple exponent fixing one nonzero component removes the scale freedom while correcting the exponent. A semisimple repeated rate leaves the choice of a basis of its eigenspace. In that case orthonormalize the whole block at the initial phase and apply the same combinations at every phase. Choose paired normalizations on conjugate blocks. The fields `frame_residual`, `inverse_residual` and `seam_residual` test the differential identity, inversion and one-turn transport on the grid. Check these residuals under refinement and verify the least period of the input orbit independently.

=== The physical quotient

Let $D$ be the diagonal matrix of the selected signs. On the double cover a single turn takes $theta$ to $theta+pi$, and the columns of $Q V$ acquire their signs by @eq-surface-seam. A chart descending to the physical bundle must obey
$
  P(theta+pi,sigma)=P(theta,D sigma).
$ <eq-periodic-parity>
Already at $sigma=0$ the two arguments on the left and right describe the same point. Injectivity can only hold after the identification. In a Fourier--Taylor series a term $a_(k,alpha) exp(i k theta) sigma^alpha$ acquires the factors $(-1)^k$ and $product_j D_(j j)^(alpha_j)$ on the two sides. Uniqueness of the coefficients therefore requires equality of these factors for every nonzero term. For the half-turn system of @sec-surface-seam, the core uses the second harmonic in the angle on the cover. The radial and vertical offsets rotate at the first harmonic. Multiplication of the radial offset by the Cartesian direction at the second harmonic gives the first and third harmonics. All powers above one vanish since the equations for the offset are exactly linear.

== The Fourier--Taylor equations <sec-periodic-chart>

Choose transverse columns $v_j$ of $V$ with real parts of their rates $lambda_j$ all strictly positive or all strictly negative. Assume the field has continuous derivatives through the requested fibre degree near the orbit, and each fibre coefficient is continuously differentiable in the angle. The reduced motion is $dot(theta)=omega$, $dot(sigma)=Lambda sigma$. Set
$
  P(theta,sigma)=sum_alpha a_alpha (theta) sigma^alpha, quad
  a_0 (theta)=gamma(theta/omega), quad a_(e_j) (theta)=Q(theta) v_j .
$
Each linear column may carry a fixed nonzero scale. The time derivative along the reduced motion gives the invariance equation
$
  omega partial_theta P + D_sigma P Lambda sigma = f(P) .
$ <eq-periodic-invariance>
The uniqueness argument for @eq-chart-conjugacy applies with the angle included.

#proposition[
  Write $b_alpha=[sigma^alpha] f(P_(<n))$ for $n=abs(alpha) gt.eq.slant 2$ and put $a_alpha=Q z_alpha$. The Fourier coefficients of $z_alpha$ in the basis $exp(i k theta)$ satisfy
  $
    ((i k omega + nu_alpha) I - R) hat(z)_(k,alpha)
    = [ Q^(-1) b_alpha ]_k .
  $ <eq-periodic-shift>
] <prop-periodic-shift>

#proof[
  At each angle the coefficient argument of @prop-equilibrium-shift splits the field into $A a_alpha+b_alpha$. The coefficient on the left of @eq-periodic-invariance is $omega a'_alpha+nu_alpha a_alpha$. Substituting $Q z_alpha$ and using @eq-periodic-frame cancels the term $A Q z_alpha$ and leaves
  $
    Q (omega z'_alpha + nu_alpha z_alpha - R z_alpha)=b_alpha .
  $
  Multiplication by $Q^(-1)$ and integration against $exp(-i k theta)/(2pi)$ over one turn of the cover give @eq-periodic-shift. Integration by parts has zero boundary term by periodicity and gives the factor $i k$.
]

Transforming by $V^(-1)$ reduces each block to the scalar divisors $i k omega +nu_alpha-mu_j$. The index $j$ runs through the entire ambient frame, including the tangent and opposite side. On two turns, in this transformed basis, the allowed parity acquires the extra factor $epsilon_j$ from the inverse frame. For a permitted mode with zero divisor the corresponding transformed forcing must vanish. A compatible mode leaves a free component, set to zero together with its conjugate partner by `parameterize_periodic_manifold`. An incompatible mode raises an error. The field `parity_leakage` measures forbidden components before discarding them in physical coordinates.

Let $a>0$ be the smallest selected absolute real rate and $b$ the largest absolute real rate on that side in the full spectrum. A resonance needs $n a lt.eq.slant b$ since the selected real parts have one sign. For each candidate degree, the only possible integer frequency is $(op("Im") mu_j-op("Im") nu_alpha)/omega$ when that number is integral. Check candidate frequencies even beyond the retained modes. Small divisors in floating point call for a resolution and conditioning study.

=== An analytic chart at exact resonance

The divergence lemma (2.10) in the preprint dated 27 May 2014 of @Castelli2015a[pp. 11–15 of the preprint] asserts that a resonance precludes a solution of the invariance equation. The accompanying remark on resonances (2.13) appeals to a division in the recurrence, which requires a nonzero divisor. The original equation at a zero divisor retains the range test. The following system distinguishes the two assertions.

#proposition[
  Set $r^2=x^2+y^2$ and $a=(1-r^2)/(1+r^2)$. The real analytic vector field
  $
    dot(x)=a x-y, quad dot(y)=x+a y, quad dot(z)=-2z
  $ <eq-compatible-field>
  has a complete flow and a periodic orbit with stable rates $-1,-2$. Despite $2(-1)=-2$ its stable manifold admits an analytic parameterization with linear reduced dynamics.
] <prop-castelli-counterexample>

#proof[
  The denominator is positive on real space and $abs(a) lt.eq.slant 1$. The field has norm at most a constant times the state norm, so the norm of a solution on any finite time interval is bounded by its initial norm times an exponential in elapsed time. Local existence and continuation on bounded sets give a global solution in both time directions. For $r>0$ polar coordinates give $dot(theta)=1$ and $dot(r)=r(1-r^2)/(1+r^2)$. The circle $r=1$, $z=0$ therefore has least period $2pi$.

  Introduce $s=r-1/r$ and $u=z$. Direct differentiation gives $dot(s)=(1+1/r^2)dot(r)=-s$ and $dot(u)=-2u$. The positive radial inverse and chart are
  $
    R_0 (s)=(s+sqrt(s^2+4))/2, quad
    P(theta,s,u)=(R_0 (s)cos theta,R_0 (s)sin theta,u).
  $ <eq-compatible-chart>
  The inverse is analytic near zero with $R_0 (0)=1$ and $R_0^prime (0)=1/2$. The angular, radial and vertical derivatives at zero are independent. The polar angle modulo $2pi$, the function $r-1/r$ and height recover the three coordinates locally around the cycle. The reduced solution at time $t$ is
  $
    (theta+t,s exp(-t),u exp(-2t)).
  $
  Its image solves @eq-compatible-field by the preceding identities. Thus @eq-periodic-invariance holds exactly and the two normal multipliers are $exp(-2pi)$ and $exp(-4pi)$. The height component has zero forcing at power $s^2$, so the resonant equation is compatible. If an additional expanding direction is desired, append $dot(b)=b$ and use $b=0$ on the chart. This preserves completeness and gives a saddle cycle with the same stable chart.
]

In `resonant_counterexample_system` the fibre scales $1/2,1$ reproduce @eq-compatible-chart. For a controlled failure add $(r^2-1)^2$ to the height equation. The value and first derivative of this term vanish on the orbit, so its frame is unchanged. Since $r^2-1=r s$, the quadratic forcing is $s^2$ with coefficient one. A periodic height coefficient $c(theta)$ at that power would satisfy $c'-2c=-2c+1$. Integration over a period contradicts periodicity. This obstruction concerns the chosen linear reduced field. The change $dot(u)=-2u+s^2$ in reduced coordinates absorbs the leading forcing.

#remark[
  For the preprint dated 27 May 2014 of @Castelli2015a[sections 2 and 4, pp. 10–15 and 25–26], apply the one-turn identification in @eq-periodic-parity on a doubled domain. In the recurrence (21) test every admissible ambient component. The dimension discussion on p. 26 interchanges the stable and unstable labels. Use the unstable chart at departure and the stable chart at arrival, including the core phase once for each cycle. The flight time appears as an argument in (35). Its omission from the argument list of the integrated operator (36) does not remove its role as an unknown in a free-time matching problem.
] <rem-castelli-labels>


== From a defect to an error bound <sec-chart-error>

Evaluate the defect in the original state coordinates. Let $P$ be a trial chart and write
$
  E(P)=omega partial_theta P+D_sigma P h-f(P) .
$ <eq-chart-defect>
At an equilibrium drop the angular term. For linear diagonal $h$ the coefficient at $(k,alpha)$ is $(i k omega+nu_alpha)a_(k,alpha)-[f(P)]_(k,alpha)$. Include the derivative contributions of @sec-chart-resonances when $h$ contains other terms. In particular, recompute the constant and first-order defects even when the higher-order solves use a transformed basis.

=== A norm on coefficients

For positive radii $rho_j$ and angular strip half-width $eta gt.eq.slant 0$, take the weighted $ell^1_(eta,rho)$ norm, following the defect measure of @Castelli2015a[preprint of 27 May 2014, section 2, p. 19, (27)–(28)],
$
  norm(E)_(eta,rho)=sum_(k,alpha)
    norm(E_(k,alpha))_1 exp(eta abs(k)) product_j rho_j^(alpha_j) .
$ <eq-chart-weight>
The sum over components in $norm(dot.op)_1$ uses absolute values. A time strip of half-width $b$ corresponds to $eta=omega b$. For a common radius the product becomes $rho^abs(alpha)$.

#lemma[
  The weighted coefficient space is complete. Scalar multiplication of series obeys $norm(u v)_(eta,rho) lt.eq.slant norm(u)_(eta,rho) norm(v)_(eta,rho)$. The norm bounds the absolute value throughout $abs(op("Im") theta) lt.eq.slant eta$ and $abs(sigma_j) lt.eq.slant rho_j$.
] <lem-chart-algebra>

#proof[
  Multiplication of each coefficient by its positive weight is an isometry onto the space of absolutely summable sequences. For a Cauchy sequence the individual coefficients converge. Apply the Cauchy bound on an arbitrary finite set of coordinates and pass to the coefficient limits. Taking the supremum over finite sets proves convergence in the norm and summability of the limit. In a product each pair of input indices $(k,alpha)$ and $(l,beta)$ contributes at $(k+l,alpha+beta)$. The radial weights multiply exactly. The angular weight is at most the product by $abs(k+l) lt.eq.slant abs(k)+abs(l)$. Summation of the absolute convolution proves the product bound. Point evaluation follows by bounding $abs(exp(i k theta))$ by $exp(eta abs(k))$ and each power by its radial weight.
]

For a chart through Taylor degree $N$ and Fourier frequencies $abs(k) lt.eq.slant K$, a polynomial field of degree $d_f gt.eq.slant 1$ produces at most degree $d_f N$ and frequency $d_f K$ by addition of indices. An odd grid with at least $2 d_f K+1$ samples separates these frequencies, since two distinct retained integers cannot differ by a multiple of its size. The derivative product also needs degree $N-1+op("deg") h$ for nonlinear $h$. The call `invariance_defect` assigns all powers above $N$ to `omitted_taylor` first. Of the rest, frequencies beyond $K$ go to `omitted_fourier`. The remaining terms split into `orbit`, `frame` and `interior` at degrees zero, one and higher. Their sum with the tails is `total`.

The flag `complete` describes polynomial support. Determining a degree requires the same polynomial at every state. A value-dependent branch such as a special case for a zero coordinate can hide an entire tail when evaluated at the core. The degree calculation therefore uses formal coordinates without numerical values. A detected branch leaves the support incomplete. Floating-point evaluation still involves rounding. For a nonpolynomial field the measured sum uses finite cutoffs and needs a remainder estimate. A separate diagnostic, `flow_error`, compares brief trajectories in the physical and reduced variables, including time integration error. For example, in the tutorial the radial law $dot(r)=r(1-r^2)/2$ gives $dot(s)=-s$ for $s=1/r^2-1$ by differentiation. The exact radial chart $(1+s)^(-1/2)$ has derivative $-1/2$ at zero. This tests the sign and scale of the periodic chart independently of its residual.

=== A sufficient contraction test

For a periodic chart in the following theorem require $eta>0$ so that differentiation is available on a narrower angular strip. The norm with $eta=0$ still measures the defect on the real circle. An equilibrium chart has no angular variable. Assume exact core and linear data, a fixed diagonal reduced field and a trial $P_a$ with the prescribed constant and first-order coefficients. Work on the closed subspace of corrections beginning in degree two. On that subspace the linear part of @eq-chart-defect at the core is
$
  cal(L) v=omega partial_theta v+D_sigma v Lambda sigma-A(theta)v .
$
Use its natural domain of coefficients for which the result has finite norm. For equilibrium graphs one may restrict to active components when all other equations are identically satisfied and unaffected by the correction.

#theorem[
  Suppose $cal(L)$ has an inverse bounded by $C$ on the correction space. Assume the nonlinear composition has a continuous derivative there on the ball $norm(v) lt.eq.slant r$, with all norms taken as in @eq-chart-weight or their induced operator norms. Take bounds
  $
    Y gt.eq.slant norm(cal(L)^(-1) E(P_a)), quad
    q(r) gt.eq.slant C sup_(norm(v) lt.eq.slant r) norm(D f(P_a+v)-A) .
  $
  If $Y+r q(r)<r$, a unique correction in this ball solves the invariance equation with the prescribed data. Its uniform error relative to the trial is at most $r$ on the parameter domain.
] <thm-chart-contraction>

#proof[
  Put $N(v)=f(P_a+v)-f(P_a)-A v$. The absence of constant and linear corrections ensures $N(v)$ also starts at degree at least two. Cancel the differential part before estimating the map
  $
    T(v)=-cal(L)^(-1) E(P_a)+cal(L)^(-1) N(v).
  $
  Its fixed point satisfies $cal(L)v=-E(P_a)+N(v)$, equivalent to $E(P_a+v)=0$. Conversely every such solution in the domain is a fixed point. Integration of $D N$ on the line segment between two ball elements bounds the difference of their images by $q(r)$ times their distance. Since $N(0)=0$, the image norm is bounded by $Y+r q(r)<r$, and $q(r)<1$.

  Starting at zero, successive differences are bounded by $Y q(r)^j$ for $j=0,1,dots.h$ by induction. The convergent geometric series makes the iterates Cauchy. Completeness from @lem-chart-algebra gives a limit inside the closed ball. Continuity gives a fixed point, which belongs to the domain because it is an inverse image under $cal(L)$. Two fixed points have distance at most $q(r)$ times that distance and hence coincide. The pointwise bound follows from @lem-chart-algebra. On smaller fibre disks and, for a periodic chart, an angular strip of half-width $0 lt.eq.slant eta' < eta$, the geometric decrease absorbs the degree and frequency factors from differentiation. This gives the differential equation in the interior.
]

For a diagonalizable periodic frame, multiplication by $Q V$ and $V^(-1) Q^(-1)$ on either side of the scalar inverse in @eq-periodic-shift gives an inverse bound. Multiply the two induced multiplication norms by the largest reciprocal divisor over admissible modes. For $n a>b$ the real part gives a lower bound $n a-b$ on the divisor modulus. At the remaining degrees the imaginary part gives the lower bound $abs(k)omega-abs(op("Im")(nu_alpha-mu_j))$ whenever positive. Enclose the finite remaining blocks separately. At a compatible resonance the unrestricted inverse may fail to exist, so the theorem requires an appropriate restriction or a different choice of unknowns.

The call `verify_chart_contraction` tests equilibrium charts with diagonal internal dynamics. The user supplies the derivative bound. Exact recomputation requires a real diagonal linearization and a polynomial field built with integer or rational coefficients, exact scalar operations and no state-dependent tests. The field must implement the same polynomial for every scalar type. A floating-point intermediate can erase a small coefficient even when the final number converts exactly to a rational. The verifier declines certification on detecting a branch or inexact coefficient. The caller remains responsible for calculations performed outside the polynomial arithmetic, including the derivative estimate. Other cases give numerical estimates. In a periodic computation with uncertain orbit, frame or rates, their errors must also be bounded or included as unknowns with normalization conditions. The bounds of @VandenBerg2016[pp. 1073–1075] and @Reinhardt2019[preprint, pp. 24–29] illustrate the need to control the inverse and its tails. A successful coefficient test by itself does not check immersion or global injectivity.

=== A rational bound that can be checked by hand

#proposition[
  For the field of `curved_graph_system`,
  $
    dot(x)=x, quad dot(y)=2y(1-y)+3(x^2-(1+x^2)y),
  $
  the degree-four unstable graph $h_4 (x)=x^2-x^4$ has exact maximum real error $1/4352$ on $abs(x) lt.eq.slant 1/4$. Independently of its closed form, the true graph lies within $1/3000$ of $h_4$ in the weighted coefficient norm at radius $1/4$.
] <prop-graph-bound>

#proof[
  The second field component expands to $-y+3x^2-3x^2 y-2y^2$. The graph equation is
  $
    (x partial_x +1) h=3x^2-3x^2 h-2h^2 .
  $
  At degrees two and four the equations give $3c_2=3$ and $5c_4=-3c_2-2c_2^2=-5$. The odd coefficients through degree four vanish because the forcing at those powers is zero. Substitution of $h_4$ gives the residual, left side minus right side,
  $
    E(h_4)=-7x^6+2x^8 .
  $
  Hold $x$ fixed as a coordinate, since its equation is independent of $y$. The inverse of $x partial_x+1$ divides each coefficient by its degree plus one. Its norm on corrections of degree at least two is $C=1/3$. At $rho=1/4$ the exact displacement bound is
  $
    Y=rho^6+(2rho^8)/9=73/294912 .
  $
  The derivative of the nonlinear right side with respect to the graph is multiplication by $-3x^2-4h$. On the ball of radius $r=1/3000$ about $h_4$, the product inequality gives
  $
    q(r)=(3rho^2+4(rho^2+rho^4+r))/3=10907/72000,
  $
  and direct reduction to a common denominator yields
  $
    Y+r q(r)-r= -488077/13824000000 < 0 .
  $ <eq-exact-graph-margin>
  The conclusion of @thm-chart-contraction now applies without knowledge of the exact solution. The first coordinate guarantees rank one and tends to zero in backward time.

  For an independent comparison put $h(x)=x^2/(1+x^2)$. The identity $x h'=2h(1-h)$ and cancellation of $x^2-(1+x^2)h$ prove invariance. Each coefficient of the graph is fixed recursively because the factor at degree $n$ is $n+1$, so the analytic solution just found has this expansion. The real error is $x^6/(1+x^2)$. It is even and its derivative on the positive axis is $x^5(6+4x^2)/(1+x^2)^2>0$. Evaluation at $1/4$ gives $1/4352$.
]


== Using charts as boundary conditions <sec-chart-connection>

An exact shell cuts the flow once locally and places an endpoint on the desired invariant manifold. Choose a small sphere in each fibre parameter space, or another surface transverse to the reduced dynamics. A line gives a signed scalar and no continuous fibre angle. A cycle supplies one free phase on the chosen cover. Let $U(xi)$ denote the outgoing unstable chart restricted to its shell and $S(zeta)$ the incoming stable chart restricted to its shell. The boundary problem of @Castelli2015a[preprint of 27 May 2014, section 4, pp. 25–26, (35)–(36)] becomes
$
  u'(tau)=H f(u(tau)), quad u(0)=U(xi), quad u(1)=S(zeta), quad H>0 .
$ <eq-chart-connection>
The physical trajectory extends backward from the outgoing shell and forward from the incoming shell by conjugacy, provided the reduced orbits remain in their domains and approach their respective cores. The two conditions fix the ends of the segment in @fig-param_charts_connect.

#drawing("param_charts_connect", caption: [The left panel shows the graph error and the periodic invariance defect as the chart order increases. The dotted line marks the exact contraction bound of $1/3000$ for the fourth-order graph. The right panel follows the height and log radius of a heteroclinic orbit between two cycles. Its height crosses from the outgoing chart to the incoming chart in time $2 ln 3$. Shading marks the chart height ranges $[0,1/4]$ and $[3/4,1]$.]) <fig-param_charts_connect>

Let $n_u,n_s$ denote the manifold dimensions including a phase for each cycle. There are $n_u-1$ outgoing and $n_s-1$ incoming shell coordinates. After adding $H$ there are $n_u+n_s-1$ unknowns for $d$ endpoint equations. Eliminating the profile gives the residual $phi_H (U(xi))-S(zeta)$ and its derivative in the order $xi,H,zeta$,
$
  cal(J)=[D phi_H (U(xi)) D U(xi) quad f(u(1)) quad -D S(zeta)] .
$ <eq-chart-match>
The middle column follows by differentiating the flow in time. The transported outgoing shell tangent together with the flow direction spans the unstable tangent space, since the shell is transverse to the flow. The incoming shell tangent and that same direction span the stable tangent space. Their sum therefore has dimension equal to the rank of @eq-chart-match. In the square case a nonsingular derivative gives a transverse connection isolated up to time translation.

The call `solve_manifold_connection` uses a free physical period $H$ in `WaveOrbits`. The field supplied to the collocation problem is $f$ itself because the free period already multiplies it. In the square case the $d-1$ auxiliary coordinates and the free period complement $d$ state values, matching the $2d$ boundary rows. Additional free coordinates require a slice. When too few are available, the solver complements the terminal conditions by gap directions and checks the original endpoint mismatch after correction. The field `metadata[:gap]` records those remaining coordinates. The reported smallest singular value is zero in the deficit case.

For finite charts the endpoints solve a perturbed problem. A small initial error is transported to first order by $D phi_H$. Inspect `mismatch` and `min_singular_value` in the chosen units. Refine the chart and the trajectory discretization separately. If the shell radii change, compare at an intermediate section because the times spent near the cores also change. For a homoclinic connection supply a profile making a nonlocal excursion to exclude short local matches.

== Two independent tests of transversality <sec-exact-connections>

The examples below have transverse sections on which the separation of the two traces is a scalar function of phase. A simple zero means that their slopes differ in the section. Since both invariant surfaces contain the flow direction and the flow crosses the section, different section tangents span the remaining two dimensions. This proves transversality without a numerical estimate of a singular value.

=== From one cycle to another

In `cycle_heteroclinic_system` put $(x,y)=(exp(h)cos theta,exp(h)sin theta)$ away from the axis. The variable $h$ is the logarithm of the cylindrical radius here. Take
$
  dot(theta)=1/2, quad dot(z)=g=z(1-z), quad
  dot(h)=(2z-1)h+g sin theta .
$ <eq-pair-field>
At $h=0$ and $z=0$ or $1$ the cycles have period $4pi$. In the order $z,h$ the transverse linearization is triangular. At the lower cycle its diagonal rates are $1,-1$ and at the upper cycle they are $-1,1$. Restrict to $0<z<1$.

#proposition[
  With phase $phi.alt$ at the section $z=1/2$, the outgoing minus incoming gap in $g h$ is $I sin phi.alt$ with $I gt.eq.slant 5/48>0$. The phases zero and $pi$ give transverse connections. For the shells $z/(1-z)=1/3$ at departure and $(1-z)/z=1/3$ at arrival, the flight time is $H=2 ln 3$.
] <prop-cycle-gap>

#proof[
  Fix the section time at zero. Then $z(t)=1/(1+exp(-t))$, $theta(t)=phi.alt+t/2$ and $dot(g)=(1-2z)g$. The last equation of @eq-pair-field gives
  $
    (g h)'=g^2 sin(phi.alt+t/2).
  $
  Convergence to the lower and upper cycles imposes vanishing $g h$ at the corresponding infinite ends. Thus
  $
    g(t) h_u (t)&=integral_(-infinity)^t g(v)^2 sin(phi.alt+v/2) dif v, \
    g(t) h_s (t)&=-integral_t^infinity g(v)^2 sin(phi.alt+v/2) dif v .
  $ <eq-cycle-integrals>
  At negative times $g(t)=exp(t)/(1+exp(t))^2$ lies between $exp(t)/4$ and $exp(t)$. The first integral is bounded in modulus by $exp(2t)/2$, so $h_u$ tends to zero at the lower end. Evenness of $g$ gives $abs(h_s (t)) lt.eq.slant 2exp(-t)$ for $t gt.eq.slant 0$, proving convergence at the upper end. A nonzero integration constant would give a multiple of $1/g$ and diverge there.

  Subtraction on the section eliminates the odd integrand proportional to $sin(t/2)$. The remaining amplitude is
  $
    I=integral_(-infinity)^infinity g(t)^2 cos(t/2) dif t .
  $
  Substitution $dif z=g dif t$ gives $integral g^2 dif t=integral_0^1 z(1-z) dif z=1/6$ over the full time axis. Since $g(t) lt.eq.slant exp(-abs(t))$, integrating twice by parts gives
  $
    integral_(-infinity)^infinity t^2 g(t)^2 dif t
    lt.eq.slant 2 integral_0^infinity t^2 exp(-2t) dif t = 1/2 .
  $
  The inequality $1-cos u=2 sin^2(u/2) lt.eq.slant u^2/2$ yields $I gt.eq.slant 1/6-1/16=5/48$. The gap derivative $I cos phi.alt$ is nonzero at both zeros, and $dot(z)=1/4$ on the section. Thus the two connections are transverse.

  The linear fibre coordinates $sigma_u=z/(1-z)=exp(t)$ and $sigma_s=(1-z)/z=exp(-t)$ equal $1/3$ at $t=-ln 3$ and $t=ln 3$, respectively. The endpoint heights are $1/4$ and $3/4$. Subtraction gives the claimed flight time.
]

The half-line integrals also determine the scales of the local charts. Write $epsilon=1$ for the outgoing chart and $epsilon=-1$ for the incoming chart. At current phase $theta$ use $sigma=exp(epsilon t)$. Change the integration time in @eq-cycle-integrals to $t-epsilon v$. The resulting logarithmic radius is
$
  h_epsilon (theta,sigma)=epsilon sigma (1+sigma)^2
  integral_0^infinity
  (exp(-2v) sin(theta-epsilon v/2))/(1+sigma exp(-v))^4 dif v .
$ <eq-cycle-local-chart>
On $abs(sigma) lt.eq.slant c<1$, expansion of the reciprocal fourth power gives terms bounded in the integral by $exp(-2v) binom(j+3,3)c^j$ at degree $j$. The geometric series differentiated three times shows summability. Termwise integration therefore gives an analytic chart. The respective vertical derivatives at the cycles are $+1$ and $-1$, fixing the scales used in the tutorial. At $phi.alt=0$ the endpoint logarithmic radii are equal by the oddness of the sine and evenness of $g$. The tutorial compares both computed endpoints with independent quadrature of @eq-cycle-integrals and prints the common value.

=== From an equilibrium to a cycle

For `eq_to_cycle_system` take $x=r cos theta$, $y=r sin theta$ and
$
  dot(r)=r(1-r^2), quad dot(theta)=1/4, quad
  dot(z)=(2r^2-1)z+(x^2-y^2)(1-r^2) .
$ <eq-mixed-field>
The planar Cartesian components are $(1-r^2)x-y/4$ and $(1-r^2)y+x/4$, so the field extends polynomially across the origin. The equilibrium has rates $1 plus.minus i/4$ and $-1$. The unit cycle at height zero has transverse rates $-2,1$ from the radial derivative and the height coefficient.

#proposition[
  In $0<r<1$ there are four transverse connections per turn, with phases $phi.alt=(2j+1)pi/4$ for $j=0,1,2,3$ at $r^2=1/2$. The outgoing shell $r/sqrt(1-r^2)=1/3$ and incoming shell $(1-r^2)/r^2=1/9$ are separated by $H=2 ln 3$.
] <prop-equilibrium-gap>

#proof[
  Put $a=r^2$. The equation $dot(a)=2a(1-a)$ gives $a(t)=1/(1+exp(-2t))$ with the section at zero. Then $theta=phi.alt+t/4$ and
  $
    mu=r sqrt(1-r^2)=1/(2 cosh t), quad dot(mu)=(1-2a)mu .
  $
  Since $x^2-y^2=a cos(2theta)$, multiplication of the height equation by $mu$ gives
  $
    (mu z)'=mu^3 cos(2phi.alt+t/2).
  $
  Integrate from minus infinity for the outgoing trace and take the negative integral to plus infinity for the incoming trace. These are the unique endpoint choices because $mu$ vanishes there. Indeed $exp(-abs(t))/2 lt.eq.slant mu(t) lt.eq.slant exp(-abs(t))$, so each tail integral divided by $mu$ decays at least as fast as $2 exp(-2abs(t))/3$ at its own end. The outgoing trace tends to the origin and the incoming one to the unit cycle.

  Evenness reduces the section gap in $mu z$ to $J cos(2phi.alt)$, where $J=integral_(-infinity)^infinity mu^3 cos(t/2) dif t$. The substitution $u=tanh t$ gives
  $
    integral_(-infinity)^infinity mu^3 dif t
    =1/8 integral_(-1)^1 sqrt(1-u^2) dif u=pi/16 .
  $
  The second moment is at most $2 integral_0^infinity t^2 exp(-3t) dif t=4/27$ by two integrations by parts. Therefore $J gt.eq.slant pi/16-1/54>0$. The four stated phases are the only zeros in a turn, and the gap derivative $-2J sin(2phi.alt)$ is nonzero there. The section is transverse because $dot(a)=1/2$ there.

  Along this solution $r/sqrt(1-r^2)=exp(t)$ and $(1-r^2)/r^2=exp(-2t)$. The shell conditions again give times $-ln 3$ and $ln 3$, and the difference gives $2 ln 3$.
]

The outgoing real coordinates can be taken as $(x,y)/sqrt(1-r^2)$. Differentiation gives a unit growth rate and rotation at $1/4$. To see the regularity of the height at the origin, put $b=exp(t)$. The outgoing integral divided by $mu$ becomes
$
  b^2(1+b^2) integral_0^infinity
    (exp(-3v)cos(2theta-v/2))/(1+b^2 exp(-2v))^3 dif v .
$
The products $b^2 cos(2theta)$ and $b^2 sin(2theta)$ are quadratic polynomials in the two outgoing coordinates. Expansion of the denominator converges uniformly on compact subdisks $abs(b)<1$, by the summable majorant $binom(j+2,2) abs(b)^(2j) exp(-3v)$. This gives an analytic height. At the cycle the incoming coordinate $c=exp(-2t)$ gives $r=(1+c)^(-1/2)$. The incoming height is
$
  -c(1+c) integral_0^infinity
    (exp(-3v)cos(2theta+v/2))/(1+c exp(-2v))^3 dif v .
$
The same expansion now has majorant $binom(j+2,2) abs(c)^j exp(-3v)$ for $abs(c)<1$. The derivative of the radius at $c=0$ is $-1/2$. These normalizations explain the tangent scales in @tutorial-floquet-parameterization. The initial tangent column sets the angular offset between the equilibrium chart and the physical plane. Accounting for this offset lets the numerical matching recover all four phases with one common shell choice.
