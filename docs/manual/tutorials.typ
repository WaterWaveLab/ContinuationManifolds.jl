// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Progressive five-act tutorials <tutorials>

Five self-contained tutorials walk step by step through every capability of `ContinuationManifolds`, moving from hand-checkable baselines through controlled breakdowns to principled recoveries and physical water-wave or dynamical applications. Each five-act script runs standalone or inside one continuous Julia session, asserting every numerical claim automatically and pairing the web pages' interactive looping animations with synchronized vector key-frame montages below.

== Two-parameter wave sheets, folds, and higher-dimensional atlases <tutorial-atlas-waves>

Multi-parameter continuation traces smooth solution sheets across parameter folds, separates closely spaced branches, and extends seamlessly from two-dimensional polygons to three-dimensional spherical polytopes.

The first act covers the unit two-sphere with `Atlas2D`, checking frontier exhaustion, Euler characteristic two, area convergence toward $4 pi$, and the exact equatorial level set.

#example("tut_atlas_waves-1")

The second act traces the Whitney folded cubic sheet $w^3 + p_1 w + p_2 = 0$, extracts its fold curve $(-3 w^2, 2 w^3)$ and cusp at the origin, and recovers all three distinct states at $(p_1, p_2) = (-1, 0)$.

#example("tut_atlas_waves-2")

The third act demonstrates two classic failure modes. First, an inscribed square has zero vertices outside the working circle and therefore stalls immediately. Second, two closely spaced sheets $z^2 - delta^2 = 0$ must stay separated through full-state lift verification rather than naive spatial proximity.

#example("tut_atlas_waves-3")

The fourth act solves two physical nonlinear water-wave sheets: deep-water capillary waves of @Crapper1957 (verifying constant $c^2 lambda$ at fixed steepness and exact free-surface profiles) and resonant gravity--capillary Kawahara Wilton ripples of @Kawahara1972 and @Creedon2026 near $(beta, c) = (1/5, 4/5)$.

#example("tut_atlas_waves-4")

#drawing("tut_atlas_fold_waves", caption: [Left: Whitney folded cubic sheet with extracted fold curve and cusp at the origin. Right: resonant gravity--capillary Kawahara Wilton-ripple sheet near $(beta, c) = (1/5, 4/5)$ comparing the exact two-mode seed with eight Fourier modes.]) <fig-tut_atlas_fold_waves>

#animation("tut_atlas_anim", caption: [Four synchronized key frames showing the `Atlas2D` frontier expanding across the two-parameter wave sheet, clipping neighbouring power cells, and closing cleanly along the domain box.]) <fig-tut_atlas_anim>

The fifth act moves to three-dimensional polytopes in `AtlasKD`, verifying the exact seven-vertex cut cube of volume $20/3$ and covering the three-sphere $S^3 subset RR^4$ alongside two-dimensional cell equivalence with `Atlas2D`.

#example("tut_atlas_waves-5")

== Global two-dimensional invariant manifolds and geodesic level sets <tutorial-global-manifolds>

Different distance notions on a two-dimensional invariant manifold produce fundamentally different boundary curves whenever eigenvalues separate or trajectories spiral around a saddle-focus.

The first act contrasts fixed elapsed time, fixed orbit arclength, and intrinsic geodesic radius on the exact linear unstable plane of $(dot(x), dot(y), dot(z)) = (x, 2 y, -z)$.

#example("tut_global_manifolds-1")

The second act grows geodesic level sets on the rotating paraboloid $z = r^2$, checking the exact meridian radius $rho(r) = r sqrt(1 + 4 r^2) / 2 + op("asinh")(2 r) / 4$ and disk Euler characteristic one.

#example("tut_global_manifolds-2")

The third act shows how a naive Euclidean launch circle fails on a strongly nonnormal saddle matrix while the Lyapunov ellipse solving $D^T G_0 + G_0 D = I$ guarantees uniform outward crossing, and locates a quadratic grazing tangency on a Poincaré section.

#example("tut_global_manifolds-3")

The fourth act grows the global stable manifold of the Lorenz origin from @Lorenz1963 and @Krauskopf2003, verifying exact vertical-axis distance $|z|$, reflection symmetry $(x, y, z) -> (-x, -y, z)$, and section curves.

#example("tut_global_manifolds-4")

#drawing("tut_global_paraboloid_lorenz", caption: [Left: geodesic level sets on the rotating paraboloid $z = r^2$ matching exact intrinsic radii across strong swirl. Right: global stable manifold rings of the Lorenz origin preserving vertical-axis distance and reflection symmetry.]) <fig-tut_global_paraboloid_lorenz>

#animation("tut_global_anim", caption: [Four synchronized key frames showing successive Krauskopf--Osinga geodesic rings marching outward across the invariant surface with adaptive point insertion and triangulation.]) <fig-tut_global_anim>

The fifth act compares orientable cylindrical and non-orientable Möbius periodic-orbit invariant manifolds, verifying double-cover seam parity, Euler characteristic zero, and boundary loop counts two versus one.

#example("tut_global_manifolds-5")

== Floquet normal forms, Fourier--Taylor charts, and connecting orbits <tutorial-floquet-parameterization>

High-order local parameterizations deliver machine-precision manifold charts with quantitative error radii and exact boundary shells for transverse connecting orbits.

The first act computes a degree-four equilibrium chart on the exact curved graph $y = x^2 / (1 + x^2)$, verifies the exact supremum error $1 / 4352$ on $|x| lt.eq.slant 1 / 4$, confirms the computer-free contraction bound $r = 1 / 3000$, and checks the corrected homological sign of @VandenBerg2016.

#example("tut_floquet_parameterization-1")

The second act resolves a forced internal resonance by nonlinear reduced dynamics and constructs a complex-conjugate saddle-focus chart at the Lorenz equilibrium $p_+$.

#example("tut_floquet_parameterization-2")

The third act tests our analytic counterexample to Lemma 2.10 of the @Castelli2015a preprint, confirming that vanishing resonant forcing admits a smooth periodic manifold chart even under exact $2 : 1$ resonance.

#example("tut_floquet_parameterization-3")

The fourth act builds a double-cover Floquet normal form and periodic Fourier--Taylor chart on a twisted Möbius bundle, verifying the differential reduction identity and flow conjugacy.

#example("tut_floquet_parameterization-4")

#drawing("tut_param_defect_connect", caption: [Left: exponential decay of the invariance defect on the curved-graph equilibrium chart and periodic Fourier--Taylor bundle. Right: transverse cycle-to-cycle heteroclinic connecting orbit bridging the outgoing and incoming local chart shells with exact flight time $2 ln 3$.]) <fig-tut_param_defect_connect>

#animation("tut_param_anim", caption: [Four synchronized instants along the transverse heteroclinic trajectory bridging the outgoing $[0, 1/4]$ and incoming $[3/4, 1]$ periodic chart shells, paired with its logarithmic radial excursion over exact flight time $2 ln 3$.]) <fig-tut_param_anim>

The fifth act solves both exact cycle-to-cycle and equilibrium-to-cycle transverse connecting orbits via `WaveOrbits` collocation coupled to local manifold shells, recovering the exact flight time $H = 2 ln 3$.

#example("tut_floquet_parameterization-5")

== Quasi-periodic invariant tori and Arnol'd resonance tongues <tutorial-invariant-tori>

Multi-segment Fourier collocation and direct spectral invariance equations follow smooth two-tori across parameter space, launch branches from Neimark--Sacker bifurcations, and switch to bordered fold continuation whenever frequencies lock.

The first act solves the exact coupled Stuart--Landau two-torus by odd-grid multi-segment collocation, recovering period $2 pi$ and rotation number $sqrt(2) - 1$.

#example("tut_invariant_tori-1")

The second act seeds a newborn two-torus directly from a Neimark--Sacker periodic orbit and continues its emergent amplitude branch $sqrt(s)$ smoothly.

#example("tut_invariant_tori-2")

The third act exposes two pitfalls: an even angular grid breaks the group property of the discrete shift operator at the Nyquist mode, and imposing rigid irrational conjugacy inside a locked $1 : 7$ resonance fails.

#example("tut_invariant_tori-3")

The fourth act recovers both saddle-node fold boundaries of the $1 : 7$ Arnol'd tongue in the delayed logistic map of @Kuznetsov2023a, reproducing the interval-certified fold locations and slopes $d r / d e$.

#example("tut_invariant_tori-4")

#drawing("tut_tori_wave_tongues", caption: [Left: continued upper and lower fold curves enclosing the $1 : 7$ Arnol'd resonance tongue of the delayed logistic map alongside the certified slice points. Right: discrete Fourier mode amplitudes of the crossing gravity-wave envelope torus and linear bichromatic standing-wave torus showing the two active harmonics above the rounding floor.]) <fig-tut_tori_wave_tongues>

#animation("tut_tori_anim", caption: [Four synchronized key frames illustrating the birth and growth of a quasi-periodic two-torus beyond a Neimark--Sacker bifurcation, with open markers showing the odd-grid collocation circle on the exact radius $sqrt(s)$.]) <fig-tut_tori_anim>

The fifth act solves two physical water-wave quasi-periodic tori by direct spectral invariance: perpendicular crossing gravity-wave envelopes from @Gramstad2011a and bichromatic finite-depth standing gravity waves from @Baldi2018.

#example("tut_invariant_tori-5")

== Normal-bundle stability, reducibility, and surface-mesh interchange <tutorial-torus-stability-mesh>

Stability and geometric validity of a computed torus require independent checks: circular transfer spectra alone cannot certify reducibility, and visual smoothness cannot certify manifold topology.

The first act tests transfer spectra, Lyapunov exponents, and iterative bundle reduction from @Haro2006a on an exact scalar reducible cocycle.

#example("tut_torus_stability_mesh-1")

The second act continues the golden-mean invariant circle of the Chirikov--Taylor standard map, monitoring Sobolev tails and shrinking analytic strip width as coupling approaches breakdown.

#example("tut_torus_stability_mesh-2")

The third act constructs the planar rotation cocycle $A(theta) = op("Rot")(theta)$ of @Jorba2001 over an irrational shift: every discrete transfer eigenvalue sits on the unit circle and Lyapunov exponents vanish, yet bundle reduction cleanly flags non-reducibility.

#example("tut_torus_stability_mesh-3")

The fourth act extracts both radial Lyapunov exponents $-3/2$ and $-5/2$ on the coupled Stuart--Landau torus and triangulates its unsheared surface into an outward-oriented `ManifoldMesh` converging to exact area $4 pi^2 R r$ and volume $2 pi^2 R r^2$.

#example("tut_torus_stability_mesh-4")

#drawing("tut_stability_mesh_checks", caption: [Left: shrinking analytic strip width $delta(kappa)$ and fit-window range of the golden-mean standard-map invariant circle for $0.5 lt.eq.slant kappa lt.eq.slant 0.85$. Right: second-order area and signed-volume convergence of the unsheared triangulated torus mesh.]) <fig-tut_stability_mesh_checks>

#animation("tut_stability_anim", caption: [Four synchronized key frames showing the golden-mean invariant circle deforming as the standard-map kick increases from $kappa = 0.45$ to $0.85$ while the fitted analytic strip width $delta(kappa)$ shrinks monotonically toward criticality.]) <fig-tut_stability_anim>

The fifth act demonstrates orientation-conflict detection on a reversed triangle and round-trips a certified torus mesh cleanly through PLY, OBJ, and VTU v2.2 interchange formats.

#example("tut_torus_stability_mesh-5")
