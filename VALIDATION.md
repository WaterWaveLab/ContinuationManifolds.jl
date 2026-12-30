<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Validation and verification record

Verify `ContinuationManifolds.jl` against exact analytical solutions, measured convergence rates, independent high-precision arithmetic, exact rational and interval proofs, and topological checks across `Float32`, `Float64`, `Double64`, and `BigFloat`.

A small nonlinear residual alone never certifies manifold geometry, branch identity, normal reducibility, or mesh topology. Every engine therefore pairs its solvers with independent structural checks: Euler characteristic and vertex-link manifoldness, full-state lift separation between close sheets, exact rational contraction bounds, interval-certified resonance folds, flow-conjugacy checks, and cross-precision comparisons. The [worked examples](docs/examples/) reproduce every check below, and the [shared bibliography](docs/refs.bib) identifies each primary source.

## Reproduce the checks

Run the complete test suite and all five standalone five-act tutorials from the package root with a single BLAS thread:

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=test -e 'using Pkg; Pkg.instantiate()'
make test
make tutorials
```

The test driver accepts group names (`atlas`, `invariant_manifolds`, `tori_mesh`, `precision`, `readers`). All `1,357` assertions across all five groups, all `130` exported docstrings and doctests, `Aqua`, `ExplicitImports`, zero method ambiguities, and all six example scripts (`first.jl` and the five progressive tutorials run standalone and sequentially in one session) pass identically on both Julia 1.10.14 LTS and Julia 1.13.6.

## Multi-dimensional solution manifolds (`Atlas2D` and `AtlasKD`)

The [first example](docs/examples/first.jl) covers the deep-water pure-capillary wave sheet of [Crapper1957](@cite) with `Atlas2D`, producing `142` triangles, one closed boundary loop, Euler characteristic `1`, and maximum residual below `10⁻¹²`. The [first tutorial](docs/examples/tut_atlas_waves.jl) covers the unit two-sphere (`χ = 2`, area approaching `4π` from `12.50674` to `12.55137`, equator approaching `2π`), traces the Whitney folded cubic `w³ + p₁ w + p₂ = 0` with cusp within `10⁻⁷` of the origin and recovers all three roots `w ∈ {−1, 0, 1}` at `(p₁, p₂) = (−1, 0)`, proves why an inscribed square has zero exterior vertices whereas an enclosing square has four, separates two parallel sheets `z² − 10⁻⁶ = 0` by full-state lifting, verifies the Crapper invariant `c² λ = 5.7998634` along fixed steepness, compares two-mode and eight-mode resonant gravity–capillary Kawahara Wilton ripples of [Kawahara1972](@cite) and [Creedon2026](@cite) on both `σ = ±1` branches, verifies the exact seven-vertex, twelve-edge, seven-facet cut cube `[-1, 1]³ ∩ {x + y + z ⩽ 1}` of volume `20/3`, and covers the unit three-sphere `S³ ⊂ ℝ⁴` with `30,672` tetrahedra (`208` charts, intrinsic volume `19.2330` within `2.6%` of `2π²`). Non-dyadic sphere lifts, corrected orthogonal Procrustes alignment (correcting [Allgower2003](@cite), p. 236), and cut-cube volumes match machine precision across `Float32` (`2.38 × 10⁻⁷`), `Float64` (`1.11 × 10⁻¹⁶`), `Double64` (`6.93 × 10⁻³³`), and 256-bit `BigFloat` (`1.73 × 10⁻⁷⁷`).

## Global two-dimensional invariant manifolds

The [global manifolds tutorial](docs/examples/tut_global_manifolds.jl) contrasts equal elapsed time (`H = ln 2`, axes `1.0` and `2.0`), equal arclength (`L = 0.5`, diagonal radius `0.978871`), and intrinsic geodesic radius (`ρ = 1.0`) on `(x, 2y, −z)`, matches geodesic rings on the rotating paraboloid `z = r²` (`b = 10`) against the exact meridian integral `ρ(r) = r√(1 + 4r²)/2 + asinh(2r)/4` with radius and height errors below `4 × 10⁻⁵` and disk topology `(χ = 1, 1 loop)`, contrasts an inward-pointing Euclidean launch circle (`−6.0222`) against a strictly outgoing Lyapunov ellipse (`+0.1383`) preserved directly inside `grow_geodesic_manifold`, locates a quadratic grazing tangency with exact second derivative `8`, grows the Lorenz stable manifold of [Lorenz1963](@cite) and [Krauskopf2003](@cite) with axial and symmetry errors below `10⁻⁹` and `18` transverse section segments at `z = 0.075` (correcting the Lorenz forcing sign in the [ENGLAND2007](@cite) preprint), and distinguishes orientable cylindrical `(χ = 0, 2 loops)` from non-orientable Möbius `(χ = 0, 1 loop)` periodic-orbit manifolds.

## Fourier–Taylor parameterizations and connecting orbits

The [parameterization tutorial](docs/examples/tut_floquet_parameterization.jl) computes the degree-four equilibrium chart on `y = x²/(1 + x²)`, matching the exact supremum error `1/4352` on `|x| ⩽ 1/4`, and verifies the exact branchless rational contraction proof `Y = 73/294912`, `C = 1/3`, `q = 10907/72000`, `Y + r q − r = −488077/13824000000 < 0` at `r = 1/3000`, together with the corrected homological sign of [VandenBerg2016](@cite). It verifies complex-conjugate saddle-focus charts at the Lorenz equilibrium `p_+` (defect `1.42 × 10⁻¹⁴`, flow error `7.11 × 10⁻¹⁵`), tests our analytic counterexample to Lemma 2.10 of the [Castelli2015a](@cite) preprint showing smooth compatible periodic charts under exact `2:1` resonance (defect `6.07 × 10⁻¹⁴` at order eight) while rejecting forced obstructions, constructs double-cover Floquet normal forms on twisted cycles with parity leakage below `10⁻¹³`, and solves exact cycle-to-cycle and equilibrium-to-cycle transverse connecting orbits recovering exact flight time `H = 2 ln 3 ≈ 2.1972245773` and endpoint log-radii `−0.1012052142` (`I ⩾ 5/48`, independently checked to 78 decimal digits).

## Quasi-periodic invariant tori, Arnol'd tongues, stability, and meshes

The [invariant tori tutorial](docs/examples/tut_invariant_tori.jl) solves the coupled Stuart–Landau two-torus by odd-grid multi-segment collocation (`T = 2π`, `ρ = √2 − 1`, residual below `10⁻¹¹`), continues Neimark–Sacker torus birth branches matching `√s`, proves 100% Nyquist loss of the alternating mode on even grids, locates and continues both `1:7` Arnol'd resonance tongue fold boundaries on the delayed logistic map of [Kuznetsov2023a](@cite) (`r_low = 2.1763981144`, slope `−0.54735`; `r_up = 2.2006609293`, slope `+0.28411`, both independently certified to 60 decimal places by two exact integer interval proofs), and computes the crossing gravity-wave envelope torus of [Gramstad2011a](@cite) (`E = (4√2 − 5)/14`) and linear bichromatic standing-wave torus of [Baldi2018](@cite) (`ω₁/ω₂ = √5/4`) with unfolding norms below `10⁻¹¹`.

The [stability and mesh tutorial](docs/examples/tut_torus_stability_mesh.jl) verifies transfer spectra, Lyapunov exponents, and iterative bundle reduction of [Haro2006a](@cite) on reducible cocycles, tracks the monotonically shrinking analytic strip width of the golden-mean standard-map circle from `κ = 0.5` to `0.85`, demonstrates the non-reducible planar rotation cocycle of [Jorba2001](@cite) (all `34` discrete eigenvalues on the unit circle, zero Lyapunov exponents, yet `:nonreducible`), verifies second-order `O(n⁻²)` area and volume convergence of unsheared torus meshes toward `4π²` and `π²` alongside per-shell signed volumes and pinched-vertex link checks, detects three orientation conflicts from a single reversed triangle, and round-trips `1,024` vertices and `2,048` triangles losslessly across `WaterWaveBase`-compliant PLY, OBJ, and VTU v2.2 formats from [Schroeder2000](@cite).

## Documentation build and independent checks

Regenerate all CSV tables, numbers, vector figures, looping animations, the 106-page Typst manual, and all thirteen synchronized web pages and plain-text twins with:

```sh
make measure
make docs
make check
```
