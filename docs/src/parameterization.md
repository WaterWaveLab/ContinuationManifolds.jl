<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Local manifold charts and connecting orbits

Build a local invariant surface near an equilibrium or a periodic orbit, check its accuracy and use its boundary to find a trajectory joining two invariant sets.

The [Floquet tutorial](tutorial-floquet-parameterization.md) works through a rigorous graph bound, a compatible resonance, a double cover and two transverse connections. See [parameterization](@manual) for the proofs. The [global surface methods](invariant-manifolds.md) extend a launch by following orbits across the state space.

## Read the Taylor coefficients

The parameterization method of [Cabre2003](@cite) and [Cabre2005](@cite) couples a chart ``W`` to a reduced field ``h``. For flows the equation is ``DW(\sigma)h(\sigma)=f(W(\sigma),p)``. Each column of `indices` holds a multi-index. Coefficients are ordinary powers without factorial weights. Use `index_of` to locate a power and `partners` to find the ordered pairs contributing to its product coefficient, as in [Reinhardt2019](@cite).

```@docs
AbstractManifoldChart
MultiIndexTable
index_of
```

## Parameterize an equilibrium

Supply a hyperbolic zero, an autonomous field `f(x,p)` that supports truncated series arithmetic and the desired `side`. For diagonal internal dynamics the unknown coefficient solves

```math
(\nu_{\alpha} I-A)w_{\alpha}=b_{\alpha},  \nu_{\alpha}=\sum_j\alpha_j\lambda_j .
```

The matrix ``A`` is the full Jacobian and the forcing uses lower degrees. See [rem-vandenberg-sign](@manual) for the sign test against [VandenBerg2016](@cite). The field `internal_poly` contains the reduced dynamics, including terms absorbed at internal resonances. Inspect `resonances` for the affected powers and coefficients. The option `auto_rescale=false` preserves prescribed fibre units when comparing different orders.

```@docs
EquilibriumManifoldChart
parameterize_equilibrium_manifold
```

## Choose the period of the frame

Pass a periodic orbit or a harmonic balance solution from `WaveOrbits`. Use an odd `n_modes` of at least five. The frame of [Castelli2015a](@cite) solves ``\omega Q'=A Q-Q R``. A negative real multiplier requires two turns for a real returning vector. The field `period` gives the physical period of the orbit, `cover` the number of turns and `omega` the angular speed on that cover. Inspect `frame_residual`, `seam_residual` and `inverse_residual` as the resolution increases.

```@docs
FloquetNormalForm
floquet_normal_form
```

## Resolve periodic coefficients and resonances

Select distinct indices of the full Floquet frame on the requested side, keeping conjugate directions together. The default takes all transverse directions on that side. The array `coefficients` is ordered by state, frequency and multi-index. The signs in `parity_signs` encode the action of one physical turn. A small `parity_leakage` measures suppression of forbidden modes.

At a zero divisor the projected forcing decides solvability. A compatible mode receives zero free coefficient. An incompatible mode raises an error identifying the obstruction. See [prop-castelli-counterexample](@manual) for an exact resonant chart. A near collision deserves a second computation with more modes and higher precision.

```@docs
PeriodicManifoldChart
parameterize_periodic_manifold
```

## Evaluate and test a chart

Use `evaluate_chart(c,σ)` at an equilibrium or `evaluate_chart(c,θ,σ)` on a cycle. A real coordinate pair represents a complex coordinate and its conjugate. The first column of a periodic tangent matrix differentiates with respect to the cover angle in radians. Physical angular speed converts that column into a time contribution.

The field `total` sums the orbit, frame, interior and two omitted contributions in a weighted coefficient norm. The parameter `radius` sets the fibre radii and `eta` sets the angular strip width. The flag `complete` records full polynomial support. Nonpolynomial tails need additional estimates. The separate `flow_error` includes numerical integration error.

For an equilibrium with diagonal reduced dynamics, use `domain` for the parameter radii and `radius` for a correction ball. Supply `df_bound` for the nonlinear derivative on that entire ball. Inspect `exact` and `verified` together. A rigorous conclusion requires an independently proved derivative bound, exact data and control of the full tail. Use a branchless polynomial with integer or rational coefficients and exact arithmetic throughout. A detected state-dependent test or floating-point coefficient prevents verification. See [thm-chart-contraction](@manual) and [prop-graph-bound](@manual).

```@docs
evaluate_chart
chart_tangent
invariance_defect
verify_chart_contraction
```

## Match two chart boundaries

Use an outgoing unstable chart and an incoming stable chart of equal precision. A signed scalar fixes the branch on a line. In higher dimensions give a sphere radius or a function of the shell angles. Each cycle adds a phase in radians before the fibre angles. Use an empty coordinate vector for an equilibrium with a one-dimensional fibre.

[The left panel shows the graph error and the periodic invariance defect as the chart order increases. The dotted line marks the exact contraction bound of 1/3000 for the fourth-order graph. The right panel follows the height and log radius of a heteroclinic orbit between two cycles. Its height crosses from the outgoing chart to the incoming chart in time 2 ln 3. Shading marks the chart height ranges from 0 to 1/4 and from 3/4 to 1.](@drawing:param_charts_connect)

The boundary value problem follows [Castelli2015a](@cite) with the conventions in [rem-castelli-labels](@manual). Provide a positive `flight_guess` and, for a specific excursion, a `profile_guess` on normalized time. Check `converged`, `flight_time`, `mismatch` and `metadata[:gap]`. A positive `min_singular_value` tests a square matching derivative in the supplied units. A dimension deficit leaves gap coordinates and reports zero for this singular value. Excess free coordinates require additional constraints.

```@docs
ManifoldConnectionProblem
ManifoldConnection
solve_manifold_connection
```

## Choose a benchmark

The field of [Lorenz1963](@cite) supplies a stable surface at the origin and conjugate unstable directions at the positive equilibrium. The curved graph gives an exact supremum error. The rotating paraboloid and twisted cycle test the intrinsic distance and seam geometry of [Krauskopf2003](@cite). The resonant cycle separates singularity from incompatibility. The last two systems test the matching problem against the exact flight times and section gaps in [prop-cycle-gap](@manual) and [prop-equilibrium-gap](@manual).

```@docs
lorenz_system
curved_graph_system
rotating_paraboloid_system
twisted_cycle_system
resonant_counterexample_system
cycle_heteroclinic_system
eq_to_cycle_system
```
