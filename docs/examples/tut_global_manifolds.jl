# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
using LinearAlgebra: dot, norm

tg_plane(x, p) = [x[1], 2x[2], -x[3]]
tg_δ = 0.5
tg_c = equilibrium_launch_curve(tg_plane, zeros(3), nothing; radius=tg_δ)
tg_time = continue_orbit_manifold(tg_plane, tg_c, nothing;
    mode=:fixed_time, target=log(2), n_points=8)
tg_arc = continue_orbit_manifold(tg_plane, tg_c, nothing;
    mode=:fixed_arclength, target=tg_δ, n_points=8)
tg_alg = KrauskopfOsingaAlgorithm(max_radius=2tg_δ, n_initial=8,
    initial_step=0.25, max_step=0.25, delta_max=0.55)
tg_disk = grow_geodesic_manifold(tg_plane, tg_c, nothing, tg_alg)
tg_axes = [norm(tg_time.endpoints[:, j]) for j in (1, 3)]
tg_diag = norm(tg_arc.endpoints[:, 2])
@assert tg_time.converged && tg_arc.converged && tg_disk.status == :complete
@assert tg_axes ≈ [2tg_δ, 4tg_δ] && all(≈(log(2)), tg_time.flight_times)
@assert all(≈(tg_δ), tg_arc.arclengths) && tg_δ < tg_diag < 2tg_δ
@assert all(x -> norm(x) ≈ 2tg_δ, eachcol(last(tg_disk.rings).points))
println("Timed axes ", round.(tg_axes; digits=8), ", arc diagonal radius ",
        round(tg_diag; digits=6), ", intrinsic radius ", 2tg_δ)
##
# Each boundary vertex has two neighbours. Count connected boundary loops.
function tg_topology(surface)
    mesh = manifold_mesh(surface)
    counts = Dict{Tuple{Int,Int},Int}()
    for j in 1:n_cells(mesh)
        v = cell_vertices(mesh, j)
        @assert length(unique(v)) == 3
        for k in 1:3
            edge = minmax(v[k], v[mod1(k+1, 3)])
            counts[edge] = get(counts, edge, 0) + 1
        end
    end
    @assert all(n -> n in (1, 2), values(counts))
    adj = Dict{Int,Vector{Int}}()
    for ((a, b), n) in counts
        n == 1 || continue
        push!(get!(adj, a, Int[]), b)
        push!(get!(adj, b, Int[]), a)
    end
    @assert all(v -> length(v) == 2, values(adj))
    loops = 0
    while !isempty(adj)
        loops += 1
        stack = [first(keys(adj))]
        while !isempty(stack)
            append!(stack, pop!(adj, pop!(stack), Int[]))
        end
    end
    (n_vertices(mesh) - length(counts) + n_cells(mesh), loops)
end
tg_s = rotating_paraboloid_system(; b=10.0)
tg_seed = equilibrium_launch_curve(tg_s.f, tg_s.x0, tg_s.p; radius=0.02)
tg_steps = KrauskopfOsingaAlgorithm(max_radius=0.08, n_initial=16,
    initial_step=0.01, max_step=0.02, delta_max=0.04)
tg_bowl = grow_geodesic_manifold(tg_s.f, tg_seed, tg_s.p, tg_steps;
    jacobian=tg_s.jacobian)
tg_ρ(r) = r*sqrt(1+4r^2)/2 + asinh(2r)/4
tg_dr = maximum(abs(tg_ρ(norm(x[1:2])) - ring.radius)
    for ring in tg_bowl.rings for x in eachcol(ring.points))
tg_dz = maximum(abs(x[3] - sum(abs2, x[1:2]))
    for x in eachcol(last(tg_bowl.rings).points))
@assert tg_bowl.status == :complete && tg_topology(tg_bowl) == (1, 1)
@assert tg_dr < 1e-4 && tg_dz < 2e-4
println("Disk (χ, loops) ", tg_topology(tg_bowl),
        ", radius and height errors ", round.([tg_dr, tg_dz]; sigdigits=3))
##
tg_shear(x, p) = [x[1]+9x[2], 2x[2], -x[3]]
tg_launch(mode) = equilibrium_launch_curve(tg_shear, zeros(3), nothing;
    mode, radius=1)
function tg_min_rate(c)
    # The squared radius in the coordinates of this launch is one.
    minimum(2dot(c.basis \ c(t), c.basis \ tg_shear(c(t), nothing))
            for t in range(0, 2π; length=65))
end
tg_rates = tg_min_rate.([tg_launch(:circle), tg_launch(:lyapunov)])
@assert tg_rates[1] < 0 < tg_rates[2]
tg_radial(x, p) = x
tg_unit = equilibrium_launch_curve(tg_radial, zeros(2), nothing; radius=1)
tg_section(x) = x[2] + (x[1]-2)^2
tg_normal(x) = [2(x[1]-2), one(eltype(x))]
tg_hit = detect_grazing_tangency(tg_radial, tg_unit, nothing, tg_section,
    tg_normal; flight_guess=0.7)
@assert tg_hit.converged && tg_hit.quadratic && tg_hit.point ≈ [2, 0]
@assert abs(tg_hit.rate) < 1e-9 && tg_hit.second_derivative ≈ 8
println("Minimum rates ", round.(tg_rates; digits=4),
        ", grazing second derivative ",
        round(tg_hit.second_derivative; digits=6))
##
tg_l = lorenz_system()
tg_stable = equilibrium_launch_curve(tg_l.f, tg_l.x0, tg_l.p;
    radius=0.1, side=:stable, jacobian=tg_l.jacobian)
tg_control = KrauskopfOsingaAlgorithm(max_radius=0.2, n_initial=12,
    initial_step=0.03, delta_max=0.15)
tg_surface = grow_geodesic_manifold(tg_l.f, tg_stable, tg_l.p, tg_control;
    side=:stable, jacobian=tg_l.jacobian)
tg_axis = maximum(norm(x - [0, 0, sign*ring.radius])
    for ring in tg_surface.rings for sign in (-1, 1)
    for x in (ring.points[:, argmax(sign .* ring.points[3, :])],))
tg_sym = maximum(minimum(norm(x.*[-1,-1,1] - y) for y in eachcol(r.points))
    for r in tg_surface.rings for x in eachcol(r.points))
tg_cut = section_intersection(tg_surface, x -> x[3]-0.075;
    f=tg_l.f, p=tg_l.p)
@assert tg_surface.status == :complete && max(tg_axis, tg_sym) < 1e-9
@assert !isempty(tg_cut.segments) && maximum(tg_cut.rates) < 0
@assert maximum(abs, tg_cut.points[3, :] .- 0.075) < 1e-12
println("Axis and symmetry errors below 1e-9, transverse segments ",
        size(tg_cut.segments, 2))
##
function tg_band(orientable)
    s = twisted_cycle_system(; orientable)
    c = cycle_launch_curve(s.f, s.po, s.p; radius=0.05, n_modes=13)
    q = orientable ? 1 : 2
    @assert c.orientation == (orientable ? 1 : -1)
    @assert c.period ≈ q*s.period && c(0) ≈ c(c.period)
    @assert norm(c(s.period) - c.core(0) -
                 c.orientation*(c(0) - c.core(0))) < 1e-11
    alg = KrauskopfOsingaAlgorithm(max_radius=0.06, n_initial=32,
        initial_step=0.01, delta_max=0.21, min_step=0.001)
    surface = grow_geodesic_manifold(s.f, c, s.p, alg)
    @assert surface.status == :complete && last(surface.rings).radius ≈ 0.06
    @assert surface.kind == (orientable ? :cylinder : :mobius)
    tg_topology(surface)
end
tg_cylinder, tg_mobius = tg_band(true), tg_band(false)
@assert tg_cylinder == (0, 2) && tg_mobius == (0, 1)
println("Cylinder (χ, loops) ", tg_cylinder, ", Möbius band ", tg_mobius)
