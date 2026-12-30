# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run from the package root:
# julia --startup-file=no -O0 --project=test docs/measure_tutorials.jl

using LinearAlgebra: norm
using ContinuationManifolds
using WaveContinuation: PALC
using WaveOrbits: CollocationDiscretization, OrbitSegment, PeriodicOrbit,
                  evaluate_orbit, mesh_base_grid

if !isdefined(@__MODULE__, :measure_csv)
    const MEASURE_CREDIT = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
    function measure_csv(key, header, rows)
        data = collect(rows)
        width = length(split(header, ','))
        @assert !isempty(data) "Empty CSV for $key"
        @assert all(row -> length(row) == width &&
            all(v -> v isa AbstractString ? !isempty(v) : isfinite(v), row), data) key
        mkpath(joinpath(@__DIR__, "data"))
        open(joinpath(@__DIR__, "data", key * ".csv"), "w") do io
            println(io, MEASURE_CREDIT)
            println(io, header)
            for row in data
                println(io, join(measure_cell.(row), ','))
            end
        end
        println(key, "  ", length(data), " rows")
    end
    measure_cell(x::Integer) = string(x)
    measure_cell(x::AbstractFloat) = string(Float64(x))
    measure_cell(s::AbstractString) = occursin(r"[,\n\r\"]", s) ?
        "\"" * replace(s, "\"" => "\"\"") * "\"" : s
end

function measure_tut_atlas_frames()
    # Growing Atlas2D on the Crapper deep-water capillary wave sheet (domain box)
    cap = crapper_sheet_problem()
    full_a = continue_manifold(cap.problem, cap.x0, cap.p0, Atlas2D(radius = 0.22))
    @assert full_a.status == :domain_boundary
    total_charts = length(full_a.charts)
    counts = unique(round.(Int, range(1, total_charts; length = min(24, total_charts))))
    rows = Tuple{Int,Int,Float64,Int,Float64,Float64,Int}[]
    for (fi, nc) in enumerate(counts)
        sub = continue_manifold(cap.problem, cap.x0, cap.p0,
            Atlas2D(radius = 0.22, max_charts = nc))
        area_est = sum(polytope_volume_2d(cell) for cell in sub.cells)
        for (ci, (ch, cell)) in enumerate(zip(sub.charts, sub.cells))
            is_new = Int(ci == length(sub.charts))
            for v in cell.vertices
                pt = ch.center .+ ch.tangent * v
                push!(rows, (fi, length(sub.charts), area_est, ci, pt[4], pt[1], is_new))
            end
        end
    end
    measure_csv("tut_atlas_anim_frames",
        "frame,n_charts,area_est,chart_id,lambda,c,is_newest", rows)
end

function polytope_volume_2d(cell)
    vs = cell.vertices
    n = length(vs)
    n < 3 && return 0.0
    s = 0.0
    for i in 1:n
        a = vs[i]
        b = vs[i == n ? 1 : i + 1]
        s += a[1] * b[2] - a[2] * b[1]
    end
    abs(s) / 2
end

function measure_tut_global_frames()
    # 1. Rotating paraboloid geodesic rings (static figure, linked CSV, and animation)
    s = rotating_paraboloid_system(; b = 10.0)
    seed = equilibrium_launch_curve(s.f, s.x0, s.p; radius = 0.02)
    alg = KrauskopfOsingaAlgorithm(max_radius = 0.16, n_initial = 20,
        initial_step = 0.01, max_step = 0.01, delta_max = 0.04)
    bowl = grow_geodesic_manifold(s.f, seed, s.p, alg; jacobian = s.jacobian)
    @assert bowl.status == :complete && length(bowl.rings) >= 12
    rho_exact(r) = r * sqrt(1 + 4r^2) / 2 + asinh(2r) / 4

    csv_rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64,Float64,Float64}[]
    anim_rows = Tuple{Int,Int,Float64,Int,Int,Float64,Float64,Float64}[]
    for (ri, ring) in enumerate(bowl.rings)
        pts = ring.points
        r_vals = [hypot(pts[1, j], pts[2, j]) for j in axes(pts, 2)]
        z_vals = [pts[3, j] for j in axes(pts, 2)]
        r_mean = sum(r_vals) / length(r_vals)
        z_mean = sum(z_vals) / length(z_vals)
        dr = maximum(abs(rho_exact(rv) - ring.radius) for rv in r_vals)
        dz = maximum(abs(zv - rv^2) for (rv, zv) in zip(r_vals, z_vals))
        push!(csv_rows, (ri, ring.radius, rho_exact(r_mean), r_mean, z_mean, r_mean^2, dr, dz))
        n_total = sum(size(bowl.rings[k].points, 2) for k in 1:ri)
        for k in 1:ri
            rk = bowl.rings[k].points
            for j in axes(rk, 2)
                push!(anim_rows, (ri, ri, ring.radius, n_total, k, rk[1, j], rk[2, j], rk[3, j]))
            end
            push!(anim_rows, (ri, ri, ring.radius, n_total, k, rk[1, 1], rk[2, 1], rk[3, 1]))
        end
    end
    measure_csv("tut_global_paraboloid",
        "ring,rho_num,rho_exact,r_xy,z_num,z_exact,radius_err,height_err", csv_rows)
    measure_csv("tut_global_anim_frames",
        "frame,ring_count,rho,n_pts,ring_id,x,y,z", anim_rows)

    # 2. Lorenz stable manifold rings + Poincare section z = 0.075
    l = lorenz_system()
    st = equilibrium_launch_curve(l.f, l.x0, l.p;
        radius = 0.08, side = :stable, jacobian = l.jacobian)
    lalg = KrauskopfOsingaAlgorithm(max_radius = 0.24, n_initial = 20,
        initial_step = 0.02, max_step = 0.025, delta_max = 0.10)
    surf = grow_geodesic_manifold(l.f, st, l.p, lalg; side = :stable, jacobian = l.jacobian)
    @assert surf.status == :complete
    l_rows = Tuple{Int,Float64,Float64,Float64}[]
    for (ri, ring) in enumerate(surf.rings)
        pts = ring.points
        for j in axes(pts, 2)
            push!(l_rows, (ri, pts[1, j], pts[2, j], pts[3, j]))
        end
        push!(l_rows, (ri, pts[1, 1], pts[2, 1], pts[3, 1]))
    end
    measure_csv("tut_global_lorenz", "ring,x,y,z", l_rows)

    cut = section_intersection(surf, x -> x[3] - 0.075; f = l.f, p = l.p)
    sec_rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64,Float64}[]
    for j in axes(cut.segments, 2)
        p1 = cut.points[:, cut.segments[1, j]]
        p2 = cut.points[:, cut.segments[2, j]]
        push!(sec_rows, (j, p1[1], p1[2], p1[3], p2[1], p2[2], p2[3]))
    end
    measure_csv("tut_global_lorenz_sec", "seg,x1,y1,z1,x2,y2,z2", sec_rows)
end

function measure_tut_param_frames()
    # Cycle-to-cycle heteroclinic animation frames showing outgoing/incoming shells
    pair = cycle_heteroclinic_system()
    nf_out = floquet_normal_form(pair.f, pair.hbm_out, pair.p; n_modes = 25)
    nf_in = floquet_normal_form(pair.f, pair.hbm_in, pair.p; n_modes = 25)
    su = inv(real(nf_out.V[3, argmax(real.(nf_out.exponents))]))
    ss = -inv(real(nf_in.V[3, argmin(real.(nf_in.exponents))]))
    cu = parameterize_periodic_manifold(pair.f, nf_out, pair.p;
        order = 26, scales = su, auto_rescale = false)
    cs = parameterize_periodic_manifold(pair.f, nf_in, pair.p;
        order = 26, side = :stable, scales = ss, auto_rescale = false)
    conn = solve_manifold_connection(pair.f, cu, cs, pair.p;
        shell_out = 1 / 3, shell_in = 1 / 3, xi_guess = -log(3) / 2 + 0.01,
        zeta_guess = log(3) / 2, flight_guess = 2.18,
        discretization = CollocationDiscretization(20, 5))
    @assert conn.converged

    # Record outgoing and incoming local chart profiles in (r, z) for s in [0, 1/3]
    shell_rows = Tuple{String,Float64,Float64,Float64}[]
    for s in range(0.0, 1 / 3; length = 41)
        pu = evaluate_chart(cu, conn.phase_out, s)
        ps = evaluate_chart(cs, conn.phase_in, s)
        push!(shell_rows, ("outgoing", s, hypot(pu[1], pu[2]), pu[3]))
        push!(shell_rows, ("incoming", s, hypot(ps[1], ps[2]), ps[3]))
    end
    measure_csv("tut_param_shells", "kind,s,r,z", shell_rows)

    taus = range(0.0, 1.0; length = 25)
    anim_rows = map(enumerate(taus)) do (fi, tau)
        x = evaluate_orbit(conn.segment, tau)
        t = (tau - 0.5) * conn.flight_time
        r = hypot(x[1], x[2])
        (fi, tau, t, r, log(r), x[3])
    end
    measure_csv("tut_param_anim_frames", "frame,tau,t,r,log_r,z", anim_rows)
end

function measure_tut_tori_frames()
    # 1. Crossing MNLS and bichromatic standing-wave torus Fourier mode spectra
    cross = crossing_mnls_torus()
    E = (4sqrt(2) - 5) / 14
    w_cross = (1 / 25)^2 .* [1 + 4E, 4 + E]
    u_cross = solve_flow_torus(cross.problem, 1.001 * cross.guess, 0.0; omega = 1.001 * w_cross)
    @assert u_cross.converged

    bich = bichromatic_gravity_wave_torus()
    w_bich = sqrt.([1 / 2, 8 / 5])
    u_bich = solve_flow_torus(bich.problem, 1.001 * bich.guess, 0.0; omega = 1.001 * w_bich)
    @assert u_bich.converged

    wave_rows = Tuple{String,Int,Float64,Float64}[]
    for (label, sol) in (("crossing_mnls", u_cross), ("bichromatic", u_bich))
        n1, n2 = size(sol.modes, 2), size(sol.modes, 3)
        h1, h2 = (n1 - 1) ÷ 2, (n2 - 1) ÷ 2
        idx = 0
        for k1 in 0:h1, k2 in 0:h2
            amp = norm(sol.modes[:, k1 + 1, k2 + 1])
            freq = k1 * sol.frequencies[1] + k2 * sol.frequencies[2]
            idx += 1
            push!(wave_rows, (label, idx, freq, max(amp, 1e-17)))
        end
    end
    measure_csv("tut_tori_waves_modes", "wave,mode_idx,freq,amp", wave_rows)

    # 2. Neimark-Sacker torus birth animation frames (20 steps in s)
    disc = CollocationDiscretization(6, 5)
    rate = sqrt(2) - 1
    function ns_field(x, s)
        a = s - x[1]^2 - x[2]^2
        b = 1 - x[3]^2 - x[4]^2
        [a * x[1] - rate * x[2], rate * x[1] + a * x[2],
         b * x[3] - x[4], x[3] + b * x[4]]
    end
    grid = mesh_base_grid(disc.mesh)
    u0 = hcat([[0.0, 0.0, cospi(2t), sinpi(2t)] for t in grid]...)
    parent = PeriodicOrbit(OrbitSegment(disc.mesh, u0, 2pi, 0.0))
    seed = neimark_sacker_torus_seed(ns_field, parent, 0.004; n_angles = 9, amplitude = sqrt(0.004))
    prob = TorusCollocationProblem(ns_field, 4; n_angles = 9, discretization = disc)
    st0 = solve_torus_collocation(prob, seed.segments_guess, 0.004; rotation = seed.rotation)
    path = continue_torus_collocation(prob, st0, PALC(step = 0.0025, max_steps = 19))
    @assert all(u -> u.converged, path)
    ns_rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64,Float64}[]
    for (fi, sol) in enumerate(path)
        r_num = norm(first(sol.segments).values[1:2, 1])
        r_ex = sqrt(sol.parameter)
        # Sample invariant circle at tau = 0 across 65 angles using exact Fourier interpolation
        # plus the 9 discrete collocation segments!
        n_seg = length(sol.segments)
        pts = hcat([seg.values[1:2, 1] for seg in sol.segments]...)
        for j in 1:n_seg
            th = 2pi * (j - 1) / n_seg
            push!(ns_rows, (fi, sol.parameter, r_num, r_ex, th, pts[1, j], pts[2, j]))
        end
        push!(ns_rows, (fi, sol.parameter, r_num, r_ex, 2pi, pts[1, 1], pts[2, 1]))
    end
    measure_csv("tut_tori_anim_frames",
        "frame,s,r_num,r_exact,angle,x1,x2", ns_rows)
end

function measure_tut_stability_frames()
    # Golden-mean standard-map invariant circle deforming from kappa = 0.45 to 0.85
    # (the regime where the fitted analytic strip width delta decreases strictly monotonically).
    sm = standard_map(n_angles = 81)
    s0 = solve_map_torus(sm.problem, sm.guess, 0.2; rotation = sm.rotation)
    warm = continue_map_torus(sm.problem, s0, [0.35, 0.45])
    kicks = collect(0.47:0.02:0.85)
    path = continue_map_torus(sm.problem, last(warm), kicks)
    @assert all(u -> u.converged, path)
    rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64}[]
    N = size(first(path).values, 2)
    for (fi, sol) in enumerate(path)
        d = torus_spectral_diagnostics(sol)
        @assert isfinite(d.delta) && d.delta > 0
        for j in 1:N
            th = (j - 1) / N
            push!(rows, (fi, sol.parameter, d.delta, d.sobolev_tail, th, sol.values[2, j]))
        end
        push!(rows, (fi, sol.parameter, d.delta, d.sobolev_tail, 1.0, sol.values[2, 1]))
    end
    measure_csv("tut_stability_anim_frames",
        "frame,kappa,delta,sobolev_tail,theta,y_val", rows)
end

measure_tut_atlas_frames()
measure_tut_global_frames()
measure_tut_param_frames()
measure_tut_tori_frames()
measure_tut_stability_frames()
