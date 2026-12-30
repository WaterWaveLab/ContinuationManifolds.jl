# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run from the package root:
# julia --startup-file=no -O0 --project=test docs/measure.jl

using Printf: @sprintf
using LinearAlgebra: I, det, norm, transpose
using DoubleFloats: Double64
using ContinuationManifolds
using WaveContinuation: PALC
using WaveOrbits: CollocationDiscretization, OrbitSegment, PeriodicOrbit,
                  evaluate_orbit, mesh_base_grid

const MEASURE_CREDIT = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
const MEASURE_NUMBERS = Dict{String,NamedTuple}()
const MEASURE_TYPES = (("Float32", Float32), ("Float64", Float64),
                       ("Double64", Double64), ("BigFloat", BigFloat))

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

measure_sci(x) = iszero(x) ? "0" : @sprintf("%.3e", Float64(x))
measure_number(key, value, digits = 0) = MEASURE_NUMBERS[key] = (; value, digits)
function measure_table(key, header, digits, rows)
    @assert length(header) == length(digits) && all(r -> length(r) == length(header), rows)
    MEASURE_NUMBERS[key] = (; header, digits, rows)
end

function measure_json(s::AbstractString)
    @assert !any(iscntrl, s)
    "\"" * replace(s, "\\" => "\\\\", "\"" => "\\\"") * "\""
end
function measure_json(x::Real)
    @assert isfinite(x)
    string(x)
end
measure_json(xs::Union{Tuple,AbstractVector}) = "[" * join(measure_json.(xs), ", ") * "]"
function measure_json(item::NamedTuple)
    props = (measure_json(string(k)) * ": " * measure_json(v) for (k, v) in pairs(item))
    "{" * join(props, ", ") * "}"
end

function measure_write_numbers()
    open(joinpath(@__DIR__, "numbers.json"), "w") do io
        println(io, "{")
        names = sort!(collect(keys(MEASURE_NUMBERS)))
        for (j, name) in enumerate(names)
            item = MEASURE_NUMBERS[name]
            print(io, "  ", measure_json(name), ": ")
            if hasproperty(item, :rows)
                println(io, "{\n    \"header\": ", measure_json(item.header), ",")
                println(io, "    \"digits\": ", measure_json(item.digits), ",")
                println(io, "    \"rows\": [\n      ", join(measure_json.(item.rows), ",\n      "))
                print(io, "    ]\n  }")
            else
                print(io, measure_json(item))
            end
            println(io, j == length(names) ? "" : ",")
        end
        println(io, "}")
    end
    println("numbers.json  ", length(MEASURE_NUMBERS), " entries")
end

function measure_precision_row(name, ::Type{T}) where {T}
    sp = sphere_manifold_problem(2; T = T)
    u0 = T[1, 2, 3] ./ sqrt(T(14))
    Q = compute_tangent_frame(sp.problem, u0)
    step_s = T[T(1) / T(5), T(1) / T(7)]
    lifted = chart_lift(sp.problem, u0, Q, step_s)
    @assert lifted.converged
    res_err = lifted.residual_norm
    lift_err = abs(norm(lifted.u) - one(T))
    # Rotate frame by pi/4 and transport back onto u0 with corrected Procrustes alignment.
    c45 = cos(T(pi) / T(4))
    s45 = sin(T(pi) / T(4))
    R = T[c45 -s45; s45 c45]
    Q_rot = Q * R
    Q_back = transport_tangent_frame(sp.problem, u0, Q_rot)
    orth_err = maximum(abs, transpose(Q_back) * Q_rot - Matrix{T}(I, 2, 2))
    # Cut [-1, 1]^3 by x + 2y + 3z <= 1/2 (exact volume 8 - (11/2)^3 / (6*1*2*3) ... wait:
    # keep the classic cut x + y + z <= 1 on radius 4/5 (half-width 1) whose exact volume is 20/3,
    # scaled by non-dyadic radius 7/10 (half-width 7/8 -> cube vol (7/4)^3, cut corner leg 7/4 - 1?):
    # Better: cut [-1, 1]^3 by x + y + z <= 1/3 -> corner leg 8/3? No, keep x+y+z <= 1 with
    # radius = 4/5 (exact volume 20/3, non-dyadic in binary floating point!).
    cube = init_enclosing_cube(3, T(4) / T(5))
    cut = clip_polytope(cube, ones(T, 3), one(T), 7)
    vol_err = abs(polytope_volume(cut) - T(20) / T(3))
    @assert max(res_err, lift_err, orth_err, vol_err) < 500 * eps(T)
    (name, res_err, lift_err, orth_err, vol_err)
end

function measure_atlas_and_waves()
    # 1. Whitney folded cubic atlas + fold curve (used in hero & atlas_waves_folds)
    cubic = folded_cubic_problem()
    sheet = continue_manifold(cubic.problem, cubic.x0, cubic.p0, Atlas2D(radius = 0.22))
    @assert sheet.status == :domain_boundary
    chart_rows = Tuple{Int,Float64,Float64,Float64}[]
    for (ci, (ch, cell)) in enumerate(zip(sheet.charts, sheet.cells))
        for v in cell.vertices
            pt = ch.center .+ ch.tangent * v
            push!(chart_rows, (ci, pt[2], pt[3], pt[1]))
        end
    end
    measure_csv("hero_cubic_charts", "chart_id,p1,p2,w", chart_rows)

    folds = extract_fold_curves(sheet)
    fcurve = only(folds.curves)
    @assert norm(only(folds.cusps)) < 1e-7
    measure_csv("hero_cubic_fold", "p1,p2,w",
        ((u[2], u[3], u[1]) for u in fcurve))

    # 2. Sphere and ring torus closure + convergence
    sp = sphere_manifold_problem(2)
    tor = torus_manifold_problem(major_radius = 2.0, minor_radius = 0.5)
    st_rows = Tuple{String,Float64,Int,Float64,Int}[]
    for r in (0.45, 0.30, 0.20, 0.14)
        a_s = continue_manifold(sp.problem, sp.x0, sp.p0, Atlas2D(radius = r, max_charts = 1500))
        m_s = atlas_mesh(a_s)
        @assert a_s.status == :exhausted && euler_characteristic(m_s) == 2
        push!(st_rows, ("sphere", r, length(a_s.charts), abs(mesh_area(m_s) - 4pi) / (4pi), 2))
    end
    for r in (0.40, 0.30, 0.22, 0.16)
        a_t = continue_manifold(tor.problem, tor.x0, tor.p0, Atlas2D(radius = r, max_charts = 2000))
        m_t = atlas_mesh(a_t)
        exact_area = 4pi^2 * 2.0 * 0.5
        @assert a_t.status == :exhausted && euler_characteristic(m_t) == 0
        push!(st_rows, ("torus", r, length(a_t.charts), abs(mesh_area(m_t) - exact_area) / exact_area, 0))
    end
    measure_csv("atlas_sphere_torus_conv", "surface,radius,n_charts,area_err,euler_chi", st_rows)

    a_s2 = continue_manifold(sp.problem, sp.x0, sp.p0, Atlas2D(radius = 0.25))
    eq_line = only(extract_levelset(a_s2, last, 0.0).polylines)
    measure_csv("atlas_sphere_equator", "x,y,z", ((u[1], u[2], u[3]) for u in eq_line))

    a_t2 = continue_manifold(tor.problem, tor.x0, tor.p0, Atlas2D(radius = 0.28, max_charts = 1200))
    measure_csv("atlas_torus_centers", "x,y,z",
        ((ch.center[1], ch.center[2], ch.center[3]) for ch in a_t2.charts))

    # 3. Crapper capillary wave sheet & exact free-surface profiles
    cap = crapper_sheet_problem()
    cap_a = continue_manifold(cap.problem, cap.x0, cap.p0, Atlas2D())
    ratio(u) = u[2] / u[4]
    h0 = ratio([cap.x0; cap.p0])
    cap_lvl = only(extract_levelset(cap_a, ratio, h0).polylines)
    measure_csv("atlas_waves_crapper_sheet", "lambda,c,h,c2lam",
        ((u[4], u[1], u[2], u[1]^2 * u[4]) for u in cap_lvl))
    measure_number("crapperInvariant", 2pi * (1 - 0.2^2) / (1 + 0.2^2), 7)

    prof_rows = Tuple{Float64,Float64,Float64}[]
    for A in (0.10, 0.25, 0.42)
        for xi in range(-0.5, 0.5; length = 161)
            pt = crapper_profile(A, 1.0, xi)
            push!(prof_rows, (A, pt.x, pt.y))
        end
    end
    measure_csv("atlas_waves_crapper", "A,x,y", prof_rows)

    # 4. Resonant Kawahara Wilton-ripple branches (2-mode seed vs 8-mode Fourier)
    kaw_rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64}[]
    for sigma in (-1, 1)
        for amp in (0.002, 0.004, 0.006, 0.008, 0.010, 0.012, 0.015, 0.018, 0.020)
            b = sigma * amp / sqrt(2)
            two = kawahara_two_mode_seed(amp, b)
            eight = kawahara_wilton_problem(8; amplitude = amp, sign = sigma)
            push!(kaw_rows, (sigma, eight.p0, two.c, eight.x0[end], eight.x0[2], eight.x0[3]))
        end
    end
    measure_csv("atlas_waves_kawahara", "branch,beta,c_two,c_eight,amp1,amp2", kaw_rows)
    measure_csv("tut_atlas_kawahara", "branch,beta,c_two,c_eight,amp1,amp2", kaw_rows)

    # 5. Cut cube (exact volume 20/3) and 3-sphere S^3 in R^4
    cube = init_enclosing_cube(3, 0.8)
    cut = clip_polytope(cube, ones(3), 1.0, 7)
    @assert length(cut.vertices) == 7 && length(cut.edges) == 12
    @assert polytope_volume(cut) ≈ 20 / 3
    cube_rows = Tuple{Int,Float64,Float64,Float64,Float64,Float64,Float64,Int}[]
    for (ei, (i, j)) in enumerate(cut.edges)
        v1, v2 = cut.vertices[i], cut.vertices[j]
        on_cut = Int((7 in cut.incidences[i]) && (7 in cut.incidences[j]))
        push!(cube_rows, (ei, v1[1], v1[2], v1[3], v2[1], v2[2], v2[3], on_cut))
    end
    measure_csv("atlaskd_cut_cube", "edge_id,x1,y1,z1,x2,y2,z2,on_cut", cube_rows)

    sp3 = sphere_manifold_problem(3)
    s3_rows = Tuple{Float64,Int,Int,Float64,Float64}[]
    function tet_vol(m, j)
        v = m.metadata[:full_points][:, cell_vertices(m, j)]
        E = v[:, 2:4] .- v[:, 1]
        sqrt(det(transpose(E) * E)) / 6
    end
    for r in (0.42, 0.40, 0.36, 0.32)
        a3 = continue_manifold(sp3.problem, sp3.x0, sp3.p0,
            AtlasKD(3; radius = r, adapt_radius = false, max_charts = 1200))
        m3 = atlas_mesh(a3)
        @assert a3.status == :exhausted && isempty(m3.metadata[:boundary_facets])
        vol = sum(j -> tet_vol(m3, j), 1:n_cells(m3))
        push!(s3_rows, (r, length(a3.charts), n_cells(m3), vol, abs(vol - 2pi^2) / (2pi^2)))
    end
    measure_csv("atlaskd_s3_conv", "radius,n_charts,n_tets,volume,rel_err", s3_rows)

    # 6. Four-precision table (used by atlaskd.md & atlaskd.typ)
    prec_rows = [measure_precision_row(name, T) for (name, T) in MEASURE_TYPES]
    measure_table("atlasPrecision",
        ["Precision", "Residual", "Lift error", "Procrustes orth.", "Cut-cube vol. err."],
        zeros(Int, 5),
        [(r[1], measure_sci.(r[2:5])...) for r in prec_rows])
    measure_csv("atlaskd_precision", "precision,res,lift_err,orth_err,vol_err", prec_rows)
end

function measure_invariant_and_param()
    # 1. Equal-time vs equal-arclength vs intrinsic geodesic fronts on (x, 2y, -z)
    plane(x, p) = [x[1], 2x[2], -x[3]]
    delta = 0.5
    c0 = equilibrium_launch_curve(plane, zeros(3), nothing; radius = delta)
    ft = continue_orbit_manifold(plane, c0, nothing;
        mode = :fixed_time, target = log(2), n_points = 48)
    fa = continue_orbit_manifold(plane, c0, nothing;
        mode = :fixed_arclength, target = delta, n_points = 48)
    alg = KrauskopfOsingaAlgorithm(max_radius = 2delta, n_initial = 32,
        initial_step = 0.125, max_step = 0.125, delta_max = 0.35)
    gd = grow_geodesic_manifold(plane, c0, nothing, alg)
    @assert ft.converged && fa.converged && gd.status == :complete
    front_rows = Tuple{String,Float64,Float64}[]
    for j in axes(ft.endpoints, 2)
        push!(front_rows, ("fixed_time", ft.endpoints[1, j], ft.endpoints[2, j]))
    end
    push!(front_rows, ("fixed_time", ft.endpoints[1, 1], ft.endpoints[2, 1]))
    for j in axes(fa.endpoints, 2)
        push!(front_rows, ("fixed_arclength", fa.endpoints[1, j], fa.endpoints[2, j]))
    end
    push!(front_rows, ("fixed_arclength", fa.endpoints[1, 1], fa.endpoints[2, 1]))
    ring_end = last(gd.rings).points
    for j in axes(ring_end, 2)
        push!(front_rows, ("geodesic", ring_end[1, j], ring_end[2, j]))
    end
    push!(front_rows, ("geodesic", ring_end[1, 1], ring_end[2, 1]))
    for th in range(0, 2pi; length = 65)
        pt = c0(th)
        push!(front_rows, ("launch", pt[1], pt[2]))
    end
    measure_csv("invman_fronts", "kind,x,y", front_rows)

    # 2. Nonnormal shear: Euclidean circle vs Lyapunov outgoing ellipse
    shear(x, p) = [x[1] + 9x[2], 2x[2], -x[3]]
    lc = equilibrium_launch_curve(shear, zeros(3), nothing; mode = :circle, radius = 1.0)
    ll = equilibrium_launch_curve(shear, zeros(3), nothing; mode = :lyapunov, radius = 1.0)
    rate(c, th) = 2 * sum((c.basis \ c(th)) .* (c.basis \ shear(c(th), nothing)))
    launch_rows = map(range(0, 2pi; length = 129)) do th
        pc, pl = lc(th), ll(th)
        (th, pc[1], pc[2], rate(lc, th), pl[1], pl[2], rate(ll, th))
    end
    measure_csv("invman_launch_rates",
        "theta,circle_x,circle_y,circle_rate,lyap_x,lyap_y,lyap_rate", launch_rows)

    # 3. Chart invariance defect vs order (curved graph & Castelli counterexample)
    g = curved_graph_system()
    rc = resonant_counterexample_system()
    nf = floquet_normal_form(rc.f, rc.hbm, rc.p; n_modes = 13)
    def_rows = Tuple{Int,Float64,Float64,Float64,Float64}[]
    for ord in (2, 4, 6, 8, 10, 12)
        cg = parameterize_equilibrium_manifold(g.f, g.x0, g.p; order = ord, auto_rescale = false)
        sup_err = maximum(abs(g.graph(x) - evaluate_chart(cg, x)[2]) for x in range(-0.25, 0.25; length = 101))
        dg = invariance_defect(cg, g.f, g.p; radius = 0.25, n_test = 17).total
        cp = parameterize_periodic_manifold(rc.f, nf, rc.p;
            side = :stable, order = ord, scales = [0.5, 1.0], auto_rescale = false)
        dp = invariance_defect(cp, rc.f, rc.p; radius = 0.1, n_test = 11)
        push!(def_rows, (ord, sup_err, dg, dp.total, dp.flow_error))
    end
    measure_csv("param_defect_order",
        "order,graph_sup_err,graph_defect,periodic_defect,periodic_flow_err", def_rows)
    measure_csv("tut_param_defect",
        "order,graph_sup_err,graph_defect,periodic_defect,periodic_flow_err", def_rows)

    # 4. Exact cycle-to-cycle heteroclinic connecting orbit (H = 2 log 3)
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
    @assert conn.converged && abs(conn.flight_time - 2log(3)) < 1e-10
    measure_number("heteroclinicFlight", conn.flight_time, 10)
    het_rows = map(range(0.0, 1.0; length = 121)) do tau
        x = evaluate_orbit(conn.segment, tau)
        t = (tau - 0.5) * conn.flight_time
        r = hypot(x[1], x[2])
        (tau, t, r, log(r), x[3])
    end
    measure_csv("param_heteroclinic", "tau,t,r,log_r,z", het_rows)
end

function measure_tori_and_mesh()
    # 1. Delayed logistic 1:7 Arnol'd tongue fold curves
    dl = delayed_logistic_map()
    lock = ArnoldTongueProblem(dl.map, 1, 7; jacobian = dl.jacobian, center = dl.center)
    tongue_rows = Tuple{String,Int,Float64,Float64,Float64}[]
    for (side, z) in (("lower", dl.lower), ("upper", dl.upper))
        v = locate_resonance_fold(lock, z[1:2] + [1e-5, 0.0], [z[3] - 1e-5, 0.0])
        @assert v.converged && v.primitive && v.winding_ok && v.nondegenerate
        c = continue_arnold_tongue(lock, v.state, v.beta; step = 0.002, max_steps = 12)
        @assert c.converged
        for (j, bp) in enumerate(c.parameters)
            push!(tongue_rows, (side, j - 1, bp[1], bp[2], v.slope))
        end
    end
    measure_csv("tut_tori_tongues", "side,step,r,e,slope_at_zero", tongue_rows)

    # 2. Neimark-Sacker torus birth branch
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
    seed = neimark_sacker_torus_seed(ns_field, parent, 0.006; n_angles = 5, amplitude = sqrt(0.006))
    prob = TorusCollocationProblem(ns_field, 4; n_angles = 5, discretization = disc)
    st0 = solve_torus_collocation(prob, seed.segments_guess, 0.006; rotation = seed.rotation)
    path = continue_torus_collocation(prob, st0, PALC(step = 0.004, max_steps = 12))
    @assert all(u -> u.converged, path)
    measure_csv("tori_ns_branch", "s,radius_num,radius_exact",
        ((u.parameter, norm(first(u.segments).values[1:2, 1]), sqrt(u.parameter)) for u in path))

    # 3. Standard map golden-mean Fourier decay & strip widths
    sm = standard_map(n_angles = 81)
    s0 = solve_map_torus(sm.problem, sm.guess, 0.1; rotation = sm.rotation)
    kicks = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85]
    spath = continue_map_torus(sm.problem, s0, kicks)
    @assert all(u -> u.converged, spath)
    strip_rows = Tuple{Float64,Float64,Float64,Float64,Float64,String}[]
    mode_rows = Tuple{Float64,Int,Float64}[]
    for sol in spath
        d = torus_spectral_diagnostics(sol)
        # Keep kicks >= 0.5 where exponential decay sits cleanly above machine precision.
        if sol.parameter >= 0.5 - 1e-12
            push!(strip_rows, (sol.parameter, d.delta, minimum(d.strip_widths),
                maximum(d.strip_widths), d.sobolev_tail, string(d.status)))
        end
        if any(k -> abs(sol.parameter - k) < 1e-9, (0.3, 0.5, 0.7, 0.85))
            N = size(sol.modes, 2)
            half = (N - 1) ÷ 2
            for k in 0:half
                amp = hypot(abs(sol.modes[1, k + 1]), abs(sol.modes[2, k + 1]))
                push!(mode_rows, (sol.parameter, k, max(amp, 1e-17)))
            end
        end
    end
    measure_csv("tut_standard_strip",
        "kappa,delta,strip_min,strip_max,sobolev_tail,status", strip_rows)
    measure_csv("tori_standard_modes", "kappa,k,amp", mode_rows)

    # 4. Discrete transfer spectra: Stuart-Landau torus vs Jorba non-reducible rotation
    sl = coupled_stuart_landau_torus(discretization = disc)
    sl_sol = solve_torus_collocation(sl.problem, sl.segments, sl.parameter; rotation = sl.rotation)
    sl_st = torus_stability(sl_sol, sl.problem; attempt_reduction = true)
    angles = 2pi .* (0:16) ./ 17
    rot_samples = [[cos(t) -sin(t); sin(t) cos(t)] for t in angles]
    jorba_spec = torus_transfer_spectrum(rot_samples, rate)
    spec_rows = Tuple{String,Float64,Float64}[]
    for ev in sl_st.transfer_eigenvalues
        push!(spec_rows, ("stuart_landau", real(ev), imag(ev)))
    end
    for ev in jorba_spec.eigenvalues
        push!(spec_rows, ("jorba_rotation", real(ev), imag(ev)))
    end
    measure_csv("tori_transfer_spec", "system,re,im", spec_rows)

    # 5. Unsheared torus mesh convergence + hero torus rings
    xyz(x) = [(2 + x[3] / 2) * x[1], (2 + x[3] / 2) * x[2], x[4] / 2]
    mconv_rows = Tuple{Int,Int,Int,Float64,Float64}[]
    for n in (8, 16, 32, 64)
        m = torus_mesh(sl_sol; na = n, nb = n, projection = xyz)
        d = mesh_diagnostics(m)
        @assert d.closed && d.orientable && d.euler_characteristic == 0
        push!(mconv_rows, (n, n_vertices(m), n_cells(m),
            abs(d.area / (4pi^2) - 1), abs(d.signed_volume / pi^2 - 1)))
    end
    measure_csv("mesh_torus_conv", "n,n_verts,n_faces,area_err,vol_err", mconv_rows)

    # Sample rings of the projected torus for hero figure (16 meridian rings x 33 points)
    m_hero = torus_mesh(sl_sol; na = 32, nb = 24, projection = xyz)
    pts = m_hero.points
    hero_t = Tuple{Int,Float64,Float64,Float64}[]
    for j in 1:32
        for k in 1:24
            idx = (k - 1) * 32 + j
            push!(hero_t, (j, pts[1, idx], pts[2, idx], pts[3, idx]))
        end
        idx0 = j
        push!(hero_t, (j, pts[1, idx0], pts[2, idx0], pts[3, idx0]))
    end
    measure_csv("hero_torus_rings", "ring_id,x,y,z", hero_t)
end

measure_atlas_and_waves()
measure_invariant_and_param()
measure_tori_and_mesh()
measure_write_numbers()
