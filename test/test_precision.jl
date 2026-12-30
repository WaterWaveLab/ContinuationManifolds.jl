# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module PrecisionAndIntegrationTests

using ContinuationManifolds
using DoubleFloats: Double64
using LinearAlgebra: Diagonal, I, det, norm
using Test
using WaveContinuation: BEMBordered, EuclideanMetric, PALC, WeightedMetric
using WaveOrbits: CollocationDiscretization

@testset "Generic precision across all four pillars" begin
    for (T, tol_scale) in ((Float32, 1e-4), (Float64, 1e-11), (Double64, 1e-24), (BigFloat, 1e-50))
        # Pillar 1: tangent frame, corrected Procrustes alignment, bordered lift, and cut cube
        prob, x0, p0 = sphere_manifold_problem(2; T = T)
        u0 = vcat(x0, p0)
        Q = compute_tangent_frame(prob, u0)
        @test eltype(Q) === T
        @test maximum(abs, transpose(Q) * Q - I) < tol_scale
        s = T[T(1) / T(5), -T(3) / T(20)]
        lifted = chart_lift(prob, u0, Q, s; linear_solver = BEMBordered())
        @test lifted.converged
        @test eltype(lifted.u) === T
        r2 = sum(abs2, s)
        exact = sqrt(one(T) - r2) .* u0 .+ Q * s
        @test norm(lifted.u - exact) < tol_scale

        cube = init_enclosing_cube(3, T(4) / T(5); scale = T(5) / T(4))
        cut = clip_polytope(cube, T[one(T), one(T), one(T)], one(T), 1)
        @test eltype(cut.vertices[1]) === T
        @test length(cut.vertices) == 7
        @test abs(polytope_volume(cut) - T(20) / T(3)) < tol_scale

        # Pillar 3: equilibrium parameterization of y = x^2 / (1 + x^2)
        sys = curved_graph_system(; T = T)
        chart = parameterize_equilibrium_manifold(sys.f, sys.x0, sys.p;
            order = 6, side = :unstable, jacobian = sys.jacobian, auto_rescale = false)
        @test chart isa EquilibriumManifoldChart{T}
        pt = evaluate_chart(chart, T[T(1) / T(10)])
        @test eltype(pt) === T
        exact_y = (T(1) / T(10))^2 / (one(T) + (T(1) / T(10))^2)
        @test abs(pt[2] - exact_y) < max(T(1e-7), tol_scale)

        # Pillar 4: odd-grid Fourier translation matrix and derivative
        rho = sqrt(T(2)) - one(T)
        F = fourier_shift_matrix(9, rho)
        Fm = fourier_shift_matrix(9, -rho)
        @test eltype(F) === T
        @test maximum(abs, transpose(F) - Fm) < tol_scale
        @test maximum(abs, F * Fm - I) < tol_scale
        dF = fourier_shift_derivative(9, rho)
        @test eltype(dF) === T
        @test norm(dF * ones(T, 9)) < tol_scale
    end
end

@testset "Cross-pillar integration: Atlas2D, GeodesicManifold, Torus, and Mesh I/O" begin
    # 1. Atlas2D -> atlas_mesh -> mesh_diagnostics -> PLY/OBJ/VTU round trip
    prob, x0, p0 = sphere_manifold_problem(2)
    atl = continue_manifold(prob, x0, p0, Atlas2D(; radius = 0.38, max_charts = 260))
    @test atl.status == :exhausted
    smesh_raw = atlas_mesh(atl)
    smesh = ManifoldMesh(smesh_raw.points, smesh_raw.connectivity, smesh_raw.offsets, smesh_raw.kinds;
                         normals = vertex_normals(smesh_raw),
                         vertex_fields = smesh_raw.vertex_fields,
                         metadata = smesh_raw.metadata)
    sdiag = mesh_diagnostics(smesh)
    @test sdiag.euler_characteristic == 2
    @test sdiag.n_boundary_edges == 0
    @test sdiag.n_nonmanifold_edges == 0
    @test sdiag.n_pinched_vertices == 0
    @test abs(sdiag.area - 4π) < 0.35

    mktempdir() do dir
        ply_path = joinpath(dir, "sphere.ply")
        obj_path = joinpath(dir, "sphere.obj")
        vtu_path = joinpath(dir, "sphere.vtu")
        write_ply(ply_path, smesh)
        write_obj(obj_path, smesh)
        write_vtu(vtu_path, smesh)
        m_ply = read_ply(ply_path)
        m_obj = read_obj(obj_path)
        m_vtu = read_vtu(vtu_path)
        @test n_vertices(m_ply) == n_vertices(smesh) && n_cells(m_ply) == n_cells(smesh)
        @test n_vertices(m_obj) == n_vertices(smesh) && n_cells(m_obj) == n_cells(smesh)
        @test n_vertices(m_vtu) == n_vertices(smesh) && n_cells(m_vtu) == n_cells(smesh)
        @test maximum(abs, m_ply.points - smesh.points) < 1e-12
        @test maximum(abs, m_vtu.points - smesh.points) < 1e-12
    end

    # 2. GeodesicManifold -> manifold_mesh -> mesh_diagnostics -> VTU round trip
    parab = rotating_paraboloid_system(; b = 4.0)
    launch = equilibrium_launch_curve(parab.f, parab.x0, parab.p;
        jacobian = parab.jacobian, side = :unstable, radius = 0.08, mode = :circle)
    gman = grow_geodesic_manifold(parab.f, launch, parab.p,
        KrauskopfOsingaAlgorithm(; max_radius = 0.45, initial_step = 0.08,
            n_initial = 16, discretization = CollocationDiscretization(6, 3));
        side = :unstable, jacobian = parab.jacobian)
    gmesh = manifold_mesh(gman)
    gdiag = mesh_diagnostics(gmesh)
    @test gdiag.euler_characteristic == 1
    @test gdiag.n_boundary_loops == 1
    @test gdiag.n_nonmanifold_edges == 0
    @test gdiag.n_pinched_vertices == 0
    io = IOBuffer()
    write_vtu(io, gmesh)
    seekstart(io)
    gmesh_rt = read_vtu(io)
    @test n_vertices(gmesh_rt) == n_vertices(gmesh)
    @test n_cells(gmesh_rt) == n_cells(gmesh)

    # 3. TorusCollocation -> torus_mesh -> mesh_diagnostics -> torus_atlas_problem
    sl = coupled_stuart_landau_torus(; n_angles = 7,
        discretization = CollocationDiscretization(6, 3))
    tsol = solve_torus_collocation(sl.problem, sl.segments, sl.parameter; rotation = sl.rotation)
    @test tsol.converged
    proj = z -> [(2 + 0.5 * z[3]) * z[1], (2 + 0.5 * z[3]) * z[2], 0.5 * z[4]]
    tmesh = torus_mesh(tsol; projection = proj, na = 16, nb = 16)
    tdiag = mesh_diagnostics(tmesh)
    @test tdiag.euler_characteristic == 0
    @test tdiag.closed
    @test tdiag.n_nonmanifold_edges == 0
    @test tdiag.n_pinched_vertices == 0
end

@testset "Generic eigensolver scaling, defective blocks, and ManifoldMesh guards" begin
    for T in (Double64, BigFloat)
        # Defective Jordan block [1 1; 0 1]: eigenvectors must satisfy (A - λI)v ≈ 0 and be rank-1
        J = T[1 1; 0 1]
        F = ContinuationManifolds._generic_eigen(J)
        @test maximum(abs, F.values .- one(T)) < 64 * eps(T)
        for col in 1:2
            v = F.vectors[:, col]
            @test norm(J * v - F.values[col] * v) < 64 * eps(T)
        end
        @test abs(det(F.vectors)) < 64 * eps(T)
        # Tiny scaled rotation matrix eps(T)^2 * [1 -2; 2 1] must preserve complex eigenpairs
        sc = eps(T)^2
        A = sc .* T[1 -2; 2 1]
        Fs = ContinuationManifolds._generic_eigen(A)
        @test all(v -> abs(imag(v)) > sc, Fs.values)
        for col in 1:2
            v = Fs.vectors[:, col]
            @test norm(A * v - Fs.values[col] * v) / (sc * norm(v)) < 128 * eps(T)
        end
    end
    # Post-conversion finiteness checks in Float32 ManifoldMesh (M8)
    pts32 = Float32[0 1 0; 0 0 1; 0 0 0]
    @test_throws ArgumentError ManifoldMesh(pts32, [1, 2, 3], [3], [:triangle];
        normals = [1e100 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0])
    @test_throws ArgumentError ManifoldMesh(pts32, [1, 2, 3], [3], [:triangle];
        vertex_fields = Dict(:u => [1e100, 0.0, 0.0]))
    @test_throws ArgumentError ManifoldMesh(pts32, [1, 2, 3], [3], [:triangle];
        cell_fields = Dict(:u => [1e100]))
    # Actionable ArgumentError instead of raw BoundsError (N3)
    @test_throws ArgumentError ManifoldMesh(pts32, [1, 2], [3], [:triangle])
    @test_throws ArgumentError ManifoldMesh(pts32, [1, 2, 9], [3], [:triangle])
end

end
