# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
using LinearAlgebra: norm
using WaveOrbits: CollocationDiscretization
using WaterWaveBase: MESH_EXPORT_SCHEMA, VTU_SCHEMA, vtu_cell_code

tm_rho = sqrt(2) - 1
tm_mu = 0.8
tm_angles = 2π .* (0:16) ./ 17
tm_B(t) = exp(0.12cos(t))
tm_A(t) = fill(tm_mu * tm_B(t + 2π*tm_rho) / tm_B(t), 1, 1)
tm_samples = tm_A.(tm_angles)
tm_spec = torus_transfer_spectrum(tm_samples, tm_rho)
tm_rate = torus_lyapunov_exponents(tm_A, tm_rho)
tm_red = reduce_torus_bundle(tm_samples, tm_rho)
@assert minimum(abs.(tm_spec.filtered_eigenvalues .- tm_mu)) < 1e-10
@assert abs(only(tm_rate.exponents) - log(tm_mu)) < 0.001
@assert tm_red.reducible == :reduced && tm_red.defect < 1e-11
@assert abs(only(tm_red.reduced_matrix) - tm_mu) < 1e-10
println("The multiplier is ", round(only(real.(tm_red.reduced_matrix));
        digits=6), " and the log rate is ",
        round(only(tm_rate.exponents); digits=4), " per return.")
##
tm_map = standard_map(n_angles=81)
tm_first = solve_map_torus(tm_map.problem, tm_map.guess, 0.2;
    rotation=tm_map.rotation)
tm_kicks = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85]
tm_path = continue_map_torus(tm_map.problem, tm_first, tm_kicks)
@assert length(tm_path) == 8 && all(u -> u.converged, tm_path)
tm_fits = torus_spectral_diagnostics.(tm_path)
tm_widths = [a.delta for a in tm_fits[4:end]]
@assert all(a -> all(>(0), a.strip_widths), tm_fits[4:end])
@assert all(<(0), diff(tm_widths))
@assert tm_fits[end].sobolev_tail > tm_fits[4].sobolev_tail
@assert tm_fits[end].status == :unresolved
println("Fitted widths from kick 0.5 to 0.85 are ",
        round.(tm_widths; digits=3), ".")
println("The last tail is ", tm_fits[end].status, " on 81 nodes.")
##
tm_rot(t) = [cos(t) -sin(t); sin(t) cos(t)]
tm_R = tm_rot.(tm_angles)
tm_circle = torus_transfer_spectrum(tm_R, tm_rho)
tm_neutral = torus_lyapunov_exponents(tm_rot, tm_rho)
tm_test = reduce_torus_bundle(tm_R, tm_rho)
@assert length(tm_circle.eigenvalues) == 34
@assert maximum(abs.(abs.(tm_circle.eigenvalues) .- 1)) < 1e-12
@assert norm(tm_neutral.exponents) < 1e-13
@assert tm_test.reducible == :nonreducible
println("All 34 radii differ from one by less than 1e-12.")
println("The rotation model is ", tm_test.reducible, ".")
##
tm_pair = coupled_stuart_landau_torus(
    discretization=CollocationDiscretization(6, 5))
tm_sol = solve_torus_collocation(tm_pair.problem, tm_pair.segments,
    tm_pair.parameter; rotation=tm_pair.rotation)
tm_st = torus_stability(tm_sol, tm_pair.problem; attempt_reduction=true)
@assert norm(tm_st.lyapunov_exponents - [-1.5, -2.5], Inf) < 4e-6
@assert maximum(abs.(tm_st.dominant_radii ./ exp.([-3π, -5π]) .- 1)) < 3e-5
tm_xyz(x) = [(2 + x[3]/2)*x[1], (2 + x[3]/2)*x[2], x[4]/2]
function tm_surface(n)
    m = torus_mesh(tm_sol; na=n, nb=n, projection=tm_xyz)
    a = mesh_diagnostics(m)
    @assert a.closed && a.orientable && a.normal_consistency
    @assert a.euler_characteristic == 0 && a.genus == 1
    @assert a.signed_volume > 0 && isempty(a.self_intersections)
    @assert all(v -> abs(norm(v) - 1) < 1e-12, eachcol(m.normals))
    err = abs.([a.area/(4π^2) - 1, a.signed_volume/π^2 - 1])
    println("Relative errors at n = ", n, " are ", round.(err; digits=5), ".")
    (mesh=m, errors=err)
end
println("Normal rates are ", round.(tm_st.lyapunov_exponents; digits=4), ".")
tm_grids = tm_surface.([8, 16, 32])
@assert all(i -> all(tm_grids[i+1].errors .< tm_grids[i].errors/3), 1:2)
tm_mesh = last(tm_grids).mesh
##
tm_faces = copy(reshape(tm_mesh.connectivity, 3, :))
reverse!(view(tm_faces, :, 1))
tm_bad = surface_mesh(tm_mesh.points, tm_faces; compute_normals=false)
tm_report = mesh_diagnostics(tm_bad)
@assert tm_report.closed && tm_report.orientation_conflicts == 3
@assert !tm_report.orientable && tm_report.can_orient
@assert MESH_EXPORT_SCHEMA.required_attributes == (:position, :normal)
@assert VTU_SCHEMA.vtk_version == "2.2" && vtu_cell_code(:triangle) == 5
function tm_copy(m, writer, reader)
    io = IOBuffer()
    writer == write_vtu ? writer(io, m; include_normals=true) : writer(io, m)
    a = reader(seekstart(io))
    @assert a.points == m.points && a.normals == m.normals
    @assert a.connectivity == m.connectivity && a.offsets == m.offsets
    @assert a.kinds == m.kinds
    true
end
@assert tm_copy(tm_mesh, write_ply, read_ply)
@assert tm_copy(tm_mesh, write_obj, read_obj)
@assert tm_copy(tm_mesh, write_vtu, read_vtu)
println("One reversed triangle causes three conflicts.")
println("All three formats preserve ", n_vertices(tm_mesh), " vertices and ",
        n_cells(tm_mesh), " triangles.")
