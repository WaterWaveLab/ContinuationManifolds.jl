# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
q_wave = crapper_sheet_problem()
q_a = continue_manifold(q_wave.problem, q_wave.x0, q_wave.p0, Atlas2D())
q_m = atlas_mesh(q_a)
q_d = mesh_diagnostics(q_m)
@assert q_a.status == :domain_boundary && q_d.n_boundary_loops == 1
@assert q_d.euler_characteristic == 1 && q_d.n_components == 1
q_err = maximum(c.residual_norm for c in q_a.charts)
@assert q_err < 1e-12
println("The wave sheet has ", q_d.n_cells,
        " triangles and one boundary loop.")
