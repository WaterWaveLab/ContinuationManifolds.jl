# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
using WaveContinuation: PALC
using WaveOrbits: CollocationDiscretization, OrbitSegment, PeriodicOrbit
using WaveOrbits: mesh_base_grid
using LinearAlgebra: norm

ti_disc = CollocationDiscretization(6, 5)
ti_pair = coupled_stuart_landau_torus(discretization=ti_disc)
ti_rate = sqrt(2) - 1
ti_sol = solve_torus_collocation(ti_pair.problem, ti_pair.segments,
    ti_pair.parameter; rotation=ti_rate)
@assert ti_sol.converged && ti_sol.residual_norm < 1e-11
@assert abs(ti_sol.period - 2π) < 1e-8
@assert abs(ti_sol.rotation - ti_rate) < 1e-8
println("Return time ", round(ti_sol.period; digits=7),
        ", turns ", round(ti_sol.rotation; digits=7), ", residual < 1e-11.")
##
function ti_field(x, s)
    a = s - x[1]^2 - x[2]^2
    b = 1 - x[3]^2 - x[4]^2
    [a*x[1] - ti_rate*x[2], ti_rate*x[1] + a*x[2],
     b*x[3] - x[4], x[3] + b*x[4]]
end
ti_grid = mesh_base_grid(ti_disc.mesh)
ti_u = hcat([[0., 0., cospi(2t), sinpi(2t)] for t in ti_grid]...)
ti_parent = PeriodicOrbit(OrbitSegment(ti_disc.mesh, ti_u, 2π, 0.))
ti_seed = neimark_sacker_torus_seed(ti_field, ti_parent, 0.01;
    n_angles=5, amplitude=0.1)
ti_prob = TorusCollocationProblem(ti_field, 4; n_angles=5,
    discretization=ti_disc)
ti_start = solve_torus_collocation(ti_prob, ti_seed.segments_guess,
    0.01; rotation=ti_seed.rotation)
ti_path = continue_torus_collocation(ti_prob, ti_start,
    PALC(step=0.005, max_steps=3))
ti_radius(u) = norm(first(u.segments).values[1:2, 1])
@assert length(ti_path) == 4 && ti_path[end].parameter > 0.01
@assert all(u -> u.converged, ti_path)
@assert maximum(abs(ti_radius(u) - sqrt(u.parameter)) for u in ti_path) < 1e-7
println("The radius grows from ", round(ti_radius(ti_start); digits=5),
        " to ", round(ti_radius(ti_path[end]); digits=5), ".")
##
function ti_rejected(n)
    try
        fourier_shift_matrix(n, 1/(2n))
        return false
    catch err
        err isa ArgumentError || rethrow()
        return true
    end
end
@assert ti_rejected(16)
ti_mode = [(-1.0)^j for j in 0:15]
ti_half = fourier_shift_matrix(16, 1/32; allow_even=true)
ti_full = fourier_shift_matrix(16, 1/16; allow_even=true)
@assert norm(ti_half * ti_mode) < 1e-12
@assert norm(ti_full * ti_mode + ti_mode) < 1e-12
ti_loss = norm((ti_half^2 - ti_full)*ti_mode) / norm(ti_mode)
@assert abs(ti_loss - 1) < 1e-12
println("Two half steps lose ", round(Int, 100ti_loss),
        "% of the alternating mode relative to one full step.")
ti_map = delayed_logistic_map()
ti_lock = ArnoldTongueProblem(ti_map.map, 1, 7;
    jacobian=ti_map.jacobian, center=ti_map.center)
ti_cycle = solve_resonant_cycle(ti_lock, [0.9036, 0.7066], [2.177, 0.])
@assert ti_cycle.converged && ti_cycle.primitive && ti_cycle.winding_ok
@assert maximum(abs, ti_cycle.multipliers) < 0.8
println("The locked cycle has no unit tangent multiplier after seven returns.")
##
function ti_edge(z, r, slope)
    v = locate_resonance_fold(ti_lock, z[1:2] + [1e-5, 0.], [z[3]-1e-5, 0.])
    @assert v.converged && v.primitive && v.winding_ok && v.nondegenerate
    @assert abs(v.beta[1] - r) < 1e-10 && abs(v.slope - slope) < 5e-6
    c = continue_arnold_tongue(ti_lock, v.state, v.beta;
        step=0.001, max_steps=3)
    @assert c.converged && length(c.states) == 4
    @assert c.parameters[end][2] > 0
    @assert (c.parameters[end][1] - v.beta[1])*slope > 0
    println("The ", v.side, " fold has r = ", round(v.beta[1]; digits=10),
            " and slope ", round(v.slope; digits=5), ".")
    c
end
ti_low = ti_edge(ti_map.lower, 2.1763981144, -0.54735)
ti_high = ti_edge(ti_map.upper, 2.2006609293, 0.28411)
##
function ti_wave(b, predicted)
    u = solve_flow_torus(b.problem, 1.001*b.guess, 0.;
        omega=1.001*predicted)
    @assert u.converged && norm(u.unfolding) < 1e-11
    @assert isapprox(u.frequencies, predicted; rtol=1e-8)
    u
end
ti_cross = crossing_mnls_torus()
ti_E = (4sqrt(2) - 5)/14
@assert abs(ti_cross.E - ti_E) < 1e-15
ti_rates = (1/25)^2 .* [1 + 4ti_E, 4 + ti_E]
ti_A = ti_wave(ti_cross, ti_rates)
ti_B = ti_wave(bichromatic_gravity_wave_torus(), sqrt.([1/2, 8/5]))
@assert abs(ti_B.rotation - sqrt(5)/4) < 1e-9
println("The envelope rates are ", round.(ti_A.frequencies; digits=8), ".")
println("The standing modes have ratio ", round(ti_B.rotation; digits=8),
        ". Both unfolding norms are below 1e-11.")
