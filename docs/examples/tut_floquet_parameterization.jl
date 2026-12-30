# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
using LinearAlgebra: norm
using WaveOrbits: CollocationDiscretization

tp_g = curved_graph_system()
tp_c = parameterize_equilibrium_manifold(tp_g.f, tp_g.x0, tp_g.p;
    order=4, auto_rescale=false)
@assert tp_c.coefficients[2, :] == [0, 0, 1, 0, -1]
tp_x = 1//4
tp_err = tp_g.graph(tp_x) - (tp_x^2 - tp_x^4)
@assert tp_err == 1//4352
@assert tp_g.graph(tp_x) - evaluate_chart(tp_c, tp_x)[2] ≈ tp_err
tp_bound(r) = 3//16 + 4*(1//16 + 1//256 + r)
tp_b = verify_chart_contraction(tp_c, tp_g.f, tp_g.p; domain=tp_x,
    radius=1//3000, df_bound=tp_bound)
@assert tp_b.exact && tp_b.verified && tp_b.Y == 73//294912
@assert tp_b.C == 1//3 && tp_b.q == 10907//72000
@assert tp_b.margin == -488077//13824000000 && tp_err < tp_b.radius
tp_sign(x, p) = [x[1], -x[2]+3x[1]^2]
tp_w = parameterize_equilibrium_manifold(tp_sign, zeros(2), nothing;
    order=3, auto_rescale=false)
@assert tp_w.coefficients[2, 3] == 1 && iszero(tp_w.defect)
println("Graph error ", tp_err, ", Y = ", tp_b.Y, ", bound ", tp_b.radius)
##
tp_forced(x, p) = [-x[1], -2x[2]+x[1]^2]
tp_res = parameterize_equilibrium_manifold(tp_forced, zeros(2), nothing;
    side=:stable, order=3, auto_rescale=false)
tp_j = index_of(tp_res.multi_indices, (2, 0))
@assert only(tp_res.resonances).tau == tp_res.internal_poly[2, tp_j] == 1
@assert iszero(tp_res.defect)
tp_l = lorenz_system()
tp_focus = parameterize_equilibrium_manifold(tp_l.f, tp_l.plus, tp_l.p;
    jacobian=tp_l.jacobian, order=6)
tp_v = tp_focus.eigenvectors
@assert tp_v[:, 2] ≈ conj.(tp_v[:, 1]) && !isreal(tp_focus.eigenvalues[1])
@assert evaluate_chart(tp_focus, [0, 0]) ≈ tp_l.plus
tp_e = invariance_defect(tp_focus, tp_l.f, tp_l.p; radius=0.02, n_test=5)
@assert tp_e.complete && tp_e.total < 1e-11 && tp_e.flow_error < 1e-10
println("Reduced forcing 1, Lorenz defect and flow error ",
        round.([tp_e.total, tp_e.flow_error]; sigdigits=3))
##
tp_r = resonant_counterexample_system()
tp_nf = floquet_normal_form(tp_r.f, tp_r.hbm, tp_r.p; n_modes=13)
tp_chart(f, n) = parameterize_periodic_manifold(f, tp_nf, tp_r.p;
    side=:stable, order=n, scales=[0.5, 1.0], auto_rescale=false)
# Change only the quadratic forcing. The orbit and its frame stay fixed.
function tp_obstructed(x, p)
    y = tp_r.f(x, p)
    y[3] += (x[1]^2 + x[2]^2 - 1)^2
    y
end
function tp_rejected()
    try
        tp_chart(tp_obstructed, 2)
        false
    catch e
        e isa ArgumentError && occursin("Incompatible resonance", e.msg)
    end
end
@assert tp_rejected()
tp_a = tp_chart(tp_r.f, 8)
tp_match = only(tp_a.resonances)
@assert tp_match.compatible && tp_match.alpha == [2, 0]
@assert 2tp_a.selected_exponents[1] ≈ tp_a.selected_exponents[2]
tp_exact = [tp_r.radius(0.1), 0.0, 0.2]
@assert norm(evaluate_chart(tp_a, 0.0, [0.1, 0.2]) - tp_exact) < 1e-12
tp_def(c) = invariance_defect(c, tp_r.f, tp_r.p; radius=0.1, n_test=9)
tp_low, tp_high = tp_def(tp_chart(tp_r.f, 4)), tp_def(tp_a)
@assert !tp_high.complete && tp_high.flow_error < 1e-11
@assert tp_high.total < 1e-10 < tp_low.total
println("Forced case rejected, defects at orders 4 and 8 ",
        round.([tp_low.total, tp_high.total]; sigdigits=3))
##
tp_s = twisted_cycle_system()
tp_twist = floquet_normal_form(tp_s.f, tp_s.hbm, tp_s.p; n_modes=13)
@assert tp_twist.cover == 2 && tp_twist.omega ≈ 0.5
@assert max(tp_twist.seam_residual, tp_twist.inverse_residual,
            tp_twist.frame_residual) < 1e-12
tp_band = parameterize_periodic_manifold(tp_s.f, tp_twist, tp_s.p;
    side=:stable, order=4, auto_rescale=false)
@assert tp_band.parity_signs == [-1] && tp_band.parity_leakage < 1e-13
@assert evaluate_chart(tp_band, π+0.3, 0.1) ≈
        evaluate_chart(tp_band, 0.3, -0.1)
tp_eb = invariance_defect(tp_band, tp_s.f, tp_s.p; radius=0.1, n_test=9)
@assert max(tp_eb.total, tp_eb.flow_error) < 1e-10
function tp_radial(x, p)
    a = (1-x[1]^2-x[2]^2)/2
    [a*x[1]-x[2], x[1]+a*x[2], x[3]]
end
tp_frame = floquet_normal_form(tp_radial, tp_r.hbm, nothing; n_modes=13)
tp_curve = parameterize_periodic_manifold(tp_radial, tp_frame, nothing;
    side=:stable, order=8, scales=-0.5, auto_rescale=false)
tp_en = invariance_defect(tp_curve, tp_radial, nothing;
                          radius=0.04, n_test=9)
@assert abs(evaluate_chart(tp_curve, 0.0, 0.04)[1] - 1/sqrt(1.04)) < 1e-12
@assert tp_en.complete && tp_en.omitted_taylor > 0
@assert tp_en.interior < 1e-12 && tp_en.flow_error < 1e-11
println("Double cover, parity leakage below 1e-13, radial flow error ",
        round(tp_en.flow_error; sigdigits=3))
##
# Set the fibre units by the vertical components at the two cycles.
tp_pair = cycle_heteroclinic_system()
tp_out, tp_in = [floquet_normal_form(tp_pair.f, h, tp_pair.p; n_modes=25)
                 for h in (tp_pair.hbm_out, tp_pair.hbm_in)]
tp_su = inv(real(tp_out.V[3, argmax(real.(tp_out.exponents))]))
tp_ss = -inv(real(tp_in.V[3, argmin(real.(tp_in.exponents))]))
tp_u = parameterize_periodic_manifold(tp_pair.f, tp_out, tp_pair.p;
    order=26, scales=tp_su, auto_rescale=false)
tp_vin = parameterize_periodic_manifold(tp_pair.f, tp_in, tp_pair.p;
    order=26, side=:stable, scales=tp_ss, auto_rescale=false)
tp_q = solve_manifold_connection(tp_pair.f, tp_u, tp_vin, tp_pair.p;
    shell_out=1/3, shell_in=1/3, xi_guess=-log(3)/2+0.01,
    zeta_guess=log(3)/2, flight_guess=2.18,
    discretization=CollocationDiscretization(20, 5))
@assert tp_q.converged && tp_q.min_singular_value > 0.1
@assert tp_q.mismatch < 1e-11 && abs(tp_q.flight_time-2log(3)) < 1e-10
tp_ends = tp_q.segment.values[:, [1, end]]
tp_logs = [log(norm(x[1:2])) for x in eachcol(tp_ends)]
@assert maximum(abs, tp_logs .+ 0.1012052142301196) < 1e-10
@assert norm(tp_ends - hcat(tp_pair.profile(-log(3)),
                            tp_pair.profile(log(3)))) < 2e-10

tp_mix = eq_to_cycle_system()
tp_fm = floquet_normal_form(tp_mix.f, tp_mix.hbm, tp_mix.p; n_modes=13)
tp_sm = -0.5/real(tp_fm.V[1, argmin(real.(tp_fm.exponents))])
tp_start = parameterize_equilibrium_manifold(tp_mix.f, tp_mix.x0, tp_mix.p;
    order=22, scales=inv(sqrt(2)), auto_rescale=false)
tp_end = parameterize_periodic_manifold(tp_mix.f, tp_fm, tp_mix.p;
    side=:stable, order=13, scales=tp_sm, auto_rescale=false)
tp_D = chart_tangent(tp_start, [0, 0])
tp_offset = atan(tp_D[2, 1], tp_D[1, 1])
tp_problem = ManifoldConnectionProblem(tp_mix.f, tp_start, tp_end, tp_mix.p;
    shell_out=1/3, shell_in=1/9)
function tp_connect(φ)
    q = solve_manifold_connection(tp_problem;
        xi_guess=φ-log(3)/4-tp_offset, zeta_guess=φ+log(3)/4,
        flight_guess=2.18, discretization=CollocationDiscretization(16, 5))
    @assert q.converged && q.mismatch < 1e-11 && q.min_singular_value > 0.05
    @assert abs(q.flight_time-2log(3)) < 1e-10
    @assert abs(q.phase_in-log(3)/4-φ) < 1e-9
    q.min_singular_value
end
tp_min = minimum(tp_connect, tp_mix.phases)
println("Flight ", round(tp_q.flight_time; digits=10),
        ", endpoint log radii ", round.(tp_logs; digits=10))
println("Minimum singular value over four phases ", round(tp_min; digits=6))
