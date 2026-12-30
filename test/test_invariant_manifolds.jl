# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module TestInvariantManifolds

# Compile the assertion harness cheaply. Library methods retain their normal optimization.
Base.Experimental.@compiler_options optimize=0

using Test
using LinearAlgebra: norm, dot
using DoubleFloats: Double64
using WaveOrbits: CollocationDiscretization
using ContinuationManifolds

linear(x,p) = [x[1],2x[2],-x[3]]
radial(x,p) = x

# Count boundary components independently of the growth algorithm. Every
# boundary vertex must have degree two and every interior edge two faces.
function topology(M)
    mesh = manifold_mesh(M)
    edges = Dict{Tuple{Int,Int},Int}()
    for j in 1:n_cells(mesh)
        t = cell_vertices(mesh,j)
        length(unique(t))==3 || error("Collapsed triangle")
        for k in 1:3
            key = minmax(t[k],t[mod1(k+1,3)])
            edges[key] = get(edges,key,0)+1
        end
    end
    @test all(x->x in (1,2),values(edges))
    adj = Dict{Int,Vector{Int}}()
    for ((a,b),count) in edges
        count==1 || continue
        push!(get!(adj,a,Int[]),b)
        push!(get!(adj,b,Int[]),a)
    end
    @test all(x->length(x)==2,values(adj))
    loops = 0
    while !isempty(adj)
        loops+=1
        todo = [first(keys(adj))]
        while !isempty(todo)
            append!(todo,pop!(adj,pop!(todo),Int[]))
        end
    end
    n_vertices(mesh)-length(edges)+n_cells(mesh),loops
end

@testset "Launch geometry and orbit continuation" begin
    c = equilibrium_launch_curve(linear,zeros(3),nothing;radius=1)
    ellipse = equilibrium_launch_curve(linear,zeros(3),nothing;mode=:ellipse,radius=1)
    @test ellipse.min_distance ≈ 1/2
    @test ellipse.max_distance ≈ 1
    @test norm(c(0)-c(2π)) < 1e-14
    @test norm(c.deriv_fn(0)) ≈ 1
    f = (x,p)->[x[1]+9x[2],2x[2]]
    lyap = equilibrium_launch_curve(f,zeros(2),nothing;mode=:lyapunov)
    @test all(dot(lyap.basis\(lyap(t)-lyap.center),lyap.basis\f(lyap(t),nothing))>0
              for t in range(0,2π;length=24))
    @test_throws ArgumentError equilibrium_launch_curve(linear,zeros(3),nothing;side=:stable)
    @test_throws ArgumentError equilibrium_launch_curve((x,p)->[x[1],zero(x[2])],zeros(2),nothing)
    @test_throws ArgumentError equilibrium_launch_curve(linear,ones(3),nothing)
    timed = continue_orbit_manifold(linear,c,nothing;mode=:fixed_time,target=log(2),n_points=8)
    arcs = continue_orbit_manifold(linear,c,nothing;target=1,n_points=8)
    @test timed.converged && arcs.converged
    @test timed.metadata[:palc_steps]>0
    @test arcs.metadata[:palc_steps]>0
    @test timed.endpoints[:,1] ≈ [2,0,0]
    @test timed.endpoints[:,3] ≈ [0,4,0] atol=1e-11
    @test all(h->h≈log(2),timed.flight_times)
    @test all(l->l≈1,arcs.arclengths)
    @test all(q->q.period==1 && q.aux_params[1]>0,arcs.segments)
    @test norm(arcs.endpoints[:,2])<2
    @test n_cells(manifold_mesh(timed))==2*8*48
    alg = KrauskopfOsingaAlgorithm(max_radius=2,initial_step=0.5,max_step=0.5,
                                  n_initial=8,delta_max=1.1)
    M = grow_geodesic_manifold(linear,c,nothing,alg)
    @test M.status==:complete
    @test maximum(abs(norm(y)-2) for y in eachcol(last(M.rings).points)) < 1e-11
    @test topology(M)==(1,1)
    @test size(last(M.rings).points,2)>size(first(M.rings).points,2)
    cuts = section_intersection(M,x->x[2];f=linear)
    @test !isempty(cuts.segments)
    @test maximum(abs,cuts.points[2,:])<1e-12
    @test length(cuts.grazing)==length(cuts.rates)
    c2 = equilibrium_launch_curve(radial,zeros(2),0;radius=1)
    traces = continue_orbit_manifold(radial,c2,0;mode=:section,section=x->sum(abs2,x)-4,
                                    n_points=6,target=log(2))
    @test traces.converged
    @test all(isapprox(8),traces.metadata[:crossing_rates])
    g(x) = x[2]+(x[1]-2)^2
    dg(x) = [2(x[1]-2),one(eltype(x))]
    grazing = detect_grazing_tangency(radial,c2,0,g,dg;flight_guess=0.7)
    @test grazing.converged && grazing.quadratic
    @test grazing.point ≈ [2,0]
    @test grazing.second_derivative ≈ 8
end

function precision_case(T)
    c = equilibrium_launch_curve(linear,zeros(T,3),0;radius=1)
    d = CollocationDiscretization(2,2;T)
    a = continue_orbit_manifold(linear,c,0;n_points=1,target=one(T)/4,discretization=d)
    @test a isa OrbitManifoldFamily{T}
    @test a.converged
    @test abs(a.endpoints[1,1]-T(5)/4)<1000eps(T)
    @test abs(only(a.flight_times)-log1p(one(T)/4)) < T(1)/10^6
end
@testset "Floating types and collocation order" begin
    for T in (Float32,Float64,Double64,BigFloat)
        precision_case(T)
    end
    c = equilibrium_launch_curve(linear,zeros(3),0;radius=1)
    err = Float64[]
    for n in (2,4,8,16)
        d = CollocationDiscretization(n,2)
        a = continue_orbit_manifold(linear,c,0;n_points=1,target=1/4,discretization=d,tol=1e-14)
        push!(err,abs(only(a.flight_times)-log1p(1/4)))
    end
    @test all(15.9 .< err[1:3]./err[2:4] .< 16.1)
end

@testset "Surface geometry and topology" begin
    s = rotating_paraboloid_system()
    c = equilibrium_launch_curve(s.f,s.x0,s.p;radius=.02)
    @test_throws ArgumentError equilibrium_launch_curve(s.f,s.x0,s.p;mode=:ellipse)
    alg = KrauskopfOsingaAlgorithm(max_radius=.08,n_initial=16,initial_step=.01,
                                  max_step=.02,delta_max=.04)
    M = grow_geodesic_manifold(s.f,c,s.p,alg;jacobian=s.jacobian)
    @test M.kind==:disk && M.status==:complete
    @test topology(M)==(1,1)
    @test maximum(abs(x[3]-sum(abs2,x[1:2])) for x in eachcol(last(M.rings).points)) < 2e-4
    @test maximum(abs(s.geodesic_radius(norm(x[1:2]))-r.radius)
        for r in M.rings for x in eachcol(r.points))<1e-4
    l = lorenz_system()
    c = equilibrium_launch_curve(l.f,l.x0,l.p;radius=.1,side=:stable,jacobian=l.jacobian)
    alg = KrauskopfOsingaAlgorithm(max_radius=.2,n_initial=12,initial_step=.03,delta_max=.15)
    L = grow_geodesic_manifold(l.f,c,l.p,alg;side=:stable,jacobian=l.jacobian)
    @test L.status==:complete
    for r in L.rings
        @test maximum(r.points[3,:]) ≈ r.radius
        @test minimum(r.points[3,:]) ≈ -r.radius
        @test maximum(minimum(norm(x.*[-1,-1,1]-y) for y in eachcol(r.points))
                      for x in eachcol(r.points))<1e-9
    end
    for orientable in (true,false)
        s = twisted_cycle_system(;orientable)
        c = cycle_launch_curve(s.f,s.po,s.p;radius=.05,n_modes=13)
        @test c.orientation==(orientable ? 1 : -1)
        @test c.period ≈ (orientable ? 1 : 2)*s.period
        @test c(0) ≈ c(c.period)
        @test abs(c(s.period)[3]-c.orientation*c(0)[3])<1e-11
        alg = KrauskopfOsingaAlgorithm(max_radius=.06,n_initial=32,initial_step=.01,
                                      delta_max=.21,min_step=.001)
        M = grow_geodesic_manifold(s.f,c,s.p,alg)
        @test M.status==:complete
        @test M.kind==(orientable ? :cylinder : :mobius)
        @test topology(M)==(0,orientable ? 2 : 1)
        @test last(M.rings).radius ≈ .06
    end
end

@testset "Taylor arithmetic, signs, normal forms and error bounds" begin
    t = MultiIndexTable(3,4)
    @test length(t)==binomial(7,3)
    @test length(t.partners[index_of(t,[1,2,1])])==12
    @test t.indices[:,index_of(t,(0,1,0))]==[0,1,0]
    @test_throws KeyError index_of(t,(1,2,3))
    w = parameterize_equilibrium_manifold((x,p)->[x[1],-x[2]+3x[1]^2],zeros(2),0;order=3)
    @test w.coefficients[2,3]==w.scales[1]^2
    @test w.defect==0
    s = curved_graph_system()
    c = parameterize_equilibrium_manifold(s.f,s.x0,s.p;order=4,auto_rescale=false)
    @test c.coefficients[2,:]==[0,0,1,0,-1]
    @test s.graph(1//4)-15//256==1//4352
    @test s.graph(.25)-evaluate_chart(c,.25)[2] ≈ 1/4352
    @test chart_tangent(c,.25)[:,1] ≈ [1,7/16]
    e = invariance_defect(c,s.f,s.p;radius=.25,n_test=9)
    @test e.complete && e.total==e.omitted_taylor==7/4^6+2/4^8
    b = verify_chart_contraction(c,s.f,s.p;radius=1//3000,domain=1//4,
         df_bound=r->3//16+4*(1//16+1//256+r))
    @test b.verified && b.exact
    @test b.Y==73//294912 && b.C==1//3 && b.q==10907//72000
    @test b.margin==-488077//13824000000
    @test !verify_chart_contraction(c,s.f,s.p;radius=1//5000,domain=1//4,df_bound=1).verified
    shrunk = parameterize_equilibrium_manifold(s.f,s.x0,s.p;order=4)
    @test shrunk.defect<c.defect && shrunk.scales[1]<1
    forced = (x,p)->[-x[1],-2x[2]+x[1]^2]
    r = parameterize_equilibrium_manifold(forced,zeros(2),0;side=:stable,order=3,auto_rescale=false)
    @test only(r.resonances).tau==1
    @test r.internal_poly[2,index_of(r.multi_indices,(2,0))]==1
    @test r.defect==0
    j = (x,p)->[-x[1]+x[2],-x[2]+x[1]^2]
    J = parameterize_equilibrium_manifold(j,zeros(2),0;side=:stable,order=4,auto_rescale=false)
    @test J.internal_poly[1,3]==1
    @test invariance_defect(J,j,0;radius=.01,n_test=4).interior < 1e-13
    l = lorenz_system()
    for x in (l.plus,l.minus)
        chart = parameterize_equilibrium_manifold(l.f,x,l.p;order=6,jacobian=l.jacobian)
        @test chart.eigenvalues[1] ≈ 0.0939556239646855+10.19450522092785im
        @test chart.eigenvectors[:,2] ≈ conj.(chart.eigenvectors[:,1])
        @test evaluate_chart(chart,[0,0]) ≈ x
        @test invariance_defect(chart,l.f,l.p;radius=.02,n_test=5).total < 1e-11
    end
end

@testset "Fourier transport and a compatible resonance" begin
    s = twisted_cycle_system()
    nf = floquet_normal_form(s.f,s.hbm,s.p;n_modes=13)
    @test nf.cover==2 && nf.omega≈1/2
    @test nf.seam_residual<1e-12 && nf.frame_residual<1e-12 && nf.inverse_residual<1e-12
    @test sort(real.(nf.multipliers)) ≈ sort([s.multipliers;1])
    @test_throws ArgumentError floquet_normal_form(s.f,s.hbm,s.p;double_cover=false)
    for side in (:stable,:unstable)
        c = parameterize_periodic_manifold(s.f,nf,s.p;side,order=4,auto_rescale=false)
        @test c.parity_signs==[-1]
        @test c.parity_leakage<1e-13
        @test evaluate_chart(c,π+.3,.1) ≈ evaluate_chart(c,.3,-.1)
        @test maximum(abs,c.coefficients[:,:,3:end])<1e-12
        @test size(chart_tangent(c,.3,.01))==(3,2)
        e = invariance_defect(c,s.f,s.p;radius=.1,n_test=9)
        @test e.flow_error<1e-10 && e.total<1e-10
    end
    r = resonant_counterexample_system()
    nf = floquet_normal_form(r.f,r.hbm,r.p;n_modes=13)
    a = parameterize_periodic_manifold(r.f,nf,r.p;order=8,side=:stable,
                                       scales=[.5,1.],auto_rescale=false)
    @test nf.cover==1
    @test only(a.resonances).compatible
    @test only(a.resonances).alpha==[2,0]
    @test evaluate_chart(a,0.,[.1,.2]) ≈ [r.radius(.1),0.,.2] atol=1e-12
    e = invariance_defect(a,r.f,r.p;radius=.1,n_test=9)
    @test !e.complete && e.flow_error<1e-11
    @test e.total<1e-10
    # A polynomial limit cycle with a known nonlinear radial chart.
    function limit(x,p)
        a = (1-x[1]^2-x[2]^2)/2
        [a*x[1]-x[2],x[1]+a*x[2],x[3]]
    end
    nf = floquet_normal_form(limit,r.hbm,0;n_modes=13)
    a = parameterize_periodic_manifold(limit,nf,0;order=8,side=:stable,scales=-.5,auto_rescale=false)
    @test evaluate_chart(a,0.,.04)[1] ≈ 1/sqrt(1.04) atol=1e-12
    e = invariance_defect(a,limit,0;radius=.04,n_test=9)
    @test e.complete && e.flow_error<1e-11
    @test e.omitted_taylor>0 && e.interior<1e-12
end

@testset "Launch scales, growth limits and section units" begin
    shear(x,p) = [x[1]+5x[2],3x[2],-2x[3]]
    c = equilibrium_launch_curve(shear,zeros(3),nothing;mode=:lyapunov,radius=0.05)
    M = grow_geodesic_manifold(shear,c,nothing,KrauskopfOsingaAlgorithm(max_radius=.15))
    @test M.kind==:disk && M.status==:complete
    @test topology(M)==(1,1)
    @test maximum(abs,M.metadata[:points][3,:]) < 1e-12
    R = first(M.rings)
    @test size(R.points,2)==24
    @test R.points ≈ hcat(c.(R.launch_coords)...)
    @test maximum(norm,eachcol(R.points)) > 2minimum(norm,eachcol(R.points))
    for (x,t) in zip(eachcol(R.points),R.launch_coords)
        # Independent solution of A'G + GA = I for this shear.
        @test x[1]^2/2 - 5x[1]*x[2]/4 + 29x[2]^2/24 ≈ c.radius^2
        v = c.deriv_fn(t)
        n = x-v*(dot(x,v)/dot(v,v))
        @test dot(n,shear(x,nothing))>0
    end
    ellipse = equilibrium_launch_curve(linear,zeros(3),nothing;mode=:ellipse,radius=.05)
    E = grow_geodesic_manifold(linear,ellipse,nothing,KrauskopfOsingaAlgorithm(max_radius=.05))
    @test E.rings[1].points ≈ hcat(ellipse.(E.rings[1].launch_coords)...)

    fan = equilibrium_launch_curve(radial,zeros(2),nothing;radius=1)
    disk = grow_geodesic_manifold(radial,fan,nothing,
        KrauskopfOsingaAlgorithm(max_radius=1,n_initial=16,delta_max=1))
    plain = section_intersection(disk,x->x[1]-.2)
    small = section_intersection(disk,x->1e-20*(x[1]-.2);atol=0)
    @test size(plain.segments,2)==8
    @test small.segments==plain.segments && small.points≈plain.points
    @test isempty(section_intersection(disk,x->1e-20*(x[1]-.2);atol=1e-18).segments)
    @test_throws ArgumentError section_intersection(disk,x->x[1];atol=-1)
    @test_throws ArgumentError section_intersection(disk,x->0.)
    @test_throws ArgumentError section_intersection(disk,x->Inf)
    fine = KrauskopfOsingaAlgorithm(max_radius=1,n_initial=4,delta_max=1e-5,delta_min=1e-6)
    short = grow_geodesic_manifold(radial,fan,nothing,fine)
    @test short.status==:unresolved && length(short.rings)==1
    P = only(short.rings).points
    @test norm(P[:,1]-P[:,2])>fine.delta_max
    s = rotating_paraboloid_system()
    seed = equilibrium_launch_curve(s.f,s.x0,s.p;radius=.02)
    tight = KrauskopfOsingaAlgorithm(max_radius=.03,min_step=.01,initial_step=.01,
                                     alpha_max=1e-6,strict=false)
    @test grow_geodesic_manifold(s.f,seed,s.p,tight;jacobian=s.jacobian).status==:relaxed
    for bad in (1e-80,1e80)
        @test_throws ArgumentError equilibrium_launch_curve(linear,zeros(Float32,3),0;radius=bad)
        po = twisted_cycle_system(T=Float32)
        @test_throws ArgumentError cycle_launch_curve(po.f,po.hbm,po.p;radius=bad)
    end
    for T in (Double64,BigFloat)
        launch = equilibrium_launch_curve(linear,zeros(T,3),nothing)
        @test launch.radius == one(T)/100
        a = KrauskopfOsingaAlgorithm(max_radius=one(T))
        @test a.initial_step==one(T)/20 && a.min_step==one(T)/100000
        @test a.max_step==a.delta_max==one(T)/5 && a.delta_min==one(T)/200
        @test a.alpha_max==T(2)/5 && a.delta_alpha_max==one(T)/10
    end
end

@testset "Polynomial support, exact operations and the real slice" begin
    t = MultiIndexTable(3,2)
    @test index_of(t,(1,0,1)) < index_of(t,(0,2,0))
    guarded(u,p) = [u[1],-u[2]+(p && iszero(u[1]) ? zero(u[1]) : u[1]^4)]
    for p in (false,true)
        c = parameterize_equilibrium_manifold(guarded,zeros(2),p;order=3,auto_rescale=false)
        b = verify_chart_contraction(c,guarded,p;domain=1//4,radius=1//3000,df_bound=1//8)
        d = invariance_defect(c,guarded,p;radius=.25,n_test=9)
        @test !b.verified && b.exact==!p && d.complete==!p
        if !p
            @test b.Y==1//1280 && b.margin==133//288000
        end
    end
    # The degree test must not sample even branches that cancel algebraically.
    for op in (==, <, >, <=, >=)
        branch(u,p) = [u[1],-u[2]+(op(u[1],0) ? zero(u[1]) : u[1]^4)]
        @test ContinuationManifolds._im_degree(branch,nothing,zeros(2)) < 0
    end
    cancel(u,p) = [u[1],-u[2]+((p*u[1]^2+u[1]^2)-p*u[1]^2)]
    for p in (big(2)^400,2.0^400)
        c = parameterize_equilibrium_manifold(cancel,zeros(2),p;order=3,auto_rescale=false)
        b = verify_chart_contraction(c,cancel,p;domain=1//4,radius=1//3000,df_bound=3//5)
        @test !b.verified
        @test p isa Integer ? (b.exact && b.Y==1//48) : !b.exact
    end
    f(u,p) = [u[1]-u[2],u[1]+u[2],-u[3]+3*(abs2(u[1])+abs2(u[2]))]
    c = parameterize_equilibrium_manifold(f,zeros(3),nothing;order=4,auto_rescale=false)
    R = c.metadata[:realmap]
    for v in ([.2,.1],[-.1,.25])
        u = evaluate_chart(c,v)
        w = real.(R\(c.eigenvalues.*(R*v)))
        @test abs(u[3]-u[1]^2-u[2]^2)<1e-14
        @test norm(chart_tangent(c,v)*w-f(u,nothing))<1e-13
    end
end

@testset "Floquet resolution and multiplicity" begin
    s = twisted_cycle_system()
    low = floquet_normal_form(s.f,s.hbm,s.p;n_modes=5)
    @test low.frame_residual>.1 && low.seam_residual<1e-12
    @test_throws ArgumentError cycle_launch_curve(s.f,s.hbm,s.p;n_modes=5)
    @test cycle_launch_curve(s.f,s.hbm,s.p;n_modes=7).orientation==-1
    hi = twisted_cycle_system(T=BigFloat)
    @test cycle_launch_curve(hi.f,hi.hbm,hi.p;n_modes=7).radius==one(BigFloat)/100
    function repeated(u,p)
        x,y,z = u
        a = (1-x^2-y^2)/2
        [a*x-y,a*y+x,-z]
    end
    nf = floquet_normal_form(repeated,s.hbm,nothing;n_modes=13)
    ids = findall(z->abs(z+1)<1e-11,nf.exponents)
    @test length(ids)==2
    @test abs(dot(nf.V[:,ids[1]],nf.V[:,ids[2]]))<1e-12
    @test max(nf.frame_residual,nf.inverse_residual,nf.seam_residual)<1e-11
end

@testset "Heteroclinic half-lines and matching convention" begin
    setprecision(BigFloat,256) do
        s = cycle_heteroclinic_system(T=BigFloat)
        h = parse(BigFloat,"-0.101205214230119598816263079186488332162737096387400774270391779449880226")
        for sign in (-1,1)
            u = s.profile(sign*log(BigFloat(3)))
            @test abs(log(norm(u[1:2]))-h)<big"1e-65"
        end
    end
    s = cycle_heteroclinic_system()
    @test s.profile(250.) ≈ [cos(125.),sin(125.),1.]
    @test all(isfinite,s.profile(-1000.))
    f(x,p) = [x[1]*(1-x[1]),(2x[1]-1)*x[2]]
    U = parameterize_equilibrium_manifold(f,zeros(2),nothing;order=12,auto_rescale=false)
    S = parameterize_equilibrium_manifold(f,[1.,0.],nothing;side=:stable,order=12,auto_rescale=false)
    prob = ManifoldConnectionProblem(f,U,S,nothing;shell_out=1/8,shell_in=-1/8)
    q = solve_manifold_connection(prob;flight_guess=4.,xi_guess=[],zeta_guess=[])
    @test q.converged && q.mismatch<1e-11
    @test iszero(q.min_singular_value) && length(q.metadata[:gap])==1
end

@testset "Transverse shell matching" begin
    s = cycle_heteroclinic_system()
    @test s.gap_amplitude ≈ .1422019688189287
    a,b = [floquet_normal_form(s.f,h,s.p;n_modes=25) for h in (s.hbm_out,s.hbm_in)]
    su = inv(real(a.V[3,argmax(real.(a.exponents))]))
    ss = -inv(real(b.V[3,argmin(real.(b.exponents))]))
    u = parameterize_periodic_manifold(s.f,a,s.p;order=26,scales=su,auto_rescale=false)
    v = parameterize_periodic_manifold(s.f,b,s.p;side=:stable,order=26,scales=ss,auto_rescale=false)
    q = solve_manifold_connection(s.f,u,v,s.p;shell_out=1/3,shell_in=1/3,
        xi_guess=-log(3)/2+.01,zeta_guess=log(3)/2,flight_guess=s.flight*.99,
        discretization=CollocationDiscretization(20,5))
    @test q.converged && q.min_singular_value>.1
    @test q.mismatch < 1e-11
    @test abs(q.flight_time-2log(3)) < 1e-10
    for (j,sign) in ((1,-1),(size(q.segment.values,2),1))
        x = q.segment.values[:,j]
        @test abs(log(norm(x[1:2]))+.1012052142301196)<1e-10
        @test norm(x-s.profile(sign*log(3))) < 1e-10
    end
    l = eq_to_cycle_system()
    nf = floquet_normal_form(l.f,l.hbm,l.p;n_modes=13)
    u = parameterize_equilibrium_manifold(l.f,l.x0,l.p;order=22,scales=inv(sqrt(2)),auto_rescale=false)
    v = parameterize_periodic_manifold(l.f,nf,l.p;side=:stable,order=13,
        scales=-.5/real(nf.V[1,argmin(real.(nf.exponents))]),auto_rescale=false)
    D = chart_tangent(u,[0,0])
    offset = atan(D[2,1],D[1,1])
    prob = ManifoldConnectionProblem(l.f,u,v,l.p;shell_out=1/3,shell_in=1/9)
    for φ in l.phases
        q = solve_manifold_connection(prob;xi_guess=φ-log(3)/4-offset,zeta_guess=φ+log(3)/4,
                flight_guess=l.flight,discretization=CollocationDiscretization(16,5))
        @test q.converged && q.min_singular_value>.05
        @test q.mismatch<1e-11
        @test abs(q.flight_time-l.flight)<1e-10
        @test abs(q.phase_in-log(3)/4-φ)<1e-9
    end
end

end

