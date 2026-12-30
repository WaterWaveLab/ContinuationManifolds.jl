# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module TorusMeshTests

using Test
using LinearAlgebra: I, dot, norm
using ContinuationManifolds
using DoubleFloats: Double64
using WaveOrbits: OrbitSegment, PeriodicOrbit, CollocationDiscretization, mesh_base_grid
using WaveContinuation: PALC

function check_shift_precision(T)
    n = 7
    h,r = T(1)/9,sqrt(T(2))-one(T)
    α = 2T(π)
    F = fourier_shift_matrix(n,r)
    D = fourier_shift_derivative(n,r)
    D2 = fourier_shift_derivative(n,r;order=2)
    e = 200eps(T)
    @test eltype(D) == eltype(D2) == eltype(F) == T
    @test norm(fourier_shift_matrix(n,zero(T))-I,Inf)<e
    @test norm(F'-fourier_shift_matrix(n,-r),Inf)<e
    @test norm(F*fourier_shift_matrix(n,h)-fourier_shift_matrix(n,r+h),Inf)<e
    for k in -3:3
        x = [cis(α*k*T(j)/n) for j in 0:n-1]
        y = cis(α*k*r).*x
        @test norm(F*x-y,Inf)<e
        @test norm(D*x-im*α*k*y,Inf)<32e
        @test norm(D2*x+(α*k)^2*y,Inf)<512e
    end
    @test_throws ArgumentError fourier_shift_matrix(6,h)
    @test_throws ArgumentError fourier_shift_derivative(7,h;order=3)
    @test norm(fourier_shift_matrix(6,T(1)/12;allow_even=true)*T[1,-1,1,-1,1,-1])<e
    @test eltype(crossing_mnls_torus(;T).guess)==T
end

@testset "Fourier translation in turns" begin
    for T in (Float32,Float64,Double64,BigFloat)
        check_shift_precision(T)
    end
end

function check_torus_parent()
    Ω = sqrt(2)-1
    function field(x,s)
        h = s-x[1]^2-x[2]^2
        k = 1-x[3]^2-x[4]^2
        [h*x[1]-Ω*x[2],Ω*x[1]+h*x[2],k*x[3]-x[4],x[3]+k*x[4]]
    end
    disc = CollocationDiscretization(6,5)
    ts = mesh_base_grid(disc.mesh)
    U = hcat([[0.,0.,cospi(2t),sinpi(2t)] for t in ts]...)
    po = PeriodicOrbit(OrbitSegment(disc.mesh,U,2π,0.))
    seed = neimark_sacker_torus_seed(field,po,0.01;n_angles=5,amplitude=0.1)
    @test seed.rotation ≈ Ω atol=1e-7
    @test seed.info.defect < 1e-12
    @test length(seed.V_modes)==5
    p = TorusCollocationProblem(field,4;n_angles=5,discretization=disc)
    s = solve_torus_collocation(p,seed.segments_guess,0.01;rotation=seed.rotation)
    @test s.converged
    @test norm(first(s.segments).values[1:2,1]) ≈ 0.1 atol=1e-7
    @test s.period ≈ 2π atol=1e-7
end

# A separate integration provides a reduced Langford cycle, avoiding dependence
# on a rounded period from the example in Dankowicz and Schilder, Section 9.2.
function check_langford_strip()
    b = langford_torus_system()
    h = 0.01
    f(x) = b.reduced(x)
    x = [0.3,0.4]
    hits = Float64[]
    path = [x]
    for i in 1:16000
        k1 = f(x)
        k2 = f(x+h/2*k1)
        k3 = f(x+h/2*k2)
        k4 = f(x+h*k3)
        y = x+h/6*(k1+2k2+2k3+k4)
        if x[2]<0.7<=y[2]
            push!(hits,i-1+(0.7-x[2])/(y[2]-x[2]))
        end
        push!(path,y)
        x = y
    end
    P = h*(hits[end]-hits[end-1])
    @test 5 < P < 6
    function embedding(a,t)
        u = hits[end-1]+mod(a,2π)*P/(2π*h)
        j = floor(Int,u)
        v = path[j+1]+(u-j)*(path[j+2]-path[j+1])
        [v[1]*cos(t),v[1]*sin(t),v[2]]
    end
    n = 13
    disc = CollocationDiscretization(4,4)
    p = TorusCollocationProblem(b.f,3;discretization=disc,n_angles=n)
    guess = ContinuationManifolds._torus_guess(embedding,disc,n,b.period/P,b.period,b.b)
    sol = solve_torus_collocation(p,guess,b.b;rotation=b.period/P,tol=1e-10)
    @test sol.converged
    @test sol.period ≈ b.period atol=5e-5
    @test sol.rotation ≈ b.period/P atol=5e-4
end

function check_torus_strips()
    b = coupled_stuart_landau_torus(discretization=CollocationDiscretization(6,5))
    s = solve_torus_collocation(b.problem,b.segments,b.parameter;rotation=b.rotation)
    @test s.converged
    @test s.residual_norm < 1e-11
    @test norm(s.phase_residuals)<1e-12
    @test s.period ≈ b.period atol=1e-8
    @test s.rotation ≈ b.rotation atol=1e-8
    K = torus_surface_grid(s;na=11,nb=6)
    @test size(K)==(4,11,6)
    @test K[:,4,3] ≈ b.K(6π/11,2π/3) atol=1e-7
    br = continue_torus_collocation(b.problem,s,PALC(step=0.01,max_steps=2))
    @test length(br)==3
    @test br[end].parameter>b.parameter
    @test all(v->v.converged && abs(v.rotation-v.parameter)<1e-8,br)
    @test all(v->v.residual_norm<1e-10,br)
    a = torus_atlas_problem(b.problem2p,s)
    y = vcat(s.metadata[:packed],b.coupling)
    @test a.dim==2
    @test norm(a.zp.residual(y,s.parameter),Inf)<1e-11
    A,p = a.zp.jacobian(y,s.parameter)
    @test size(A)==(length(y)-1,length(y))
    @test length(p)==size(A,1)
    y[1] += 0.02
    @test norm(last(a.zp.jacobian(y,s.parameter))[1:4])>0
    @test norm(first(a.zp.jacobian(y,s.parameter))[:,end])>0
    st = torus_stability(s,b.problem;attempt_reduction=true,n_steps=250)
    @test length(st.transfer_eigenvalues)==10
    @test st.lyapunov_exponents ≈ b.exponents atol=4e-6
    @test all(abs.(st.dominant_radii./b.multipliers .- 1).<3e-5)
    @test st.bifurcation_candidate==:none
    @test st.metadata[:tangent_defect]<1e-7
    @test st.reducible==:reduced
    mesh = torus_mesh(s;na=10,nb=12,projection=torus_projection)
    @test euler_characteristic(mesh)==0
    @test_throws ArgumentError torus_mesh(s)
end
torus_projection(x) = [(2+x[3]/2)*x[1],(2+x[3]/2)*x[2],x[4]/2]

function check_forced_strip()
    disc = CollocationDiscretization(4,4)
    n = 5
    function f(x,p,t)
        u,v = x[1]-cos(t),x[2]
        g = 1-u^2-v^2
        [g*u-p*v-sin(t),g*v+p*u]
    end
    K(a,t) = [cos(a)+cos(t),sin(a)]
    guess = ContinuationManifolds._torus_guess(K,disc,n,0.3,2π,0.3)
    prob = TorusCollocationProblem(f,2;n_angles=n,discretization=disc,forcing_period=2π)
    s = solve_torus_collocation(prob,guess,0.3;rotation=0.3)
    @test s.converged
    @test s.rotation ≈ 0.3 atol=1e-5
    @test length(s.phase_residuals)==1
    pf = TorusCollocationProblem(f,2;n_angles=n,discretization=disc,forcing_period=2π,
        fixed_rotation=s.rotation)
    sf = solve_torus_collocation(pf,s.segments,0.305)
    @test sf.converged
    @test sf.parameter ≈ 0.3 atol=1e-7
end

function check_strip_directions(T)
    disc = CollocationDiscretization(3,3;T)
    b = coupled_stuart_landau_torus(;T,n_angles=3,discretization=disc)
    s = solve_torus_collocation(b.problem,b.segments,b.parameter;rotation=b.rotation)
    @test s.converged
    backward = PALC(step=T(1)/200,max_steps=2,direction=-1)
    minus = continue_torus_collocation(b.problem,s,backward)
    plus = continue_torus_collocation(b.problem,s,backward;direction=1)
    @test length(minus)==length(plus)==3
    @test minus[end].parameter<s.parameter<plus[end].parameter
    @test all(v->v.converged && v.parameter isa T,minus)
    @test all(v->v.converged && v.parameter isa T,plus)
    if T===Float32
        fixed = TorusCollocationProblem(b.f,4;discretization=disc,n_angles=3,
            jacobian=b.jacobian,param_jacobian=b.param_jacobian,
            fixed_rotation=s.rotation,extra_param=b.coupling)
        seed = solve_torus_collocation(fixed,s.segments,b.parameter+T(1)/128)
        @test seed.converged
        curve = continue_torus_collocation(fixed,seed,backward)
        @test length(curve)==3
        @test all(v->v.converged && v.rotation==s.rotation,curve)
        @test curve[end].metadata[:extra_param] != seed.metadata[:extra_param]
        # The retry must also refuse a rank-deficient initial system.
        singular(x,p) = (Float32[1 1;1 1],zeros(Float32,2))
        @test isnothing(ContinuationManifolds._tstrip_tangent(singular,zeros(T,2),zero(T),1))
    end
    # Opposite perturbations relax more slowly than equal perturbations.
    D = -2T[1 b.coupling;b.coupling 1]
    for (rate,v) in zip(b.exponents,(T[1,-1],T[1,1]))
        @test D*v==rate*v
    end
end

function check_empty_targets()
    T = Double64
    b = standard_map(;T,n_angles=7)
    @test isempty(b.problem.targets)
    @test b.map(T[1//4,0],one(T))[2] ≈ inv(2T(π))
    s = solve_map_torus(b.problem,b.guess,T(1)/10;rotation=b.rotation)
    @test s.converged && s.metadata[:iterations]>0
    @test s.residual_norm isa T && eltype(s.values)===T
    sweep = continue_map_torus(b.problem,s,T[1//8,1//5])
    @test length(sweep)==3
    @test all(v->v.converged && v.metadata[:iterations]>0 && v.parameter isa T,sweep)

    # Let Newton correct a perturbed rotation as well as the invariant circle.
    r = sqrt(T(3))-1
    R = T[cospi(2r) -sinpi(2r);sinpi(2r) cospi(2r)]
    circle = MapTorusProblem((z,p)->(1+p-sum(abs2,z))*(R*z),2)
    seed = hcat([T[cospi(T(2j)/7),sinpi(T(2j)/7)] for j in 0:6]...)
    free = solve_map_torus(circle,seed./5,T(1)/25;rotation=r+T(1)/1000,
                           free_rotation=true,dealias_pad=3)
    @test free.converged && free.metadata[:iterations]>0
    @test free.rotation isa T && free.rotation ≈ r

    a = coupled_stuart_landau_torus(;T,n_angles=3,coupling=0,
        discretization=CollocationDiscretization(3,3;T))
    grid = [2T(π)*i/5 for i in 0:4]
    K = reshape(hcat([a.K(x,y) for y in grid for x in grid]...),4,5,5)
    p = FlowTorusProblem(a.f,4)
    @test isempty(p.targets)
    z = solve_flow_torus(p,K.*(T(101)/100),a.parameter;omega=a.omega)
    @test z.converged && z.metadata[:iterations]>0
    @test z.residual_norm isa T && eltype(z.values)===T
    @test z.values ≈ K rtol=100sqrt(eps(T))
end

function check_scalar_immersion()
    a = 2π .* (0:4) ./ 5
    K = reshape([sin(x)+sin(y) for x in a,y in a],1,5,5)
    s = solve_flow_torus(FlowTorusProblem((x,p)->zero(x),1),K,0.;omega=(1e-16,1e-16))
    d = torus_spectral_diagnostics(s)
    @test s.converged && s.residual_norm<1e-14
    @test iszero(d.sigma_min) && d.status==:unresolved
    @test hasproperty(s,:residual_norm) && !hasproperty(s,:sigma_min)
    @test all(k->hasproperty(d,k),(:delta,:strip_widths,:sobolev_tail,:sigma_min,:status))
end

@testset "Sheared trajectory strips, startup and surface adapter" begin
    check_torus_strips()
    check_strip_directions(Float32)
    check_strip_directions(Float64)
    check_torus_parent()
    check_langford_strip()
    check_forced_strip()
end


function check_direct_tori()
    θ = 2π*(sqrt(2)-1)
    R = [cos(θ) -sin(θ);sin(θ) cos(θ)]
    radial(z,p) = (1+p-dot(z,z))*(R*z)
    p = MapTorusProblem(radial,2)
    K = hcat([[cospi(2j/9),sinpi(2j/9)] for j in 0:8]...)
    s = solve_map_torus(p,0.19K,0.04;rotation=θ/(2π)+0.001,free_rotation=true,dealias_pad=4)
    @test s.converged
    @test s.values ≈ 0.2K atol=1e-10
    @test s.rotation ≈ θ/(2π)
    @test torus_spectral_diagnostics(s).sigma_min ≈ 0.2
    @test torus_stability(s,p;n_steps=60).dominant_radii ≈ [0.92] atol=1e-10
    b = standard_map(n_angles=81)
    a = solve_map_torus(b.problem,b.guess,0.;rotation=b.rotation)
    @test a.converged
    @test norm(a.modes[:,2:end])<1e-12
    branch = continue_map_torus(b.problem,a,0.1:0.1:0.9)
    @test length(branch)==10
    @test all(x->x.converged && norm(x.unfolding)<1e-11,branch)
    fits = [torus_spectral_diagnostics(x) for x in branch[6:end]]
    @test all(x->all(>(0),x.strip_widths),fits)
    @test all(diff([x.delta for x in fits]).<0)
    @test fits[end].sobolev_tail>fits[1].sobolev_tail
    @test fits[end].status==:unresolved
    @test_throws ArgumentError torus_mesh(a)
    for b in (crossing_mnls_torus(),bichromatic_gravity_wave_torus())
        t = solve_flow_torus(b.problem,b.guess,0.;omega=b.omega)
        @test t.converged
        @test t.residual_norm<1e-14
        @test t.frequencies ≈ b.omega
        @test iszero(t.unfolding)
        @test torus_spectral_diagnostics(t).sigma_min>0
        t1 = solve_flow_torus(b.problem,1.001b.guess,0.;omega=b.omega.*1.001)
        @test t1.converged
        @test t1.frequencies ≈ b.omega rtol=1e-8
        @test norm(t1.unfolding)<1e-11
        @test t1.values ≈ b.guess atol=1e-9
    end
    @test crossing_mnls_torus().E ≈ (4sqrt(2)-5)/14
    @test bichromatic_gravity_wave_torus().rotation ≈ sqrt(5)/4
end

# Check all stored decimals by an independent forward recurrence for the
# seventh return and its two derivative columns. No nonlinear solve is used.
function check_logistic_centres()
    b = delayed_logistic_map(T=BigFloat)
    for z in (b.lower,b.upper)
        x,y,r = z
        a,c = one(r),zero(r)
        h,d = zero(r),one(r)
        for j in 1:7
            a,h,c,d = r*((1-y)*a-x*c),r*((1-y)*h-x*d),a,h
            x,y = r*x*(1-y),x
        end
        @test max(abs(x-z[1]),abs(y-z[2])) < big"2e-30"
        @test abs((1-a)*(1-d)-h*c) < big"2e-29"
    end
end

function check_resonances()
    b = delayed_logistic_map()
    P = ArnoldTongueProblem(b.map,1,7;jacobian=b.jacobian,center=b.center)
    for (z,side,slope) in ((b.lower,:lower,-0.5473473255402116),
                          (b.upper,:upper,0.2841126090790645))
        v = locate_resonance_fold(P,z[1:2].+[1e-5,0.],[z[3]-1e-5,0.])
        @test v.converged
        @test v.simple && v.nondegenerate && v.primitive
        @test v.winding ≈ 1
        @test v.beta[1] ≈ z[3] atol=2e-11
        @test v.slope ≈ slope atol=2e-8
        @test v.side==side
        @test minimum(abs.(v.multipliers .- 1))<1e-10
        curve = continue_arnold_tongue(P,v.state,v.beta;max_steps=2,step=0.001)
        @test curve.converged
        @test length(curve.parameters)==3
        @test curve.parameters[end][2]>0
        @test curve.metadata[:slopes][1] ≈ slope atol=2e-8
    end
    for z in (b.lower,b.upper)
        u = 1-1/z[3]
        fixed = solve_resonant_cycle(P,[u,u],[z[3],0.])
        @test !fixed.primitive && !fixed.converged
    end
    q = 3
    mapfn(z,β) = [z[1]+2π/q+β[1]+β[2]*sin(q*z[1])]
    jac(z,β) = reshape([1+q*β[2]*cos(q*z[1])],1,1)
    circle = ArnoldTongueProblem(mapfn,1,q;jacobian=jac)
    @test solve_resonant_cycle(circle,[0.01],[0.,0.1]).converged
    for sign in (-1,1)
        v = locate_resonance_fold(circle,[-sign*π/(2q)+0.001],[sign*0.099,0.1])
        @test v.converged
        @test v.beta[1] ≈ sign*0.1 atol=1e-10
        @test v.slope ≈ sign atol=1e-8
        c = continue_arnold_tongue(circle,v.state,v.beta;max_steps=2,step=0.01)
        @test c.converged
        @test all(v->abs(v[1]-sign*v[2])<1e-10,c.parameters)
    end
    @test_throws ArgumentError ArnoldTongueProblem(mapfn,2,4)
end

function check_cocycles()
    r = sqrt(2)-1
    B(t) = exp(0.12cos(t))
    f(t) = reshape([0.8B(t+2π*r)/B(t)],1,1)
    a = 2π.*(0:16)./17
    A = f.(a)
    M = torus_transfer_matrix(A,r)
    @test M*B.(a) ≈ 0.8B.(a) atol=1e-12
    spec = torus_transfer_spectrum(A,r)
    @test !isempty(spec.retained)
    @test minimum(abs.(spec.eigenvalues .- 0.8))<1e-10
    red = reduce_torus_bundle(A,r)
    @test red.reducible==:reduced
    @test only(red.reduced_matrix) ≈ 0.8 atol=1e-11
    @test red.defect<1e-11
    rate = torus_lyapunov_exponents(f,r;period=2)
    @test only(rate.exponents) ≈ log(0.8)/2 atol=1e-4
    @test only(rate.spreads)<0.003
    rot(t) = [cos(t) -sin(t);sin(t) cos(t)]
    R = rot.(a)
    sp = torus_transfer_spectrum(R,r)
    @test all(x->abs(abs(x)-1)<1e-12,sp.eigenvalues)
    @test reduce_torus_bundle(R,r).reducible==:nonreducible
    @test norm(torus_lyapunov_exponents(rot,r).exponents)<1e-13
    @test detect_torus_bifurcation([1.])==:fold
    @test detect_torus_bifurcation([-1.])==:doubling
    @test detect_torus_bifurcation([cis(0.7)])==:neimark_sacker
end

function check_ambiguous_cycles()
    for X in ([0. -1 -1;0 1 -1], [1. -1 0;0 0 -1], [1e-16 -1 -1;0 1 -1])
        A = X[:,[2,3,1]]/vcat(X,ones(1,3))
        p = ArnoldTongueProblem((x,b)->A*vcat(x,1.),1,3;
            center=zeros(2),jacobian=(x,b)->A[:,1:2])
        v = solve_resonant_cycle(p,X,[0.,0.])
        @test v.primitive && v.residual_norm<1e-12
        @test isnan(v.winding) && !v.winding_ok && !v.converged
    end
    X = [1. -1 0;0 0 -1]
    A = X[:,[2,3,1]]/vcat(X,ones(1,3))
    p = ArnoldTongueProblem((x,b)->A*vcat(x,1.),1,3;
        angle_fn=x->atan(x[2],x[1]),jacobian=(x,b)->A[:,1:2])
    v = solve_resonant_cycle(p,X,[0.,0.])
    @test isnan(v.winding) && !v.winding_ok && !v.converged

    # A small but well-separated regular triangle and its reverse both have a winding.
    for sign in (-1,1)
        θ = sign*2π/3
        R = [cos(θ) -sin(θ);sin(θ) cos(θ)]
        q = ArnoldTongueProblem((x,b)->R*x,sign,3;center=(0,0),jacobian=(x,b)->R)
        u = solve_resonant_cycle(q,[1e-6,0.],[0.,0.])
        @test u.converged && u.winding≈sign
    end
end

function check_sampled_rotation()
    # A periodic sine polynomial interpolates the same five rotation samples.
    θ = 2π .* (0:4) ./ 5
    v = [0.,2π/5,4π/5,-4π/5,-2π/5]
    a = [2dot(v,sin.(k.*θ))/5 for k in 1:2]
    r = sqrt(2)-1
    w = 2π*r
    rot(t) = [cos(t) -sin(t);sin(t) cos(t)]
    F(t) = rot(sum(a[k]*sin(k*t) for k in 1:2))
    B(t) = rot(imag(sum(a[k]*cis(k*t)/(cis(k*w)-1) for k in 1:2)))
    @test maximum(t->norm(F(t)*B(t)-B(t+w)),range(0,2π,length=100))<1e-13
    @test maximum(t->norm(F(t)-rot(t)),θ)<1e-14
    assumed = reduce_torus_bundle(rot.(θ),r)
    @test assumed.reducible==:nonreducible && assumed.metadata[:rotation_model_assumption]
    alias = reduce_torus_bundle(F.(θ),r;detect_rotation_model=false)
    @test alias.reducible==:unresolved && !alias.metadata[:rotation_model_assumption]
    @test isnothing(alias.reduced_matrix)
end

@testset "Lifted maps and two-frequency waves" begin
    check_direct_tori()
    check_empty_targets()
    check_scalar_immersion()
end
@testset "Two boundaries of a resonance" begin
    check_logistic_centres()
    check_ambiguous_cycles()
    check_resonances()
end
@testset "Normal cocycles" begin
    check_cocycles()
    check_sampled_rotation()
end


function mesh_roundtrip(m)
    for (writer,reader) in ((write_ply,read_ply),(write_obj,read_obj),(write_vtu,read_vtu))
        io = IOBuffer()
        writer==write_vtu ? writer(io,m;include_normals=true) : writer(io,m)
        seekstart(io)
        a = reader(io)
        @test a.points==m.points && eltype(a.points)==eltype(m.points)
        @test a.connectivity==m.connectivity
        @test a.offsets==m.offsets
        @test a.kinds==m.kinds
        @test a.normals==m.normals
    end
end

function check_geometry()
    b = crossing_mnls_torus()
    s = solve_flow_torus(b.problem,b.guess,0.0;omega=b.omega)
    proj(x) = torus_projection([x[1]/b.s,-x[2]/b.s,x[3]/(2b.s),-x[4]/(2b.s)])
    err = [1.,1.]
    for n in (8,16,32)
        m = torus_mesh(s;projection=proj,na=n,nb=n)
        a = mesh_diagnostics(m)
        @test (a.n_vertices,a.n_edges,a.n_cells)==(n^2,3n^2,2n^2)
        @test a.closed && a.orientable && a.normal_consistency
        @test a.euler_characteristic==0 && a.genus==1
        @test isempty(a.self_intersections)
        @test a.min_triangle_area>0 && isempty(a.degenerate_cells)
        @test a.n_boundary_loops==a.n_pinched_vertices==a.n_nonmanifold_edges==0
        newerr = abs.([a.area/(4π^2)-1,a.signed_volume/π^2-1])
        @test all(0 .< newerr .< err/3)
        err = newerr
        if n==8
            mesh_roundtrip(m)
            q = torus_mesh(s;projection=proj,na=n,nb=n,faces=:quad,
                fields=Dict(:amplitude=>x->x[1],:order=>collect(1:n^2)))
            @test q.vertex_fields[:order]==collect(1:n^2)
            @test q.vertex_fields[:amplitude][1]≈s.values[1,1,1]
            @test all(v->norm(v)≈1,eachcol(q.normals))
            g = mesh_diagnostics(q)
            @test (g.n_edges,g.n_cells,g.genus)==(2n^2,n^2,1)
            @test g.area ≈ a.area
            mesh_roundtrip(torus_mesh(s;projection=proj,na=n,nb=n,faces=:quad))
        end
    end
    @test err[1]<0.006 && err[2]<0.013
    P = [0. 1 0 0;0 0 1 0;0 0 0 1]
    F = [1 1 2 3;3 2 3 1;2 4 4 4]
    m = surface_mesh(P,F)
    @test mesh_volume(m) ≈ 1/6
    @test mesh_area(m) ≈ (3+sqrt(3))/2
    @test euler_characteristic(m)==2
    mesh_roundtrip(m)
    v = ManifoldMesh(P,collect(1:4),[4],[:tetra];cell_fields=Dict(:level=>[2.]))
    @test euler_characteristic(v)==1
    @test mesh_volume(v) ≈ 1/6
    @test mesh_area(v) ≈ mesh_area(m)
    @test mesh_diagnostics(v).closed
    buf = IOBuffer()
    write_vtu(buf,v)
    seekstart(buf)
    @test read_vtu(buf).cell_fields==v.cell_fields
    F[:,1] = reverse(F[:,1])
    flip = surface_mesh(P,F;compute_normals=false)
    @test !mesh_diagnostics(flip).orientable
    @test mesh_diagnostics(flip).can_orient
    @test mesh_volume(surface_mesh(P,F;orient_outward=true)) ≈ 1/6
    patch = surface_mesh(Float32.(P[:,1:3]),reshape(1:3,3,1))
    @test length(only(boundary_edges(patch).loops))==4
    @test mesh_diagnostics(patch).n_boundary_edges==3
    @test_throws ArgumentError mesh_volume(patch)
    mesh_roundtrip(patch)
    pinch = surface_mesh(hcat(P[:,1:3],-P[:,2:3]),[1 1;2 4;3 5])
    @test mesh_diagnostics(pinch).pinched_vertices==[1]
    cut = [0. 2 0 0.5 0.5 0.5;0 0 2 0.2 0.2 1.;0 0 0 1 -1 0]
    @test mesh_diagnostics(surface_mesh(cut,reshape(1:6,3,2))).self_intersections==[(1,2)]
    overlap = hcat(P[:,1:3],P[:,1:3].+reshape([0.1,0.1,0.],3,1))
    @test mesh_diagnostics(surface_mesh(overlap,reshape(1:6,3,2))).self_intersections==[(1,2)]
    @test_throws ArgumentError surface_mesh(P,reshape([1,2,1],3,1))
    @test_throws DimensionMismatch surface_mesh(P,reshape([1,2,3],1,3))
    attr = surface_mesh(P,reshape(m.connectivity,3,:);vertex_fields=Dict(:pressure=>collect(1.:4.)))
    for (writer,reader) in ((write_ply,read_ply),(write_vtu,read_vtu))
        io = IOBuffer()
        writer(io,attr)
        seekstart(io)
        @test reader(io).vertex_fields==attr.vertex_fields
    end
    @test_throws ArgumentError write_obj(IOBuffer(),attr)
    wide = surface_mesh(BigFloat.(P[:,1:3]),reshape(1:3,3,1))
    for writer in (write_ply,write_vtu,write_obj)
        @test_throws ArgumentError writer(IOBuffer(),wide)
        @test isnothing(writer(IOBuffer(),wide;allow_lossy=true))
    end
    mktempdir() do dir
        for (writefmt,readfmt,name) in ((write_ply,read_ply,"a.ply"),(write_obj,read_obj,"a.obj"),
                                        (write_vtu,read_vtu,"a.vtu"))
            path = joinpath(dir,name)
            writefmt(path,m)
            @test readfmt(path).points==m.points
            @test_throws ArgumentError writefmt(path,wide)
            @test readfmt(path).points==m.points
        end
    end
    io = IOBuffer()
    write_vtu(io,m)
    text = String(take!(io))
    @test occursin("0 2 1 0 1 3",text)
    @test occursin(">3 6 9 12<",text)
    @test occursin(">5 5 5 5<",text)
    @test_throws ArgumentError read_vtu(IOBuffer(replace(text,">5 5 5 5<"=>">7 5 5 5<")))
    @test_throws ArgumentError read_vtu(IOBuffer(replace(text,"NumberOfPoints=\"4\""=>"NumberOfPoints=\"7\"")))
    @test_throws ArgumentError read_ply(IOBuffer("ply\nformat binary\n"))
    @test_throws ArgumentError read_obj(IOBuffer("f 1//2 2//3 3//1\n"))
end

function check_shell_measures()
    F = [1 1 2 3;3 2 3 1;2 4 4 4]
    for (T,shift) in ((Float64,1e9),(Float32,1f6))
        P = hcat(zeros(T,3),Matrix{T}(I,3,3))
        for points in (hcat(P,P.+shift),hcat(P.-shift,P))
            m = surface_mesh(points,[F F.+4];orient_outward=true)
            @test mesh_volume(m)===T(1)/3
            @test mesh_diagnostics(m).signed_volume===T(1)/3
            reversed = surface_mesh(points,[F reverse(F,dims=1).+4])
            @test iszero(mesh_volume(reversed))
            @test iszero(mesh_diagnostics(reversed).signed_volume)
        end
        # A smaller inward tetrahedron removes one eighth of the outer volume.
        inside = P./2 .+ T(1)/8
        cavity = surface_mesh([P inside],[F reverse(F,dims=1).+4])
        @test mesh_volume(cavity)===T(7)/48
    end

    P = hcat(zeros(3),Matrix{Float64}(I,3,3))
    G = map(i->i==1 ? 1 : i+3,F)
    points = [P -P[:,2:4]]
    # Reflecting the second shell reverses its orientation.
    faces = [F reverse(G,dims=1)]
    m = surface_mesh(points,faces;compute_normals=false)
    d = mesh_diagnostics(m)
    @test !d.closed && d.pinched_vertices==[1] && isnothing(d.signed_volume)
    @test_throws "Pinched vertex 1" mesh_volume(m)
    @test_throws "Pinched vertex 1" surface_mesh(points,faces;orient_outward=true,compute_normals=false)

    V = [sum(P,dims=2)./4 P -P[:,2:4]]
    C = [vcat(1,F[:,j].+1) for j in 1:4]
    solid = ManifoldMesh(V,vcat(C...,[2,7,6,8]),collect(4:4:20),fill(:tetra,5))
    skin = mesh_diagnostics(solid)
    @test skin.pinched_vertices==[2]
    @test skin.metadata[:skin_vertex_map]==collect(2:8)
    parents = skin.metadata[:skin_face_map]
    @test length(parents)==8
    @test [f.parent_cell for f in parents]==[1,2,3,4,5,5,5,5]
    @test [f.local_face for f in parents]==[1,1,1,1,1,2,3,4]
    @test skin.n_vertices==8 && skin.n_cells==5
end

function check_interchange_headers()
    P = hcat(zeros(Float32,3),Matrix{Float32}(I,3,3))
    m = surface_mesh(P,[1 1 2 3;3 2 3 1;2 4 4 4])
    function malformed(writer,reader,changes)
        io = IOBuffer()
        writer(io,m)
        text = String(take!(io))
        @test reader(IOBuffer(text)).points==P
        for change in changes
            bad = replace(text,change)
            @test bad!=text
            @test_throws ArgumentError reader(IOBuffer(bad))
        end
    end
    malformed(write_ply,read_ply,("element vertex 4"=>"element vertex 4 garbage",
        "element face 4"=>"element face 4 garbage","end_header"=>"oops"))
    malformed(write_obj,read_obj,("# precision Float32"=>"# precision Float32\n# precision Float64",
        "# precision Float32"=>"# precision Float64\n# precision Float32","1//1"=>"1//2"))
    malformed(write_vtu,read_vtu,(" -->"=>" "," -->"=>" --> garbage","<Piece "=>"<Piece !broken ",
        "LittleEndian"=>"Bogus"," byte_order=\"LittleEndian\""=>"",
        "NumberOfPoints=\"4\""=>"NumberOfPoints=\"3\"","Name=\"points\""=>"Name=\"foo\"",
        " NumberOfCells"=>"NumberOfCells","<DataArray "=>"<DataArray !invalid ",
        "<Piece "=>"<Piece NumberOfPoints=\"4\" "))
end

@testset "Periodic mesh topology, geometry and interchange" begin
    check_geometry()
    check_shell_measures()
    check_interchange_headers()
end

end
