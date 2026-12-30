# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module AtlasTests

# Compile the assertion wrappers cheaply. The numerical package keeps its
# normal optimization level across all four tested scalar types.
Base.Experimental.@optlevel 0

using Test
using LinearAlgebra: I, Diagonal, dot, norm, det, cross
using DoubleFloats: Double64
using WaveContinuation: BEMBordered, DirectBordered, KrylovBordered, MonitorFunction,
                        WeightedMetric, ZeroProblem, evaluate_residual, evaluate_jacobian
using ContinuationManifolds
const CM = ContinuationManifolds

function check_frame(T)
    s = sphere_manifold_problem(;T)
    p,u = s.problem,[s.x0;s.p0]
    Q = compute_tangent_frame(p,u)
    y = T[1//5,1//10]
    ε = 256eps(T)
    @test Q isa Matrix{T}
    @test norm(transpose(Q)*Q-I) < ε
    @test norm(transpose(Q)*u) < ε
    @test abs(chart_curvature(p,u,Q)-sqrt(T(2))) < ε
    @test chart_radius_proposal(T(1)) isa T
    for solver in (BEMBordered(),KrylovBordered())
        r = chart_lift(p,u,Q,y;linear_solver=solver)
        @test r.converged
        @test r.u isa Vector{T}
        @test r.tangent isa Matrix{T}
        @test r.iterations > 0
        @test max(r.residual_norm,r.tangent_residual) < ε
        @test norm(r.u-s.lift(u,Q,y)) < ε
        @test norm(transpose(r.tangent)*r.u) < ε
        @test abs(r.principal_angle-asin(norm(y))) < ε
        @test abs(2r.chord_angle-r.principal_angle) < ε
        @test abs(r.normal_departure-(1-sqrt(1-dot(y,y)))) < ε
        @test issorted(principal_angles(Q,r.tangent))
    end
end

@testset "Local inverse, rank and precision" begin
    for T in (Float32,Float64,Double64,BigFloat)
        check_frame(T)
        for alg in (Atlas2D(radius=T(1)),AtlasKD(3;radius=T(1)))
            @test alg.max_angle == T(π)/6
            @test alg.max_chord_angle == T(π)/9
            @test T(alg.radius_ratio) == T(19)/20
            @test T(alg.geo_tol) == T(1)/10
        end
        # A single algorithm can be reused with seeds of different precision.
        o = Atlas2D().options
        @test CM._atlas_angle(T,o.max_angle,6) == T(π)/6
        @test CM._atlas_angle(T,o.max_chord_angle,9) == T(π)/9
    end
    @test_throws ArgumentError Atlas2D(max_angle=0)
    @test_throws ArgumentError AtlasKD(3;max_chord_angle=big(π)/2)
    @test Atlas2D(max_angle=1//3).max_angle == 1//3
    # The printed factor ordering in Allgower and Georg, p. 236, doubles this rotation.
    Q = [0.0 0;1 0;0 1]
    R = [1.0 -1;1 1]/sqrt(2)
    @test CM._procrustes_align(Q,Q*R).Q ≈ Q
    @test norm(Q*R*R-Q)>1
    @test principal_angles(Q,Q*R) ≈ zeros(2) atol=1e-14
    @test principal_angles(Q,[1.0 0;0 0;0 1]) ≈ [0,π/2]
    p = sphere_manifold_problem().problem
    @test chart_curvature(ManifoldProblem(p.zp,2),[1.,0,0],Q) ≈ sqrt(2) atol=1e-6
    graph = ManifoldProblem(folded_cubic_problem().problem.zp,2)
    @test chart_curvature(graph,zeros(3),compute_tangent_frame(graph,zeros(3))) ≈ sqrt(2) atol=1e-6
    @test chart_lift(p,[1.,0,0],Q,[0.1,0];linear_solver=DirectBordered()).converged
    @test !chart_lift(p,[1.,0,0],Q,[0.2,0];max_displacement=0.001).converged
    @test !chart_lift(p,[1.,0,0],Q,[2.,0];max_iter=2).converged
    @test chart_radius_proposal(0.;max_radius=0.4)==0.4
    @test chart_radius_proposal(0.;parent_radius=0.2)==0.25
    @test_throws ArgumentError chart_radius_proposal(-1.0)
    @test_throws ArgumentError Atlas2D(radius_ratio=2)
    @test_throws ArgumentError AtlasKD(1)
    @test_throws DimensionMismatch continue_manifold(p,[1.,0,0],AtlasKD(3))
    @test_throws DimensionMismatch compute_tangent_frame(p,[1.,0,0,0])
    @test_throws ArgumentError compute_tangent_frame(pillow_manifold_problem().problem,zeros(3))
end

@testset "Column permutation, staged rows and matrix-free actions" begin
    metric = WeightedMetric([4.,9.];param_weight=16.)
    f(x,p) = [x[1]^3+x[1]*x[2]+p]
    jac(x,p) = (reshape([3x[1]^2+x[2],x[1]],1,2),[1.])
    u = [1.,-3,2]
    W = Diagonal([4.,9.,16.])
    ref = [0.5 0.;0. 0.2;0. -0.2]
    p = ManifoldProblem(f,2;jacobian=jac,metric)
    Q = compute_tangent_frame(p,u;reference=ref)
    @test Q ≈ ref
    @test transpose(Q)*W*Q ≈ Matrix{Float64}(I,2,2)
    @test transport_tangent_frame(p,u,ref) ≈ ref
    calls = Ref(0)
    function action(x,p,v,μ)
        calls[]+=1
        return [(3x[1]^2+x[2])*v[1]+x[1]*v[2]+μ]
    end
    zp = ZeroProblem(f;jacobian=(x,p)->error("Assembled Jacobian used"),jvp=action,metric)
    op = ManifoldProblem(zp,2)
    r = chart_lift(op,u,ref,[0.02,0.03];linear_solver=KrylovBordered())
    @test r.converged && calls[]>0
    @test norm(transpose(ref)*W*(r.u-u)-[0.02,0.03])<1e-13
    @test r.u ≈ chart_lift(p,u,ref,[0.02,0.03]).u
    fixed = MonitorFunction(:plane,(x,p)->x[3];active=false,target=0.)
    q = ManifoldProblem((x,p)->[x[1]-p],2;monitors=[fixed])
    Z = compute_tangent_frame(q,zeros(4))
    @test norm(Z[3,:])<1e-10
    @test norm(Z[1,:]-Z[4,:])<1e-10
    @test_throws ArgumentError ManifoldProblem(q.zp,2;domain=DomainBox(:plane=>(0,1)))
    @test_throws ArgumentError DomainBox(1=>(1,0))
    @test_throws ArgumentError DomainBox(1=>(0,Inf))
    @test_throws ArgumentError DomainBox(0=>(0,1))
    @test_throws ArgumentError DomainBox(typemax(UInt)=>(0,1))
    @test boundary_distances(DomainBox(1=>(0,1),:p=>(0,3)),u,p)==[1.,0.,2.,1.]
    @test !in_domain(DomainBox(1=>(0,0.5)),u,p)
    bad = DomainBox(9=>(1,2))
    @test_throws ArgumentError boundary_distances(bad,zeros(3),nothing)
    @test_throws "Coordinate index 9" in_domain(bad,zeros(3),nothing)
    @test_throws ArgumentError continue_manifold(p,u,Atlas2D(domain_box=bad))
end

@testset "Jacobian columns and bilinear directions" begin
    f(x,p) = [x[1]+p, x[2]+x[3]^2+p^2]
    J(x,p) = [1. 0. 0.; 0. 1. 2x[3]]
    H(x::AbstractVector{T},p::T,v::AbstractVector{T},μ::T,
      w::AbstractVector{T},ν::T) where T = T[0,2(v[3]*w[3]+μ*ν)]
    u = zeros(4)
    for jp in ([1.,0.],reshape([1.,0.],2,1))
        p = ManifoldProblem(f,2;jacobian=(x,y)->(J(x,y),jp),second_derivative=H)
        Q = compute_tangent_frame(p,u)
        @test norm(hcat(J(u,0.),vec(jp))*Q) < 1e-14
        @test chart_curvature(p,u,Q) ≈ sqrt(5.)
    end
    invalid = ManifoldProblem(f,2;jacobian=(x,y)->(J(x,y),ones(1,2)))
    @test_throws DimensionMismatch compute_tangent_frame(invalid,u)
end

@testset "Clipped cells own all retained coordinates" begin
    for (cell,clip,n) in ((init_enclosing_polygon(0.8),clip_polygon,[1.,0.]),
                          (init_enclosing_cube(3,0.8),clip_polytope,ones(3)))
        original = copy.(cell.vertices)
        for bound in (0.4,1.0,4.0)
            child = clip(cell,n,bound,1)
            @test all(v !== w for v in child.vertices for w in cell.vertices)
            retained = findfirst(v->v in original,child.vertices)
            @test !isnothing(retained)
            child.vertices[retained][1] = 42.
            @test cell.vertices == original
        end
    end
end

@testset "Atlas help and printed examples" begin
    examples = joinpath(@__DIR__,"..","docs","examples")
    for (file,width) in (("first.jl",72),("tut_atlas_waves.jl",76))
        @test maximum(textwidth,eachline(joinpath(examples,file))) <= width
    end
    @test occursin("@cite:Sutherland1974",string(@doc clip_polygon))
    @test occursin("Figures 3.14",string(@doc atlas_mesh))
end

@testset "Clipping and power geometry" begin
    p = init_enclosing_polygon(1.)
    d = init_enclosing_cube(2,1.)
    @test length(p.active_vertices)==length(d.active_vertices)==4
    @test p.exposed_arcs==[(0.,2π)]
    @test length(init_enclosing_polygon(1.;sides=7).vertices)==7
    @test_throws ArgumentError init_enclosing_polygon(1.;scale=1)
    @test all(norm(v)<=1+eps() for v in [[i,j]/sqrt(2) for i in (-1,1),j in (-1,1)])
    @test CM._atlas_power(2.,1.,1.)==2
    @test CM._atlas_power(0.5,1.,1.2) ≈ -19/200
    @test CM._atlas_power(1.,1.,0.5)==7/8
    @test_throws ArgumentError clip_polygon(p,[1.,0],0.,3)
    @test_throws ArgumentError clip_polytope(d,[1.,0],-0.1,3)
    p1 = clip_polygon(p,[1.,0],0.5,1)
    @test first(p1.exposed_arcs)[1] ≈ π/3
    @test first(p1.exposed_arcs)[2] ≈ 5π/3
    @test count(==(1),p1.edge_supports)==1
    for (i,(a,b)) in enumerate((([1.,0.],0.625),([0.,1.],0.625),([-1.,0.],0.625),
                               ([0.,-1.],0.625),([1.,1.],1.25),([1.,0.],0.625),
                               ([1.,-2.],0.4)))
        p = clip_polygon(p,a,b,i)
        d = clip_polytope(d,a,b,i)
        @test length(p.vertices)==length(d.vertices)
        @test all(v->any(z->norm(v-z)<1e-12,d.vertices),p.vertices)
        @test all(v->dot(a,v)<=b+1e-14,p.vertices)
        @test length(d.edges)==length(p.vertices)
        if i==4
            @test isempty(p.active_vertices) && isempty(d.active_vertices) && isempty(p.exposed_arcs)
            @test polytope_volume(d) ≈ 25/16
        elseif i==6
            @test count(ids->1 in ids && 6 in ids,p.vertex_supports)==2
        end
    end
    cube = init_enclosing_cube(3,0.8)
    @test length(cube.vertices)==8 && length(cube.edges)==12
    @test length(cube.active_vertices)==8
    @test all(length(Iv)==3 for Iv in cube.incidences)
    @test all(v->all(cube.A*v .<= cube.b),cube.vertices)
    @test polytope_volume(cube) ≈ 8
    cut = clip_polytope(cube,ones(3),1.,7)
    @test (length(cut.vertices),length(cut.edges),size(cut.A,1))==(7,12,7)
    @test count(ids->length(ids)==4,cut.incidences)==3
    @test polytope_volume(cut) ≈ 20/3
    again = clip_polytope(cut,ones(3),1.,8)
    @test length(again.edges)==12 && polytope_volume(again)≈20/3
    @test_throws ArgumentError clip_polytope(cube,ones(3),1.,2;max_vertices=6)
    @test_throws ArgumentError init_enclosing_cube(20,1.)
    @test length(init_enclosing_cube(4,1.).edges)==32
end

function check_closed(m,χ)
    @test isempty(m.metadata[:boundary_facets])
    @test iszero(m.metadata[:nonmanifold_facets])
    @test iszero(m.metadata[:skipped])
    @test n_vertices(m)-n_cells(m)÷2==χ
    @test n_cells(m)>0 && all(==(:triangle),m.kinds)
end
function area(m)
    s = zero(eltype(m.points))
    for j in 1:n_cells(m)
        ids = cell_vertices(m,j)
        p,q,r = (m.points[:,i] for i in ids)
        s += norm(cross(q-p,r-p))/2
    end
    return s
end
arclength(line) = sum(norm,diff(line))

@testset "Closed surfaces, seams, levels and budgets" begin
    s = sphere_manifold_problem()
    p,u = s.problem,[s.x0;s.p0]
    mini = continue_manifold(p,u,Atlas2D(max_charts=3))
    @test mini.status==:max_charts && length(mini.charts)==3
    @test !isempty(mini.metadata[:frontier])
    @test_throws ArgumentError atlas_mesh(mini;mode=:dual)
    a = continue_manifold(p,u,Atlas2D())
    b = continue_manifold(p,s.x0,s.p0,AtlasKD(2))
    @test a.status==b.status==:exhausted
    @test a.edges==b.edges
    @test all(norm(i.center-j.center)<1e-11 for (i,j) in zip(a.charts,b.charts))
    @test all(isempty(c.active_vertices) for c in a.cells)
    @test all(j in chart_neighbors(a,i) && i in chart_neighbors(a,j) for (i,j) in a.edges)
    @test locate_chart(a,u)==1
    @test isnothing(locate_chart(a,-2u))
    @test all(!isnothing(locate_chart(a,[cos(t),sin(t),0.])) for t in 0:0.05:2π)
    for mode in (:dual,:primal)
        m = atlas_mesh(a;mode,vertex_fields=Dict(:height=>last))
        check_closed(m,2)
        @test area(m) ≈ 4π rtol=(mode===:dual ? 0.04 : 0.01)
        @test m.vertex_fields[:height]==m.points[3,:]
    end
    check_closed(atlas_mesh(b),2)
    line = only(extract_levelset(a,last,0.).polylines)
    @test first(line)==last(line)
    @test arclength(line) ≈ 2π rtol=0.002
    @test maximum(abs(last(v)) for v in line)<1e-11
    @test isempty(extract_levelset(a,last,2).polylines)
    s = sphere_manifold_problem(center=[1.,0,0])
    a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D())
    @test a.status==:exhausted && !isnothing(locate_chart(a,zeros(3)))
    check_closed(atlas_mesh(a),2)
    s = torus_manifold_problem()
    a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D())
    @test a.status==:exhausted
    m = atlas_mesh(a)
    check_closed(m,0)
    @test area(m) ≈ s.area rtol=0.005
    check_closed(atlas_mesh(a;mode=:dual),0)
    lines = extract_levelset(a,last,0).polylines
    @test length(lines)==2 && all(first(v)==last(v) for v in lines)
    @test sort(arclength.(lines)) ≈ [3π,5π] rtol=0.002
    s = pillow_manifold_problem()
    a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D())
    @test a.status==:exhausted
    @test all(norm(s.radial(c.center)-c.center)<1e-11 for c in a.charts)
    @test minimum(c.radius for c in a.charts)<maximum(c.radius for c in a.charts)
    check_closed(atlas_mesh(a),2)
end

@testset "Contours in observable units" begin
    box = DomainBox(1=>(-0.3,0.3),2=>(-0.3,0.3))
    p = ManifoldProblem((x,y)->[y],2;jacobian=(x,y)->(zeros(1,2),[1.]),domain=box)
    a = continue_manifold(p,zeros(3),Atlas2D(radius=0.2,max_charts=150,adapt_radius=false))
    base = extract_levelset(a,u->u[1]-0.02,0.)
    line = only(base.polylines)
    @test base.metadata[:segments] == length(line)-1 == 22
    @test arclength(line) ≈ 0.6
    for factor in (1e-20,1e20)
        result = extract_levelset(a,u->factor*(u[1]-0.02),0.)
        @test length(result.polylines)==1
        @test result.metadata[:segments]==base.metadata[:segments]
        @test isempty(result.metadata[:flat_triangles])
        @test maximum(norm.(only(result.polylines).-line)) <= eps()
        @test result.metadata[:tolerance] ≈ factor*base.metadata[:tolerance]
    end
    flat = extract_levelset(a,u->3.,3.)
    @test isempty(flat.polylines) && isempty(flat.metadata[:isolated])
    @test flat.metadata[:flat_triangles] == collect(1:n_cells(atlas_mesh(a)))
    @test iszero(flat.metadata[:tolerance])
    @test isempty(extract_levelset(a,u->1e-20,0.).metadata[:flat_triangles])
    tiny = extract_levelset(a,u->1e-20,0.;atol=1e-20)
    @test tiny.metadata[:tolerance] == 1e-20
    @test tiny.metadata[:flat_triangles] == flat.metadata[:flat_triangles]
    for tol in (-1.,NaN,Inf)
        @test_throws ArgumentError extract_levelset(a,first,0.;atol=tol)
    end
    @test_throws ArgumentError extract_levelset(a,u->NaN,0.)
end

@testset "Domain walls, nearby sheets and the cubic cusp" begin
    cyl = ManifoldProblem((x,p)->[(x[1]-1)^2+x[2]^2-1],2;
        jacobian=(x,p)->(reshape([2*(x[1]-1),2x[2]],1,2),[0.]),
        second_derivative=(u,v,w)->[2*dot(v[1:2],w[1:2])],
        monitors=[MonitorFunction(:angle,(x,p)->atan(p,x[1]+0.2))],
        domain=DomainBox(:angle=>(-0.5,0.5)))
    a = continue_manifold(cyl,[2.,0.,0.],Atlas2D())
    @test a.status==:domain_boundary
    @test !isempty(a.boundary_charts) && !isempty(a.metadata[:boundary_hits])
    @test all(in_domain(cyl.domain,c.center,cyl;tol=1e-12) for c in a.charts)
    m = atlas_mesh(a)
    @test area(m) ≈ (24π/5)*tan(0.5) rtol=0.002
    @test length(m.metadata[:boundary_curves])==2
    @test all(abs(abs(atan(p[3],p[1]+0.2))-0.5)<1e-10 for line in m.metadata[:boundary_curves] for p in line)
    corner = DomainBox(1=>(0,1),:p=>(0,1))
    m = atlas_mesh(continue_manifold(cyl,[1.,-1.,0.],Atlas2D(domain_box=corner)))
    @test area(m) ≈ π rtol=0.005
    @test length(m.metadata[:boundary_curves])==1
    p = ManifoldProblem((x,p)->[p^2-1e-6],2;domain=DomainBox(1=>(-1,1),2=>(-1,1)))
    for v in (-0.001,0.001)
        a = continue_manifold(p,[0.,0.,v],Atlas2D(radius=0.4))
        @test isnothing(locate_chart(a,[0.1,0.,-v]))
        m = atlas_mesh(a)
        @test all(isapprox(y,v;atol=1e-11) for y in m.points[3,:])
        @test area(m) ≈ 4
    end
    s = folded_cubic_problem()
    a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D())
    @test a.status==:domain_boundary
    @test all(!isnothing(locate_chart(a,[w,-1.,0.])) for w in -1:1)
    result = extract_fold_curves(a)
    @test length(result.curves)==1
    @test norm(only(result.cusps)) < 1e-7
    @test maximum(norm(u-s.fold(first(u))) for u in only(result.curves)) < 1e-7
    @test isempty(result.metadata[:rank_zero])
end

@testset "Three-sphere and tetrahedral cells" begin
    s = sphere_manifold_problem(3)
    a = continue_manifold(s.problem,s.x0,s.p0,AtlasKD(3;radius=0.4,adapt_radius=false))
    @test a.status==:exhausted
    @test all(isempty(c.active_vertices) for c in a.cells)
    @test all(!isnothing(locate_chart(a,[cos(t),0.,sin(t),0.])) for t in 0:0.15:2π)
    for mode in (:primal,:dual)
        m = atlas_mesh(a;mode)
        @test all(==(:tetra),m.kinds) && n_cells(m)>0
        @test isempty(m.metadata[:boundary_facets])
        @test m.metadata[:nonmanifold_facets]==m.metadata[:skipped]==0
        F = m.metadata[:full_points]
        @test size(F,1)==4
        volume = 0.
        for j in 1:n_cells(m)
            v = F[:,cell_vertices(m,j)]
            E = v[:,2:4].-v[:,1]
            volume += sqrt(max(det(transpose(E)*E),0))/6
        end
        @test volume ≈ 2π^2 rtol=(mode===:primal ? 0.06 : 0.2)
    end
end

@testset "Wave reference ranges and scaled seeds" begin
    s = crapper_sheet_problem()
    @test iszero(s.exact(0,1)[2])
    for (A,λ) in ((1,1),(-1,1),(-0.1,1),(0.1,0),(0.1,-1),(Inf,1),
                   (NaN,1),(0.2,Inf),(0.2,NaN))
        @test_throws ArgumentError s.exact(A,λ)
    end
    narrow = crapper_sheet_problem(T=Float32)
    @test_throws ArgumentError narrow.exact(prevfloat(1.),1)
    @test_throws ArgumentError narrow.exact(0.1,1e-80)
    @test_throws ArgumentError narrow.exact(0.1,1e80)
    for b in (1f25,-1f25)
        seed = kawahara_two_mode_seed(1f25,b)
        @test all(z->z isa Float32 && isfinite(z),values(seed))
        # Evaluate the unscaled projected equations in wider arithmetic.
        a64,b64 = Float64(seed.a),Float64(b)
        β = (3+b64-a64^2/(2b64))/15
        L = 1-β-b64
        c = sqrt(L^2+2(a64^2+b64^2))
        @test seed.beta ≈ β rtol=4eps(Float32)
        @test seed.c ≈ c rtol=4eps(Float32)
        @test seed.m ≈ (L-c)/2 rtol=4eps(Float32)
    end
    @test all(isfinite,values(kawahara_two_mode_seed(1f-5,nextfloat(0f0))))
    @test_throws ArgumentError kawahara_two_mode_seed(floatmax(Float32),1f0)
    @test_throws ArgumentError kawahara_two_mode_seed(1f-25,1f-25)
end

@testset "Nonlinear waves" begin
    s = crapper_sheet_problem()
    for A in (0.05,0.2,0.3)
        u,v = s.exact(A,1.),s.exact(A,2.)
        @test u[1]^2*u[4] ≈ v[1]^2*v[4]
        @test u[2]/u[4] ≈ v[2]/v[4]
        @test crapper_profile(A,2.,0.).y-crapper_profile(A,2.,0.5).y ≈ v[2]
        @test norm(evaluate_residual(s.problem.zp,v[1:3],v[4]))<1e-13
    end
    a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D())
    @test a.status==:domain_boundary && length(a.charts)>1
    @test all(c.center≈s.exact(c.center[3],c.center[4]) for c in a.charts)
    @test_throws ArgumentError kawahara_two_mode_seed(0.,1.)
    for branch in (-1,1)
        a0 = 0.01
        b = branch*a0/sqrt(2)
        s = kawahara_two_mode_seed(a0,b)
        @test s.beta ≈ 1/5
        @test abs(s.c*s.m+s.m^2+(a0^2+b^2)/2)<1e-14
        cases = [kawahara_wilton_problem(N;sign=branch) for N in (2,4,8)]
        tail = [norm(v.tail([v.x0;v.p0])) for v in cases]
        @test tail[1]>tail[2]>tail[3]
        @test cases[1].tail([cases[1].x0;cases[1].p0]) ≈ [a0*b,b^2/2]
        @test abs(cases[2].x0[end]-cases[3].x0[end]) < abs(s.c-cases[3].x0[end])
        for v in cases
            @test norm(evaluate_residual(v.problem.zp,v.x0,v.p0))<1e-13
            @test v.p0 ≈ 1/5
        end
        v = cases[end]
        u = v.reference(1e-5)
        @test u[3]/u[2] ≈ branch/sqrt(2) atol=1e-4
        @test (u[end-1]-4/5)/u[2] ≈ -branch/sqrt(2) atol=1e-4
        J,jp = evaluate_jacobian(v.problem.zp,v.x0,v.p0)
        @test jp[2] ≈ a0
        @test norm(hcat(J,jp)*compute_tangent_frame(v.problem,[v.x0;v.p0])) < 1e-10
        a = continue_manifold(v.problem,v.x0,v.p0,Atlas2D(radius=0.004,max_charts=100))
        @test a.status==:domain_boundary && length(a.charts)>2
        @test all(sign(c.monitor_values[:b])==branch for c in a.charts)
    end
end

end # module
