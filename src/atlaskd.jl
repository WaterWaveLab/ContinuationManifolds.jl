# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export PolytopeCell, init_enclosing_cube, clip_polytope, polytope_volume,
       AtlasKD, ManifoldAtlasKD, sphere_manifold_problem, torus_manifold_problem,
       pillow_manifold_problem, folded_cubic_problem, crapper_sheet_problem,
       crapper_profile, kawahara_wilton_problem, kawahara_two_mode_seed

"""
    PolytopeCell{T}

Keep both the inequalities `A s ⩽ b` and the extreme points. Each incidence
set lists tight row indices, with chart or boundary labels in `support_ids`.
This is the convex cell of Henderson in
[Krauskopf et al. (2007)](@cite:Krauskopf2007), pp. 80–81.

```jldoctest
julia> using ContinuationManifolds

julia> init_enclosing_cube(3,1.0) isa PolytopeCell{Float64}
true
```
"""
struct PolytopeCell{T<:AbstractFloat}
    A::Matrix{T}
    b::Vector{T}
    support_ids::Vector{Int}
    vertices::Vector{Vector{T}}
    incidences::Vector{Set{Int}}
    edges::Vector{Tuple{Int,Int}}
    radius::T
    half_width::T
    active_vertices::Vector{Int}
end

"""
    init_enclosing_cube(k, radius; scale=5/4, max_vertices=4096)

Build all sign vectors of a cube of half-width `L = scale*radius`.
Both normals on each axis have right-hand side `L`, correcting the lower
inequalities on p. 80 of [Krauskopf et al. (2007)](@cite:Krauskopf2007).
The working sphere lies strictly inside the walls.

```jldoctest
julia> using ContinuationManifolds

julia> c = init_enclosing_cube(3,1.0); (length(c.vertices),length(c.edges))
(8, 12)
```
"""
function init_enclosing_cube(k::Integer,radius::Real;scale=5//4,max_vertices=4096)
    _check_positive_int("k",k;min_val=2)
    _check_positive_int("max_vertices",max_vertices)
    k < 8sizeof(Int)-1 && 1<<k <= max_vertices ||
        throw(ArgumentError("The cube exceeds the vertex budget."))
    r = float(_check_positive_real("radius",radius))
    T = typeof(r)
    L = r*T(scale)
    isfinite(L) && L>r || throw(ArgumentError("Use a finite scale above one."))
    A = zeros(T,2k,k)
    for j in 1:k
        A[2j-1,j],A[2j,j] = one(T),-one(T)
    end
    V = Vector{T}[]
    inc = Set{Int}[]
    edges = Tuple{Int,Int}[]
    for bits in 0:(1<<k)-1
        v,Iv = Vector{T}(undef,k),Set{Int}()
        for j in 1:k
            mask = 1<<(j-1)
            plus = !iszero(bits & mask)
            v[j] = plus ? L : -L
            push!(Iv,plus ? 2j-1 : 2j)
            plus && push!(edges,(bits-mask+1,bits+1))
        end
        push!(V,v)
        push!(inc,Iv)
    end
    return PolytopeCell(A,fill(L,2k),zeros(Int,2k),V,inc,edges,r,L,collect(eachindex(V)))
end

function _atlas_cell_edges(A,inc,τ)
    k = size(A,2)
    result = Tuple{Int,Int}[]
    rows = Int[]
    for i in eachindex(inc), j in 1:i-1
        empty!(rows)
        for a in inc[j]
            a in inc[i] && push!(rows,a)
        end
        length(rows) >= k-1 || continue
        if k == 2 || _generic_qr_pivoted(A[rows,:];rtol=τ).rank == k-1
            push!(result,(j,i))
        end
    end
    return result
end

"""
    clip_polytope(cell, a, b, support_id; tol=nothing, max_vertices=4096)

Intersect a cell with `aᵀs ⩽ b`. Retain vertices on the plane and insert
intersections only on crossing edges. The returned cell owns its vertices
even when the cut removes nothing. The common tight rows must have
rank `k−1` for an edge, extending the rule in Henderson's Fig. 3.3 in
[Krauskopf et al. (2007)](@cite:Krauskopf2007) to nonsimple vertices.

```jldoctest
julia> using ContinuationManifolds

julia> c = init_enclosing_cube(3,0.8); d = clip_polytope(c,ones(3),1.0,7);

julia> (length(d.vertices),length(d.edges))
(7, 12)
```
"""
function clip_polytope(cell::PolytopeCell{T},a::AbstractVector{T},b::T,support_id::Int;
                       tol=nothing,max_vertices=4096) where T
    k = size(cell.A,2)
    n,h = _atlas_plane(a,b,support_id,k)
    τ = _atlas_cut_tol(T,tol)
    δ = τ*cell.half_width
    old = cell.vertices
    d = [dot(n,v)-h for v in old]
    _check_positive_int("max_vertices",max_vertices)
    if maximum(d) < -δ
        length(old) <= max_vertices || throw(ArgumentError("Vertex budget exceeded."))
        return PolytopeCell(copy(cell.A),copy(cell.b),copy(cell.support_ids),
                            copy.(old),copy.(cell.incidences),copy(cell.edges),
                            cell.radius,cell.half_width,copy(cell.active_vertices))
    end
    A = vcat(cell.A,transpose(n))
    rhs = vcat(cell.b,h)
    V = [copy(old[i]) for i in eachindex(old) if d[i]<=δ]
    for (i,j) in cell.edges
        p,q = d[i],d[j]
        (p < -δ && q > δ || q < -δ && p > δ) || continue
        v = old[i]+(p/(p-q))*(old[j]-old[i])
        any(u -> norm(u-v)<=δ,V) || push!(V,v)
        length(V) <= max_vertices || throw(ArgumentError("Vertex budget exceeded."))
    end
    k+1 <= length(V) <= max_vertices ||
        throw(ArgumentError("The cell collapsed or exceeded its vertex budget."))
    inc = Set{Int}[]
    for v in V
        slacks = rhs - A*v
        minimum(slacks) >= -δ || throw(ArgumentError("Infeasible clipped vertex."))
        rows = findall(x -> abs(x)<=δ,slacks)
        length(rows) >= k && (length(rows)==k ||
            _generic_qr_pivoted(A[rows,:];rtol=τ).rank == k) ||
            throw(ArgumentError("Unresolved vertex incidence."))
        push!(inc,Set(rows))
    end
    edges = _atlas_cell_edges(A,inc,τ)
    return PolytopeCell(A,rhs,vcat(cell.support_ids,support_id),V,inc,edges,
                        cell.radius,cell.half_width,_atlas_active(V,cell.radius,τ))
end

function _atlas_polygon_order(V,ids,normal=nothing)
    c = sum(V[i] for i in ids)/length(ids)
    if isnothing(normal)
        return sort(ids;by=i->atan(V[i][2]-c[2],V[i][1]-c[1]))
    end
    a = V[first(ids)]-c
    b = cross(normal,a)
    return sort(ids;by=i->atan(dot(V[i]-c,b),dot(V[i]-c,a)))
end

"""
    polytope_volume(cell)

Compute area or volume by decomposing the convex cell into simplices.
Coincident supporting planes count only once. The result concerns the
polytope, before restriction to the ball in Henderson's construction in
[Krauskopf et al. (2007)](@cite:Krauskopf2007), §3.2.8.

```jldoctest
julia> using ContinuationManifolds

julia> polytope_volume(init_enclosing_cube(3,0.8)) ≈ 8
true
```
"""
function polytope_volume(cell::PolytopeCell{T}) where T
    k,V = size(cell.A,2),cell.vertices
    k in (2,3) || throw(ArgumentError("Volume requires dimension two or three."))
    total = zero(_acc_type(T))
    if k == 2
        ids = _atlas_polygon_order(V,collect(eachindex(V)))
        for i in eachindex(ids)
            total += _atlas_cross(V[ids[i]],V[ids[_atlas_next(i,length(ids))]])
        end
        return T(abs(total)/2)
    end
    seen = Set{Vector{Int}}()
    for j in axes(cell.A,1)
        ids = findall(Iv->j in Iv,cell.incidences)
        (length(ids)<3 || ids in seen) && continue
        push!(seen,ids)
        face = _atlas_polygon_order(V,ids,cell.A[j,:])
        a = V[face[1]]
        for i in 2:length(face)-1
            total += abs(dot(a,cross(V[face[i]],V[face[i+1]])))
        end
    end
    return T(total/6)
end

"""
    AtlasKD(dim; radius=1/4, max_radius=radius, max_charts=2000,
            max_vertices=4096, adapt_radius=true, kwargs...)

Use convex cells of intrinsic dimension `dim ⩾ 2` as in Henderson's covering
algorithm in [Krauskopf et al. (2007)](@cite:Krauskopf2007), §3.2.8.
The other controls have the same units and defaults as `Atlas2D`. The
initial cell always uses a cube. The vertex budget applies per chart.

```jldoctest
julia> using ContinuationManifolds

julia> AtlasKD(3).dim
3
```
"""
struct AtlasKD <: AbstractManifoldAlgorithm
    dim::Int
    options::_AtlasOptions
end
function AtlasKD(dim::Integer;kwargs...)
    a = AtlasKD(_check_positive_int("dim",dim;min_val=2),_atlas_options(;kwargs...))
    a.init_sides == 4 || throw(ArgumentError("A cube has four sides in each coordinate plane."))
    return a
end
Base.getproperty(a::AtlasKD,n::Symbol) = n in (:options,:dim) ? getfield(a,n) :
    _atlas_option(getfield(a,:options),n)
Base.propertynames(::AtlasKD,private::Bool=false) = (:dim,fieldnames(_AtlasOptions)...,:options)

"""
    ManifoldAtlasKD{T}

Store chart centres, full polytope incidence, overlaps, unresolved directions
and the termination status of the covering in
[Krauskopf et al. (2007)](@cite:Krauskopf2007), Fig. 3.32.

```jldoctest
julia> using ContinuationManifolds

julia> ManifoldAtlasKD{Float32} <: AbstractManifoldAtlas{Float32}
true
```
"""
struct ManifoldAtlasKD{T<:AbstractFloat} <: AbstractManifoldAtlas{T}
    problem::ManifoldProblem
    algorithm::AtlasKD
    charts::Vector{ManifoldChart{T}}
    cells::Vector{PolytopeCell{T}}
    edges::Vector{Tuple{Int,Int}}
    boundary_charts::Vector{Int}
    unresolved::Vector{NamedTuple}
    status::Symbol
    metadata::Dict{Symbol,Any}
end
_atlas_dim(a::AtlasKD) = a.dim
_atlas_newcell(a::AtlasKD,r) = init_enclosing_cube(a.dim,r;max_vertices=a.max_vertices)
_atlas_cut(a::AtlasKD,c,n,b,id) = clip_polytope(c,n,b,id;max_vertices=a.max_vertices)
_atlas_finish(::AtlasKD,args...) = ManifoldAtlasKD(args...)

# Reference families keep every physical coordinate in the same packed order
# as the residual. The first three returned values are always problem, x0, p0.
function _atlas_example(prob,u;kwargs...)
    _atlas_validate(prob,u)
    return (;problem=prob,x0=u[1:end-1],p0=last(u),kwargs...)
end

"""
    sphere_manifold_problem(dim=2; center=nothing, radius=1, T=Float64)

Return a sphere of the specified intrinsic dimension, a seed on the first
axis and the near-branch analytic tangent lift. The default centre is zero.
The translated test of [Dankowicz and Schilder (2013)](@cite:Dankowicz2013),
Eq. (13.4), uses centre `[1,0,0]`.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(3); (length(s.x0),s.p0)
(3, 0.0)
```
"""
function sphere_manifold_problem(dim::Integer=2;center=nothing,radius=1,T=Float64)
    k = _check_positive_int("dim",dim;min_val=2)
    o = isnothing(center) ? zeros(T,k+1) : collect(T,center)
    length(o) == k+1 || throw(DimensionMismatch("Wrong sphere centre dimension."))
    r = T(_check_positive_real("radius",radius))
    u = copy(o)
    u[1] += r
    residual(x,p) = [sum(abs2,vcat(x,p)-o)-r^2]
    jac(x,p) = (reshape(2*(x-o[1:end-1]),1,:),[2*(p-o[end])])
    hess(x,p,v,μ,z,ν) = [2*(dot(v,z)+μ*ν)]
    prob = ManifoldProblem(residual,k;jacobian=jac,second_derivative=hess)
    lift(y,Q,s) = o + sqrt(one(T)-dot(s,s)/r^2)*(y-o) + Q*s
    return _atlas_example(prob,u;center=o,radius=r,lift)
end

"""
    torus_manifold_problem(; major_radius=2, minor_radius=1/2, T=Float64)

Return a ring torus with angular parametrization and exact area. Both
radii have the same length unit. The hole tests the frontier in
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Chapter 13.

```jldoctest
julia> using ContinuationManifolds

julia> torus_manifold_problem().area ≈ 4π^2
true
```
"""
function torus_manifold_problem(;major_radius=2,minor_radius=1//2,T=Float64)
    A,b = T(major_radius),T(minor_radius)
    isfinite(A) && A>b>0 || throw(ArgumentError("Require major radius above positive minor radius."))
    param(t,v) = T[(A+b*cos(T(v)))*cos(T(t)),(A+b*cos(T(v)))*sin(T(t)),b*sin(T(v))]
    f(x,p) = [(norm(x)-A)^2+p^2-b^2]
    jac(x,p) = (reshape(2*(1-A/norm(x))*x,1,2),[2p])
    h(x,p,v,μ,z,ν) = [2*((1-A/norm(x))*dot(v,z)+A*dot(x,v)*dot(x,z)/norm(x)^3+μ*ν)]
    prob = ManifoldProblem(f,2;jacobian=jac,second_derivative=h)
    return _atlas_example(prob,param(0,0);param,area=4T(π)^2*A*b)
end

"""
    pillow_manifold_problem(; T=Float64)

Return the quartic surface in [Dankowicz and Schilder (2013)](@cite:Dankowicz2013),
Eq. (13.16), and a radial reference for its regular outer sheet. The
isolated origin fails the rank test.

```jldoctest
julia> using ContinuationManifolds

julia> pillow_manifold_problem().radial([1.0,1.0,1.0]) ≈ ones(3)
true
```
"""
function pillow_manifold_problem(;T=Float64)
    f(x,p) = [sum(y->y^4-y^2,x)+p^4-p^2]
    jac(x,p) = (reshape(4*x.^3-2*x,1,2),[4p^3-2p])
    h(x,p,v,μ,z,ν) = [dot((12*x.^2 .- 2).*v,z)+(12p^2-2)*μ*ν]
    radial(d) = T.(d)*sqrt(sum(abs2,T.(d))/sum(t->t^4,T.(d)))
    return _atlas_example(ManifoldProblem(f,2;jacobian=jac,second_derivative=h),T[1,0,0];radial)
end

"""
    folded_cubic_problem(; T=Float64)

Return the regular graph `p₂ = −w³ − p₁w` in a box on `(w,p₁)`. Its projection
has the cusp and fold parametrization `(−3w²,2w³)`. This tests the loss of
natural coordinates discussed by Henderson in
[Krauskopf et al. (2007)](@cite:Krauskopf2007), Fig. 3.18.

```jldoctest
julia> using ContinuationManifolds

julia> folded_cubic_problem().fold(1) == [1,-3,2]
true
```
"""
function folded_cubic_problem(;T=Float64)
    f(x,p) = [x[1]^3+x[1]*x[2]+p]
    jac(x,p) = (reshape([3x[1]^2+x[2],x[1]],1,2),[one(p)])
    h(x,p,v,μ,z,ν) = [6x[1]*v[1]*z[1]+v[1]*z[2]+v[2]*z[1]]
    domain = DomainBox(1=>(-6//5,6//5),2=>(-3//2,1//2))
    observable(u) = u[2:3]
    prob = ManifoldProblem(f,2;jacobian=jac,second_derivative=h,domain,observable,parameter_name=:p2)
    param(w,p) = T[w,p,-w^3-w*p]
    fold(w) = param(w,-3w^2)
    return _atlas_example(prob,zeros(T,3);param,fold,observable,cusp=zeros(T,3))
end

"""
    crapper_profile(A, λ, α)

Return physical `(x,y)` over one wavelength `0 ⩽ α ⩽ 1` from
[Crapper (1957)](@cite:Crapper1957), Eq. (63). The algebraic parameter
satisfies `abs(A) < 1`. Large values can give self-intersections.

```jldoctest
julia> using ContinuationManifolds

julia> crapper_profile(0.0,2.0,0.5)
(x = 1.0, y = 0.0)
```
"""
function crapper_profile(A::Real,λ::Real,α::Real)
    T = float(promote_type(typeof(A),typeof(λ),typeof(α)))
    a,l,t = T(A),T(_check_positive_real("wavelength",λ)),T(_check_finite_real("phase",α))
    abs(a)<1 || throw(ArgumentError("The capillary parameter must have magnitude below one."))
    s,c = sincos(2T(π)*t)
    D = (one(T)+a*c)^2+(a*s)^2
    return (x=l*(t-2a*s/(T(π)*D)),y=l*(2/T(π)-2*(1+a*c)/(T(π)*D)))
end

"""
    crapper_sheet_problem(; tau=1, lambda0=1, T=Float64)

Return the deep-water pure capillary sheet in order `[speed,height,A,λ]`.
The ratio of surface tension to density is `tau`. The reference length is
`lambda0`. Height is crest to trough as in [Crapper (1957)](@cite:Crapper1957),
Eqs. (59)–(65). The helper `exact(A,λ)` returns a packed point for
`0 ⩽ A < 1` and finite `λ > 0`. The continuation box uses a smaller
amplitude interval. Invalid inputs raise `ArgumentError`.

```jldoctest
julia> using ContinuationManifolds

julia> s = crapper_sheet_problem(); s.exact(0.2,1.5) ≈ [s.x0;s.p0]
true
```
"""
function crapper_sheet_problem(;tau=1,lambda0=1,T=Float64)
    τ,l = T(_check_positive_real("tau",tau)),T(_check_positive_real("lambda0",lambda0))
    C = 2T(π)*τ
    height(a) = 4a/(T(π)*(1-a^2))
    speed2(a,λ) = C*(1-a^2)/((1+a^2)*λ)
    function exact(A,λ)
        a = T(_check_nonneg_real("A",A))
        a < one(T) || throw(ArgumentError("Use a capillary parameter 0 ⩽ A < 1."))
        wave = T(_check_positive_real("wavelength",λ))
        isfinite(wave) && wave > 0 ||
            throw(ArgumentError(lazy"Use a finite positive wavelength in $T."))
        c² = speed2(a,wave)
        c = isfinite(c²) && c² > 0 ? sqrt(c²) : sqrt(speed2(a,one(T)))/sqrt(wave)
        h = wave*height(a)
        isfinite(c) && c > 0 && isfinite(h) ||
            throw(ArgumentError(lazy"Capillary speed or height is out of range for $T."))
        return T[c,h,a,wave]
    end
    f(x,p) = [x[1]^2-speed2(x[3],p),x[2]/p-height(x[3])]
    function jac(x,p)
        c,y,a = x
        return (T[2c 0 4C*a/(p*(1+a^2)^2); 0 1/p -4(1+a^2)/(T(π)*(1-a^2)^2)],
                T[speed2(a,p)/p,-y/p^2])
    end
    domain = DomainBox(3=>(T(1)/20,T(3)/10),:lambda=>(l,2l))
    prob = ManifoldProblem(f,2;jacobian=jac,domain,parameter_name=:lambda,
                           observable=u->u[[3,4,1]])
    return _atlas_example(prob,exact(T(1)/5,3l/2);exact,profile=crapper_profile)
end

"""
    kawahara_two_mode_seed(a, b)

Solve the mean and first two cosine equations for nonzero amplitudes `a,b`.
Return `(m,a,b,c,beta)` on the positive speed branch. The projection of
[Creedon (2026)](@cite:Creedon2026), Eq. (5), omits `ab` and `b²/2` in
modes three and four. The full periodic problem requires further correction.
The seed raises `ArgumentError` if its coefficients exceed the working range.

```jldoctest
julia> using ContinuationManifolds

julia> kawahara_two_mode_seed(0.01,0.01/sqrt(2)).beta ≈ 0.2
true
```
"""
function kawahara_two_mode_seed(a::Real,b::Real)
    T = float(promote_type(typeof(a),typeof(b)))
    a,b = T(a),T(b)
    isfinite(a) && isfinite(b) && !iszero(a) && !iszero(b) ||
        throw(ArgumentError("Both amplitudes must be finite and nonzero."))
    # Separate the exponents so even a²/(30b) need not form a² or a/b.
    x,i = frexp(a)
    y,j = frexp(b)
    beta = (3+b)/15 - ldexp(x*(x/(30y)),2i-j)
    L = 1-beta-b
    r = hypot(a,b)
    c = hypot(L,sqrt(T(2))*r)
    # Rationalize the small root for nonnegative L, without forming r² or L+c.
    m = L>=0 ? -r*((r/c)/(1+L/c)) : L/2-c/2
    isfinite(beta) && isfinite(c) && isfinite(m) && m<0 ||
        throw(ArgumentError(lazy"The two-mode coefficients are out of range for $T."))
    return (;m,a,b,c,beta)
end

# Complex Fourier coefficients of an even real cosine series.
_kw_coeff(x,j,N) = iszero(j) ? x[1] : abs(j)>N ? zero(eltype(x)) : x[abs(j)+1]/2
function _kw_product(x,y,j,N)
    s = zero(eltype(x))
    for l in max(-N,j-N):min(N,j+N)
        s += _kw_coeff(x,l,N)*_kw_coeff(y,j-l,N)
    end
    return j==0 ? s : 2s
end
function _kw_residual(x,p)
    N = length(x)-2
    return [(x[end]-j^2+p*j^4)*x[j+1]+_kw_product(x,x,j,N) for j in 0:N]
end
function _kw_jacobian(x,p)
    N = length(x)-2
    T = eltype(x)
    J = zeros(T,N+1,N+2)
    for j in 0:N
        for l in 0:N
            d = l==0 ? 2*_kw_coeff(x,j,N) :
                _kw_coeff(x,j-l,N)+_kw_coeff(x,j+l,N)
            J[j+1,l+1] = j==0 ? d : 2d
        end
        J[j+1,j+1] += x[end]-j^2+p*j^4
        J[j+1,end] = x[j+1]
    end
    return J,[j^4*x[j+1] for j in 0:N]
end
function _kw_hessian(x,p,v,μ,z,ν)
    N = length(x)-2
    return [(v[end]+μ*j^4)*z[j+1]+(z[end]+ν*j^4)*v[j+1]+2*_kw_product(v,z,j,N)
            for j in 0:N]
end
function _kw_reference(N,a::T,sign) where T
    sign in (-1,1) || throw(ArgumentError("Choose sign +1 or −1."))
    s = kawahara_two_mode_seed(a,sign*a/sqrt(T(2)))
    x = zeros(T,N+2)
    x[1:3] = T[s.m,s.a,s.b]
    x[end] = s.c
    free = [1;3:N+2]
    for it in 1:15
        J = first(_kw_jacobian(x,s.beta))
        step = J[:,free] \ _kw_residual(x,s.beta)
        x[free] .-= step
        norm(step) <= 32eps(T)*max(one(T),norm(x)) && return [x;s.beta]
    end
    throw(ArgumentError("The periodic reference did not converge. Reduce the amplitude."))
end

"""
    kawahara_wilton_problem(N=8; T=Float64, amplitude=1/100, sign=1)

Return the even periodic cosine projection of the model introduced by
[Kawahara (1972)](@cite:Kawahara1972) in the normalization of
[Creedon (2026)](@cite:Creedon2026), Eq. (5). The packed order is
`[mean,q₁,…,q_N,c,β]`. The helper `reference(a,sign)` corrects either resonant
branch at fixed `β = 1/5`. The helper `tail(u)` returns the omitted harmonics.

```jldoctest
julia> using ContinuationManifolds

julia> s = kawahara_wilton_problem(2); s.p0 ≈ 1/5
true
```
"""
function kawahara_wilton_problem(N::Integer=8;T=Float64,amplitude=1//100,sign=1)
    _check_positive_int("N",N;min_val=2)
    reference(a,branch=sign) = _kw_reference(N,T(a),branch)
    tail(u) = [_kw_product(u,u,j,N) for j in N+1:2N]
    observable(u) = u[[length(u)-1,length(u),2]]
    monitors = [MonitorFunction(:a,(x,p)->x[2]),MonitorFunction(:b,(x,p)->x[3])]
    u = reference(amplitude)
    a,b = u[2],u[3]
    domain = DomainBox(:a=>minmax(a/2,2a),:b=>minmax(b/2,2b))
    prob = ManifoldProblem(_kw_residual,2;jacobian=_kw_jacobian,second_derivative=_kw_hessian,
                           domain,monitors,parameter_name=:beta,observable)
    return _atlas_example(prob,u;reference,tail,observable)
end

function _atlas_has_wall(P::PolytopeCell)
    return any(rows -> any(j->P.support_ids[j]<0,rows),P.incidences)
end

_atlas_labels(P::PolytopeCell,i) = unique(P.support_ids[collect(P.incidences[i])])

function _atlas_tetra_flags!(conn,faces,edges,points,owners,a,c,ci,ids,coords,labels)
    w = a.metadata[:weights]
    skipped = 0
    facets = Dict{Int,Vector{Int}}()
    for (l,j) in pairs(ids), h in labels[j]
        h==c.id || push!(get!(facets,h,Int[]),l)
    end
    for (h,local_ids) in sort!(collect(facets);by=first)
        length(local_ids)>=3 || continue
        rows,_ = _atlas_equalities(a,c,c.center,[h])
        n = transpose(c.tangent)*vec(rows)
        order = ids[_atlas_polygon_order(coords,local_ids,n)]
        fi = get!(faces,minmax(c.id,h)) do
            v = sum(points[j] for j in order)/length(order)
            u = _atlas_facepoint(a,c,v,[c.id,h])
            isnothing(u) && throw(ArgumentError("Unable to lift a common facet."))
            _atlas_newpoint!(points,owners,u,c.id)
        end
        for l in eachindex(order)
            i,j = order[l],order[_atlas_next(l,length(order))]
            if length(intersect(labels[i],labels[j])) < 3
                skipped += 1
                continue
            end
            mid = _atlas_midpoint!(edges,points,owners,a,c,labels,i,j)
            for t in (i,j)
                _atlas_orient!(conn,points,[ci,fi,mid,t],c,w) || (skipped+=1)
            end
        end
    end
    return skipped
end

# Resolve ties by pulling the smallest site ID. Enumerate supporting faces
# of the small convex hull in a single tangent coordinate system.
function _atlas_pull_tetra!(conn,points,sites,c,w)
    X = [transpose(c.tangent)*(w .* (points[i]-c.center)) for i in sites]
    tol = 256eps(eltype(w))*maximum(norm,X)
    seen = Set{Vector{Int}}()
    skipped = 0
    for i in 2:length(X),j in i+1:length(X),l in j+1:length(X)
        n = cross(X[j]-X[i],X[l]-X[i])
        norm(n) > tol^2 || continue
        n /= norm(n)
        d = [dot(n,p-X[i]) for p in X]
        minimum(d)<-tol && maximum(d)>tol && continue
        face = findall(y->abs(y)<=tol,d)
        (1 in face || face in seen) && continue
        push!(seen,face)
        ids = sites[_atlas_polygon_order(X,face,n)]
        ids = circshift(ids,1-argmin(ids))
        for m in 2:length(ids)-1
            _atlas_orient!(conn,points,[sites[1],ids[1],ids[m],ids[m+1]],c,w) || (skipped+=1)
        end
    end
    return skipped+isempty(seen)
end

# Cache common dense and operator kernels independently of residual closure
# types. The optional extended scalar types specialize on first use.
for T in (Float32,Float64,BigFloat)
    V,M = Vector{T},Matrix{T}
    Z = typeof(sphere_manifold_problem(;T).problem.zp)
    X = typeof(_atlas_x(zeros(T,3)))
    precompile(_atlas_jac,(Z,V))
    precompile(_atlas_res,(Z,V))
    precompile(evaluate_jvp,(Z,X,T,X,T))
    precompile(principal_angles,(M,M))
    precompile(compute_tangent_frame,(ManifoldProblem,V))
    precompile(chart_lift,(ManifoldProblem,V,M,V))
    precompile(chart_curvature,(ManifoldProblem,V,M))
    for S in (BEMBordered,DirectBordered,typeof(KrylovBordered()))
        precompile(_atlas_correct,(ManifoldProblem,V,M,V,V,T,Int,S,T))
        precompile(_atlas_transport,(ManifoldProblem,V,M,V,S))
    end
end
for (A,C,R) in ((Atlas2D,PolygonCell{Float64},ManifoldAtlas2D{Float64}),
                (AtlasKD,PolytopeCell{Float64},ManifoldAtlasKD{Float64}))
    precompile(continue_manifold,(ManifoldProblem,Vector{Float64},A))
    precompile(_atlas_insert!,(_AtlasRun{Float64,C},Vector{Float64},Matrix{Float64},Int,Float64))
    precompile(_atlas_grow!,(_AtlasRun{Float64,C},))
    precompile(Core.kwcall,(NamedTuple{(:mode,),Tuple{Symbol}},typeof(atlas_mesh),R))
    precompile(atlas_mesh,(R,))
    precompile(_atlas_corners,(R,))
    precompile(locate_chart,(R,Vector{Float64}))
    precompile(_atlas_build_corners,(R,))
end

let T = Float64, R = ManifoldAtlas2D{Float64}
    for example in (torus_manifold_problem,pillow_manifold_problem,folded_cubic_problem,
                    crapper_sheet_problem)
        Z = typeof(example().problem.zp)
        precompile(_atlas_jac,(Z,Vector{T}))
        precompile(_atlas_res,(Z,Vector{T}))
    end
    precompile(_atlas_chord_curvature,(ManifoldProblem,Vector{T},Matrix{T},Vector{T},BEMBordered))
    precompile(_atlas_trace,(R,_AtlasLevel{T},Bool,T,T))
    precompile(_atlas_folds,(_AtlasProjection{R},Bool,T))
    precompile(_kw_reference,(Int,T,Int))
    precompile(polytope_volume,(PolytopeCell{T},))
    precompile(clip_polytope,(PolytopeCell{T},Vector{T},T,Int))
    precompile(clip_polygon,(PolygonCell{T},Vector{T},T,Int))
end
