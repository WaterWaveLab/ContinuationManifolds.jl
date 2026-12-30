# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export PolygonCell, init_enclosing_polygon, clip_polygon, Atlas2D, ManifoldAtlas2D,
       continue_manifold, locate_chart, chart_neighbors, atlas_mesh,
       extract_levelset, extract_fold_curves

"""
    PolygonCell{T}

Store a counterclockwise chart polygon. Each edge starts at the vertex of
the same index. Positive labels denote neighbours, negative labels denote
bounds and zero denotes a temporary wall. The exposed arcs of the working
circle are angular intervals in radians following the construction of
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), §13.3.

```jldoctest
julia> using ContinuationManifolds

julia> init_enclosing_polygon(1.0) isa PolygonCell{Float64}
true
```
"""
struct PolygonCell{T<:AbstractFloat}
    vertices::Vector{Vector{T}}
    edge_supports::Vector{Int}
    vertex_supports::Vector{Set{Int}}
    radius::T
    half_width::T
    active_vertices::Vector{Int}
    exposed_arcs::Vector{Tuple{T,T}}
end

_atlas_cross(a,b) = a[1]*b[2]-a[2]*b[1]
_atlas_next(i,n) = i == n ? 1 : i+1
_atlas_cut_tol(::Type{T},tol) where T = isnothing(tol) ? 64eps(T) : T(_check_nonneg_real("tol",tol))
_atlas_active(v,r,tol) = findall(x -> norm(x) > r*(1+tol),v)
_atlas_power(d,ri,rj) = (d*d+(ri-rj)*(ri+rj))/2

function _atlas_plane(a::AbstractVector{T},b,id,k) where T
    length(a) == k || throw(DimensionMismatch("Inconsistent plane dimension."))
    h = norm(a)
    isfinite(h) && h > 0 && isfinite(b) ||
        throw(ArgumentError("Supply a finite plane with a nonzero normal."))
    (b > 0 || (b == 0 && id < 0)) ||
        throw(ArgumentError("A neighbour cut must leave the centre strictly inside."))
    return a ./ h,b/h
end

# Intersect the angular intervals of the inward half-planes on the circle.
function _atlas_arcs(V,r::T,tol) where T
    period = 2T(π)
    arcs = [(zero(T),period)]
    for i in eachindex(V)
        u,v = V[i],V[_atlas_next(i,length(V))]
        dx,dy = v[1]-u[1],v[2]-u[2]
        t = (dy*u[1]-dx*u[2])/(r*hypot(dx,dy))
        t >= 1-tol && continue
        θ = mod(atan(-dx,dy),period)
        h = acos(clamp(t,-one(T),one(T)))
        for α in (θ-period,θ,θ+period)
            lo,hi = α-h,α+h
            (hi <= 0 || lo >= period) && continue
            out = Tuple{T,T}[]
            for (l,b) in arcs
                l < min(b,lo)-tol && push!(out,(l,min(b,lo)))
                max(l,hi) < b-tol && push!(out,(max(l,hi),b))
            end
            arcs = out
        end
    end
    return arcs
end

"""
    init_enclosing_polygon(radius; sides=4, scale=5/4)

Place a polygon of inradius `scale*radius` around the working disk. The
exterior corners start the frontier as in Henderson's construction in
[Krauskopf et al. (2007)](@cite:Krauskopf2007), p. 109.

```jldoctest
julia> using ContinuationManifolds

julia> length(init_enclosing_polygon(1.0).active_vertices)
4
```
"""
function init_enclosing_polygon(radius::Real;sides=4,scale=5//4)
    r = float(_check_positive_real("radius",radius))
    T = typeof(r)
    n = _check_positive_int("sides",sides;min_val=3)
    L = T(scale)*r
    isfinite(L) && L > r || throw(ArgumentError("Use a finite scale above one."))
    if n == 4
        V = [T[-L,-L],T[L,-L],T[L,L],T[-L,L]]
    else
        ρ = L/cos(T(π)/n)
        V = [ρ .* T[cos(2T(π)*i/n),sin(2T(π)*i/n)] for i in 0:n-1]
    end
    return PolygonCell(V,zeros(Int,n),[Set([0]) for _ in 1:n],r,L,collect(1:n),
                       [(zero(T),2T(π))])
end

"""
    clip_polygon(cell, a, b, support_id; tol=nothing)

Return the portion satisfying `aᵀs ⩽ b` by the edge traversal of
[Sutherland and Hodgman (1974)](@cite:Sutherland1974). The returned cell
owns its vertices even when the cut removes nothing. The intersections
are those of
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Eq. (13.15).
A neighbour requires positive centre slack. A domain wall can pass
through the centre. Relative tolerance defaults to 64 machine epsilons.

```jldoctest
julia> using ContinuationManifolds

julia> p = clip_polygon(init_enclosing_polygon(1.0),[1.,0.],0.5,2);

julia> maximum(first,p.vertices)
0.5
```
"""
function clip_polygon(cell::PolygonCell{T},a::AbstractVector{T},b::T,support_id::Int;
                      tol=nothing) where T
    n,h = _atlas_plane(a,b,support_id,2)
    τ = _atlas_cut_tol(T,tol)
    δ = τ*cell.half_width
    old = cell.vertices
    d = [dot(n,v)-h for v in old]
    if maximum(d) < -δ
        return PolygonCell(copy.(old),copy(cell.edge_supports),copy.(cell.vertex_supports),
                           cell.radius,cell.half_width,copy(cell.active_vertices),copy(cell.exposed_arcs))
    end
    V = Vector{T}[]
    incoming = Int[]
    labels = Set{Int}[]
    function emit(v,edge,ids)
        if !isempty(V) && norm(v-last(V)) <= δ
            union!(last(labels),ids)
        else
            push!(V,copy(v))
            push!(incoming,edge)
            push!(labels,ids)
        end
    end
    for i in eachindex(old)
        j = _atlas_next(i,length(old))
        p,q = old[i],old[j]
        hp,hq = d[i],d[j]
        e = cell.edge_supports[i]
        if (hp > δ) != (hq > δ)
            t = clamp(hp/(hp-hq),zero(T),one(T))
            v = abs(hp)<=δ ? p : abs(hq)<=δ ? q : p + t*(q-p)
            emit(v,hp>δ ? support_id : e,Set([support_id,e]))
        end
        if hq <= δ
            ids = copy(cell.vertex_supports[j])
            abs(hq) <= δ && push!(ids,support_id)
            emit(q,e,ids)
        end
    end
    if length(V)>1 && norm(first(V)-last(V)) <= δ
        union!(first(labels),pop!(labels))
        incoming[1] = pop!(incoming)
        pop!(V)
    end
    length(V)>=3 && sum(_atlas_cross(V[i],V[_atlas_next(i,length(V))]) for i in eachindex(V)) > δ^2 ||
        throw(ArgumentError("The polygon has collapsed."))
    return PolygonCell(V,circshift(incoming,-1),labels,cell.radius,cell.half_width,
                       _atlas_active(V,cell.radius,τ),_atlas_arcs(V,cell.radius,τ))
end

# The two engines differ only in the representation and update of the cells.
struct _AtlasOptions
    radius::Real
    min_radius::Real
    max_radius::Real
    radius_ratio::Real
    max_angle::Union{Nothing,Real}
    max_chord_angle::Union{Nothing,Real}
    geo_tol::Real
    tol::Union{Nothing,Real}
    max_charts::Int
    max_iter::Int
    init_sides::Int
    linear_solver::AbstractBorderedSolver
    adapt_radius::Bool
    domain_box::Union{Nothing,DomainBox}
    max_vertices::Int
end

# Resolve defaults only when the seed supplies the working precision.
function _atlas_angle(::Type{T},value,divisor) where T
    θ = isnothing(value) ? T(π)/divisor : T(value)
    0 < θ < T(π)/2 || throw(ArgumentError("Give angles strictly between zero and π/2."))
    return θ
end

function _atlas_option(o::_AtlasOptions,name)
    value = getfield(o,name)
    if isnothing(value) && name in (:max_angle,:max_chord_angle)
        return _atlas_angle(float(typeof(o.radius)),nothing,name===:max_angle ? 6 : 9)
    end
    return value
end

function _atlas_options(; radius=1//4,min_radius=1//10000,max_radius=radius,
        radius_ratio=19//20,max_angle=nothing,max_chord_angle=nothing,geo_tol=1//10,
        tol=nothing,max_charts=2000,max_iter=20,init_sides=4,linear_solver=BEMBordered(),
        adapt_radius=true,domain_box=nothing,max_vertices=4096)
    for (name,value) in (("min_radius",min_radius),("radius",radius),
                         ("max_radius",max_radius),("geo_tol",geo_tol),
                         ("radius_ratio",radius_ratio))
        _check_positive_real(name,value)
    end
    min_radius<=radius<=max_radius || throw(ArgumentError("Inconsistent radius limits."))
    radius_ratio <= 1 || throw(ArgumentError("The radius ratio must be at most one."))
    isnothing(max_angle) || _atlas_angle(float(typeof(max_angle)),max_angle,6)
    isnothing(max_chord_angle) || _atlas_angle(float(typeof(max_chord_angle)),max_chord_angle,9)
    isnothing(tol) || _check_positive_real("tol",tol)
    _check_positive_int("max_charts",max_charts)
    _check_positive_int("max_iter",max_iter)
    _check_positive_int("init_sides",init_sides; min_val=3)
    _check_positive_int("max_vertices",max_vertices; min_val=4)
    return _AtlasOptions(radius,min_radius,max_radius,radius_ratio,max_angle,max_chord_angle,
        geo_tol,tol,max_charts,max_iter,init_sides,linear_solver,adapt_radius,domain_box,max_vertices)
end

"""
    Atlas2D(; radius=1/4, min_radius=1/10000, max_radius=radius,
            radius_ratio=0.95, max_angle=π/6, max_chord_angle=π/9,
            geo_tol=0.1, tol=nothing, max_charts=2000, max_iter=20,
            init_sides=4, linear_solver=BEMBordered(), adapt_radius=true,
            domain_box=nothing, max_vertices=4096)

Grow a two-dimensional chart cover with the polygon frontier of
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), §13.3. Radii and normal
errors use metric lengths. Angles are in radians. Fixed radius skips the
curvature proposal but retains lift and angle checks. An algorithm box
overrides the problem domain.

```jldoctest
julia> using ContinuationManifolds

julia> Atlas2D(radius=0.2).radius
0.2
```
"""
struct Atlas2D <: AbstractManifoldAlgorithm
    options::_AtlasOptions
end
Atlas2D(;kwargs...) = Atlas2D(_atlas_options(;kwargs...))
Base.getproperty(a::Atlas2D,n::Symbol) = n===:options ? getfield(a,:options) :
    _atlas_option(getfield(a,:options),n)
Base.propertynames(::Atlas2D,private::Bool=false) = (fieldnames(_AtlasOptions)...,:options)

"""
    ManifoldAtlas2D{T}

Collect the chart network of [Dankowicz and Schilder (2013)](@cite:Dankowicz2013),
§13.2, with one polygon per centre. Inspect `status`, `unresolved` and
`boundary_charts` to distinguish a closed cover from a partial run.

```jldoctest
julia> using ContinuationManifolds

julia> ManifoldAtlas2D{Float64} <: AbstractManifoldAtlas{Float64}
true
```
"""
struct ManifoldAtlas2D{T<:AbstractFloat} <: AbstractManifoldAtlas{T}
    problem::ManifoldProblem
    algorithm::Atlas2D
    charts::Vector{ManifoldChart{T}}
    cells::Vector{PolygonCell{T}}
    edges::Vector{Tuple{Int,Int}}
    boundary_charts::Vector{Int}
    unresolved::Vector{NamedTuple}
    status::Symbol
    metadata::Dict{Symbol,Any}
end
_atlas_newcell(a::Atlas2D,r) = init_enclosing_polygon(r;sides=a.init_sides)
_atlas_cut(a::Atlas2D,c,n,b,id) = clip_polygon(c,n,b,id)
_atlas_finish(::Atlas2D,args...) = ManifoldAtlas2D(args...)
_atlas_dim(::Atlas2D) = 2

# A revision stamp makes entries stale as soon as a reciprocal cut is made.
mutable struct _AtlasRun{T,C}
    prob::ManifoldProblem
    alg::AbstractManifoldAlgorithm
    opts::_AtlasOptions
    max_angle::T
    max_chord_angle::T
    box::Union{Nothing,DomainBox}
    w::Vector{T}
    tol::T
    charts::Vector{ManifoldChart{T}}
    cells::Vector{C}
    heap::Vector{Tuple{T,Int,Int,Int}}
    failures::Vector{NamedTuple}
    hits::Vector{NamedTuple}
    retries::Int
end

function _atlas_push!(heap,item)
    push!(heap,item)
    i = length(heap)
    while i>1 && heap[i>>1] < item
        heap[i] = heap[i>>1]
        i >>= 1
    end
    heap[i] = item
end

function _atlas_pop!(heap)
    item = first(heap)
    tail = pop!(heap)
    isempty(heap) && return item
    i = 1
    while 2i<=length(heap)
        j = 2i
        j < length(heap) && heap[j] < heap[j+1] && (j+=1)
        heap[j] <= tail && break
        heap[i] = heap[j]
        i = j
    end
    heap[i] = tail
    return item
end

function _atlas_gradient(key,u::Vector{T},prob) where T
    n = length(u)
    g = zeros(T,n)
    if key isa Integer
        g[_atlas_coordinate(key,u)] = one(T)
    elseif key isa Symbol
        if key == prob.zp.parameter_name
            g[end] = one(T)
        else
            m = only(filter(m->m.name==key && m.active,prob.zp.monitors))
            v,p = evaluate_monitor_derivative(m,u[1:end-1],last(u))
            g = [v;p]
        end
    else
        for j in 1:n
            h = cbrt(eps(T))*max(one(T),abs(u[j]))
            a,b = copy(u),copy(u)
            a[j] += h
            b[j] -= h
            g[j] = (key(a)-key(b))/(2h)
        end
    end
    return g
end

function _atlas_walls(run::_AtlasRun{T},u,Q,r,chart_id=length(run.charts)+1) where T
    box = run.box
    walls = Tuple{Vector{T},T,Int}[]
    isnothing(box) && return walls
    d = boundary_distances(box,u,run.prob)
    for (j,key) in pairs(box.keys)
        g = transpose(Q)*_atlas_gradient(key,u,run.prob)
        norm(g) > 64eps(T) || continue
        for (id,a) in ((2j-1,-g),(2j,g))
            # A linearized inequality can falsely cut off a feasible branch
            # where the observable turns (for example a tangent cylinder wall).
            if d[id] > run.tol && d[id] <= r*norm(g)
                y = _atlas_correct(run.prob,u,Q,(r/norm(g))*a,run.w,run.tol,
                                   run.opts.max_iter,run.opts.linear_solver,T(Inf))
                if y.converged
                    slack = boundary_distances(box,y.u,run.prob)[id]
                    slack > run.tol && continue
                    if slack < 0
                        hit = _atlas_bracket(run,u,Q,(r/norm(g))*a,y.u)
                        if !isnothing(hit)
                            push!(run.hits,(chart=chart_id,bound=hit.id,u=hit.u))
                        end
                    end
                end
            end
            push!(walls,(a,max(d[id],zero(T)),-id))
        end
    end
    return walls
end

function _atlas_cell(run,c)
    P = _atlas_newcell(run.alg,c.radius)
    for (a,b,id) in c.metadata[:walls]
        P = _atlas_cut(run.alg,P,a,b,id)
    end
    return P
end

function _atlas_schedule!(run::_AtlasRun{T},i) where T
    c,P = run.charts[i],run.cells[i]
    c.revision += 1
    if isempty(P.active_vertices)
        c.status = _atlas_has_wall(P) ? :boundary : :interior
        return
    end
    c.status = :active
    best,idx = -one(T),0
    for j in P.active_vertices
        v = P.vertices[j]
        score = norm(v)/c.radius
        if score>best+64eps(T) || (abs(score-best)<=64eps(T) && isless(v,P.vertices[idx]))
            best,idx = score,j
        end
    end
    # Resolve last-bit priority ties by centre ID and then by local coordinate.
    score = round(best/(256eps(T)))*(256eps(T))
    _atlas_push!(run.heap,(score,-i,c.revision,idx))
end
_atlas_has_wall(P::PolygonCell) = any(<(0),P.edge_supports) ||
    any(ids -> any(<(0),ids),P.vertex_supports)

function _atlas_inverse(run::_AtlasRun{T},c,s) where T
    return _atlas_correct(run.prob,c.center,c.tangent,s,run.w,run.tol,
                          run.opts.max_iter,run.opts.linear_solver,T(Inf))
end

function _atlas_witness(run::_AtlasRun{T},a,b,s,t) where T
    # A shared tangent projection alone cannot distinguish close parallel sheets.
    r = _atlas_inverse(run,a,s)
    r.converged || return false
    v = transpose(b.tangent)*(run.w .* (r.u-b.center))
    norm(v) <= b.tested_radius*(1+64eps(T)) || return false
    q = _atlas_inverse(run,b,v)
    q.converged || return false
    δ = 32run.tol*max(one(T),_weighted_norm(r.u,run.w))
    _weighted_norm(q.u-r.u,run.w) <= δ || return false
    back = transpose(a.tangent)*(run.w .* (q.u-a.center))
    return norm(back-s)<=δ && norm(t)<=b.tested_radius*(1+64eps(T))
end

function _atlas_pair(run::_AtlasRun{T},a,b) where T
    Δ = b.center-a.center
    dist = _weighted_norm(Δ,run.w)
    span = a.radius+b.radius
    dist <= span/cos(run.max_chord_angle) || return nothing
    s = transpose(a.tangent)*(run.w .* Δ)
    t = -transpose(b.tangent)*(run.w .* Δ)
    d,e = norm(s),norm(t)
    min(d,e)>run.tol && max(d,e)<span || return nothing
    αmax = run.max_chord_angle
    cone,wide = tan(αmax),tan(min(2αmax,(αmax+T(π)/2)/2))
    height(x,r) = cone*min(x,r)+wide*max(zero(T),x-r)+run.tol
    _weighted_norm(Δ-a.tangent*s,run.w) <= height(d,a.radius) || return nothing
    _weighted_norm(Δ+b.tangent*t,run.w) <= height(e,b.radius) || return nothing
    # Use a common fraction for a witness even when a radius needs regrading.
    α = a.radius/span
    _atlas_witness(run,a,b,α*s,(one(T)-α)*t) || return nothing
    _atlas_witness(run,b,a,(one(T)-α)*t,α*s) || return nothing
    return s,t
end

function _atlas_half(run,P,a,b,s)
    h = _atlas_power(norm(s),a.radius,b.radius)
    return _atlas_cut(run.alg,P,s,h,b.id)
end

function _atlas_rebuild!(run,i)
    c = run.charts[i]
    P = _atlas_cell(run,c)
    for j in c.neighbors
        b = run.charts[j]
        s = transpose(c.tangent)*(run.w .* (b.center-c.center))
        P = _atlas_half(run,P,c,b,s)
    end
    run.cells[i] = P
    _atlas_schedule!(run,i)
end

# A changed radius releases some territory and consumes some. Propagate the
# strict centre condition through every incident edge before rebuilding.
function _atlas_regrade!(run::_AtlasRun{T},i,r) where T
    queue = [i]
    changed = Set{Int}()
    c = run.charts[i]
    c.radius = r
    c.tested_radius = r/T(run.opts.radius_ratio)
    while !isempty(queue)
        a = run.charts[pop!(queue)]
        push!(changed,a.id)
        for j in a.neighbors
            push!(changed,j)
            b = run.charts[j]
            Δ = run.w .* (b.center-a.center)
            d = min(norm(transpose(a.tangent)*Δ),norm(transpose(b.tangent)*Δ))
            cap = hypot(a.radius,T(4)*d/5)
            if b.radius > cap
                b.radius = cap
                b.tested_radius = cap/T(run.opts.radius_ratio)
                push!(queue,j)
            end
        end
    end
    for j in sort!(collect(changed))
        chart = run.charts[j]
        chart.metadata[:walls] = _atlas_walls(run,chart.center,chart.tangent,chart.radius,j)
        _atlas_rebuild!(run,j)
    end
end

function _atlas_insert!(run::_AtlasRun{T},u,Q,parent,r) where T
    o,prob = run.opts,run.prob
    κ = o.adapt_radius ? chart_curvature(prob,u,Q;linear_solver=o.linear_solver) : zero(T)
    if o.adapt_radius
        r = min(r,chart_radius_proposal(κ;radius_ratio=o.radius_ratio,max_angle=run.max_angle,
            max_chord_angle=run.max_chord_angle,geo_tol=o.geo_tol,min_radius=o.min_radius,
            max_radius=o.max_radius))
    end
    id = length(run.charts)+1
    vals = Dict{Symbol,T}(pairs(evaluate_monitors(prob.zp,_atlas_x(u),last(u))))
    vals[prob.zp.parameter_name] = last(u)
    metadata = Dict{Symbol,Any}(:walls=>_atlas_walls(run,u,Q,r))
    c = ManifoldChart(id,u,Q,r,r/T(o.radius_ratio),κ,norm(_atlas_res(prob.zp,u)),parent,
                      0,:active,vals,Int[],metadata)
    pairs_to_cut = Tuple{Int,Vector{T},Vector{T}}[]
    for a in run.charts
        _weighted_norm(a.center-u,run.w) > run.tol || return false
        pair = _atlas_pair(run,a,c)
        isnothing(pair) && continue
        s,t = pair
        push!(pairs_to_cut,(a.id,s,t))
        c.radius = min(c.radius,hypot(a.radius,T(4)*min(norm(s),norm(t))/5))
    end
    parent != 0 && !any(row->first(row)==parent,pairs_to_cut) && return false
    c.tested_radius = c.radius/T(o.radius_ratio)
    for (i,s,t) in pairs_to_cut
        cap = hypot(c.radius,T(4)*min(norm(s),norm(t))/5)
        run.charts[i].radius>cap && _atlas_regrade!(run,i,cap)
    end
    P = _atlas_cell(run,c)
    changes = Tuple{Int,typeof(P)}[]
    for (i,s,t) in pairs_to_cut
        a = run.charts[i]
        P = _atlas_half(run,P,c,a,t)
        old = run.cells[i]
        cut = _atlas_half(run,old,a,c,s)
        cut !== old && push!(changes,(i,cut))
        push!(c.neighbors,i)
    end
    push!(run.charts,c)
    push!(run.cells,P)
    for i in c.neighbors
        push!(run.charts[i].neighbors,id)
    end
    for (i,cut) in changes
        run.cells[i] = cut
        _atlas_schedule!(run,i)
    end
    _atlas_schedule!(run,id)
    return true
end

# Bracket an outward crossing on the actual lifted ray. The boundary
# equalities are imposed again at the shared mesh vertices.
function _atlas_bracket(run::_AtlasRun{T},center,Q,s,trial) where T
    box = run.box
    lo,hi = zero(T),one(T)
    u = center
    d = boundary_distances(box,trial,run.prob)
    id = argmin(d)
    for _ in 1:precision(T)+4
        mid = (lo+hi)/2
        r = _atlas_correct(run.prob,center,Q,mid*s,run.w,run.tol,
                           run.opts.max_iter,run.opts.linear_solver,T(Inf))
        r.converged || return nothing
        d = boundary_distances(box,r.u,run.prob)
        if minimum(d)<0
            id,hi = argmin(d),mid
        else
            lo,u = mid,r.u
        end
        (hi-lo)*norm(s) <= run.tol && break
    end
    return (;id,u,lo)
end

function _atlas_ray_hit!(run::_AtlasRun{T},c,s,trial) where T
    box = run.box
    walls = c.metadata[:walls]
    # Refine a chart rather than adding an unlimited sequence of secant cuts.
    length(walls) < 2length(box.keys)+16 || return false
    hit = _atlas_bracket(run,c.center,c.tangent,s,trial)
    isnothing(hit) && return false
    id,u,lo = hit.id,hit.u,hit.lo
    push!(run.hits,(chart=c.id,bound=id,u=u))
    Q = compute_tangent_frame(run.prob,u;reference=c.tangent)
    G = transpose(c.tangent)*(run.w .* Q)
    a = transpose(G) \ (transpose(Q)*_atlas_gradient(box.keys[cld(id,2)],u,run.prob))
    isodd(id) && (a = -a)
    if dot(a,s) <= run.tol
        a = copy(s)
    end
    push!(walls,(a,min(lo,1-256eps(T))*dot(a,s),-id))
    _atlas_rebuild!(run,c.id)
    return true
end

function _atlas_retry!(run::_AtlasRun{T},c,s,reason) where T
    if c.radius/2 >= T(run.opts.min_radius)
        run.retries += 1
        _atlas_regrade!(run,c.id,c.radius/2)
    else
        c.status = :unresolved
        push!(run.failures,(chart=c.id,s=s,reason=reason))
    end
end

function _atlas_grow!(run::_AtlasRun{T}) where T
    o = run.opts
    while !isempty(run.heap)
        _,negid,rev,j = _atlas_pop!(run.heap)
        c = run.charts[-negid]
        rev == c.revision && c.status === :active || continue
        length(run.charts)>=o.max_charts && break
        v = run.cells[c.id].vertices[j]
        s = (c.radius/norm(v))*v
        y = chart_lift(run.prob,c.center,c.tangent,s;tol=run.tol,max_iter=o.max_iter,
                       linear_solver=o.linear_solver)
        if !y.converged || y.principal_angle>run.max_angle ||
                y.chord_angle>run.max_chord_angle || y.normal_departure>T(o.geo_tol)
            _atlas_retry!(run,c,s,:lift)
        elseif !in_domain(run.box,y.u,run.prob;tol=run.tol)
            _atlas_ray_hit!(run,c,s,y.u) || _atlas_retry!(run,c,s,:domain)
        else
            r = o.adapt_radius ? min(5c.radius/4,T(o.max_radius)) : c.radius
            _atlas_insert!(run,y.u,y.tangent,c.id,r) || _atlas_retry!(run,c,s,:overlap)
        end
    end
end

"""
    continue_manifold(prob, x0, p0, algorithm; tangent=nothing)
    continue_manifold(prob, u0, algorithm; tangent=nothing)

Correct the seed and cover its component by the exterior-vertex method
of Henderson in [Krauskopf et al. (2007)](@cite:Krauskopf2007), pp. 109–110.
The optional tangent fixes the initial orientation. A reciprocal lift verifies
each overlap. The status `:exhausted` means no tested frontier remains.
The status `:domain_boundary` records a physical limit. A budget or failed
direction leaves the status `:max_charts` or `:failed`.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D(max_charts=2));

julia> (length(a.charts),a.status)
(2, :max_charts)
```
"""
function continue_manifold(prob::ManifoldProblem,x::AbstractVector,p::Real,
                           alg::AbstractManifoldAlgorithm;tangent=nothing)
    return continue_manifold(prob,[x;p],alg;tangent)
end
function continue_manifold(prob::ManifoldProblem,u0::AbstractVector,
                           alg::AbstractManifoldAlgorithm;tangent=nothing)
    prob.dim == _atlas_dim(alg) || throw(DimensionMismatch("Wrong algorithm dimension."))
    T = float(eltype(u0))
    u = collect(T,u0)
    _atlas_validate(prob,u)
    o = alg.options
    θ = _atlas_angle(T,o.max_angle,6)
    α = _atlas_angle(T,o.max_chord_angle,9)
    box = isnothing(o.domain_box) ? prob.domain : o.domain_box
    w,tol = _atlas_w(prob,u),_atlas_tol(T,o.tol)
    Q = compute_tangent_frame(prob,u;reference=tangent)
    seed = _atlas_correct(prob,u,Q,zeros(T,prob.dim),w,tol,o.max_iter,o.linear_solver,T(o.radius))
    seed.converged || throw(ArgumentError("Unable to correct the initial point."))
    u = seed.u
    in_domain(box,u,prob;tol) || throw(ArgumentError("The corrected seed lies outside the box."))
    Q = compute_tangent_frame(prob,u;reference=Q)
    C = typeof(_atlas_newcell(alg,T(o.radius)))
    run = _AtlasRun(prob,alg,o,θ,α,box,w,tol,ManifoldChart{T}[],C[],Tuple{T,Int,Int,Int}[],
                    NamedTuple[],NamedTuple[],0)
    _atlas_insert!(run,u,Q,0,T(o.radius))
    _atlas_grow!(run)
    edges = [(c.id,j) for c in run.charts for j in c.neighbors if c.id < j]
    boundary = [c.id for c in run.charts if c.status === :boundary]
    active = [c.id for c in run.charts if c.status === :active]
    status = !isempty(run.failures) ? :failed : !isempty(active) ? :max_charts :
             isempty(boundary) && isempty(run.hits) ? :exhausted : :domain_boundary
    meta = Dict{Symbol,Any}(:weights=>w,:tol=>tol,:domain=>box,:frontier=>active,
                            :boundary_hits=>run.hits,:retries=>run.retries)
    return _atlas_finish(alg,prob,alg,run.charts,run.cells,edges,boundary,run.failures,status,meta)
end

"""
    chart_neighbors(atlas, id)

Return a copy of the reciprocal overlap list of chart `id` as in
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), §13.2.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D(max_charts=2));

julia> chart_neighbors(a,1)
1-element Vector{Int64}:
 2
```
"""
chart_neighbors(atlas::AbstractManifoldAtlas,id::Integer) = copy(atlas.charts[id].neighbors)

"""
    locate_chart(atlas, u; tol=nothing)

Return the nearest chart ID whose inverse lift agrees with the full point,
or `nothing`. The inverse test uses the coordinates of
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Eq. (11.24).

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D(max_charts=1));

julia> locate_chart(a,[s.x0;s.p0])
1
```
"""
function locate_chart(a::AbstractManifoldAtlas{T},u;tol=nothing) where T
    w,ε = a.metadata[:weights]::Vector{T},a.metadata[:tol]::T
    y = collect(T,u)
    δ = isnothing(tol) ? 32ε*max(one(T),_weighted_norm(y,w)) : T(_check_nonneg_real("tol",tol))
    in_domain(a.metadata[:domain],y,a.problem;tol=δ) || return nothing
    best,id = T(Inf),nothing
    for c in a.charts
        d = _weighted_norm(y-c.center,w)
        d < best || continue
        s = transpose(c.tangent)*(w .* (y-c.center))
        norm(s)<=c.tested_radius+δ || continue
        r = _atlas_inverse(a,c,s)
        if r.converged && _weighted_norm(r.u-y,w)<=δ
            best,id = d,c.id
        end
    end
    return id
end
function _atlas_inverse(a::AbstractManifoldAtlas{T},c,s) where T
    return _atlas_correct(a.problem,c.center,c.tangent,s,a.metadata[:weights],a.metadata[:tol],
                          a.algorithm.max_iter,a.algorithm.linear_solver,T(Inf))
end

# Local cuts drive exploration. For the mesh solve the *ambient* power
# equalities on the manifold, so the two sides use exactly the same vertex.
_atlas_labels(P::PolygonCell,i) = collect(P.vertex_supports[i])

function _atlas_equalities(a,c,u::Vector{T},labels) where T
    n = length(u)
    w,box = a.metadata[:weights]::Vector{T},a.metadata[:domain]
    rows = Matrix{T}(undef,length(labels),n)
    rhs = Vector{T}(undef,length(labels))
    for (l,id) in pairs(labels)
        if id>0
            b = a.charts[id]
            Δ = b.center-c.center
            d = _weighted_norm(Δ,w)
            v = (w .* Δ)/d
            rows[l,:] = v
            rhs[l] = _atlas_power(d,c.radius,b.radius)/d-dot(v,u-c.center)
        else
            j = cld(-id,2)
            key = box.keys[j]
            rows[l,:] = _atlas_gradient(key,u,a.problem)
            bound = isodd(-id) ? box.lower[j] : box.upper[j]
            rhs[l] = T(bound)-_atlas_value(key,u,a.problem)
        end
    end
    return rows,rhs
end

# Any unused rows lock motion along the face to the predictor. This also
# gives exact boundary edge midpoints for the barycentric subdivision.
function _atlas_facepoint(a,c,u::Vector{T},ids) where T
    k = a.problem.dim
    ε,w = a.metadata[:tol]::T,a.metadata[:weights]::Vector{T}
    labels = filter(!=(c.id),ids)
    if isempty(labels)
        y = _atlas_inverse(a,c,transpose(c.tangent)*(w .* (u-c.center)))
        return y.converged ? y.u : nothing
    end
    rows,rhs = _atlas_equalities(a,c,u,labels)
    lock = zeros(T,0,length(u))
    if length(labels)!=k
        F = _generic_qr_pivoted(Matrix(transpose(rows*c.tangent)))
        labels = labels[F.perm[1:F.rank]]
        lock = transpose(w .* (c.tangent*F.Q[:,F.rank+1:end]))
        rows,rhs = _atlas_equalities(a,c,u,labels)
    end
    origin = u
    for it in 1:a.algorithm.max_iter
        f = _atlas_res(a.problem.zp,u)
        g = vcat(rhs,lock*(origin-u))
        max(norm(f),norm(g)) <= 4ε && return u
        B = _atlas_border(a.problem,u,vcat(rows,lock),a.algorithm.linear_solver)
        v = _atlas_apply(B,-f,g)
        isnothing(v) && return nothing
        u = u+v
        _weighted_norm(u-c.center,w) <= 2c.tested_radius || return nothing
        rows,rhs = _atlas_equalities(a,c,u,labels)
    end
    return nothing
end

function _atlas_minima(a,c,u::Vector{T}) where T
    w = a.metadata[:weights]::Vector{T}
    τ = 64*(a.metadata[:tol]::T)*max(one(T),_weighted_norm(u,w))
    ds = boundary_distances(a.metadata[:domain],u,a.problem)
    any(d -> d < -τ,ds) && return Int[]
    active = [-i for i in eachindex(ds) if abs(ds[i]) <= τ]
    push!(active,c.id)
    v = u-c.center
    p = _weighted_dot(v,v,w)-c.radius^2
    for b in a.charts
        b.id == c.id && continue
        d2 = zero(_acc_type(T))
        @inbounds for j in eachindex(w)
            d2 += _acc_type(T)(w[j])*(u[j]-b.center[j])^2
        end
        gap = T(d2)-b.radius^2-p
        gap > τ*(c.radius+b.radius) && continue
        if b.id in c.neighbors || _atlas_agrees(a,b,u)
            gap < -τ*(c.radius+b.radius) && return Int[]
            push!(active,b.id)
        end
    end
    return sort!(active)
end

function _atlas_agrees(a,c,u)
    w = a.metadata[:weights]
    s = transpose(c.tangent)*(w .* (u-c.center))
    norm(s) <= 3c.tested_radius/2 || return false
    y = _atlas_inverse(a,c,s)
    return y.converged && _weighted_norm(y.u-u,w) <=
        128a.metadata[:tol]*max(one(eltype(u)),_weighted_norm(u,w))
end

function _atlas_corners(a::AbstractManifoldAtlas{T}) where T
    # A change to any cell invalidates the entire shared incidence table.
    revisions = [c.revision for c in a.charts]
    if get(a.metadata,:mesh_revisions,nothing) == revisions
        return a.metadata[:mesh_corners]::@NamedTuple{points::Vector{Vector{T}},
            labels::Vector{Vector{Int}},incident::Vector{Vector{Int}}}
    end
    corners = _atlas_build_corners(a)
    a.metadata[:mesh_corners] = corners
    a.metadata[:mesh_revisions] = revisions
    return corners
end

function _atlas_build_corners(a::AbstractManifoldAtlas{T}) where T
    k = a.problem.dim
    points = Vector{T}[]
    labels = Vector{Int}[]
    seen = Dict{Vector{Int},Vector{Int}}()
    incident = [Int[] for _ in a.charts]
    w,ε = a.metadata[:weights]::Vector{T},a.metadata[:tol]::T
    function submit(c,ids,guess)
        length(ids) >= k+1 || return
        u = _atlas_facepoint(a,c,guess,ids)
        isnothing(u) && return
        tied = _atlas_minima(a,c,u)
        length(tied)>=k+1 && all(in(tied),ids) || return
        bucket = get!(seen,tied,Int[])
        any(i->_weighted_norm(points[i]-u,w)<=128ε*max(one(T),norm(u)),bucket) && return
        all(j->j<0 || _atlas_agrees(a,a.charts[j],u),tied) || return
        push!(points,u)
        push!(labels,tied)
        push!(bucket,length(points))
        for j in tied
            j>0 && push!(incident[j],length(points))
        end
    end
    for c in a.charts
        P = a.cells[c.id]
        for (j,v) in pairs(P.vertices)
            ids = _atlas_labels(P,j)
            0 in ids && continue
            push!(ids,c.id)
            submit(c,sort!(unique!(ids)),c.center+c.tangent*v)
        end
    end
    # Curvature can change the active supports between a tangent polygon
    # and its lift. Complete the other end of each singly incident ridge.
    # A new endpoint must pass the same global power and inverse tests.
    i = 1
    while i<=length(points)
        names = labels[i]
        for subset in _atlas_subsets(names,k)
            owner = findfirst(>(0),subset)
            isnothing(owner) && continue
            c = a.charts[subset[owner]]
            any(j->j!=i && all(in(labels[j]),subset),incident[c.id]) && continue
            cand = copy(c.neighbors)
            for id in subset
                id>0 && append!(cand,a.charts[id].neighbors)
            end
            box = a.metadata[:domain]
            !isnothing(box) && append!(cand,-2length(box.keys):-1)
            for id in unique!(cand)
                id in names && continue
                n = length(points)
                guess = id<0 ? points[i] : (points[i]+a.charts[id].center)/2
                submit(c,sort!([subset;id]),guess)
                length(points)>n && break
            end
        end
        i+=1
    end
    return (;points,labels,incident)
end

function _atlas_subsets(ids,k)
    result = Vector{Int}[]
    function visit(start,selected)
        if length(selected)==k
            push!(result,copy(selected))
        else
            for j in start:length(ids)-(k-length(selected))+1
                push!(selected,ids[j])
                visit(j+1,selected)
                pop!(selected)
            end
        end
    end
    visit(1,Int[])
    return result
end

function _atlas_orient!(connectivity,points,ids,c,w)
    k = length(ids)-1
    s = [transpose(c.tangent)*(w .* (points[ids[j]]-points[ids[1]])) for j in 2:k+1]
    d = k==2 ? _atlas_cross(s[1],s[2]) : dot(s[1],cross(s[2],s[3]))
    abs(d)>64eps(eltype(w))*prod(norm,s) || return false
    if d<0
        ids[end-1],ids[end] = ids[end],ids[end-1]
    end
    append!(connectivity,ids)
    return true
end

function _atlas_newpoint!(points,owners,u,id)
    push!(points,u)
    push!(owners,id)
    return length(points)
end

# Every primal edge is split once, using its actual common support.
function _atlas_midpoint!(cache,points,owners,a,c,labels,i,j)
    return get!(cache,minmax(i,j)) do
        ids = intersect(labels[i],labels[j])
        u = _atlas_facepoint(a,c,(points[i]+points[j])/2,ids)
        isnothing(u) && throw(ArgumentError("Unable to lift a common edge midpoint."))
        _atlas_newpoint!(points,owners,u,c.id)
    end
end

function _atlas_primal(a::AbstractManifoldAtlas{T},corners) where T
    k,w = a.problem.dim,a.metadata[:weights]::Vector{T}
    points = copy(corners.points)
    owners = [first(filter(>(0),ids)) for ids in corners.labels]
    edges = Dict{Tuple{Int,Int},Int}()
    faces = Dict{Tuple{Int,Int},Int}()
    conn = Int[]
    skipped = 0
    for c in a.charts
        ids = corners.incident[c.id]
        if length(ids)<k+1
            skipped += 1
            continue
        end
        center = c.center
        if c.status == :boundary
            u = _atlas_facepoint(a,c,sum(points[i] for i in ids)/length(ids),Int[])
            !isnothing(u) && (center = u)
        end
        ci = _atlas_newpoint!(points,owners,center,c.id)
        coords = [transpose(c.tangent)*(w .* (points[i]-center)) for i in ids]
        if k == 2
            order = ids[sortperm([atan(p[2],p[1]) for p in coords])]
            for l in eachindex(order)
                i,j = order[l],order[_atlas_next(l,length(order))]
                if length(intersect(corners.labels[i],corners.labels[j]))<2
                    skipped += 1
                    continue
                end
                mid = _atlas_midpoint!(edges,points,owners,a,c,corners.labels,i,j)
                for t in (i,j)
                    _atlas_orient!(conn,points,[ci,mid,t],c,w) || (skipped+=1)
                end
            end
        else
            skipped += _atlas_tetra_flags!(conn,faces,edges,points,owners,a,c,ci,ids,
                                            coords,corners.labels)
        end
    end
    return points,owners,conn,skipped
end

function _atlas_dual(a,corners)
    points = [c.center for c in a.charts]
    owners = collect(eachindex(points))
    conn = Int[]
    w,k = a.metadata[:weights],a.problem.dim
    skipped = 0
    for (j,sites) in pairs(corners.labels)
        any(<(0),sites) && continue
        c = a.charts[first(sites)]
        if length(sites) == k+1
            _atlas_orient!(conn,points,copy(sites),c,w) || (skipped+=1)
        elseif k == 2
            x = corners.points[j]
            coords = [transpose(c.tangent)*(w .* (points[i]-x)) for i in sites]
            ids = sites[sortperm([atan(v[2],v[1]) for v in coords])]
            ids = circshift(ids,1-argmin(ids))
            for i in 2:length(ids)-1
                _atlas_orient!(conn,points,[ids[1],ids[i],ids[i+1]],c,w) || (skipped+=1)
            end
        else
            skipped += _atlas_pull_tetra!(conn,points,sites,c,w)
        end
    end
    return points,owners,conn,skipped
end

function _atlas_facet_counts(conn,k)
    counts = Dict{Tuple,Int}()
    for first in 1:k+1:length(conn)
        ids = sort(conn[first:first+k])
        for j in eachindex(ids)
            key = Tuple(ids[l] for l in eachindex(ids) if j!=l)
            counts[key] = get(counts,key,0)+1
        end
    end
    return counts
end

"""
    atlas_mesh(atlas; projection=nothing, mode=:primal, vertex_fields=Dict())

Build an oriented simplex mesh of the restricted power cells described by
Henderson in [Krauskopf et al. (2007)](@cite:Krauskopf2007), Figures 3.14–3.15.
The primal mode subdivides shared faces. The dual mode joins centres on
closed sheets. A projection maps each packed point to three coordinates.
The default keeps the first three coordinates. Full states remain in
`metadata[:full_points]`, including for a projected three-sphere. Supply
scalar field functions of full states or one value per vertex. Check
`metadata[:boundary_facets]` and `metadata[:skipped]` for partial covers.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D());

julia> n_cells(atlas_mesh(a)) > 0
true
```
"""
function atlas_mesh(a::AbstractManifoldAtlas{T};projection=nothing,mode=:primal,
                    vertex_fields=Dict()) where T
    k = a.problem.dim
    k in (2,3) || throw(ArgumentError("Meshing supports intrinsic dimensions two and three."))
    mode in (:primal,:dual) || throw(ArgumentError("Choose primal or dual mode."))
    mode===:dual && a.status!==:exhausted &&
        throw(ArgumentError("A centre dual requires a closed sheet."))
    corners = _atlas_corners(a)
    pts,owners,conn,skipped = mode===:dual ? _atlas_dual(a,corners) : _atlas_primal(a,corners)
    full = Matrix{T}(undef,length(first(a.charts).center),length(pts))
    xyz = Matrix{T}(undef,3,length(pts))
    for (i,u) in pairs(pts)
        full[:,i] = u
        y = isnothing(projection) ? u[1:3] : projection(u)
        length(y) == 3 || throw(DimensionMismatch("Supply three display coordinates."))
        xyz[:,i] = collect(T,y)
    end
    fields = Dict{Symbol,Vector{T}}()
    for (key,f) in vertex_fields
        fields[key] = f isa AbstractVector ? collect(T,f) : T[f(u) for u in pts]
    end
    counts = _atlas_facet_counts(conn,k)
    bd = sort!([f for (f,n) in counts if n==1])
    bad = count(>(2),values(counts))
    meta = Dict{Symbol,Any}(:full_points=>full,:owners=>owners,:mode=>mode,:skipped=>skipped,
        :boundary_facets=>bd,:nonmanifold_facets=>bad,:projected=>size(full,1)>3 || !isnothing(projection))
    if k==2 && !isempty(bd)
        segments = Set{Tuple{Int,Int}}((i,j) for (i,j) in bd)
        meta[:boundary_curves] = first(_atlas_chains(pts,segments))
    end
    offsets = collect(k+1:k+1:length(conn))
    return ManifoldMesh(xyz,conn,offsets,fill(k==2 ? :triangle : :tetra,length(offsets));
                        metadata=meta,vertex_fields=fields)
end

# Trace the zero segments by shared IDs. In particular an entire zero edge
# belongs to one chain, even when both incident triangles contribute it.
function _atlas_chains(points,segments)
    adj = [Int[] for _ in points]
    for (i,j) in segments
        push!(adj[i],j)
        push!(adj[j],i)
    end
    used = Set{Tuple{Int,Int}}()
    chains = Vector{eltype(points)}[]
    ends = findall(v->length(v)!=2,adj)
    for i in [ends;collect(eachindex(points))], j in adj[i]
        minmax(i,j) in used && continue
        path = [i]
        p,q = i,j
        while !(minmax(p,q) in used)
            push!(path,q)
            push!(used,minmax(p,q))
            length(adj[q])==2 || break
            r = adj[q][1]==p ? adj[q][2] : adj[q][1]
            p,q = q,r
        end
        (i,j) in segments || reverse!(path)
        push!(chains,points[path])
    end
    return chains,points[findall(v->length(v)>2,adj)],points[findall(isempty,adj)]
end

# Opposite finite endpoint values can have an unrepresentable difference.
function _atlas_fraction(x,y)
    d = x-y
    return isfinite(d) ? x/d : (x/2)/(x/2-y/2)
end

function _atlas_edge_root(a,c,x,y,fx,fy,f,tol,refine)
    T = eltype(x)
    t = _atlas_fraction(fx,fy)
    u = x+t*(y-x)
    refine || return u
    l,r = zero(T),one(T)
    box = a.metadata[:domain]
    common = Int[]
    if !isnothing(box)
        da,db = boundary_distances(box,x,a.problem),boundary_distances(box,y,a.problem)
        common = [-i for i in eachindex(da) if max(abs(da[i]),abs(db[i]))<=64a.metadata[:tol]]
    end
    for iter in 1:precision(T)+8
        u = _atlas_facepoint(a,c,x+t*(y-x),common)
        isnothing(u) && throw(ArgumentError("An edge lift failed. Refine the atlas."))
        g = f(u,c)
        isfinite(g) || throw(ArgumentError("Nonfinite level function on a lifted edge."))
        abs(g)<=tol && return u
        if signbit(g)==signbit(fx)
            l,fx = t,g
        else
            r,fy = t,g
        end
        t = l+(r-l)*_atlas_fraction(fx,fy)
        if iter%4==0 || !(l<t<r)
            t = (r+l)/2
        end
    end
    throw(ArgumentError("Unable to resolve a level crossing."))
end

function _atlas_trace(a::AbstractManifoldAtlas{T},f,refine,atol,reltol=zero(T)) where T
    a.problem.dim==2 || throw(ArgumentError("Curve extraction requires a two-dimensional sheet."))
    m = atlas_mesh(a)
    full,owner = m.metadata[:full_points]::Matrix{T},m.metadata[:owners]::Vector{Int}
    V = [full[:,i] for i in axes(full,2)]
    vals = T[f(v,a.charts[owner[i]]) for (i,v) in pairs(V)]
    all(isfinite,vals) || throw(ArgumentError("Nonfinite level function."))
    scale = maximum(abs,vals;init=zero(T))
    tol = max(atol,reltol*scale)
    pts = Vector{T}[]
    segments = Set{Tuple{Int,Int}}()
    # A flat sheet has no isolated contacts or distinguished contour.
    if scale <= tol
        return _atlas_trace_result(m,pts,segments,collect(1:n_cells(m)),refine,tol)
    end
    cache = Dict{Tuple{Int,Int},Int}()
    flat = Int[]
    w = a.metadata[:weights]::Vector{T}
    for l in 1:n_cells(m)
        ids = cell_vertices(m,l)
        c = a.charts[owner[ids[1]]]
        hits = Int[]
        for h in 1:3
            i,j = ids[h],ids[_atlas_next(h,3)]
            x,y = vals[i],vals[j]
            if abs(x)<=tol
                node = get!(cache,(i,i)) do
                    push!(pts,V[i])
                    length(pts)
                end
                push!(hits,node)
            elseif abs(y)>tol && signbit(x)!=signbit(y)
                node = get!(cache,minmax(i,j)) do
                    push!(pts,_atlas_edge_root(a,c,V[i],V[j],x,y,f,tol,refine))
                    length(pts)
                end
                push!(hits,node)
            end
        end
        if length(hits)==3
            push!(flat,l)
        elseif length(hits)==2
            i,j = hits
            ((i,j) in segments || (j,i) in segments) && continue
            # The increasing side is to the left in the oriented tangent plane.
            z = ids[argmax(abs.(vals[ids]))]
            s = transpose(c.tangent)*(w .* (pts[j]-pts[i]))
            t = transpose(c.tangent)*(w .* (V[z]-pts[i]))
            push!(segments,_atlas_cross(s,t)*sign(vals[z])>0 ? (i,j) : (j,i))
        end
    end
    return _atlas_trace_result(m,pts,segments,flat,refine,tol)
end

function _atlas_trace_result(m,pts,segments,flat,refine,tol)
    lines,junctions,isolated = _atlas_chains(pts,segments)
    meta = Dict{Symbol,Any}(:junctions=>junctions,:isolated=>isolated,:flat_triangles=>flat,
        :segments=>length(segments),:refined=>refine,:tolerance=>tol,:mesh_skipped=>m.metadata[:skipped])
    return (;polylines=lines,metadata=meta)
end

# Keep the edge cache and chain construction independent of the user's
# particular callback type. Only the scalar evaluation varies by observable.
struct _AtlasLevel{T}
    problem::ManifoldProblem
    monitor::Any
    level::T
end
(f::_AtlasLevel{T})(u,c) where T = T(_atlas_value(f.monitor,u,f.problem))-f.level

"""
    extract_levelset(atlas, monitor_fn, level; refine=true, atol=0)

Return `polylines` of packed points and `metadata` containing junctions,
isolated contacts and flat triangles. Supply a scalar function or a monitor
name. The increasing side lies to the left. The edge correction uses the
projection of [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Eq. (11.24).
Features wholly within an unsampled triangle require a finer atlas.

The zero tolerance is the larger of `atol` and `16 * atlas.metadata[:tol]`
times the maximum absolute difference from the level at the mesh vertices.
Use a finite nonnegative `atol` in observable units. If all samples
match the level, every triangle is flat and no curve is returned.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D());

julia> length(extract_levelset(a,last,0).polylines)
1
```
"""
function extract_levelset(a::AbstractManifoldAtlas{T},monitor_fn,level::Real;
                          refine=true,atol::Real=0) where T
    h = T(_check_finite_real("level",level))
    δ = T(_check_nonneg_real("atol",atol))
    isfinite(h) && isfinite(δ) || throw(ArgumentError(lazy"Use a finite level and atol in $T."))
    f = _AtlasLevel(a.problem,monitor_fn,h)
    return _atlas_trace(a,f,refine,δ,16a.metadata[:tol])
end

function _atlas_obsjac(fn,jac,u::Vector{T}) where T
    if !isnothing(jac)
        J = Matrix{T}(jac(u))
        size(J)==(2,length(u)) || throw(DimensionMismatch("Supply a two-row observable Jacobian."))
        return J
    end
    M = zeros(T,2,length(u))
    for j in eachindex(u)
        h = cbrt(eps(T))*max(one(T),abs(u[j]))
        l,r = copy(u),copy(u)
        l[j] -= h
        r[j] += h
        M[:,j] = (collect(T,fn(r))-collect(T,fn(l)))/(r[j]-l[j])
    end
    return M
end

struct _AtlasProjection{A}
    atlas::A
    obs::Any
    jac::Any
end

function _atlas_fold_data(f::_AtlasProjection,u::Vector{T},c) where T
    Q = compute_tangent_frame(f.atlas.problem,u;reference=c.tangent)
    C = (_atlas_obsjac(f.obs,f.jac,u)::Matrix{T})*Q
    return (;value=_atlas_cross(C[1,:],C[2,:]),Q,C)
end

(f::_AtlasProjection)(u,c) = _atlas_fold_data(f,u,c).value

# Extend a null direction using a nonvanishing row. Keep this row fixed
# while differentiating the field so that a change of pivot cannot mimic a cusp.
function _atlas_kernel(data,row)
    v = [-data.C[row,2],data.C[row,1]]
    norm(v)>0 || throw(ArgumentError("The observable has rank zero."))
    return data.Q*(v/norm(v))
end
function _atlas_cusp_system(data,u,row,h)
    d = data(u)
    v = _atlas_kernel(d,row)
    slope = (data(u+h*v).value-data(u-h*v).value)/(2h)
    return [d.value,slope]
end
function _atlas_cusp(a,c,x,row,data,h)
    T = eltype(x)
    w = a.metadata[:weights]
    s = transpose(c.tangent)*(w .* (x-c.center))
    function eval_at(t)
        lift = _atlas_inverse(a,c,t)
        lift.converged || return nothing
        return _atlas_cusp_system(data,lift.u,row,h),lift.u
    end
    for it in 1:10
        y = eval_at(s)
        isnothing(y) && return nothing
        f,u = y
        J = zeros(T,2,2)
        for j in 1:2
            b = zeros(T,2)
            b[j] = h
            l,r = eval_at(s-b),eval_at(s+b)
            (isnothing(l) || isnothing(r)) && return nothing
            J[:,j] = (r[1]-l[1])/(2h)
        end
        abs(det(J)) > h^2 || return nothing
        if norm(f) <= 16h^2
            v = _atlas_kernel(data(u),row)
            second = (_atlas_cusp_system(data,u+h*v,row,h)[2]-
                      _atlas_cusp_system(data,u-h*v,row,h)[2])/(2h)
            abs(second)>h && norm(J[1,:])>h || return nothing
            return u
        end
        s -= J \ f
        norm(s) <= 2c.tested_radius || return nothing
    end
    return nothing
end

"""
    extract_fold_curves(atlas, obs_fn=atlas.problem.observable;
                        obs_jacobian=nothing, refine=true)

Trace the oriented determinant of the two control derivatives restricted
to the tangent plane. The natural-coordinate failure in Henderson's
Fig. 3.18 of [Krauskopf et al. (2007)](@cite:Krauskopf2007) can occur while
the full manifold is regular. Supply a packed-state map and optionally its
two-row Jacobian. Return `curves`, `cusps` and diagnostics. A candidate cusp
requires a rank-one map, a regular critical curve, a vanishing derivative
along the kernel and a nonzero second derivative along that field.

```jldoctest
julia> using ContinuationManifolds

julia> s = folded_cubic_problem(); a = continue_manifold(s.problem,s.x0,s.p0,Atlas2D());

julia> length(extract_fold_curves(a).cusps)
1
```
"""
function extract_fold_curves(a::AbstractManifoldAtlas{T},obs_fn=a.problem.observable;
                             obs_jacobian=nothing,refine=true) where T
    isnothing(obs_fn) && throw(ArgumentError("Supply two control observables."))
    f = _AtlasProjection(a,obs_fn,obs_jacobian)
    tol = max(16a.metadata[:tol],isnothing(obs_jacobian) ? 8cbrt(eps(T))^2 : zero(T))
    return _atlas_folds(f,refine,tol)
end

function _atlas_folds(f::_AtlasProjection,refine,tol::T) where T
    a = f.atlas
    lines,meta = _atlas_trace(a,f,refine,tol)
    cusps = Vector{T}[]
    singular = Vector{T}[]
    h = sqrt(sqrt(eps(T)))
    w = a.metadata[:weights]
    for line in lines, i in 1:length(line)-1
        x,y = line[i],line[i+1]
        c = a.charts[argmin([_weighted_norm(p.center-x,w) for p in a.charts])]
        data = u -> _atlas_fold_data(f,u,c)
        C = data(x).C
        row = norm(C[1,:])>=norm(C[2,:]) ? 1 : 2
        if norm(C[row,:]) <= sqrt(tol)
            push!(singular,x)
            continue
        end
        norm(data(y).C[row,:])>sqrt(tol) || continue
        dx = _atlas_cusp_system(data,x,row,h)[2]
        dy = _atlas_cusp_system(data,y,row,h)[2]
        if min(abs(dx),abs(dy)) <= 32h^2 || signbit(dx)!=signbit(dy)
            u = _atlas_cusp(a,c,abs(dx)<abs(dy) ? x : y,row,data,h)
            isnothing(u) && continue
            in_domain(a.metadata[:domain],u,a.problem;tol) || continue
            any(v->_weighted_norm(v-u,w)<=64h^2,cusps) || push!(cusps,u)
        end
    end
    meta[:rank_zero] = singular
    return (;curves=lines,cusps,metadata=meta)
end
