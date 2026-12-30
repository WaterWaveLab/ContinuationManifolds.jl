# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Surface geometry, topology and ASCII mesh interchange.

export surface_mesh, torus_mesh, vertex_normals, boundary_edges, euler_characteristic,
       mesh_area, mesh_volume, mesh_diagnostics, write_ply, read_ply, write_obj,
       read_obj, write_vtu, read_vtu

_mesh_fields(T,fields) = Dict{Symbol,Vector{T}}(Symbol(k)=>Vector{T}(v) for (k,v) in fields)
_mesh_status(m) = all(k->k in (:triangle,:quad),m.kinds)
function _mesh_surface(m)
    _mesh_status(m) && n_cells(m)>0 || throw(ArgumentError("Expected a nonempty triangle or quad surface."))
end
function _mesh_tris(m)
    _mesh_surface(m)
    out = NTuple{4,Int}[]
    for j in 1:n_cells(m)
        f = cell_vertices(m,j)
        push!(out,(f[1],f[2],f[3],j))
        length(f)==4 && push!(out,(f[1],f[3],f[4],j))
    end
    out
end
function _mesh_edges(m)
    _mesh_surface(m)
    edges = Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
    for j in 1:n_cells(m)
        f = cell_vertices(m,j)
        for i in eachindex(f)
            a,b = f[i],f[mod1(i+1,length(f))]
            push!(get!(edges,minmax(a,b),NTuple{3,Int}[]),(a,b,j))
        end
    end
    edges
end

function _mesh_components(adj)
    labels = zeros(Int,length(adj))
    stack = Int[]
    nc = 0
    for i in eachindex(adj)
        !iszero(labels[i]) && continue
        nc += 1
        push!(stack,i)
        labels[i] = nc
        while !isempty(stack)
            v = pop!(stack)
            for j in adj[v]
                if iszero(labels[j])
                    labels[j] = nc
                    push!(stack,j)
                end
            end
        end
    end
    labels,nc
end

# A coherent orientation can sometimes be restored even if the input has a flipped face.
function _mesh_orient(m,edges)
    adj = [Tuple{Int,Bool}[] for _ in 1:n_cells(m)]
    ok = true
    for e in values(edges)
        if length(e)==2
            (a,b,i),(x,y,j) = e
            push!(adj[i],(j,a==x))
            push!(adj[j],(i,a==x))
        elseif length(e)>2
            ok = false
        end
    end
    labels = zeros(Int,n_cells(m))
    flip = falses(n_cells(m))
    nc = 0
    for i in eachindex(labels)
        labels[i]==0 || continue
        nc += 1
        labels[i] = nc
        stack = [i]
        while !isempty(stack)
            j = pop!(stack)
            for (k,same) in adj[j]
                f = xor(flip[j],same)
                if labels[k]==0
                    labels[k] = nc
                    flip[k] = f
                    push!(stack,k)
                elseif flip[k]!=f
                    ok = false
                end
            end
        end
    end
    flip,labels,nc,ok
end

function _mesh_shells(m)
    edges = _mesh_edges(m)
    all(v->length(v)==2,values(edges)) || throw(ArgumentError("A closed shell needs two faces per edge."))
    bad = _mesh_pinched(m)
    isempty(bad) || throw(ArgumentError("Pinched vertex $(first(bad)). Separate the incident shells before computing volume or orientation."))
    flip,labels,nc,ok = _mesh_orient(m,edges)
    ok || throw(ArgumentError("Inconsistent orientation constraints."))
    flip,labels,nc
end

# Each shell has its own origin. Form the differences as well as the triple
# product in accumulator precision, before combining any signed contributions.
function _mesh_shell_sums(m::ManifoldMesh{T},labels,nc,flip=nothing) where T
    A = _acc_type(T)
    P = A===T ? m.points : A.(m.points)
    origins = zeros(Int,nc)
    vols = zeros(A,nc)
    for (i,j,k,l) in _mesh_tris(m)
        s = labels[l]
        iszero(origins[s]) && (origins[s]=i)
        a = P[:,i]
        v = dot(a-P[:,origins[s]],cross(P[:,j]-a,P[:,k]-a))
        vols[s] += !isnothing(flip) && flip[l] ? -v : v
    end
    vols
end

function _mesh_outward!(m)
    flip,labels,nc = _mesh_shells(m)
    vols = _mesh_shell_sums(m,labels,nc,flip)
    any(iszero,vols) && throw(ArgumentError("An enclosed component has zero signed volume."))
    for l in 1:n_cells(m)
        if xor(flip[l],vols[labels[l]]<0)
            f = cell_vertices(m,l)
            reverse!(f,2,length(f))
        end
    end
end

"""
    surface_mesh(points,faces; kind=:triangle,normals=nothing,compute_normals=true,
        orient_outward=false,vertex_fields=Dict(),cell_fields=Dict(),metadata=Dict())

Construct a surface from three by V positions and one face per column.
Indices start at one. Outward orientation requires two faces per edge and
a single cycle in each vertex link. It orients each shell independently.
Keep `orient_outward=false` to preserve inward faces around a cavity.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> n_cells(m)==1
true
```
"""
function surface_mesh(points::AbstractMatrix{T},faces::AbstractMatrix{<:Integer};
        kind=:triangle,normals=nothing,compute_normals=true,orient_outward=false,
        vertex_fields=Dict(),cell_fields=Dict(),metadata=Dict()) where T<:Real
    kind in (:triangle,:quad) || throw(ArgumentError("Use triangle or quad faces."))
    n = _CELL_ARITY[kind]
    size(faces,1)==n || throw(DimensionMismatch("Supply one face per column."))
    S = float(T)
    m = ManifoldMesh(Matrix{S}(points),vec(faces),collect(n:n:length(faces)),fill(kind,size(faces,2));
        vertex_fields=_mesh_fields(S,vertex_fields),cell_fields=_mesh_fields(S,cell_fields),
        metadata=Dict{Symbol,Any}(metadata))
    orient_outward && _mesh_outward!(m)
    N = isnothing(normals) && compute_normals ? vertex_normals(m) : normals
    isnothing(N) && return m
    ManifoldMesh(m.points,m.connectivity,m.offsets,m.kinds;normals=N,
        vertex_fields=m.vertex_fields,cell_fields=m.cell_fields,metadata=m.metadata)
end

function _mesh_grid(s::FourierTorusSolution{T},na,nb) where T
    s.kind==:flow && s.converged || throw(ArgumentError("A surface requires a corrected two-angle solution."))
    d,n,m = size(s.values)
    L = _tinterp(n,_tangle(T,na))
    R = _tinterp(m,_tangle(T,nb))
    x = Array{T}(undef,d,na,nb)
    for j in 1:d
        x[j,:,:] = L*s.values[j,:,:]*transpose(R)
    end
    x
end
_mesh_grid(s::TorusCollocationSolution,na,nb) = torus_surface_grid(s;na,nb)

"""
    torus_mesh(sol; projection=nothing, na=24, nb=24, faces=:triangle, fields=Dict())

Sample both angles without duplicate endpoints. Choose `faces=:triangle`
or `faces=:quad`. A projection takes a state and returns three coordinates.
Supply it explicitly when the state dimension differs from three.
The `fields` dictionary maps symbols to scalar functions of the original
state or arrays of `na*nb` vertex values, with the first angle varying
fastest. The mesh includes outward unit vertex normals in `normals`.
Closure is combinatorial. Check projected intersections with `mesh_diagnostics`.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> b = bichromatic_gravity_wave_torus();

julia> s = solve_flow_torus(b.problem,b.guess,0.;omega=b.omega);

julia> proj(x) = [(2+x[3])*x[1],(2+x[3])*x[2],x[4]];

julia> euler_characteristic(torus_mesh(s;projection=proj,na=8,nb=8))==0
true
```
"""
function torus_mesh(sol::AbstractTorusSolution{T};projection=nothing,na=24,nb=24,
        faces=:triangle,fields=Dict()) where T
    _check_positive_int("na",na;min_val=3)
    _check_positive_int("nb",nb;min_val=3)
    faces in (:triangle,:quad) || throw(ArgumentError("Use triangles or quads."))
    grid = _mesh_grid(sol,na,nb)
    X = reshape(grid,size(grid,1),:)
    projection===nothing && size(X,1)!=3 && throw(ArgumentError("Supply a three-coordinate projection."))
    coords = Matrix{T}(undef,3,na*nb)
    for i in axes(X,2)
        p = isnothing(projection) ? X[:,i] : projection(X[:,i])
        length(p)==3 || throw(DimensionMismatch("Expected three projected coordinates."))
        coords[:,i] .= p
    end
    fielddata = Dict{Symbol,Vector{T}}()
    for (k,g) in fields
        fielddata[k] = g isa AbstractArray ? vec(g) : [g(X[:,i]) for i in axes(X,2)]
    end
    F = faces==:quad ? Matrix{Int}(undef,4,na*nb) : Matrix{Int}(undef,3,2na*nb)
    id(i,j) = mod(i,na)+1+na*mod(j,nb)
    for j in 0:nb-1,i in 0:na-1
        a,b,c,d = id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
        if faces==:quad
            F[:,a] .= (a,b,c,d)
        else
            F[:,2a-1] .= (a,b,c)
            F[:,2a] .= (a,c,d)
        end
    end
    m = surface_mesh(coords,F;kind=faces,orient_outward=true,vertex_fields=fielddata,
        metadata=Dict{Symbol,Any}(:na=>na,:nb=>nb,:rotation=>sol.rotation))
    euler_characteristic(m)==0 || error("Torus connectivity lost periodicity.")
    m
end

function _mesh_cross(P,i,j,k)
    a = P[:,j]-P[:,i]
    b = P[:,k]-P[:,i]
    cross(a,b),max(dot(a,a),dot(b,b),sum(abs2,a-b))
end

"""
    vertex_normals(mesh)

Normalise the area-weighted sum of oriented triangle normals. Reject
collapsed triangles, isolated vertices and cancelling contributions.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> vertex_normals(m)[:,1] == [0,0,1]
true
```
"""
function vertex_normals(m::ManifoldMesh{T}) where T
    N = zeros(T,size(m.points))
    scales = zeros(T,n_vertices(m))
    for (a,b,c,l) in _mesh_tris(m)
        v,s = _mesh_cross(m.points,a,b,c)
        area = norm(v)
        area>32eps(T)*s || throw(ArgumentError("Degenerate triangle in cell $l."))
        for j in (a,b,c)
            N[:,j] .+= v
            scales[j] += area
        end
    end
    for i in axes(N,2)
        l = norm(view(N,:,i))
        l>32eps(T)*scales[i] || throw(ArgumentError("Undefined normal at vertex $i."))
        N[:,i] ./= l
    end
    N
end

function _mesh_boundary(edges)
    border = sort!([e[1] for e in values(edges) if length(e)==1])
    next = Dict{Int,Vector{Int}}()
    for (i,e) in enumerate(border)
        push!(get!(next,e[1],Int[]),i)
    end
    loops = Vector{Int}[]
    used = falses(length(border))
    for j in eachindex(border)
        used[j] && continue
        chain = [border[j][1]]
        k = j
        while !used[k]
            used[k] = true
            p = border[k][2]
            push!(chain,p)
            p==chain[1] && break
            choices = get(next,p,Int[])
            length(choices)==1 || break
            k = only(choices)
        end
        chain[end]==chain[1] && push!(loops,chain)
    end
    (;edges=border,loops)
end

"""
    boundary_edges(mesh)

Return a named tuple with `edges` and `loops`. Each entry of `edges` is an
oriented triple of start vertex, end vertex and incident cell. Each closed
directed loop in `loops` repeats its starting vertex at the end.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> length(boundary_edges(m).edges)==3
true
```
"""
boundary_edges(m::ManifoldMesh) = _mesh_boundary(_mesh_edges(m))

function _mesh_tet(m)
    n_cells(m)>0 && all(==(:tetra),m.kinds) || throw(ArgumentError("Expected a tetrahedral complex."))
    edges = Set{Tuple{Int,Int}}()
    facets = Dict{NTuple{3,Int},Vector{Tuple{NTuple{3,Int},Int,Int}}}()
    for i in 1:n_cells(m)
        a,b,c,d = cell_vertices(m,i)
        # Local face j lies opposite local vertex j.
        for (j,f) in enumerate(((b,c,d),(c,a,d),(a,b,d),(a,c,b)))
            push!(get!(facets,Tuple(sort(collect(f))),Tuple{NTuple{3,Int},Int,Int}[]),(f,i,j))
            for k in 1:3
                push!(edges,minmax(f[k],f[mod1(k+1,3)]))
            end
        end
    end
    edges,facets
end
function _mesh_skin(m,facets=last(_mesh_tet(m)))
    exposed = [only(v) for v in values(facets) if length(v)==1]
    isempty(exposed) && throw(ArgumentError("No exterior faces."))
    sort!(exposed;by=f->(f[2],f[3]))
    ids = sort!(unique([i for (f,_,_) in exposed for i in f]))
    ix = Dict(v=>j for (j,v) in enumerate(ids))
    faces = [ix[f[j]] for j in 1:3,(f,_,_) in exposed]
    parents = [(parent_cell=c,local_face=l) for (_,c,l) in exposed]
    metadata = Dict{Symbol,Any}(:skin_vertex_map=>ids,:skin_face_map=>parents)
    surface_mesh(m.points[:,ids],faces;compute_normals=false,metadata)
end

"""
    euler_characteristic(mesh)

Count vertices minus edges plus faces. For a tetrahedral complex
include internal faces once and subtract the number of tetrahedra.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> euler_characteristic(m)==1
true
```
"""
function euler_characteristic(m::ManifoldMesh)
    if _mesh_status(m)
        return n_vertices(m)-length(_mesh_edges(m))+n_cells(m)
    end
    e,f = _mesh_tet(m)
    n_vertices(m)-length(e)+length(f)-n_cells(m)
end

"""
    mesh_area(mesh)

Sum triangle areas, splitting quads on the first diagonal. A volume
mesh contributes only its exterior triangular facets.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> mesh_area(m)==0.5
true
```
"""
function mesh_area(m::ManifoldMesh{T}) where T
    _mesh_status(m) || return mesh_area(_mesh_skin(m))
    A = _acc_type(T)
    T(sum(A(norm(first(_mesh_cross(m.points,a,b,c)))) for (a,b,c,_) in _mesh_tris(m))/2)
end

function _mesh_tet_volume(m::ManifoldMesh{T}) where T
    all(==(:tetra),m.kinds) || throw(ArgumentError("Expected surface or tetrahedra."))
    A = _acc_type(T)
    P = A===T ? m.points : A.(m.points)
    s = zero(A)
    for l in 1:n_cells(m)
        i,j,k,h = cell_vertices(m,l)
        x = P[:,i]
        s += dot(P[:,j]-x,cross(P[:,k]-x,P[:,h]-x))
    end
    T(s/6)
end

"""
    mesh_volume(mesh)

Return the signed volume of closed oriented shells or the signed sum
of tetrahedral volumes. Each shell uses a local origin. Inward shells
subtract their volume. Open, pinched or inconsistently wound surfaces
raise an `ArgumentError`.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0 0; 0 0 1 0; 0 0 0 1];

julia> mesh_volume(ManifoldMesh(p,collect(1:4),[4],[:tetra])) ≈ 1/6
true
```
"""
function mesh_volume(m::ManifoldMesh{T}) where T
    _mesh_status(m) || return _mesh_tet_volume(m)
    flip,labels,nc = _mesh_shells(m)
    any(flip) && throw(ArgumentError("Signed volume requires consistently oriented faces."))
    T(sum(_mesh_shell_sums(m,labels,nc))/6)
end


# A vertex link must be one connected cycle or one connected path.
function _mesh_pinched(m)
    links = [Tuple{Int,Int}[] for _ in 1:n_vertices(m)]
    for i in 1:n_cells(m)
        f = cell_vertices(m,i)
        for j in eachindex(f)
            push!(links[f[j]],(f[mod1(j-1,length(f))],f[mod1(j+1,length(f))]))
        end
    end
    bad = Int[]
    for (i,link) in enumerate(links)
        adj = Dict{Int,Vector{Int}}()
        for (j,k) in link
            push!(get!(adj,j,Int[]),k)
            push!(get!(adj,k,Int[]),j)
        end
        if isempty(adj) || any(x->length(x)>2,values(adj)) ||
                !(count(x->length(x)==1,values(adj)) in (0,2))
            push!(bad,i)
            continue
        end
        visited = Set{Int}()
        stack = [first(keys(adj))]
        while !isempty(stack)
            j = pop!(stack)
            j in visited && continue
            push!(visited,j)
            append!(stack,adj[j])
        end
        length(visited)==length(adj) || push!(bad,i)
    end
    bad
end

# Clip a segment against the triangle plane and the three inward half-spaces.
function _mesh_hits(p,q,a,b,c,tol)
    n = cross(b-a,c-a)
    r = norm(n)
    iszero(r) && return false
    n ./= r
    h,k = dot(p-a,n),dot(q-a,n)
    (min(h,k)>tol || max(h,k)<-tol) && return false
    lo,hi = zero(h),one(h)
    if max(abs(h),abs(k))>tol
        lo = hi = clamp(h/(h-k),zero(h),one(h))
    end
    for (x,y) in ((a,b),(b,c),(c,a))
        v = cross(n,y-x)
        u,w = dot(v,p-x)+tol*norm(v),dot(v,q-x)+tol*norm(v)
        max(u,w)<0 && return false
        if u<0
            lo = max(lo,u/(u-w))
        elseif w<0
            hi = min(hi,u/(u-w))
        end
        lo>hi && return false
    end
    true
end
function _mesh_crossing(P,f,g,tol)
    same = 0
    ia = ib = 0
    for j in 1:3
        f[j] in g && (same+=1; ib=ia; ia=f[j])
    end
    same==3 && return true
    if same==2
        u = P[:,ia]
        v = P[:,ib]-u
        i = first(x for x in f if x!=ia && x!=ib)
        j = first(x for x in g if x!=ia && x!=ib)
        n = cross(v,P[:,i]-u)
        return abs(dot(n,P[:,j]-u))<=tol*norm(n) && dot(n,cross(v,P[:,j]-u))>0
    end
    for (s,t) in ((f,g),(g,f))
        a,b,c = P[:,t[1]],P[:,t[2]],P[:,t[3]]
        for j in 1:3
            u,w = s[j],s[mod1(j+1,3)]
            (u==ia || w==ia) && continue
            _mesh_hits(P[:,u],P[:,w],a,b,c,tol) && return true
        end
    end
    false
end
function _mesh_intersections(m::ManifoldMesh{T},tris) where T
    P = m.points
    box(t,h,op) = op(P[h,t[1]],P[h,t[2]],P[h,t[3]])
    lo = [box(t,h,min) for h in 1:3,t in tris]
    hi = [box(t,h,max) for h in 1:3,t in tris]
    tol = 64eps(T)*maximum(maximum(v)-minimum(v) for v in eachrow(P))
    order = sortperm(view(lo,1,:))
    hits = Set{Tuple{Int,Int}}()
    for a in eachindex(order)
        i = order[a]
        for b in a+1:length(order)
            j = order[b]
            lo[1,j]>hi[1,i]+tol && break
            (lo[2,j]>hi[2,i]+tol || lo[2,i]>hi[2,j]+tol ||
                lo[3,j]>hi[3,i]+tol || lo[3,i]>hi[3,j]+tol) && continue
            f,g = tris[i],tris[j]
            if _mesh_crossing(P,(f[1],f[2],f[3]),(g[1],g[2],g[3]),tol)
                push!(hits,minmax(f[4],g[4]))
            end
        end
    end
    sort!(collect(hits))
end

"""
    mesh_diagnostics(mesh; check_intersections=true)

Check edge incidences, vertex links, geometry and genus. The counts are
`n_vertices`, `n_edges`, `n_cells`, `n_components`, `n_boundary_edges`,
`n_boundary_loops`, `n_nonmanifold_edges` and `n_pinched_vertices`.
Inspect `closed`, `pinched_vertices`, `euler_characteristic` and `genus`
together. The flag `orientable` tests the supplied winding, while
`can_orient` tests whether flipping faces could repair `orientation_conflicts`.
Geometry fields are `area`, `signed_volume`, `min_triangle_area`,
`degenerate_cells`, `normal_consistency` and `self_intersections`.
The last field lists numerical contact pairs beyond shared simplices.
Skipping this test returns `nothing`.

For tetrahedra the result also gives `n_nonmanifold_facets` and `metadata`.
Surface checks use the boundary. The list `pinched_vertices` uses original
vertex numbers. The map `metadata[:skin_vertex_map]` takes boundary vertices
to original vertices. Look up each boundary face in `degenerate_cells` or
`self_intersections` through `metadata[:skin_face_map]` to obtain `parent_cell`
and `local_face`, numbered opposite the corresponding local vertex.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> mesh_diagnostics(m).n_boundary_edges==3
true
```
"""
function mesh_diagnostics(m::ManifoldMesh{T};check_intersections=true) where T
    if !_mesh_status(m)
        edges,facets = _mesh_tet(m)
        boundary = _mesh_skin(m,facets)
        skin = mesh_diagnostics(boundary;check_intersections)
        metadata = boundary.metadata
        pinched_vertices = metadata[:skin_vertex_map][skin.pinched_vertices]
        χ = n_vertices(m)-length(edges)+length(facets)-n_cells(m)
        return (;skin...,n_vertices=n_vertices(m),n_cells=n_cells(m),n_edges=length(edges),
            euler_characteristic=χ,signed_volume=_mesh_tet_volume(m),pinched_vertices,metadata,
            n_nonmanifold_facets=count(v->length(v)>2,values(facets)))
    end
    edges = _mesh_edges(m)
    border = _mesh_boundary(edges)
    bad = _mesh_pinched(m)
    _,shells,nshells,can_orient = _mesh_orient(m,edges)
    conflicts = count(v->length(v)==2 && v[1][1]==v[2][1],values(edges))
    nonmanifold = count(v->length(v)>2,values(edges))
    orientable = can_orient && conflicts==0
    adj = [Int[] for _ in 1:n_vertices(m)]
    for (a,b) in keys(edges)
        push!(adj[a],b)
        push!(adj[b],a)
    end
    _,nc = _mesh_components(adj)
    tris = _mesh_tris(m)
    areas = T[]
    degenerate = Int[]
    for (a,b,c,l) in tris
        n,s = _mesh_cross(m.points,a,b,c)
        push!(areas,norm(n)/2)
        norm(n)<=32eps(T)*s && push!(degenerate,l)
    end
    χ = n_vertices(m)-length(edges)+n_cells(m)
    valid = nonmanifold==0 && isempty(bad)
    closed = valid && isempty(border.edges)
    genus = valid && orientable ? div(2nc-length(border.loops)-χ,2) : nothing
    inter = check_intersections ? _mesh_intersections(m,tris) : nothing
    normal_ok = if isnothing(m.normals) || !isempty(degenerate) || !valid
        nothing
    else
        try
            N = vertex_normals(m)
            all(i->abs(norm(m.normals[:,i])-1)<sqrt(eps(T))*8 &&
                dot(m.normals[:,i],N[:,i])>0,axes(N,2))
        catch e
            e isa ArgumentError || rethrow()
            false
        end
    end
    (;n_vertices=n_vertices(m),n_edges=length(edges),n_cells=n_cells(m),n_components=nc,
        n_boundary_edges=length(border.edges),n_boundary_loops=length(border.loops),
        n_nonmanifold_edges=nonmanifold,n_pinched_vertices=length(bad),pinched_vertices=bad,
        orientable,can_orient,orientation_conflicts=conflicts,closed,euler_characteristic=χ,
        genus,area=sum(areas),signed_volume=closed && orientable ?
            T(sum(_mesh_shell_sums(m,shells,nshells))/6) : nothing,
        min_triangle_area=minimum(areas),degenerate_cells=unique(degenerate),
        self_intersections=inter,normal_consistency=normal_ok)
end


# The interchange profile is deliberately small. Unknown fields are errors.
const _MESH_AUTHOR = "Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
function _mesh_atomic(writer,path::AbstractString,m;kw...)
    mktemp(dirname(abspath(path))) do filename,io
        writer(io,m;kw...)
        close(io)
        Base.Filesystem.rename(filename,path)
    end
    path
end
function _mesh_wire(m::ManifoldMesh{T},fmt,lossy) where T
    if !(T in (Float32,Float64))
        lossy || throw(ArgumentError("Pass allow_lossy=true for conversion to Float64."))
        normals = isnothing(m.normals) ? nothing : Float64.(m.normals)
        m = ManifoldMesh(Float64.(m.points),m.connectivity,m.offsets,m.kinds;normals,
            vertex_fields=_mesh_fields(Float64,m.vertex_fields),cell_fields=_mesh_fields(Float64,m.cell_fields))
    end
    if fmt==:vtu
        all(is_supported_vtu_cell,m.kinds) || throw(ArgumentError("Unsupported VTK cell."))
        vnames,cnames = VTU_SCHEMA.optional_point_fields,VTU_SCHEMA.optional_cell_fields
        haskey(m.vertex_fields,:velocity) && throw(ArgumentError("Velocity requires a vector field."))
    else
        is_supported_mesh_format(fmt) || throw(ArgumentError("Unsupported surface format."))
        _mesh_surface(m)
        vnames = fmt==:ply ? MESH_EXPORT_SCHEMA.optional_vertex_fields : ()
        cnames = ()
        isnothing(m.normals) && throw(ArgumentError("The surface schema requires vertex normals."))
        if fmt==:ply && n_vertices(m)>typemax(Int32)
            throw(ArgumentError("PLY indices exceed signed 32-bit storage."))
        end
    end
    for (fields,names,n) in ((m.vertex_fields,vnames,n_vertices(m)),(m.cell_fields,cnames,n_cells(m)))
        for (k,v) in fields
            k in names || throw(ArgumentError("Field $k is outside the $fmt schema."))
            length(v)==n && all(isfinite,v) || throw(ArgumentError("Invalid field $k."))
        end
    end
    all(isfinite,m.points) || throw(ArgumentError("Nonfinite mesh coordinates."))
    all(v->1<=v<=n_vertices(m),m.connectivity) || throw(ArgumentError("Invalid cell index."))
    if !isnothing(m.normals)
        all(x->abs(norm(x)-1)<=8sqrt(eps(eltype(x))),eachcol(m.normals)) ||
            throw(ArgumentError("All normals must be unit vectors."))
    end
    for j in 1:n_cells(m)
        f = cell_vertices(m,j)
        length(unique(f))==_CELL_ARITY[m.kinds[j]] || throw(ArgumentError("Repeated cell index."))
        if m.kinds[j] in (:triangle,:quad,:tetra)
            a,b,c = f
            normal,scale = _mesh_cross(m.points,a,b,c)
            τ = 32eps(eltype(m.points))
            norm(normal)>τ*scale || throw(ArgumentError("Degenerate face."))
            if m.kinds[j]==:quad
                v,h = _mesh_cross(m.points,a,c,f[4])
                norm(v)>τ*h && dot(normal,v)>0 || throw(ArgumentError("Folded quad."))
            elseif m.kinds[j]==:tetra
                v = m.points[:,f[4]]-m.points[:,a]
                dot(normal,v)>τ*norm(normal)*norm(v) || throw(ArgumentError("Invalid tetrahedron orientation."))
            end
        end
    end
    m
end
function _mesh_load(P,conn,offs,kinds,fmt;N=nothing,vertex=Dict(),cell=Dict())
    T = eltype(P)
    m = ManifoldMesh(P,conn,offs,kinds;normals=N,
        vertex_fields=_mesh_fields(T,vertex),cell_fields=_mesh_fields(T,cell))
    _mesh_wire(m,fmt,false)
end

"""
    write_ply(io_or_path, mesh; allow_lossy=false)

Write an ASCII PLY surface with zero-based faces, unit normals and
schema scalar properties. A path is replaced only after successful
serialisation. Wider scalar types need explicit permission.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_ply(io,m);

julia> seekstart(io);

julia> read_ply(io).points == p
true
```
"""
function write_ply(io::IO,mesh::ManifoldMesh;allow_lossy=false)
    m = _mesh_wire(mesh,:ply,allow_lossy)
    fl = eltype(m.points)==Float32 ? "float" : "double"
    names = sort!(collect(keys(m.vertex_fields)))
    println(io,"ply\nformat ascii 1.0\ncomment ",_MESH_AUTHOR)
    println(io,"element vertex ",n_vertices(m))
    for name in (:x,:y,:z,:nx,:ny,:nz,names...)
        println(io,"property ",fl," ",name)
    end
    println(io,"element face ",n_cells(m),"\nproperty list uchar int vertex_indices\nend_header")
    for j in 1:n_vertices(m)
        join(io,m.points[:,j]," ")
        print(io," ")
        join(io,m.normals[:,j]," ")
        for k in names
            print(io," ",m.vertex_fields[k][j])
        end
        println(io)
    end
    for i in 1:n_cells(m)
        f = cell_vertices(m,i)
        print(io,length(f)," ")
        join(io,f .- 1," ")
        println(io)
    end
    nothing
end
write_ply(path::AbstractString,m::ManifoldMesh;kw...) = _mesh_atomic(write_ply,path,m;kw...)

_mesh_req(v,msg) = v || throw(ArgumentError(msg))
function _mesh_ply_count(line,kind)
    fields = split(line)
    _mesh_req(length(fields)==3 && fields[1]=="element" && fields[2]==kind,
        "Expected a PLY element $kind count.")
    n = tryparse(Int,fields[3])
    _mesh_req(!isnothing(n) && n>=0,"Invalid PLY $kind count.")
    n
end
function _mesh_face!(conn,offs,kinds,f)
    n = length(f)
    _mesh_req(n in (3,4),"Expected a triangular or quadrilateral face.")
    append!(conn,f)
    push!(offs,length(conn))
    push!(kinds,n==3 ? :triangle : :quad)
end

"""
    read_ply(io_or_path)

Read the ASCII surface profile with ordered position, normal and
optional scalar properties. Convert zero-based indices once.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_ply(io,m);

julia> seekstart(io);

julia> read_ply(io).points == p
true
```
"""
function read_ply(io::IO)
    _mesh_req(readline(io)=="ply" && readline(io)=="format ascii 1.0","Expected ASCII PLY.")
    line = readline(io)
    while startswith(line,"comment ")
        line = readline(io)
    end
    n = _mesh_ply_count(line,"vertex")
    line = readline(io)
    T = startswith(line,"property float ") ? Float32 : Float64
    names = Symbol[]
    while startswith(line,"property ")
        fields = split(line)
        _mesh_req(length(fields)==3 && fields[2]==(T==Float32 ? "float" : "double"),"Invalid scalar type.")
        push!(names,Symbol(fields[3]))
        line = readline(io)
    end
    _mesh_req(length(names)>=6 && names[1:6]==[:x,:y,:z,:nx,:ny,:nz] && allunique(names),
        "Invalid PLY attributes.")
    nc = _mesh_ply_count(line,"face")
    _mesh_req(readline(io)=="property list uchar int vertex_indices" && readline(io)=="end_header",
        "Unsupported face property.")
    data = Matrix{T}(undef,length(names),n)
    for i in 1:n
        v = parse.(T,split(readline(io)))
        _mesh_req(length(v)==length(names),"Wrong PLY attribute count.")
        data[:,i] = v
    end
    vertex = Dict(names[j]=>data[j,:] for j in 7:length(names))
    conn,offs,kinds = Int[],Int[],Symbol[]
    for i in 1:nc
        f = parse.(Int,split(readline(io)))
        _mesh_req(!isempty(f) && f[1]==length(f)-1,"Incorrect PLY face length.")
        _mesh_face!(conn,offs,kinds,f[2:end].+1)
    end
    _mesh_req(isempty(strip(read(io,String))),"Extra PLY data.")
    _mesh_load(data[1:3,:],conn,offs,kinds,:ply;N=data[4:6,:],vertex)
end
read_ply(path::AbstractString) = open(read_ply,path)

"""
    write_obj(io_or_path,mesh; allow_lossy=false)

Write Wavefront positions and unit normals with paired one-based
indices. Scalar attributes are rejected because this profile cannot
preserve them. The precision comment records the storage type.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_obj(io,m);

julia> seekstart(io);

julia> read_obj(io).points == p
true
```
"""
function write_obj(io::IO,mesh::ManifoldMesh;allow_lossy=false)
    m = _mesh_wire(mesh,:obj,allow_lossy)
    println(io,"# ",_MESH_AUTHOR,"\n# precision ",eltype(m.points))
    for (tag,A) in (("v",m.points),("vn",m.normals)), x in eachcol(A)
        print(io,tag," ")
        join(io,x," ")
        println(io)
    end
    for j in 1:n_cells(m)
        print(io,"f")
        for i in cell_vertices(m,j)
            print(io," ",i,"//",i)
        end
        println(io)
    end
    nothing
end
write_obj(path::AbstractString,m::ManifoldMesh;kw...) = _mesh_atomic(write_obj,path,m;kw...)

"""
    read_obj(io_or_path)

Read a Wavefront surface with one normal per vertex and positive,
matching position and normal indices. Reject texture or material data.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_obj(io,m);

julia> seekstart(io);

julia> read_obj(io).points == p
true
```
"""
function read_obj(io::IO)
    lines = readlines(io)
    precision_tag = nothing
    for line in lines
        fields = split(line)
        length(fields)>=2 && fields[1]=="#" && fields[2]=="precision" || continue
        _mesh_req(length(fields)==3 && fields[3] in ("Float32","Float64"),"Invalid OBJ precision.")
        _mesh_req(isnothing(precision_tag) || fields[3]==precision_tag,"Conflicting OBJ precision comments.")
        precision_tag = fields[3]
    end
    T = precision_tag=="Float32" ? Float32 : Float64
    coords,normals = T[],T[]
    conn,offs,kinds = Int[],Int[],Symbol[]
    for line in lines
        a = split(line)
        (isempty(a) || startswith(a[1],"#")) && continue
        if a[1] in ("v","vn")
            _mesh_req(length(a)==4,"Expected three coordinates.")
            append!(a[1]=="v" ? coords : normals,parse.(T,a[2:end]))
        elseif a[1]=="f"
            f = Int[]
            for field in a[2:end]
                v = split(field,"//")
                _mesh_req(length(v)==2 && v[1]==v[2],"OBJ normal index mismatch.")
                push!(f,parse(Int,v[1]))
            end
            _mesh_face!(conn,offs,kinds,f)
        else
            throw(ArgumentError("Unsupported OBJ statement."))
        end
    end
    _mesh_load(reshape(coords,3,:),conn,offs,kinds,:obj;N=reshape(normals,3,:))
end
read_obj(path::AbstractString) = open(read_obj,path)

function _mesh_array(io,name,A,k=1)
    print(io,"        <DataArray type=\"",eltype(A),"\" Name=\"",name,
        "\" NumberOfComponents=\"",k,"\" format=\"ascii\">")
    join(io,vec(A)," ")
    println(io,"</DataArray>")
end
"""
    write_vtu(io_or_path,mesh; allow_lossy=false,include_normals=false)

Write one ASCII VTK XML UnstructuredGrid piece. The optional
Normals array is an extension. Cell offsets are cumulative end
positions. Only connectivity is shifted to zero-based numbering.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_vtu(io,m);

julia> seekstart(io);

julia> read_vtu(io).points == p
true
```
"""
function write_vtu(io::IO,mesh::ManifoldMesh;allow_lossy=false,include_normals=false)
    m = _mesh_wire(mesh,:vtu,allow_lossy)
    include_normals && isnothing(m.normals) && throw(ArgumentError("Normals were requested but absent."))
    println(io,"<?xml version=\"1.0\"?>\n<!-- ",_MESH_AUTHOR," -->")
    println(io,"<VTKFile type=\"UnstructuredGrid\" version=\"",VTU_SCHEMA.vtk_version,
        "\" byte_order=\"LittleEndian\">\n  <UnstructuredGrid>")
    println(io,"    <Piece NumberOfPoints=\"",n_vertices(m),"\" NumberOfCells=\"",n_cells(m),"\">")
    println(io,include_normals ? "      <PointData Normals=\"Normals\">" : "      <PointData>")
    for name in sort!(collect(keys(m.vertex_fields)))
        _mesh_array(io,name,m.vertex_fields[name])
    end
    include_normals && _mesh_array(io,"Normals",m.normals,3)
    println(io,"      </PointData>\n      <CellData>")
    for name in sort!(collect(keys(m.cell_fields)))
        _mesh_array(io,name,m.cell_fields[name])
    end
    println(io,"      </CellData>\n      <Points>")
    _mesh_array(io,"points",m.points,3)
    println(io,"      </Points>\n      <Cells>")
    _mesh_array(io,"connectivity",Int64.(m.connectivity .- 1))
    _mesh_array(io,"offsets",Int64.(m.offsets))
    _mesh_array(io,"types",UInt8[vtu_cell_code(k) for k in m.kinds])
    println(io,"      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>")
    nothing
end
write_vtu(path::AbstractString,m::ManifoldMesh;kw...) = _mesh_atomic(write_vtu,path,m;kw...)


# This reader accepts one inline ASCII piece. No XML entity expansion or external resources.
function _mesh_tag(line,tag,allowed)
    # Consume the entire opening tag, including separators between attributes.
    m = match(r"\A<(\w+)((?:[ \t]+\w+=\"[^\"<>&]*\")+)[ \t]*>\z",strip(line))
    _mesh_req(!isnothing(m) && m[1]==tag,"Malformed $tag opening tag.")
    result = Dict{String,String}()
    for a in eachmatch(r"(\w+)=\"([^\"]*)\"",m[2])
        k,v = a.captures
        _mesh_req(k in allowed,"Unsupported $tag attribute $k.")
        _mesh_req(!haskey(result,k),"Repeated attribute $k.")
        result[k] = v
    end
    result
end
function _mesh_data(io,tag,expected,allowed,storage)
    opening = strip(readline(io))
    _mesh_req(opening=="<$tag>" || (tag=="PointData" && opening=="<PointData Normals=\"Normals\">"),
        "Missing $tag section.")
    result = Dict{Symbol,Any}()
    while true
        row = strip(readline(io))
        row=="</$tag>" && break
        body = split(row,'>';limit=2)
        _mesh_req(length(body)==2 && endswith(body[2],"</DataArray>"),"Malformed inline data array.")
        info = _mesh_tag(body[1]*">","DataArray",("Name","NumberOfComponents","type","format"))
        name = Symbol(get(info,"Name",""))
        _mesh_req(name in allowed && !haskey(result,name),"Unsupported or repeated $tag field.")
        _mesh_req(get(info,"format","")=="ascii","Only ASCII arrays are supported.")
        n = name in (:Normals,:points) ? 3 : 1
        _mesh_req(get(info,"NumberOfComponents","1")==string(n),"Wrong component count.")
        typ = get(info,"type","")
        if tag=="Cells"
            _mesh_req(typ==(name==:types ? "UInt8" : "Int64"),"Wrong cell integer type.")
            T = Int
        else
            _mesh_req(typ in ("Float64","Float32"),"Invalid floating-point array.")
            T = typ=="Float32" ? Float32 : Float64
            isnothing(storage[]) && (storage[]=T)
            _mesh_req(T==storage[],"Mixed precision is outside the interchange profile.")
        end
        data = parse.(T,split(chopsuffix(body[2],"</DataArray>")))
        name==:connectivity || _mesh_req(length(data)==n*expected,"Wrong $tag tuple count.")
        result[name] = data
    end
    result
end

"""
    read_vtu(io_or_path)

Read the single-piece, inline ASCII profile emitted by `write_vtu`.
Validate the LittleEndian declaration, attribute syntax, tuple counts,
field names, storage and cumulative offsets. The reader rejects binary,
appended and higher-order data.
The cell representation follows [Schroeder et al. (2000)](@cite:Schroeder2000), page 25.

```jldoctest
julia> using ContinuationManifolds

julia> p = [0. 1 0; 0 0 1; 0 0 0];

julia> m = surface_mesh(p,reshape(1:3,3,1));

julia> io = IOBuffer();

julia> write_vtu(io,m);

julia> seekstart(io);

julia> read_vtu(io).points == p
true
```
"""
function read_vtu(io::IO)
    _mesh_req(strip(readline(io))=="<?xml version=\"1.0\"?>","Expected XML declaration.")
    tag = strip(readline(io))
    if startswith(tag,"<!--")
        _mesh_req(occursin(r"\A<!--(?:[^-]|-(?!-))*-->\z",tag),"Invalid VTU comment.")
        tag = strip(readline(io))
    end
    info = _mesh_tag(tag,"VTKFile",("type","version","byte_order"))
    _mesh_req(get(info,"byte_order","")=="LittleEndian","Expected LittleEndian byte order.")
    _mesh_req(get(info,"type","")=="UnstructuredGrid" && get(info,"version","")==VTU_SCHEMA.vtk_version,
        "Incompatible unstructured grid.")
    _mesh_req(strip(readline(io))=="<UnstructuredGrid>","Missing unstructured grid.")
    piece = _mesh_tag(readline(io),"Piece",("NumberOfPoints","NumberOfCells"))
    nv = parse(Int,get(piece,"NumberOfPoints","-1"))
    nc = parse(Int,get(piece,"NumberOfCells","-1"))
    _mesh_req(nv>=0 && nc>=0,"Invalid piece counts.")
    storage = Ref{Union{Nothing,DataType}}(nothing)
    vertex = _mesh_data(io,"PointData",nv,(VTU_SCHEMA.optional_point_fields...,:Normals),storage)
    cell = _mesh_data(io,"CellData",nc,VTU_SCHEMA.optional_cell_fields,storage)
    points = _mesh_data(io,"Points",nv,(:points,),storage)
    C = _mesh_data(io,"Cells",nc,(:connectivity,:offsets,:types),storage)
    _mesh_req(length(points)==1 && length(C)==3,"Missing required arrays.")
    for closing in ("</Piece>","</UnstructuredGrid>","</VTKFile>")
        _mesh_req(strip(readline(io))==closing,"Invalid VTU structure.")
    end
    _mesh_req(isempty(strip(read(io,String))),"Extra VTU content.")
    N = pop!(vertex,:Normals,nothing)
    codes = Dict(vtu_cell_code(k)=>k for k in keys(_CELL_ARITY))
    _mesh_req(all(k->haskey(codes,k),C[:types]),"Unsupported VTK cell code.")
    kinds = Symbol[codes[k] for k in C[:types]]
    _mesh_load(reshape(points[:points],3,nv),C[:connectivity].+1,C[:offsets],kinds,:vtu;
        N=isnothing(N) ? nothing : reshape(N,3,nv),vertex,cell)
end
read_vtu(path::AbstractString) = open(read_vtu,path)

# Compile the common, field-independent surface and interchange operations once.
for T in (Float32,Float64)
    M = ManifoldMesh{T}
    precompile(surface_mesh,(Matrix{T},Matrix{Int}))
    for f in (mesh_diagnostics,mesh_volume,vertex_normals)
        precompile(f,(M,))
    end
    for f in (write_ply,write_obj,write_vtu)
        precompile(f,(IOBuffer,M))
        T===Float64 && precompile(f,(String,M))
    end
end
for f in (read_ply,read_obj,read_vtu)
    precompile(f,(IOBuffer,))
    precompile(f,(String,))
end
