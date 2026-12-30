# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export DomainBox, in_domain, boundary_distances, ManifoldProblem, ManifoldChart,
       compute_tangent_frame, transport_tangent_frame, principal_angles,
       chart_lift, chart_curvature, chart_radius_proposal

"""
    DomainBox(keys, lower, upper)
    DomainBox(key => (lo, hi), ...)
    DomainBox(; name = (lo, hi), ...)

Bound packed coordinates (positive indices), the parameter or active monitors
(names), or scalar functions of the full state. Bounds are finite, ordered
and inclusive in the units of each observable. The construction follows the
monitor domains of [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Chapter 14.

```jldoctest
julia> using ContinuationManifolds

julia> b = DomainBox(1 => (-1,1), :p => (0,2)); length(b.lower)
2
```
"""
struct DomainBox{T<:Real}
    keys::Vector{Any}
    lower::Vector{T}
    upper::Vector{T}
    function DomainBox(keys, lower, upper)
        length(keys) == length(lower) == length(upper) ||
            throw(DimensionMismatch("Give a lower and an upper bound for each observable."))
        isempty(keys) && throw(ArgumentError("Supply at least one interval."))
        allunique(keys) || throw(ArgumentError("Repeated domain observable."))
        for (key,lo,hi) in zip(keys,lower,upper)
            if key isa Integer && (key isa Bool || !(1 <= key <= typemax(Int)))
                throw(ArgumentError(lazy"Coordinate index $key must be a positive machine index."))
            end
            _check_finite_real("lower",lo)
            _check_finite_real("upper",hi)
            lo <= hi || throw(ArgumentError("Domain endpoints are reversed."))
        end
        T = promote_type(map(typeof,lower)...,map(typeof,upper)...)
        return new{T}(Any[keys...],collect(T,lower),collect(T,upper))
    end
end
DomainBox(p::Pair, ps::Pair...) = DomainBox((p,ps...))
function DomainBox(bounds::Union{AbstractDict,NamedTuple,Tuple{Vararg{Pair}},AbstractVector{<:Pair}})
    items = bounds isa Union{AbstractDict,NamedTuple} ? collect(pairs(bounds)) : collect(bounds)
    all(entry -> length(last(entry)) == 2, items) ||
        throw(ArgumentError("Each interval must have two endpoints."))
    return DomainBox(first.(items),first.(last.(items)),last.(last.(items)))
end
DomainBox(; kwargs...) = DomainBox((; kwargs...))
DomainBox(lower::AbstractVector{<:Real},upper::AbstractVector{<:Real}) =
    DomainBox(collect(eachindex(lower)),lower,upper)

"""
    ManifoldProblem(zp::ZeroProblem, dim; domain=nothing, observable=nothing,
                    second_derivative=nothing)
    ManifoldProblem(residual, dim; jacobian=nothing, second_derivative=nothing,
                    monitors=MonitorFunction[], metric=EuclideanMetric(),
                    domain=nothing, observable=nothing, parameter_name=:p)

Wrap the staged equations of [Dankowicz and Schilder (2013)](@cite:Dankowicz2013)
for dimension `dim ⩾ 2`. The packed point is `[x; p]`. For `n` state entries
and a length-`m` vector `residual(x,p)`, supply the optional Jacobian as
`jacobian(x,p) = (Jx,Jp)`. The state block `Jx` is an `m×n` matrix.
The parameter derivative `Jp` is a length-`m` vector, even for one equation.
The residual constructor also accepts an `m×1` matrix and takes its column.

The optional bilinear map `second_derivative(x,p,v,μ,w,ν)` returns the
second derivative at `[x; p]` applied to `[v; μ]` and `[w; ν]`, as a vector
with one entry per residual row. The arguments `x, v, w` are length-`n`
`AbstractVector{T}` values (possibly views). The arguments `p, μ, ν` are
scalars of the working type `T`. With extra constraint rows, supply the
derivative of the entire staged residual on the augmented state.
The seed determines the dimension check. The observable maps a packed
point to display coordinates or controls.

```jldoctest
julia> using ContinuationManifolds

julia> ManifoldProblem((x,p) -> [sum(abs2,x)+p^2-1],2).dim
2
```
"""
struct ManifoldProblem
    zp::ZeroProblem
    dim::Int
    domain::Union{Nothing,DomainBox}
    observable::Any
    second_derivative::Any
    function ManifoldProblem(zp::ZeroProblem,dim::Integer;domain=nothing,observable=nothing,
                             second_derivative=nothing)
        k = _check_positive_int("dimension",dim; min_val=2)
        if domain !== nothing
            domain isa DomainBox || throw(ArgumentError("Use a DomainBox for bounds."))
            for key in domain.keys
                key isa Symbol && key != zp.parameter_name &&
                    !any(m -> m.name == key && m.active,zp.monitors) &&
                    throw(ArgumentError("Use the parameter name or an active monitor."))
            end
        end
        new(zp,k,domain,observable,second_derivative)
    end
end
function ManifoldProblem(residual,dim::Integer; jacobian=nothing,second_derivative=nothing,
                         monitors=MonitorFunction[],metric::AbstractContinuationMetric=EuclideanMetric(),domain=nothing,
                         observable=nothing,parameter_name=:p)
    # WaveContinuation expects a vector for the parameter column.
    function jac(x,p)
        Jx,Jp = jacobian(x,p)
        if Jp isa AbstractMatrix
            size(Jp) == (size(Jx,1),1) ||
                throw(DimensionMismatch("Supply one parameter column matching the rows of Jx."))
            Jp = vec(Jp)
        end
        return Jx,Jp
    end
    zp = ZeroProblem(residual; jacobian=isnothing(jacobian) ? nothing : jac,
                     monitors,metric,parameter_name)
    return ManifoldProblem(zp,dim; domain,observable,second_derivative)
end

_atlas_x(u) = view(u,1:length(u)-1)
_atlas_w(prob,u) = _metric_weights_vector(prob.zp.metric,length(u),eltype(u))
_atlas_tol(::Type{T},tol) where T = isnothing(tol) ? T(64)*unit_roundoff(T) :
    T(_check_positive_real("tol",tol))

function _atlas_validate(prob,u)
    all(isfinite,u) || throw(ArgumentError("The seed must be finite."))
    length(u) > prob.dim || throw(DimensionMismatch("At least one residual row is required."))
    d = problem_dimension(prob.zp,_atlas_x(u),last(u))
    d.expected_dimension == prob.dim ||
        throw(DimensionMismatch(lazy"Expected dimension $(prob.dim), got $(d.expected_dimension)."))
    return nothing
end

function _atlas_coordinate(key::Integer,u)
    1 <= key <= length(u) && !(key isa Bool) ||
        throw(ArgumentError(lazy"Coordinate index $key is outside 1:$(length(u))."))
    return Int(key)
end

function _atlas_value(key,u,prob)
    if key isa Integer
        val = u[_atlas_coordinate(key,u)]
    elseif key isa Symbol
        zp = prob isa ZeroProblem ? prob : prob.zp
        if key == zp.parameter_name
            val = last(u)
        else
            idx = findfirst(m -> m.active && m.name == key,zp.monitors)
            isnothing(idx) && throw(ArgumentError("Unknown active monitor."))
            val = zp.monitors[idx].func(u[1:end-1],last(u))
        end
    else
        val = key(u)
    end
    return eltype(u)(_check_finite_real("observable",val))
end

"""
    boundary_distances(box, u, prob)

Return signed inward slacks in lower, upper order for each interval, in
observable units. Coordinate indices must lie in `1:length(u)`. An invalid
index raises `ArgumentError`. The monitor convention is that of
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), §14.2.

```jldoctest
julia> using ContinuationManifolds

julia> boundary_distances(DomainBox(1 => (0,2)),[1.0],nothing) == [1,1]
true
```
"""
function boundary_distances(box::DomainBox,u::AbstractVector{T},prob) where T
    d = Vector{T}(undef,2length(box.keys))
    for i in eachindex(box.keys)
        y = _atlas_value(box.keys[i],u,prob)
        d[2i-1] = y-T(box.lower[i])
        d[2i] = T(box.upper[i])-y
    end
    return d
end
boundary_distances(::Nothing,u,prob) = eltype(u)[]

"""
    in_domain(box, u, prob; tol=0)

Test all closed intervals at a packed point with absolute slack `tol`.
The tests use the bounds in [Dankowicz and Schilder (2013)](@cite:Dankowicz2013),
Example 14.4.

```jldoctest
julia> using ContinuationManifolds

julia> in_domain(DomainBox(1 => (-1,1)),[1.0],nothing)
true
```
"""
function in_domain(box,u,prob;tol=0)
    _check_nonneg_real("tol",tol)
    return all(d -> d >= -tol,boundary_distances(box,u,prob))
end

"""
    ManifoldChart{T}(id, center, tangent, radius, tested_radius, curvature,
                     residual_norm, parent, revision, status, monitor_values,
                     neighbors, metadata)

Store a corrected centre, a metric frame and the working and tested radii.
The chart follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), §11.1.6.
The parent of a seed is zero. A revision invalidates old frontier entries.

```jldoctest
julia> using ContinuationManifolds

julia> ManifoldChart{Float64} <: AbstractManifoldChart{Float64}
true
```
"""
mutable struct ManifoldChart{T<:AbstractFloat} <: AbstractManifoldChart{T}
    id::Int
    center::Vector{T}
    tangent::Matrix{T}
    radius::T
    tested_radius::T
    curvature::T
    residual_norm::T
    parent::Int
    revision::Int
    status::Symbol
    monitor_values::Dict{Symbol,T}
    neighbors::Vector{Int}
    metadata::Dict{Symbol,Any}
end

function _atlas_jac(zp,u::AbstractVector{T}) where T
    J,j = evaluate_jacobian(zp,_atlas_x(u),last(u))
    return Matrix{T}(hcat(J,j))
end
_atlas_res(zp,u::AbstractVector{T}) where T =
    Vector{T}(evaluate_residual(zp,_atlas_x(u),last(u)))

"""
    compute_tangent_frame(prob, u; metric=prob.zp.metric, reference=nothing)

Return the metric-orthonormal kernel of the full Jacobian. Reject rank loss.
For the singular factors on p. 236 of [Allgower and Georg (2003)](@cite:Allgower2003),
the aligned frame is `Q V₂ V₁ᵀ`, so the reference overlap is positive definite.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); size(compute_tangent_frame(s.problem,[s.x0; s.p0]))
(3, 2)
```
"""
function compute_tangent_frame(prob::ManifoldProblem,u::AbstractVector{T};
                               metric=prob.zp.metric,reference=nothing) where {T<:AbstractFloat}
    _atlas_validate(prob,u)
    w = _metric_weights_vector(metric,length(u),T)
    sw = sqrt.(w)
    J = _atlas_jac(prob.zp,u)::Matrix{T}
    all(isfinite,J) || throw(ArgumentError("Nonfinite Jacobian."))
    V = _generic_nullspace(J ./ transpose(sw))
    size(V,2) == prob.dim || throw(ArgumentError("The manifold Jacobian has lost rank."))
    Q = V ./ sw
    isnothing(reference) && return Q
    return _procrustes_align(Matrix{T}(reference),Q; w,min_overlap=sqrt(eps(T))).Q
end

"""
    principal_angles(Q1, Q2; metric=EuclideanMetric())

Return ascending angles in radians between metric-orthonormal frames using
both the projected and complementary components. The angles test neighbouring
planes as in [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), p. 359.

```jldoctest
julia> using ContinuationManifolds

julia> Q = [1.0 0; 0 1; 0 0]; maximum(principal_angles(Q,Q)) < 1e-12
true
```
"""
function principal_angles(Q1::AbstractMatrix{T},Q2::AbstractMatrix{T};
                          metric=EuclideanMetric()) where {T<:AbstractFloat}
    return _principal_angles(Q1,Q2;w=_metric_weights_vector(metric,size(Q1,1),T))
end

# Check against the public augmented metric, including the final parameter.
function _atlas_check_frame(metric::AbstractContinuationMetric,q::Matrix{T}) where T
    δ = max(T(64)*size(q,1)*eps(T),T(8)*sqrt(eps(T)))
    for j in axes(q,2)
        v = view(q,1:size(q,1)-1,j)
        abs(metric_norm(metric,v,q[end,j])-1) <= δ ||
            throw(ArgumentError("Normalize the frame in the problem metric."))
        for i in 1:j-1
            z = view(q,1:size(q,1)-1,i)
            abs(metric_dot(metric,z,q[end,i],v,q[end,j])) <= δ ||
                throw(ArgumentError("Use mutually orthogonal tangent columns."))
        end
    end
end

# The unknown permutation is independent of the physical parameter ordering.
# In the operator path pivot only the k reference rows, never assemble J.
function _atlas_border(prob::ManifoldProblem,u::AbstractVector{T},L,solver) where T
    m = length(u)-size(L,1)
    m > 0 || throw(DimensionMismatch("The core block must be nonempty."))
    J = _atlas_jac(prob.zp,u)::Matrix{T}
    size(J) == (m,length(u)) || throw(DimensionMismatch("Wrong Jacobian size."))
    piv = _generic_qr_pivoted(J)
    piv.rank == m || return nothing
    a,b = piv.perm[1:m],piv.perm[m+1:end]
    F = factorize_bordered(J[:,a],J[:,b],Matrix(transpose(L[:,a])),L[:,b];solver)
    return (F,invperm(piv.perm))
end

function _atlas_border(prob::ManifoldProblem,u::AbstractVector{T},L,solver::KrylovBordered) where T
    k = size(L,1)
    perm = _generic_qr_pivoted(L).perm
    undo = invperm(vcat(perm[k+1:end],perm[1:k]))
    function op(v,y)
        z = vcat(v,y)[undo]
        jz = evaluate_jvp(prob.zp,_atlas_x(u),last(u),_atlas_x(z),last(z))::Vector{T}
        return (jz,L*z)
    end
    return ((; op,solver),undo)
end

_atlas_solve(F,f,g) = bordered_solve(F,f,g)
_atlas_solve(F::NamedTuple,f,g) = bordered_solve(F.op,f,g;solver=F.solver)
function _atlas_apply(B,f,g)
    isnothing(B) && return nothing
    F,undo = B
    r = _atlas_solve(F,f,g)
    r.converged && isfinite(r.backward_error) || return nothing
    return vcat(r.x,r.y)[undo]
end

function _atlas_transport(prob::ManifoldProblem,u::AbstractVector{T},Q,w,solver) where T
    n,k = size(Q)
    B = _atlas_border(prob,u,transpose(w .* Q),solver)
    V = Matrix{T}(undef,n,k)
    g,f = zeros(T,k),zeros(T,n-k)
    for j in 1:k
        g[j] = one(T)
        col = _atlas_apply(B,f,g)
        isnothing(col) && return nothing
        V[:,j] = col
        g[j] = zero(T)
    end
    U = first(_metric_orthonormalize(V,w))
    return _procrustes_align(Q,U;w).Q
end

"""
    transport_tangent_frame(prob, u_new, Q_ref; linear_solver=BEMBordered())

Solve for the derivative of the inverse chart with one bordered system
and one right-hand side per column. The construction in
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Eq. (11.23), is followed
by metric orthonormalization and alignment.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); u = [s.x0; s.p0]; Q = compute_tangent_frame(s.problem,u);

julia> transport_tangent_frame(s.problem,u,Q) ≈ Q
true
```
"""
function transport_tangent_frame(prob::ManifoldProblem,u_new,Q_ref;linear_solver=BEMBordered())
    _atlas_validate(prob,u_new)
    size(Q_ref) == (length(u_new),prob.dim) || throw(DimensionMismatch("Wrong frame size."))
    Q = _atlas_transport(prob,u_new,Q_ref,_atlas_w(prob,u_new),linear_solver)
    isnothing(Q) && throw(ArgumentError("Singular or unresolved chart transport."))
    return Q
end

# A fixed lower block constrains all iterates to the same normal fibre.
function _atlas_correct(prob::ManifoldProblem,center::AbstractVector{T},Q,s,w,tol,max_iter,solver,limit) where T
    L = transpose(w .* Q)
    pred = center + Q*s
    u = pred
    f = _atlas_res(prob.zp,u)::Vector{T}
    g = L*(u-center)-s
    rn,tn = norm(f),norm(g)
    it = 0
    while max(rn,tn) > tol && it < max_iter
        step = _atlas_apply(_atlas_border(prob,u,L,solver),-f,-g)
        isnothing(step) && break
        accepted = false
        it += 1
        for backtrack in 0:12
            trial = u + step
            if all(isfinite,trial) && _weighted_norm(trial-pred,w) <= limit
                ft,gt = _atlas_res(prob.zp,trial)::Vector{T},L*(trial-center)-s
                a,b = norm(ft),norm(gt)
                if max(a,b) < max(rn,tn)
                    u,f,g,rn,tn = trial,ft,gt,a,b
                    accepted = true
                    break
                end
            end
            step ./= T(2)
        end
        accepted || break
    end
    return (;u,converged=max(rn,tn)<=tol,residual_norm=rn,tangent_residual=tn,
            iterations=it,normal_departure=_weighted_norm(u-pred,w))
end

"""
    chart_lift(prob, center, Q, s; tol=nothing, max_iter=20,
               linear_solver=BEMBordered(), max_displacement=nothing)

Lift a tangent coordinate by damped Newton correction with fixed lower rows
as in [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Eqs. (11.24)–(11.25).
The displacement limit bounds departure from the predictor in metric units.
The default tolerance is 64 units of roundoff. The direct path uses
the bordered factorization of [Govaerts (2000)](@cite:Govaerts2000), §3.6.3.
Inspect `converged` before
using the transported tangent. Both angles are in radians. Matrix-free
solves use the method of [Saad and Schultz (1986)](@cite:Saad1986), Algorithm 4.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); u = [s.x0; s.p0]; Q = compute_tangent_frame(s.problem,u);

julia> chart_lift(s.problem,u,Q,[0.1,0.0]).converged
true
```
"""
function chart_lift(prob::ManifoldProblem,center::AbstractVector{T},Q,s;
                    tol=nothing,max_iter=20,linear_solver=BEMBordered(),
                    max_displacement=nothing) where {T<:AbstractFloat}
    _atlas_validate(prob,center)
    size(Q) == (length(center),prob.dim) && length(s) == prob.dim ||
        throw(DimensionMismatch("Frame or tangent coordinate has the wrong dimension."))
    _check_positive_int("max_iter",max_iter)
    w = _atlas_w(prob,center)
    limit = isnothing(max_displacement) ? T(Inf) :
        T(_check_nonneg_real("max_displacement",max_displacement))
    q,y = Matrix{T}(Q),collect(T,s)
    all(isfinite,y) && all(isfinite,q) || throw(ArgumentError("Nonfinite predictor."))
    _atlas_check_frame(prob.zp.metric,q)
    r = _atlas_correct(prob,center,q,y,w,_atlas_tol(T,tol),max_iter,linear_solver,limit)
    newQ = r.converged ? _atlas_transport(prob,r.u,q,w,linear_solver) : nothing
    ok = newQ !== nothing
    angle = ok ? maximum(_principal_angles(q,newQ;w)) : T(Inf)
    chord = iszero(norm(y)) ? zero(T) : atan(r.normal_departure,norm(y))
    return (;r...,converged=ok,tangent=newQ,chord_angle=chord,principal_angle=angle)
end

# Differentiate X(s) in its own tangent coordinates. The centred rectangle
# for each mixed entry avoids subtracting the two diagonal curvatures.
function _atlas_chord_curvature(prob,center::AbstractVector{T},Q,w,solver) where T
    k = size(Q,2)
    ε = _atlas_tol(T,nothing)
    function lift(s)
        r = _atlas_correct(prob,center,Q,s,w,ε,20,solver,T(Inf))
        return r.converged ? r.u : nothing
    end
    h = 2sqrt(sqrt(eps(T)))*sqrt(max(one(T),_weighted_norm(center,w)))
    for attempt in 1:8
        acc = zero(_acc_type(T))
        axes = h*Matrix{T}(I,k,k)
        ok = true
        for a in 1:k
            v = axes[:,a]
            p,q = lift(v),lift(-v)
            if isnothing(p) || isnothing(q)
                ok = false
                break
            end
            d = ((p-center)+(q-center))/h^2
            acc += _weighted_dot(d,d,w)
            for b in 1:a-1
                z = axes[:,b]
                pp,pm,mp,mm = lift(v+z),lift(v-z),lift(z-v),lift(-v-z)
                if any(isnothing,(pp,pm,mp,mm))
                    ok = false
                    break
                end
                d = ((pp-pm)-(mp-mm))/(4h^2)
                acc += 2*_weighted_dot(d,d,w)
            end
            ok || break
        end
        ok && return T(sqrt(acc))
        h /= 2
    end
    throw(ArgumentError("Curvature could not be resolved on the local sheet."))
end

"""
    chart_curvature(prob, center, Q; linear_solver=BEMBordered())

Return the Frobenius norm of the second fundamental form using symmetric
bordered solves from Henderson in [Krauskopf et al. (2007)](@cite:Krauskopf2007),
pp. 101–102. Supply a second derivative or a Taylor callback for Hessian
solves. Otherwise centred differences of lifted chords estimate both the
diagonal and mixed entries.

```jldoctest
julia> using ContinuationManifolds

julia> s = sphere_manifold_problem(); u = [s.x0; s.p0];

julia> chart_curvature(s.problem,u,compute_tangent_frame(s.problem,u)) ≈ sqrt(2)
true
```
"""
function chart_curvature(prob::ManifoldProblem,center::AbstractVector{T},Q;
                         linear_solver=BEMBordered()) where T
    _atlas_validate(prob,center)
    size(Q) == (length(center),prob.dim) || throw(DimensionMismatch("Wrong frame size."))
    w,k = _atlas_w(prob,center),prob.dim
    if isnothing(prob.second_derivative) && isnothing(prob.zp.taylor)
        return _atlas_chord_curvature(prob,center,Q,w,linear_solver)
    end
    B = _atlas_border(prob,center,transpose(w .* Q),linear_solver)
    acc = zero(_acc_type(T))
    g = zeros(T,k)
    x,p = _atlas_x(center),last(center)
    for a in 1:k, b in a:k
        v,z = Q[:,a],Q[:,b]
        args = (x,p,_atlas_x(v),last(v),_atlas_x(z),last(z))
        h = prob.second_derivative
        f = isnothing(h) ? evaluate_second_derivative(prob.zp,args...) :
            applicable(h,args...) ? h(args...) : h(center,v,z)
        v2 = _atlas_apply(B,-collect(T,f),g)
        isnothing(v2) && throw(ArgumentError("Singular curvature system."))
        acc += (a==b ? 1 : 2)*_weighted_dot(v2,v2,w)
    end
    return T(sqrt(acc))
end

"""
    chart_radius_proposal(κ; radius_ratio=0.95, max_angle=π/9,
        max_chord_angle=π/12, geo_tol=0.01, min_radius=0.0001,
        max_radius=1, parent_radius=nothing, safety=0.8)

Estimate a working radius from the quadratic remainder, plane rotation and
chord inclination. The curvature step in [Rheinboldt (1998)](@cite:Rheinboldt1998),
pp. 86–87, motivates the first bound. A clipped proposal still needs a lift test.

```jldoctest
julia> using ContinuationManifolds

julia> chart_radius_proposal(0.0; max_radius=0.25)
0.25
```
"""
function chart_radius_proposal(κ::Real;radius_ratio=19//20,max_angle=nothing,
        max_chord_angle=nothing,geo_tol=1//100,min_radius=1//10000,
        max_radius=1,parent_radius=nothing,safety=4//5)
    T = float(typeof(κ))
    _check_nonneg_real("curvature",κ)
    θ = isnothing(max_angle) ? T(π)/9 : T(max_angle)
    α = isnothing(max_chord_angle) ? T(π)/12 : T(max_chord_angle)
    zero(T)<θ<T(π)/2 && zero(T)<α<T(π)/2 ||
        throw(ArgumentError("Angles must lie strictly between zero and π/2."))
    η = T(_check_positive_real("radius_ratio",radius_ratio))
    σ = T(_check_positive_real("safety",safety))
    max(η,σ) <= one(T) || throw(ArgumentError("Radius ratio and safety must be at most one."))
    lo = T(_check_positive_real("min_radius",min_radius))
    hi = T(_check_positive_real("max_radius",max_radius))
    lo <= hi || throw(ArgumentError("Inconsistent radius limits."))
    e = T(_check_positive_real("geo_tol",geo_tol))
    r = iszero(κ) ? hi : η*σ*min(sqrt(2e/T(κ)),tan(θ)/T(κ),2tan(α)/T(κ))
    if parent_radius !== nothing
        r = min(r,T(_check_positive_real("parent_radius",parent_radius))*5/4)
    end
    return clamp(r,lo,hi)
end
