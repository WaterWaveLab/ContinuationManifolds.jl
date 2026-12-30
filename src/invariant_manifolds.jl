# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export LaunchCurve, equilibrium_launch_curve, cycle_launch_curve,
       OrbitManifoldFamily, continue_orbit_manifold, KrauskopfOsingaAlgorithm,
       GeodesicRing, GeodesicManifold, grow_geodesic_manifold, manifold_mesh,
       section_intersection, detect_grazing_tangency

_im_sign(side) = side === :unstable ? 1 : side === :stable ? -1 :
    throw(ArgumentError("Choose :stable or :unstable."))
_im_grid(d) = mesh_base_grid(d.mesh; base_nodes=d.base_nodes)
_im_unit(x) = iszero(norm(x)) ? throw(ArgumentError("A direction vanished.")) : x/norm(x)
_im_tol(::Type{T}) where T = 256unit_roundoff(T)
_im_twopi(::Type{T}) where T = 2T(π)
function _im_radius(::Type{T},radius) where T
    r = T(_check_positive_real("radius",radius))
    isfinite(r) && r>0 || throw(ArgumentError("The radius must be finite and positive in $T."))
    r
end

# Keep arbitrary model closures outside the type of a numerical kernel.
# The state element type includes jets during Taylor composition.
struct _IMField
    field::Any
    parameters::Any
    jacobian::Any
end
function (F::_IMField)(x::AbstractVector{S},p) where S
    values = F.field(x,F.parameters)
    values isa Vector{S} && return values
    S[values...]
end
_im_matrix(x,F::_IMField) = F.jacobian(x,F.parameters)
function _im_bind(f,p,jac)
    F = _IMField(f,p,jac)
    F,isnothing(jac) ? nothing : _im_matrix
end

# Differentiate ordinary fields without assuming a particular array representation.
function _im_derivative(g, x::Vector{T}) where T
    try
        y = g(ContinuationJet.(x, one(T), 1))
        all(z -> z isa ContinuationJet, y) || throw(ArgumentError("Constant component"))
        return T[jet_coeff(z,1) for z in y]
    catch err
        err isa Union{MethodError,ArgumentError,InexactError,TypeError} || rethrow()
        h = cbrt(eps(T))*max(one(T),norm(x))
        return (g(x .+ h) - g(x .- h))/(2h)
    end
end

function _im_jac(f, x::AbstractVector{T}, p, jac) where T
    isnothing(jac) || return Matrix{T}(jac(x,f isa _IMField ? f : p))
    d = length(x)
    A = zeros(T,d,d)
    for j in 1:d
        function probe(t)
            u = [x[i] + (i == j ? t[1] : zero(t[1])) for i in 1:d]
            f(u,p)
        end
        A[:,j] .= _im_derivative(probe,T[0])
    end
    A
end

function _im_equilibrium(f,x,p,jac,side,threshold)
    _im_sign(side)
    _check_nonneg_real("threshold",threshold)
    A = _im_jac(f,x,p,jac)
    norm(f(x,p)) <= sqrt(eps(eltype(x)))*max(one(eltype(x)),norm(A)*norm(x)) ||
        throw(ArgumentError("The supplied point is not an equilibrium."))
    sp = asymptotic_eigenspace(A;threshold)
    sp.n_stable + sp.n_unstable == length(x) ||
        throw(ArgumentError("The equilibrium is not hyperbolic at this threshold."))
    B = side == :unstable ? sp.unstable_basis : sp.stable_basis
    size(B,2)>0 || throw(ArgumentError("The selected invariant space is empty."))
    A,B
end

function _im_phase!(v)
    z = v[argmax(abs.(v))]
    v .*= conj(z)/abs(z)
    v ./= norm(v)
end

"""
    LaunchCurve{T}

Store a differentiable seed for orbit continuation as in Chapter 4 of
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007). Call the curve with an
angle in radians for equilibria or elapsed time for cycles. Its period covers
the whole boundary component. The fields `kind`, `center`, `basis`, `radius`,
`period` and `orientation` describe its geometry. The functions `core`,
`eval_fn` and `deriv_fn` give the core point, seed and seed derivative.
The distances `min_distance` and `max_distance` are measured from the core.

```jldoctest
julia> using ContinuationManifolds

julia> c = equilibrium_launch_curve((x,p)->x, zeros(2), nothing);

julia> c isa LaunchCurve{Float64}
true
```
"""
struct LaunchCurve{T<:AbstractFloat}
    kind::Symbol
    center::Vector{T}
    basis::Matrix{T}
    radius::T
    period::T
    orientation::Int
    eval_fn::Function
    deriv_fn::Function
    min_distance::T
    max_distance::T
    core::Function
end
(c::LaunchCurve{T})(a) where T = c.eval_fn(T(a))::Vector{T}

"""
    equilibrium_launch_curve(f, x0, p; jacobian=nothing, side=:unstable,
        radius=1//100, mode=:circle, threshold=0)

Select a hyperbolic two-dimensional space. The ellipse of
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007), equation (4.13), uses
unit real eigenvectors and a speed scale. Choose `:circle` for an orthonormal
frame or `:lyapunov` for a quadratic form increasing in the growth direction.
For the latter the level is `uᵀG₀u = radius²` in orthonormal plane coordinates,
so the Euclidean distance can vary. The nonnegative `threshold` excludes
eigenvalues whose real parts have magnitude at most that value.
Supply `jacobian(x,p)` as a square matrix of size `length(x)` if available.

```jldoctest
julia> using ContinuationManifolds

julia> c = equilibrium_launch_curve((x,p)->[x[1],2x[2]],zeros(2),0; mode=:ellipse);

julia> c.max_distance ≈ 2c.min_distance
true
```
"""
function equilibrium_launch_curve(f,x0,p; jacobian=nothing,side=:unstable,
                                  radius=1//100,mode=:circle,threshold=0)
    F,J = _im_bind(f,p,jacobian)
    x = float.(collect(x0))
    T = eltype(x)
    mode in (:ellipse,:circle,:lyapunov) || throw(ArgumentError("Choose :circle, :ellipse or :lyapunov."))
    _im_launch(F,x,J,side,_im_radius(T,radius),Val(mode),T(threshold))
end
function _im_launch(f,x::Vector{T},jacobian,side,δ,::Val{mode},threshold) where {T,mode}
    p = nothing
    A,B = _im_equilibrium(f,x,p,jacobian,side,threshold)
    size(B,2)==2 || throw(ArgumentError("A surface requires two real directions."))
    if mode == :ellipse
        D = _im_sign(side)*(B'*A*B)
        F = _generic_eigen(D)
        all(z -> abs(imag(z)) <= sqrt(eps(T))*abs(z), F.values) ||
            throw(ArgumentError("Choose a circle or Lyapunov ellipse for a focus."))
        V = hcat([real.(_im_phase!(v))/real(λ) for (v,λ) in zip(eachcol(F.vectors),F.values)]...)
        norm(D*V-V*Diagonal(F.values)) <= sqrt(eps(T))*norm(D)*norm(V) ||
            throw(ArgumentError("Unresolved eigenlines. Choose a Lyapunov ellipse."))
        abs(det(V)) > eps(T)*norm(V)^2 || throw(ArgumentError("Dependent eigenlines."))
        B = B*V
    elseif mode == :lyapunov
        D = _im_sign(side)*(B'*A*B)
        E = Matrix{T}(I,2,2)
        G = reshape((kron(E,D') + kron(D',E)) \ vec(E),2,2)
        # Complete the square G = R'R without requiring a BLAS factorization.
        a = sqrt(G[1,1])
        b = G[1,2]/a
        B = B / T[a b; 0 sqrt(G[2,2]-b*b)]
    end
    σ = mode==:circle ? (one(T),one(T)) : _generic_svd(B).S
    c(a) = x + δ*(B*T[cos(a),sin(a)])
    dc(a) = δ*(B*T[-sin(a),cos(a)])
    LaunchCurve(Symbol(:equilibrium_,mode),x,B,δ,_im_twopi(T),1,c,dc,
                δ*minimum(σ),δ*maximum(σ),a->x)
end

"""
    cycle_launch_curve(f, po, p; jacobian=nothing, side=:unstable, radius=1//100,
                       n_modes=33, branch=1)

Transport a real Floquet line with constant initial scale following
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), equations
(1)–(4). A negative multiplier requires two turns. Choose `branch=-1` for
the other sign. The reported distance extrema are sampled over the cover.
A poorly conditioned frame or large frame residual requires refinement.
Inspect `floquet_normal_form` for the separate transport and seam errors.

```jldoctest
julia> using ContinuationManifolds

julia> s = twisted_cycle_system();

julia> cycle_launch_curve(s.f,s.po,s.p).orientation
-1
```
"""
function cycle_launch_curve(f,po,p; jacobian=nothing,side=:unstable,
                            radius=1//100,n_modes=33,branch=1)
    δ = _im_radius(typeof(po isa PeriodicOrbit ? po.segment.period : po.period),radius)
    nf = floquet_normal_form(f,po,p;jacobian,n_modes)
    T = typeof(nf.period)
    abs(branch)==1 || throw(ArgumentError("Choose a sign of +1 or -1."))
    tol = max(one(T)/1000,100*_im_tol(T))
    κ = opnorm(nf.V,1)*opnorm(nf.Vinv,1)
    frames = _im_transform(nf.Q_modes,true)
    inverses = _im_transform(nf.Qinv_modes,true)
    for i in 1:nf.n_modes
        Q,Qi = view(frames,:,:,i),view(inverses,:,:,i)
        κ = max(κ,opnorm(Q,1)*opnorm(Qi,1))
    end
    max(nf.frame_residual,nf.inverse_residual,nf.seam_residual)<=tol &&
        κ*sqrt(eps(T))<one(T) ||
        throw(ArgumentError("Unresolved Floquet frame. Increase n_modes and refine the orbit."))
    selected = _im_selected(nf,side)
    length(selected)==1 || throw(ArgumentError("A cycle launch requires exactly one transverse direction."))
    j = only(selected)
    abs(imag(nf.exponents[j])) <= sqrt(eps(T)) || throw(ArgumentError("A real line is required."))
    orient = nf.seam_signs[j]
    period = (orient < 0 ? 2 : 1)*nf.period
    V = nf.V[:,j]
    modes = hcat([nf.Q_modes[:,:,k]*V for k in 1:nf.n_modes]...)
    core(t) = real.(_im_eval(nf.orbit_modes,nf.omega*T(t)))
    offset(t) = real.(_im_eval(modes,nf.omega*T(t)))
    c(t) = core(t) + (branch*δ)*offset(t)
    dc(t) = nf.omega*real.(_im_eval(nf.orbit_modes+branch*δ*modes,nf.omega*T(t),1))
    norm(offset(nf.period)-orient*offset(zero(T))) <= 100sqrt(eps(T)) ||
        throw(ArgumentError("Floquet transport fails the one-turn seam test."))
    lo,hi = extrema(norm(offset(period*k/(4n_modes))) for k in 0:4n_modes-1)
    LaunchCurve(orient<0 ? :cycle_mobius : :cycle_orientable,core(0),
        reshape(offset(0),:,1),δ,period,orient,c,dc,δ*lo,δ*hi,core)
end

# The same concrete callback type lets the collocation solver reuse compiled
# linear algebra across changes of field, boundary conditions and section.
struct _IMCallback
    fn::Function
end
(c::_IMCallback)(args...) = c.fn(args...)
function _im_bvp(d,rhs,bc,n; integral=nothing,jac=nothing,free=false)
    OrbitBVPProblem(_IMCallback(rhs);state_dim=d,bc=_IMCallback(bc),
        n_aux=n,free_period=free,fixed_period=1,
        jacobian=isnothing(jac) ? nothing : _IMCallback(jac),
        integral_constraints=isnothing(integral) ? nothing : _IMCallback(integral))
end

function _im_guess(disc,Y,param,aux;period=one(eltype(Y)))
    OrbitSegment(disc.mesh,Y,period,param;base_nodes=disc.base_nodes,
                 aux_params=aux,converged=false)
end

# Independent short flow estimates for predictors and checking conjugacy.
function _im_flow(f,x,p,h,n)
    y = copy(x)
    dt = h/n
    for _ in 1:n
        a = f(y,p)
        b = f(y+(dt/2)*a,p)
        c = f(y+(dt/2)*b,p)
        d = f(y+dt*c,p)
        y += (dt/6)*(a+2b+2c+d)
    end
    y
end
function _im_profile(f,x,p,H,disc)
    t = _im_grid(disc)
    U = similar(x,length(x),length(t))
    U[:,1] = x
    for j in 2:length(t)
        U[:,j] = _im_flow(f,U[:,j-1],p,H*(t[j]-t[j-1]),2)
    end
    U
end
function _im_length(f,p,seg::OrbitSegment{T},H) where T
    ops = collocation_matrices(T,seg.mesh.degree;base_nodes=seg.base_nodes)
    m = seg.mesh.degree
    total = zero(_acc_type(T))
    for (i,h) in enumerate(diff(seg.mesh.nodes))
        U = view(seg.values,:,(i-1)*m+1:i*m+1)
        for k in 1:m
            total += h*ops.w[k]*norm(f(U*ops.L[k,:],p))
        end
    end
    T(total*H)
end
function _im_gradient(g,dg,x::Vector{T}) where T
    isnothing(dg) || return dg(x)
    T[only(_im_derivative(t -> [g([x[i]+(i==j ? t[1] : zero(t[1])) for i in eachindex(x)])],
                          T[0])) for j in eachindex(x)]
end

"""
    OrbitManifoldFamily{T}

Collect trajectories in the convention of [Krauskopf and Osinga (2007)](@cite:Krauskopf2007),
Section 4.3.1. Flight times are positive on either side and segment periods
are one. Each column of `endpoints` corresponds to one entry of `launch_params`,
`segments`, `flight_times` and `arclengths`. The fields `mode`, `side`,
`converged` and `metadata` record the constraint, direction and solve outcome.

```jldoctest
julia> using ContinuationManifolds

julia> OrbitManifoldFamily{Float64} <: AbstractInvariantManifold{Float64}
true
```
"""
struct OrbitManifoldFamily{T<:AbstractFloat} <: AbstractInvariantManifold{T}
    mode::Symbol
    side::Symbol
    segments::Vector{OrbitSegment{T}}
    launch_params::Vector{T}
    flight_times::Vector{T}
    arclengths::Vector{T}
    endpoints::Matrix{T}
    converged::Bool
    metadata::Dict{Symbol,Any}
end

"""
    continue_orbit_manifold(f, launch, p; mode=:fixed_arclength, target=1,
        side=:unstable, jacobian=nothing, section=nothing, section_gradient=nothing,
        n_points=40, discretization=CollocationDiscretization(12,4), tol=nothing,
        launch_start=0, sampling=mode==:section ? :arclength : :uniform)

Continue unit-interval collocation segments with the length constraint of
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007), equation (4.14).
Choose `:fixed_time`, `:fixed_arclength` or `:section`. For a section, target
is the initial flight estimate. Reject nonpositive times and grazing hits.
Use `sampling=:arclength` to retain the continuation steps through folds.

```jldoctest
julia> using ContinuationManifolds

julia> f = (x,p)->x; c = equilibrium_launch_curve(f,zeros(2),0);

julia> a = continue_orbit_manifold(f,c,0; mode=:fixed_time,target=0.5,n_points=4);

julia> length(a.segments)
4
```
"""
function continue_orbit_manifold(f,c::LaunchCurve{T},p;mode=:fixed_arclength,
        target=1,side=:unstable,jacobian=nothing,section=nothing,section_gradient=nothing,
        n_points=40,discretization=CollocationDiscretization(12,4;T),tol=nothing,
        launch_start=0,sampling=mode==:section ? :arclength : :uniform) where T
    F,J = _im_bind(f,p,jacobian)
    n = _check_positive_int("n_points",n_points)
    L = T(_check_positive_real("target",target))
    _im_family(F,c,mode,side,J,section,section_gradient,n,L,discretization,tol,T(launch_start),sampling,Val(n>1))
end

function _im_family(f,c::LaunchCurve{T},mode,side,jacobian,section,section_gradient,
                    n,L,disc,tol,a,sampling,::Val{multiple}) where {T,multiple}
    p = nothing
    s = _im_sign(side)
    mode in (:fixed_arclength,:fixed_time,:section) || throw(ArgumentError("Unknown family mode."))
    sampling in (:uniform,:arclength) || throw(ArgumentError("Unknown sampling rule."))
    mode == :section && isnothing(section) && throw(ArgumentError("Give a section function."))
    d = length(c.center)
    rhs(u,t,b) = (s*b[1])*f(u,p)
    jac(u,t,b) = (s*b[1])*_im_jac(f,u,p,jacobian)
    function bc(x,y,h,t,b)
        r = x-c(t)
        mode == :fixed_arclength && return r
        vcat(r, mode == :section ? section(y) : b[1]-L)
    end
    integral = mode == :fixed_arclength ? (u,τ,t,b)->[b[1]*norm(f(u,p))-L] : nothing
    prob = _im_bvp(d,rhs,bc,1;integral,jac)
    v = norm(f(c(a),p))
    v>zero(T) || throw(ArgumentError("The seed is stationary."))
    H = mode == :fixed_arclength ? norm(c(a)-c.center)/v : L
    if mode == :fixed_arclength
        r = max(norm(c(a)-c.center),c.radius)
        H = r*log1p(L/r)/v
    end
    seed = _im_guess(disc,_im_profile(f,c(a),p,s*H,disc),a,T[H])
    firstseg = _im_solve_segment(prob,seed,a,disc,tol)
    firstseg.converged && firstseg.aux_params[1]>0 ||
        throw(ArgumentError("The initial flight failed. Adjust the target or initial launch."))
    segs = OrbitSegment{T}[firstseg]
    step = c.period/n
    count = 0
    if multiple
        # Follow the actual family first, then optionally correct at prescribed angles.
        branch = _im_continue_segments(prob,firstseg,a,disc,step,n-1,tol)
        count = length(branch.orbits)-1
        for i in 2:n
            if sampling == :arclength
                i>length(branch.orbits) && break
                seg = branch.orbits[i]
            else
                t = a+(i-1)*step
                q = branch.orbits[min(i,end)]
                H = q.aux_params[1]
                pred = _im_guess(disc,_im_profile(f,c(t),p,s*H,disc),t,T[H])
                seg = _im_solve_segment(prob,pred,t,disc,tol)
            end
            seg.converged && seg.aux_params[1]>0 || break
            push!(segs,seg)
        end
    end
    times = T[q.aux_params[1] for q in segs]
    lengths = T[_im_length(f,p,q,h) for (q,h) in zip(segs,times)]
    ends = hcat([q.values[:,end] for q in segs]...)
    crossrates = T[]
    if mode == :section
        for y in eachcol(ends)
            g = _im_gradient(section,section_gradient,collect(y))
            v = f(y,p)
            push!(crossrates,dot(g,v))
            abs(last(crossrates)) > sqrt(eps(T))*norm(g)*norm(v) ||
                throw(ArgumentError("The section hit is tangent. Use detect_grazing_tangency."))
        end
    end
    meta = Dict{Symbol,Any}(:palc_steps=>count,:crossing_rates=>crossrates,
                            :closed=>sampling==:uniform && length(segs)==n && n>=3)
    OrbitManifoldFamily(mode,side,segs,T[q.parameter for q in segs],times,lengths,
                        ends,length(segs)==n,meta)
end

"""
    KrauskopfOsingaAlgorithm(; max_radius=1, initial_step=1//20, min_step=1//100000,
        max_step=1//5, alpha_max=2//5, delta_alpha_max=1//10, delta_min=1//200,
        delta_max=1//5, n_initial=24, discretization=nothing, strict=true)

Control radial turning in radians, step times turn, and allowable edge
lengths as in [Krauskopf and Osinga (2007)](@cite:Krauskopf2007), Section
4.3.2. Strict growth stops at the last accepted ring on reaching the step
floor. The default discretization uses four cubic collocation intervals.

```jldoctest
julia> using ContinuationManifolds

julia> KrauskopfOsingaAlgorithm().n_initial
24
```
"""
struct KrauskopfOsingaAlgorithm{T<:AbstractFloat,D} <: AbstractManifoldAlgorithm
    max_radius::T
    initial_step::T
    min_step::T
    max_step::T
    alpha_max::T
    delta_alpha_max::T
    delta_min::T
    delta_max::T
    n_initial::Int
    discretization::D
    strict::Bool
end
function KrauskopfOsingaAlgorithm(;max_radius=1,initial_step=1//20,min_step=1//100000,
        max_step=1//5,alpha_max=2//5,delta_alpha_max=1//10,delta_min=1//200,delta_max=1//5,
        n_initial=24,discretization=nothing,strict=true)
    a = float.(promote(max_radius,initial_step,min_step,max_step,
                       alpha_max,delta_alpha_max,delta_min,delta_max))
    for x in a
        _check_positive_real("growth parameter",x)
    end
    min_step<=initial_step<=max_step && delta_min<delta_max && alpha_max<π ||
        throw(ArgumentError("Check the step, angle and edge limits."))
    KrauskopfOsingaAlgorithm(a...,_check_positive_int("n_initial",n_initial;min_val=4),
                             discretization,strict)
end

"""
    GeodesicRing{T}

Represent a polygonal level set as in [Krauskopf and Osinga (2007)](@cite:Krauskopf2007),
Section 4.3.2. Fractional one-based parents locate the geometric footpoints
on the preceding polygon. Launch coordinates instead locate orbit starts.
The columns of `points` form the front labelled by `radius`. The fields
`parents`, `flight_times`, `launch_coords` and `orientations` follow that order.
The initial ring stores angles or physical phases as launch coordinates.

```jldoctest
julia> using ContinuationManifolds

julia> :parents in fieldnames(GeodesicRing{Float64})
true
```
"""
struct GeodesicRing{T<:AbstractFloat}
    radius::T
    points::Matrix{T}
    parents::Vector{T}
    flight_times::Vector{T}
    launch_coords::Vector{T}
    orientations::Vector{Int}
end

"""
    GeodesicManifold{T}

Store an advancing front and its triangulation using the construction of
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007), Section 4.3.2. Ring
radii accumulate normal chords starting at the chosen launch scale.
The fields `side`, `kind`, `rings`, `triangles`, `mesh` and `status` describe
the surface and its stopping condition. The `metadata` retain unprojected
points and the offsets of the individual fronts.

```jldoctest
julia> using ContinuationManifolds

julia> GeodesicManifold{Float64} <: AbstractInvariantManifold{Float64}
true
```
"""
struct GeodesicManifold{T<:AbstractFloat} <: AbstractInvariantManifold{T}
    side::Symbol
    kind::Symbol
    rings::Vector{GeodesicRing{T}}
    triangles::Matrix{Int}
    mesh::ManifoldMesh{T}
    status::Symbol
    metadata::Dict{Symbol,Any}
end

_im_point(P,i) = P[:,mod1(i,size(P,2))]
function _im_foot(P,u)
    j = floor(Int,u)
    a = u-j
    left,right = _im_point(P,j),_im_point(P,j+1)
    iszero(a) && return left
    # Interpolate the geometric parent on a local circular arc. A chord
    # midpoint shortens even an exactly circular ring by its sagitta.
    # The orbit launch itself stays on the piecewise linear polygon.
    e = right-left
    l = norm(e)
    chord = left+a*e
    iszero(l) && return chord
    mid = (left+right)/2
    v = _im_point(P,j-1)-mid
    d = v-(dot(v,e)/l^2)*e
    b = norm(d)
    b>sqrt(eps(eltype(P)))*l || return chord
    h = (sum(abs2,v)-(l/2)^2)/(2b)
    h>0 || return chord
    R = hypot(h,l/2)
    θ = atan(l/2,h)
    mid+(R*sin((2a-1)*θ)/l)*e-(2R*sin(a*θ)*sin((1-a)*θ)/b)*d
end
function _im_geometry(P,u)
    x = _im_foot(P,u)
    a,b = x-_im_foot(P,u-1),_im_foot(P,u+1)-x
    x,_im_unit(a/sum(abs2,a)+b/sum(abs2,b))
end

# Correct a predictor on one launch edge, switching at either end. The
# continuation parameter here is the outward chord, not the time of flight.
function _im_plane_step(f,p,jac,disc,s,P,base,u,δ,seed)
    if isnothing(seed)
        r,t = _im_geometry(P,u)
        n = r-_im_foot(base,u)
    else
        # The seed plane is spanned by the offset and the curve tangent.
        # Orthogonal projection preserves the outward sign on an ellipse.
        c,sign = seed
        a = c.period*(u-1)/size(P,2)
        core = c.core(a)
        n = sign*(c(a)-core)
        r = core+n
        t = _im_unit(sign==1 ? c.deriv_fn(a) : 2f(core,p)-c.deriv_fn(a))
    end
    n = _im_unit(n-dot(n,t)*t)
    T = eltype(P)
    v = s*f(r+(δ/2)*n,p)
    speed = dot(n,v)
    speed>eps(T) || return nothing
    H = δ/speed
    y = r+δ*n
    m = size(P,2)
    # Backward transport gives an edge estimate even during rapid spiralling.
    steps = clamp(ceil(Int,min(T(128),4H*norm(v)/max(δ,norm(r-_im_foot(base,u))))),4,128)
    x = _im_flow(f,y,p,-s*H,steps)
    all(isfinite,x) || return nothing
    j = argmin([norm(x-z) for z in eachcol(P)])
    dot(x-P[:,j],_im_point(P,j+1)-_im_point(P,j-1)) < 0 && (j-=1)
    profile = _im_profile(f,x,p,s*H,disc)
    all(isfinite,profile) || return nothing
    for _ in 1:min(m+1,16)
        a = _im_point(P,j)
        e = _im_point(P,j+1)-a
        ξ = dot(x-a,e)/dot(e,e)
        bc = (x,y,h,z,b)->vcat(x-a-b[2]*e,dot(y-r,t),(sum(abs2,y-r)-z^2)/(2z))
        prob = _im_bvp(length(r),(x,z,b)->(s*b[1])*f(x,p),bc,2;
                       jac=(x,z,b)->(s*b[1])*_im_jac(f,x,p,jac))
        guess = _im_guess(disc,profile,δ,T[H,ξ])
        seg = try
            solve_orbit(prob,guess,δ;disc,maxiter=12,tol=_im_tol(T)*max(one(T),norm(r)))
        catch err
            nameof(typeof(err)) in (:SingularException,:ZeroPivotException) || rethrow()
            return nothing
        end
        seg.converged || return nothing
        H,ξ = seg.aux_params
        profile = seg.values
        x,y = profile[:,1],profile[:,end]
        if -sqrt(eps(T)) <= ξ <= 1+sqrt(eps(T))
            H>0 && dot(y-r,n)>0 || return nothing
            angle = acos(clamp(dot(_im_unit(y-r),n),-one(T),one(T)))
            return (;y,H,angle,launch=T(mod1(j,m))+clamp(ξ,zero(T),one(T)))
        end
        j += ξ<0 ? -1 : 1
    end
    nothing
end

function _im_next_ring(f,p,jac,disc,s,ring,base,δ,alg,seed)
    P = ring.points
    T = eltype(P)
    m = size(P,2)
    parent = T.(1:m)
    solve(u) = _im_plane_step(f,p,jac,disc,s,P,base,u,δ,seed)
    vals = [solve(u) for u in parent]
    any(isnothing,vals) && return nothing
    i = 1
    while i<=length(vals)
        j = mod1(i+1,length(vals))
        gap = norm(vals[i].y-vals[j].y)
        if gap>alg.delta_max
            length(vals) < 16m || return nothing
            u = (parent[i]+(j==1 ? T(m+1) : parent[j]))/2
            v = solve(u)
            isnothing(v) && return nothing
            insert!(parent,i+1,u)
            insert!(vals,i+1,v)
        elseif gap<alg.delta_min && j!=1 && length(vals)>4 &&
               norm(vals[i].y-vals[mod1(j+1,length(vals))].y)<=alg.delta_max
            deleteat!(parent,j)
            deleteat!(vals,j)
        else
            i+=1
        end
    end
    ang = maximum(q.angle for q in vals)
    orient = [ring.orientations[floor(Int,u)] for u in parent]
    next = GeodesicRing(ring.radius+δ,hcat([q.y for q in vals]...),parent,
                        T[q.H for q in vals],T[q.launch for q in vals],orient)
    (;next,ang)
end

# March in unwrapped parent order, adding one face per boundary edge.
function _im_strip!(faces,old,new,parents,flip=false)
    i = j = 1
    m,n = length(old),length(new)
    while i<=m || j<=n
        a,b = old[mod1(i,m)],new[mod1(j,n)]
        if i<=m && (j>n || (j==n ? m+1 : parents[j+1]) >= i+1)
            c = old[mod1(i+1,m)]
            i+=1
        else
            c = new[mod1(j+1,n)]
            j+=1
        end
        push!(faces,flip ? (a,c,b) : (a,b,c))
    end
end

function _im_mesh(P::Matrix{T},tri,projection) where T
    Q = if isnothing(projection)
        size(P,1)>=3 ? P[1:3,:] : vcat(P,zeros(T,3-size(P,1),size(P,2)))
    elseif projection isa AbstractMatrix
        projection*P
    elseif projection isa AbstractVector || projection isa Tuple
        P[collect(projection),:]
    else
        hcat([projection(x) for x in eachcol(P)]...)
    end
    ManifoldMesh(Matrix{T}(Q),vec(tri),collect(3:3:length(tri)),fill(:triangle,size(tri,2)))
end
_im_faces(F) = reshape(Int[x for f in F for x in f],3,:)

"""
    grow_geodesic_manifold(f, launch, p, alg; side=:unstable, jacobian=nothing,
                           projection=nothing)

Advance a disk or a tubular neighborhood one level at a time. The normal
plane equations of [Krauskopf and Osinga (2007)](@cite:Krauskopf2007),
(4.18)–(4.19), distinguish the launch edge from the geometric parent.
The initial ring preserves the launch curve. Its radius is the launch scale,
which can differ from Euclidean distance on an ellipse. Subsequent radii add
normal chord lengths. The status is `:complete` at the radius limit,
`:unresolved` if the initial edge or sag limit survives twelve refinements,
or `:step_limit` if a step fails at the smallest admissible size.
With `strict=false`, the status `:relaxed` records an accepted step that
exceeded a turn limit at that size.

```jldoctest
julia> using ContinuationManifolds

julia> f = (x,p)->x; c = equilibrium_launch_curve(f,zeros(2),0);

julia> a = KrauskopfOsingaAlgorithm(max_radius=c.radius);

julia> grow_geodesic_manifold(f,c,0,a).kind
:disk
```
"""
function grow_geodesic_manifold(f,c::LaunchCurve{T},p,alg::KrauskopfOsingaAlgorithm;
                                side=:unstable,jacobian=nothing,projection=nothing) where T
    F,J = _im_bind(f,p,jacobian)
    _im_grow(F,c,alg,side,J,projection)
end
function _im_grow(f,c::LaunchCurve{T},alg,side,jacobian,projection) where T
    p = nothing
    s = _im_sign(side)
    disk = !(c.kind in (:cycle_orientable,:cycle_mobius))
    kind = disk ? :disk : c.orientation==1 ? :cylinder : :mobius
    stop = T(alg.max_radius)
    stop>=c.radius || throw(ArgumentError("The launch exceeds the requested radius."))
    disc = isnothing(alg.discretization) ? CollocationDiscretization(4,3;T) : alg.discretization
    n = alg.n_initial
    per = c.period/(kind==:mobius ? 2 : 1)
    signs = kind==:cylinder ? (1,-1) : (1,)
    # Check the actual polygon on both sides and after the last doubling.
    first_step = min(T(alg.initial_step),stop-c.radius)
    function initial(n)
        local m,params,base,fronts,P
        m = kind==:mobius ? 2n : n
        params = T[c.period*j/m for j in 0:m-1]
        base = hcat([c.core(t) for t in params]...)
        P = hcat([c(t) for t in params]...)
        fronts = kind==:cylinder ? (P,2base-P) : (P,)
        gap = maximum(norm(Q[:,j]-Q[:,mod1(j+1,m)]) for Q in fronts for j in 1:m)
        sag = disk || iszero(first_step) ? zero(T) : maximum(
            norm(c.core(per*(2j-1)/(2n))-(base[:,mod1(j+1,n)]+base[:,j])/2)
            for j in 1:n)
        (;params,base,fronts,resolved=gap<=alg.delta_max && sag<=first_step*alg.alpha_max/3)
    end
    sample = initial(n)
    for _ in 1:12
        sample.resolved && break
        n*=2
        sample = initial(n)
    end
    core = disk ? reshape(c.center,:,1) : sample.base[:,1:n]
    blocks = Matrix{T}[core]
    nv = size(core,2)
    rings = GeodesicRing{T}[]
    offsets = Int[]
    fronts = Int[]
    faces = NTuple{3,Int}[]
    status = sample.resolved ? :complete : :unresolved
    rejected = 0
    for (sign,points) in zip(signs,sample.fronts)
        params,base = sample.params,sample.base
        m = length(params)
        ids = [mod1(i,nv) for i in 1:m]
        if !disk
            ids = [mod1(i,n) for i in 1:m]
            _im_strip!(faces,ids,nv+1:nv+m,1:m,sign<0)
        else
            for i in 1:m
                push!(faces,(1,nv+i,nv+mod1(i+1,m)))
            end
        end
        orientations = [j>n ? -sign : sign for j in 1:m]
        ring = GeodesicRing(c.radius,points,T.(ids),zeros(T,m),params,orientations)
        push!(fronts,length(rings)+1)
        push!(offsets,nv)
        push!(rings,ring)
        push!(blocks,points)
        old = nv+1:nv+m
        nv+=m
        step = T(alg.initial_step)
        seed = (c,sign)
        while sample.resolved && ring.radius < stop - _im_tol(T)*stop
            δ = min(step,stop-ring.radius)
            trial = _im_next_ring(f,p,jacobian,disc,s,ring,base,δ,alg,seed)
            ok = !isnothing(trial) && trial.ang < alg.alpha_max &&
                 δ*trial.ang < alg.delta_alpha_max
            if !ok
                rejected+=1
                if δ>T(alg.min_step)
                    step = max(δ/2,T(alg.min_step))
                    continue
                elseif alg.strict || isnothing(trial)
                    status = :step_limit
                    break
                else
                    status==:complete && (status = :relaxed)
                end
            end
            seed = nothing
            new = trial.next
            count = size(new.points,2)
            _im_strip!(faces,old,nv+1:nv+count,new.parents,sign<0)
            base = hcat([_im_foot(ring.points,u) for u in new.parents]...)
            push!(rings,new)
            push!(blocks,new.points)
            push!(offsets,nv)
            old = nv+1:nv+count
            nv+=count
            ring = new
            if 2trial.ang<alg.alpha_max && 2δ*trial.ang<alg.delta_alpha_max
                step = min(2δ,T(alg.max_step))
            end
        end
    end
    P,tri = hcat(blocks...),_im_faces(faces)
    meta = Dict{Symbol,Any}(:points=>P,:offsets=>offsets,:fronts=>fronts,:rejections=>rejected)
    GeodesicManifold(side,kind,rings,tri,_im_mesh(P,tri,projection),status,meta)
end

"""
    manifold_mesh(M; projection=nothing)

Extract a triangle mesh for an orbit family or a ring surface following
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007), Section 4.3.
The optional projection accepts three indices, a matrix or a point map.

```jldoctest
julia> using ContinuationManifolds

julia> f = (x,p)->x; c = equilibrium_launch_curve(f,zeros(2),0);

julia> M = grow_geodesic_manifold(f,c,0,KrauskopfOsingaAlgorithm(max_radius=c.radius));

julia> n_cells(manifold_mesh(M))
24
```
"""
manifold_mesh(M::GeodesicManifold;projection=nothing) = isnothing(projection) ?
    M.mesh : _im_mesh(M.metadata[:points],M.triangles,projection)
function manifold_mesh(M::OrbitManifoldFamily;projection=nothing)
    P = hcat([q.values for q in M.segments]...)
    n,m = length(M.segments),size(first(M.segments).values,2)
    faces = NTuple{3,Int}[]
    for i in 1:(M.metadata[:closed] ? n : n-1), j in 1:m-1
        a,b = (i-1)*m+j,mod(i,n)*m+j
        push!(faces,(a,a+1,b),(a+1,b+1,b))
    end
    _im_mesh(P,_im_faces(faces),projection)
end

"""
    section_intersection(M, g; gradient=nothing, f=nothing, p=nothing,
                         refine=true, tol=nothing, atol=0, reltol=nothing)

Find shared edge crossings of a mesh with a section. The diagnostic
`rates` evaluates the normal velocity of [Krauskopf and Osinga (2007)](@cite:Krauskopf2007),
equation (4.2), when a field is supplied. Refinement bisects the actual
section function on each bracketed edge. Interior tangencies can be missed.
The zero tolerance is the larger of `atol` in observable units and `reltol`
times the largest sampled magnitude. The legacy `tol` sets an absolute
tolerance. An identically zero sample has no distinguished section curve.

```jldoctest
julia> using ContinuationManifolds

julia> f = (x,p)->x; c = equilibrium_launch_curve(f,zeros(2),0);

julia> M = grow_geodesic_manifold(f,c,0,KrauskopfOsingaAlgorithm(max_radius=c.radius));

julia> size(section_intersection(M,x->x[1]).segments,1)
2
```
"""
function section_intersection(M::GeodesicManifold{T},g;gradient=nothing,f=nothing,
                              p=nothing,refine=true,tol=nothing,atol=0,reltol=nothing) where T
    P = M.metadata[:points]
    h = T[g(x) for x in eachcol(P)]
    all(isfinite,h) || throw(ArgumentError("Section values must be finite."))
    scale = maximum(abs,h)
    a = T(_check_nonneg_real("atol",atol))
    r = isnothing(reltol) ? _im_tol(T) : T(_check_nonneg_real("reltol",reltol))
    τ = isnothing(tol) ? max(a,r*scale) : max(a,T(_check_nonneg_real("tol",tol)))
    isfinite(τ) || throw(ArgumentError("The section tolerance must be finite in $T."))
    iszero(scale) && throw(ArgumentError("The section vanishes at every vertex."))
    roots = Dict{Tuple{Int,Int},Int}()
    points = Vector{T}[]
    edges = Set{Tuple{Int,Int}}()
    function root(i,j)
        get!(roots,minmax(i,j)) do
            a,b = P[:,i],P[:,j]
            if i!=j
                lo,hi = zero(T),one(T)
                t = h[i]/(h[i]-h[j])
                for _ in 1:(refine ? precision(T)+2 : 0)
                    v = g(a+t*(b-a))
                    isfinite(v) || throw(ArgumentError("Nonfinite section value on an edge."))
                    abs(v)<=τ && break
                    if signbit(v)==signbit(h[i])
                        lo=t
                    else
                        hi=t
                    end
                    t = (lo+hi)/2
                end
                a = a+t*(b-a)
            end
            push!(points,a)
            length(points)
        end
    end
    for tri in eachcol(M.triangles)
        hits = Int[]
        for k in 1:3
            i,j = tri[k],tri[mod1(k+1,3)]
            if abs(h[i])<=τ
                push!(hits,root(i,i))
            elseif abs(h[j])>τ && signbit(h[i])!=signbit(h[j])
                push!(hits,root(i,j))
            end
        end
        length(hits)==2 && push!(edges,minmax(hits...))
    end
    rates = T[]
    grazing = Int[]
    if !isnothing(f)
        for (i,x) in enumerate(points)
            grad = _im_gradient(g,gradient,x)
            v = f(x,p)
            push!(rates,dot(grad,v))
            abs(last(rates))<=sqrt(eps(T))*norm(grad)*norm(v) && push!(grazing,i)
        end
    end
    (;points=isempty(points) ? similar(P,size(P,1),0) : hcat(points...),
      segments=reshape(Int[i for e in sort!(collect(edges)) for i in e],2,:),
      rates,grazing)
end

"""
    detect_grazing_tangency(f, launch, p, g, dg; ddg=nothing, jacobian=nothing,
        launch_guess=0, flight_guess=1, side=:unstable, discretization=nothing, tol=nothing)

Solve for vanishing section value and normal velocity together, following the
tangency locus of [Krauskopf and Osinga (2007)](@cite:Krauskopf2007), equation
(4.2). Supply a Hessian `ddg(x)` or use a centered directional difference.
The flag `quadratic` tests the second time derivative along the trajectory.

```jldoctest
julia> using ContinuationManifolds

julia> f = (x,p)->x; c = equilibrium_launch_curve(f,zeros(2),0;radius=1);

julia> g = x->x[2]+(x[1]-2)^2; dg = x->[2(x[1]-2),1.0];

julia> detect_grazing_tangency(f,c,0,g,dg;flight_guess=log(2)).quadratic
true
```
"""
function detect_grazing_tangency(f,c::LaunchCurve{T},p,g,dg;ddg=nothing,jacobian=nothing,
        launch_guess=0,flight_guess=1,side=:unstable,discretization=nothing,tol=nothing) where T
    disc = isnothing(discretization) ? CollocationDiscretization(12,4;T) : discretization
    s = _im_sign(side)
    H = T(_check_positive_real("flight_guess",flight_guess))
    a = T(launch_guess)
    rate(x) = dot(dg(x),f(x,p))
    prob = _im_bvp(length(c.center),(u,t,b)->s*b[1]*f(u,p),
        (x,y,h,t,b)->vcat(x-c(b[2]),g(y),rate(y)),2;
        jac=(x,t,b)->s*b[1]*_im_jac(f,x,p,jacobian))
    guess = _im_guess(disc,_im_profile(f,c(a),p,s*H,disc),zero(T),T[H,a])
    seg = solve_orbit(prob,guess,zero(T);disc,tol)
    y = seg.values[:,end]
    v = f(y,p)
    h = cbrt(eps(T))/max(one(T),norm(v))
    dv = isnothing(ddg) ? (dg(y+h*v)-dg(y-h*v))/(2h) : ddg(y)*v
    second = dot(v,dv)+dot(dg(y),_im_jac(f,y,p,jacobian)*v)
    converged = seg.converged && seg.aux_params[1]>0 && !iszero(norm(dg(y)))
    (;segment=seg,point=y,flight_time=seg.aux_params[1],launch_param=seg.aux_params[2],
      value=g(y),rate=rate(y),second_derivative=second,converged,
      quadratic=converged && abs(second)>sqrt(eps(T)))
end

# Cache the common solver specializations once per package image, independent
# of the user's particular field. A callback change need not recompile the
# bordered collocation factorization or pseudo-arclength continuation.
function _im_solve_segment(prob,guess,a,disc,tol)
    solve_orbit(prob,guess,a;disc,tol)
end
function _im_continue_segments(prob,seg,a,disc,step,steps,tol)
    method = PALC(step=step,max_step=step,min_step=step/1024,
                  max_steps=steps,newton_tol=tol,detect_folds=false)
    continue_orbit(prob,seg,a,method;disc)
end
for T in (Float32,Float64,BigFloat)
    bvp = _im_bvp(1,identity,identity,1;jac=identity,integral=identity)
    args = (typeof(bvp),OrbitSegment{T},T,CollocationDiscretization{T})
    precompile(_im_solve_segment,(args...,Nothing))
    precompile(_im_launch,(_IMField,Vector{T},Nothing,Symbol,T,Val{:circle},T))
    precompile(_im_family,(_IMField,LaunchCurve{T},Symbol,Symbol,Nothing,Nothing,
              Nothing,Int,T,CollocationDiscretization{T},Nothing,T,Symbol,Val{false}))
    if T===Float64
        precompile(_im_family,(_IMField,LaunchCurve{T},Symbol,Symbol,Nothing,Nothing,
                  Nothing,Int,T,CollocationDiscretization{T},Nothing,T,Symbol,Val{true}))
        for mode in (:ellipse,:lyapunov)
            precompile(_im_launch,(_IMField,Vector{T},Nothing,Symbol,T,Val{mode},T))
        end
        precompile(_im_grow,(_IMField,LaunchCurve{T},KrauskopfOsingaAlgorithm{T,Nothing},
                             Symbol,Nothing,Nothing))
        precompile(_im_grow,(_IMField,LaunchCurve{T},KrauskopfOsingaAlgorithm{T,Nothing},
                             Symbol,typeof(_im_matrix),Nothing))
        precompile(_im_continue_segments,(args...,T,Int,Nothing))
        bc = _im_bvp(1,identity,identity,1;jac=identity)
        precompile(_im_continue_segments,(typeof(bc),args[2:end]...,T,Int,Nothing))
    end
end

