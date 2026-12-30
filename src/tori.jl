# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Fourier–collocation and spectral invariant tori, resonances and normal dynamics.

export fourier_shift_matrix, fourier_shift_derivative, TorusCollocationProblem,
       TorusCollocationSolution, TorusBranch, solve_torus_collocation,
       continue_torus_collocation, torus_surface_grid, neimark_sacker_torus_seed,
       torus_atlas_problem, MapTorusProblem, FlowTorusProblem, FourierTorusSolution,
       solve_map_torus, continue_map_torus, solve_flow_torus, torus_spectral_diagnostics,
       ArnoldTongueProblem, ResonanceFoldCurve, solve_resonant_cycle,
       locate_resonance_fold, continue_arnold_tongue, TorusStabilityResult,
       torus_transfer_matrix, torus_transfer_spectrum, torus_lyapunov_exponents,
       reduce_torus_bundle, torus_stability, detect_torus_bifurcation,
       coupled_stuart_landau_torus, langford_torus_system, delayed_logistic_map,
       arnold_circle_map, standard_map, crossing_mnls_torus, bichromatic_gravity_wave_torus

_twopi(::Type{T}) where T = T(2)*T(π)
_tangle(T,n) = [_twopi(T)*T(i)/T(n) for i in 0:n-1]
_ttol(T,t) = isnothing(t) ? max(T(128)*unit_roundoff(T),4eps(T)^(T(4)/5)) : T(_check_positive_real("tol",t))
function _todd(n)
    _check_positive_int("grid size",n; min_val=3)
    isodd(n) || throw(ArgumentError("Use an odd number of samples."))
    Int(n)
end
function _tshift(n,rho,order,even)
    N = _check_positive_int("N",n)
    iseven(N) && !even && throw(ArgumentError("An even grid leaves the Nyquist sine undetermined."))
    _check_finite_real("rotation",rho)
    T = float(typeof(rho))
    r = rem(T(rho),one(T))
    w = _twopi(T)
    col = zeros(T,N)
    for j in 0:N-1
        a = w*(T(j)/N+r)
        v = order == 0 ? one(T) : zero(T)
        for k in 1:div(N,2)
            c = 2k == N ? one(T) : T(2)
            v += c*(order == 0 ? cos(k*a) : order == 1 ? -k*w*sin(k*a) : -(k*w)^2*cos(k*a))
        end
        col[j+1] = v/N
    end
    [col[mod(j-l,N)+1] for j in 1:N, l in 1:N]
end

"""
    fourier_shift_matrix(N, rho; allow_even=false)

Translate samples through `rho` turns. An even grid requires
`allow_even=true` to project its Nyquist cosine, which can destroy invertibility.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> fourier_shift_matrix(5, 0.2) * collect(1:5) ≈ [2,3,4,5,1]
true
```
"""
fourier_shift_matrix(N::Integer,rho::Real; allow_even=false) = _tshift(N,rho,0,allow_even)

"""
    fourier_shift_derivative(N, rho; order=1, allow_even=false)

Differentiate the interpolated rotation once or twice with respect to turns.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> maximum(abs, fourier_shift_derivative(5,0.1)*ones(5)) < 1e-12
true
```
"""
function fourier_shift_derivative(N::Integer,rho::Real; order=1,allow_even=false)
    order in (1,2) && !(order isa Bool) || throw(ArgumentError("Choose order one or two."))
    _tshift(N,rho,order,allow_even)
end

# Interpolation from an odd grid to arbitrary angular nodes.
function _tinterp(n,angles::AbstractVector{T}) where T
    _todd(n)
    B = ones(T,length(angles),n)
    for j in 1:n, i in eachindex(angles)
        a = angles[i]-_twopi(T)*(j-1)/n
        for k in 1:div(n,2)
            B[i,j] += 2cos(k*a)
        end
    end
    B ./= n
end
_tdiff(T,n) = fourier_shift_derivative(n,zero(T)) ./ _twopi(T)

function _tfd(f,x::AbstractVector{T}) where T
    y = copy(x)
    J = Matrix{T}(undef,length(f(x)),length(x))
    for i in eachindex(x)
        # The leading truncation error cancels between two centred differences.
        h = eps(T)^(one(T)/5)*max(one(T),abs(x[i]))
        y[i] = x[i]+h
        a = f(y)
        y[i] = x[i]-h
        near = a-f(y)
        y[i] = x[i]+2h
        b = f(y)
        y[i] = x[i]-2h
        J[:,i] = (8near-(b-f(y)))/(12h)
        y[i] = x[i]
    end
    J
end

function _tnewton(f,J,x::Vector{T},tol,maxiter; admissible = _ -> true) where T
    _check_positive_int("max_iter",maxiter)
    all(isfinite,x) && admissible(x) || throw(ArgumentError("Invalid initial state."))
    y = f(x)
    n = norm(y,Inf)
    for it in 0:maxiter
        if !isfinite(n) || n <= tol || it == maxiter
            return (; x, norm=n, iterations=it, converged=n<=tol)
        end
        A = J(x)
        size(A,1) >= size(A,2) || throw(ArgumentError("Missing phase or action constraints."))
        if size(A,1) == size(A,2)
            F = lu(A;check=false)
            issuccess(F) || return (; x, norm=n, iterations=it, converged=false)
            step = F \ y
        else
            step = qr(A) \ y
        end
        accepted = false
        for k in 0:14
            z = x-step/(1<<k)
            all(isfinite,z) && admissible(z) || continue
            fz = f(z)
            nz = norm(fz,Inf)
            if isfinite(nz) && nz < n
                x,y,n = z,fz,nz
                accepted = true
                break
            end
        end
        accepted || return (; x, norm=n, iterations=it+1, converged=false)
    end
end

"""
    TorusCollocationProblem(f, state_dim; ...)
    TorusCollocationProblem(f; state_dim, n_angles=15, discretization=CollocationDiscretization(8,4),
        jacobian=nothing, param_jacobian=nothing, fixed_rotation=nothing,
        autonomous=true, forcing_period=nothing, t0=0, parameter_name=:p, extra_param=nothing)

Use a field `f(x,p)` or a clocked field `f(x,p,t)` with physical time `t`.
Supply `extra_param` for a field taking a pair of controls in place of `p`.
The parameter derivative then describes the first control. A prescribed
rotation uses the physical scalar as an unknown in a single solve.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> TorusCollocationProblem((x,p)->x; state_dim=2).autonomous
true
```
"""
struct TorusCollocationProblem{F,D,J,P,R,H,S,E} <: AbstractTorusProblem
    f::F
    state_dim::Int
    n_angles::Int
    discretization::D
    jacobian::J
    param_jacobian::P
    fixed_rotation::R
    autonomous::Bool
    forcing_period::H
    t0::S
    parameter_name::Symbol
    extra_param::E
end
function TorusCollocationProblem(f; state_dim,n_angles=15,discretization=CollocationDiscretization(8,4),
        jacobian=nothing,param_jacobian=nothing,fixed_rotation=nothing,
        forcing_period=nothing,autonomous=isnothing(forcing_period),t0=0,parameter_name=:p,extra_param=nothing)
    autonomous == isnothing(forcing_period) || throw(ArgumentError("Specify a period only for a forced field."))
    !autonomous && _check_positive_real("forcing_period",forcing_period)
    isnothing(fixed_rotation) || _check_finite_real("fixed_rotation",fixed_rotation)
    isnothing(extra_param) || _check_finite_real("extra_param",extra_param)
    discretization isa CollocationDiscretization || throw(ArgumentError("Expected collocation discretization."))
    TorusCollocationProblem(f,_check_positive_int("state_dim",state_dim),_todd(n_angles),
        discretization,jacobian,param_jacobian,fixed_rotation,autonomous,forcing_period,
        _check_finite_real("t0",t0),parameter_name,extra_param)
end
TorusCollocationProblem(f,d::Integer;kw...) = TorusCollocationProblem(f;state_dim=d,kw...)

"""
    TorusCollocationSolution{T}

Store corrected trajectories, physical period, unwrapped rotation in turns,
control, angles in radians, phase residuals and convergence evidence.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> TorusCollocationSolution{Float64} <: AbstractTorusSolution{Float64}
true
```
"""
struct TorusCollocationSolution{T<:AbstractFloat} <: AbstractTorusSolution{T}
    segments::Vector{OrbitSegment{T}}
    period::T
    rotation::T
    parameter::T
    aux_params::Vector{T}
    angles::Vector{T}
    residual_norm::T
    phase_residuals::Vector{T}
    converged::Bool
    metadata::Dict{Symbol,Any}
end

"""
    TorusBranch{T}

Keep the accepted tori in order, including the initial solution. The `status`
records termination and `metadata[:arclength]` holds the total accepted length.
The arclength constraint follows [Keller (1986)](@cite:Keller1986), Section 4.5.

```jldoctest
julia> using ContinuationManifolds

julia> TorusBranch{Float64} isa DataType
true
```
"""
struct TorusBranch{T<:AbstractFloat}
    solutions::Vector{TorusCollocationSolution{T}}
    status::Symbol
    metadata::Dict{Symbol,Any}
end
Base.length(b::TorusBranch) = length(b.solutions)
Base.getindex(b::TorusBranch,i::Int) = b.solutions[i]
Base.lastindex(b::TorusBranch) = length(b)
Base.iterate(b::TorusBranch,s...) = iterate(b.solutions,s...)

function _torus_spec(prob,::Type{T},extra=prob.extra_param) where T
    par(p) = isnothing(extra) ? p : (p,T(extra))
    wrap(f) = isnothing(f) ? nothing : prob.autonomous ?
        ((x,p)->f(x,par(p))) : ((x,p,t)->f(x,par(p),T(prob.t0)+T(prob.forcing_period)*t))
    SegmentSpec(wrap(prob.f),prob.state_dim,prob.discretization;
        jacobian=wrap(prob.jacobian),param_jacobian=wrap(prob.param_jacobian),
        free_period=prob.autonomous,nonautonomous=!prob.autonomous,
        fixed_period=prob.autonomous ? one(T) : T(prob.forcing_period))
end

function _torus_ms(prob,::Type{T},extra=prob.extra_param) where T
    n,d = prob.n_angles,prob.state_dim
    free = isnothing(prob.fixed_rotation)
    rho(aux) = free ? aux[1] : T(prob.fixed_rotation)
    function boundary(a,b,t,p,aux)
        F = fourier_shift_matrix(n,rho(aux))
        c = vec(hcat(b...)-hcat(a...)*transpose(F))
        prob.autonomous ? vcat(c, [t[j]-t[1] for j in 2:n]) : c
    end
    function dbc(a,b,t,p,aux)
        r = rho(aux)
        F = fourier_shift_matrix(n,r)
        rows = n*d+(prob.autonomous ? n-1 : 0)
        starts = [zeros(T,rows,d) for _ in 1:n]
        ends = [zeros(T,rows,d) for _ in 1:n]
        times = zeros(T,rows,n)
        for l in 1:n
            for i in 1:d
                ends[l][(l-1)*d+i,i] = one(T)
                for j in 1:n
                    starts[l][(j-1)*d+i,i] = -F[j,l]
                end
            end
            if prob.autonomous && l>1
                times[n*d+l-1,1] = -one(T)
                times[n*d+l-1,l] = one(T)
            end
        end
        da = zeros(T,rows,Int(free))
        free && (da[1:n*d,1] = -vec(hcat(a...)*transpose(fourier_shift_derivative(n,r))))
        (Tuple(starts),Tuple(ends),times,zeros(T,rows),da)
    end
    MultiSegmentProblem(fill(_torus_spec(prob,T,extra),n),boundary;
        coupling_jacobian=dbc,n_aux=Int(free),parameter_name=prob.parameter_name)
end

function _torus_segs(prob,segs,::Type{T}) where T
    length(segs)==prob.n_angles || throw(DimensionMismatch("Expected one trajectory per angle."))
    disc = prob.discretization
    [begin
        s = resample_segment(seg,disc.mesh;base_nodes=disc.base_nodes)
        OrbitSegment(disc.mesh,Matrix{T}(s.values),prob.autonomous ? T(seg.period) :
            T(prob.forcing_period),T(seg.parameter);base_nodes=disc.base_nodes)
    end for seg in segs]
end

# Exact frozen mass rows in the interleaved WaveOrbits layout.
function _torus_phase(prob,segs,r::T) where T
    n,d = prob.n_angles,prob.state_dim
    mesh = prob.discretization.mesh
    m = mesh.degree
    nn = length(first(segs).values)
    stride = nn+Int(prob.autonomous)
    H = zeros(T,1+Int(prob.autonomous),stride*n+Int(isnothing(prob.fixed_rotation)))
    c,w = gauss_legendre(T,m+1)
    base = collocation_matrices(T,m;base_nodes=prob.discretization.base_nodes).sigma
    L = lagrange_eval_matrix(base,c)
    D = _tdiff(T,n)
    for l in 1:n_intervals(mesh)
        h = mesh.nodes[l+1]-mesh.nodes[l]
        for q in eachindex(c)
            t = mesh.nodes[l]+h*c[q]
            U = hcat([evaluate_orbit(s,t) for s in segs]...)
            g = U*transpose(D)
            g2 = prob.autonomous ? hcat([evaluate_orbit_derivative(s,t) for s in segs]...)/_twopi(T)-r*g : nothing
            for j in 1:n, k in 1:m+1, i in 1:d
                col = (j-1)*stride+((l-1)*m+k-1)*d+i
                a = h*w[q]*L[q,k]/n
                H[1,col] += a*g[i,j]
                prob.autonomous && (H[2,col] += a*g2[i,j])
            end
        end
    end
    for j in axes(H,1)
        v = view(H,j,:)
        for k in 1:j-1
            u = view(H,k,:)
            v .-= dot(v,u).*u
        end
        norm(v) > 64eps(T) || throw(ArgumentError("Dependent phase rows. Increase the seed amplitude."))
        v ./= norm(v)
    end
    H
end


# Keep the arclength driver independent of the field type. There is one
# dynamic dispatch per assembled residual or Jacobian, outside nodal loops.
struct _TorusResidual
    evaluate::Function
end
struct _TorusDerivative
    evaluate::Function
end
function (f::_TorusResidual)(x::AbstractVector{T},p::T) where T
    f.evaluate(x isa Vector{T} ? x : Vector{T}(x),p)::Vector{T}
end
function (f::_TorusDerivative)(x::AbstractVector{T},p::T) where T
    f.evaluate(x isa Vector{T} ? x : Vector{T}(x),p)::Tuple{Matrix{T},Vector{T}}
end
function _tpath(f,J,x::Vector{T},p,weights,alg,tangent,name) where T
    _tpath_impl(_TorusResidual(f),_TorusDerivative(J),x,p,weights,alg,tangent,name)
end
function _tpath_impl(f,J,x::Vector{T},p,weights,alg,tangent,name) where T
    zp = ZeroProblem(f;jacobian=J,parameter_name=name,
        metric=WeightedMetric(weights;param_weight=one(T)))
    continue_branch(zp,x,p,alg;tangent=tangent)
end

function _tchart(prob,segs,r::T,extra=prob.extra_param) where T
    ms = _torus_ms(prob,T,extra)
    H = _torus_phase(prob,segs,r)
    center = pack_multisegment(ms,segs,ms.n_aux==1 ? T[r] : T[])
    function residual(x,p)
        vcat(multisegment_residual(ms,x,p),H*(x-center))
    end
    function jac(x,p)
        A,b = multisegment_jacobian(ms,x,p)
        (vcat(A,H), vcat(b,zeros(T,size(H,1))))
    end
    weights = ones(T,length(center))
    j = 0
    for s in segs
        sw = segment_l2_weights(s.mesh;base_nodes=s.base_nodes)
        for v in sw, i in 1:prob.state_dim
            weights[j+=1] = v/prob.n_angles
        end
        prob.autonomous && (weights[j+=1] = inv(T(prob.n_angles)*s.period^2))
    end
    (;ms,H,center,residual,jac,weights)
end

function _tdecode(prob,c,x,p::T,tol,extra) where T
    U,t,a = unpack_multisegment(c.ms,x)
    r = isempty(a) ? T(prob.fixed_rotation) : a[1]
    err = norm(c.residual(x,p),Inf)
    good = err <= tol && all(isfinite,x) && all(>(zero(T)),t)
    disc = prob.discretization
    segs = OrbitSegment{T}[OrbitSegment(disc.mesh,U[j],t[j],p;base_nodes=disc.base_nodes,
                converged=good,residual_norm=err) for j in eachindex(t)]
    meta = Dict{Symbol,Any}(:extra_param=>extra,:packed=>copy(x),:tolerance=>tol)
    TorusCollocationSolution(segs,t[1],r,p,a,_tangle(T,length(t)),err,c.H*(x-c.center),good,meta)
end

"""
    solve_torus_collocation(prob, segments_guess, p; rotation=prob.fixed_rotation,
        tol=nothing, max_iter=20, reference=nothing)

Correct the sheared strip with a common time mesh. The reference can be
a previous solution or a vector of segments. Each phase is a frozen
integral with an exact linear derivative. A fixed rotation releases p.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> b = coupled_stuart_landau_torus();

julia> s = solve_torus_collocation(b.problem, b.segments, b.parameter; rotation=b.rotation);

julia> s.converged
true
```
"""
function solve_torus_collocation(prob::TorusCollocationProblem,segments_guess,p;
        rotation=prob.fixed_rotation,tol=nothing,max_iter=20,reference=nothing)
    T = eltype(prob.discretization.mesh.nodes)
    free = isnothing(prob.fixed_rotation)
    free && isnothing(rotation) && throw(ArgumentError("Give an initial rotation in turns."))
    r = T(_check_finite_real("rotation",free ? rotation : prob.fixed_rotation))
    guess = _torus_segs(prob,segments_guess,T)
    ref = isnothing(reference) ? guess : _torus_segs(prob,reference isa TorusCollocationSolution ?
        reference.segments : reference,T)
    c = _tchart(prob,ref,reference isa TorusCollocationSolution ? T(reference.rotation) : r)
    x = pack_multisegment(c.ms,guess,free ? T[r] : T[])
    p0 = T(_check_finite_real("parameter",p))
    u(y) = free ? y : y[1:end-1]
    control(y) = free ? p0 : y[end]
    F(y) = c.residual(u(y),control(y))
    function J(y)
        A,b = c.jac(u(y),control(y))
        free ? A : hcat(A,b)
    end
    τ = _ttol(T,tol)
    stride = length(first(guess).values)+1
    valid(y) = !prob.autonomous || all(j->y[j*stride]>0,1:prob.n_angles)
    a = _tnewton(F,J,free ? x : vcat(x,p0),τ,max_iter;admissible=valid)
    sol = _tdecode(prob,c,u(a.x),control(a.x),τ,prob.extra_param)
    sol.metadata[:iterations] = a.iterations
    sol
end

function _tcontrols(prob,c,T)
    # A fresh closure passes the second physical scalar into every segment.
    function f(y,p)
        x = y[1:end-1]
        ms = _torus_ms(prob,T,y[end])
        vcat(multisegment_residual(ms,x,p),c.H*(x-c.center))
    end
    function jac(y,p)
        x = y[1:end-1]
        e = y[end]
        ms = _torus_ms(prob,T,e)
        A,b = multisegment_jacobian(ms,x,p)
        h = cbrt(eps(T))*max(one(T),abs(e))
        fun(z) = multisegment_residual(_torus_ms(prob,T,z),x,p)
        a = (fun(e+h)-fun(e-h))/(2h)
        z = zeros(T,size(c.H,1))
        (vcat(hcat(A,a),hcat(c.H,z)),vcat(b,z))
    end
    f,jac
end

"""
    torus_atlas_problem(prob2p, sol0; domain=nothing)

Build a two-dimensional manifold with free rotation and two physical
controls. Append the second scalar to the packed seed in metadata[:packed].
Use the first physical control as the external continuation parameter.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> b = coupled_stuart_landau_torus();

julia> s = solve_torus_collocation(b.problem,b.segments,b.parameter; rotation=b.rotation);

julia> torus_atlas_problem(b.problem2p,s) isa ManifoldProblem
true
```
"""
function torus_atlas_problem(prob::TorusCollocationProblem,sol::TorusCollocationSolution{T};
        domain=nothing) where T
    sol.converged || throw(ArgumentError("Correct the initial torus first."))
    isnothing(prob.fixed_rotation) && !isnothing(prob.extra_param) ||
        throw(ArgumentError("A surface needs free rotation and two physical controls."))
    c = _tchart(prob,sol.segments,sol.rotation)
    f,j = _tcontrols(prob,c,T)
    zp = ZeroProblem(f;jacobian=j,parameter_name=prob.parameter_name,
        metric=WeightedMetric(vcat(c.weights,one(T));param_weight=one(T)))
    ManifoldProblem(zp,2;domain=domain)
end

# A large single-precision system can fail the dimension-scaled PALC rank
# test even at a regular point. Retry only with a well-separated null line.
function _tstrip_tangent(jac,x::Vector{Float32},p,direction)
    A,b = jac(x,p)
    D = hcat(A,b)
    scales = norm.(eachrow(D))
    all(s->isfinite(s) && s>0,scales) || return nothing
    D ./= scales
    F = svd(D;full=true)
    floor = max(sqrt(eps(Float32)),size(D,2)*eps(Float32))*first(F.S)
    last(F.S)>floor || return nothing
    v = F.Vt[end,:]
    norm(D*v,Inf) <= 32eps(Float32)*first(F.S) || return nothing
    orient = abs(v[end])>1f-6 ? v[end] : v[argmax(abs.(v))]
    orient*direction<0 && (v .*= -1)
    v[1:end-1],v[end]
end

"""
    continue_torus_collocation(prob, sol0, alg; direction=nothing)

Follow an arclength branch with a refreshed reference after each
accepted step. At fixed rotation the second control becomes an unknown.
The default uses `alg.direction`. An explicit `direction` of +1 or −1
overrides it. The bordered solve transports the accepted tangent.
For large `Float32` systems the default `PALC` singular-value threshold
can reject a valid initial tangent. A retry uses a row-scaled Jacobian
and checks the tangent residual. The branch records this retry in
`metadata[:equilibrated_tangent]`. If `status == :tangent_failed`,
check the scaling of the equations or use `Float64`.
The arclength constraint follows [Keller (1986)](@cite:Keller1986), Section 4.5.

```jldoctest
julia> using ContinuationManifolds

julia> b = coupled_stuart_landau_torus();

julia> s = solve_torus_collocation(b.problem,b.segments,b.parameter; rotation=b.rotation);

julia> length(continue_torus_collocation(b.problem,s,ContinuationManifolds.PALC(max_steps=1))) == 2
true
```
"""
function continue_torus_collocation(prob::TorusCollocationProblem,sol0::TorusCollocationSolution{T},
        alg::PALC;direction=nothing) where T
    sol0.converged || throw(ArgumentError("Correct the initial torus first."))
    dir = isnothing(direction) ? alg.direction : direction
    equilibrated = false
    fixed = !isnothing(prob.fixed_rotation)
    fixed && isnothing(prob.extra_param) && throw(ArgumentError("Fixed rotation needs two controls for continuation."))
    sols = [sol0]
    tangent = nothing
    status = :max_steps
    arclength = zero(T)
    step = T(alg.step)
    tol = isnothing(alg.newton_tol) ? max(T(64)*eps(T),eps(T)^(T(3)/4)) : T(alg.newton_tol)
    for _ in 1:alg.max_steps
        sol = last(sols)
        extra = get(sol.metadata,:extra_param,nothing)
        isnothing(extra) && (extra=prob.extra_param)
        c = _tchart(prob,sol.segments,sol.rotation,extra)
        f,jac = fixed ? _tcontrols(prob,c,T) : (c.residual,c.jac)
        x = fixed ? vcat(c.center,T(extra)) : c.center
        weights = fixed ? vcat(c.weights,one(T)) : c.weights
        left = T(alg.max_arclength)-arclength
        if left < alg.min_step
            status = :max_arclength
            break
        end
        once = PALC(clamp(step,T(alg.min_step),T(alg.max_step)),alg.min_step,alg.max_step,1,
            dir,alg.corrector,alg.controller,alg.linear_solver,tol,
            isnothing(alg.step_tol) ? max(T(64)*eps(T),eps(T)^(T(3)/4)) : T(alg.step_tol),
            alg.max_newton,alg.max_angle,alg.polish_seed,alg.detect_folds,alg.detect_branch_points,
            alg.parameter_bounds,left,alg.precision_policy)
        br = _tpath(f,jac,x,sol.parameter,weights,once,tangent,prob.parameter_name)
        if T===Float32 && isnothing(tangent) && br.status===:tangent_failed
            initial = _tstrip_tangent(jac,x,sol.parameter,dir)
            if !isnothing(initial)
                equilibrated = true
                br = _tpath(f,jac,x,sol.parameter,weights,once,initial,prob.parameter_name)
            end
        end
        if length(br.points)<2 || !last(br.points).valid
            status = br.status
            break
        end
        pt = last(br.points)
        xn,en = fixed ? (pt.state[1:end-1],pt.state[end]) : (pt.state,extra)
        cn = fixed ? _tchart(prob,sol.segments,sol.rotation,en) : c
        sn = _tdecode(prob,cn,xn,pt.parameter,tol,en)
        if !sn.converged
            status = :residual_failed
            break
        end
        push!(sols,sn)
        tangent = (pt.tangent_state,pt.tangent_param)
        arclength += pt.arclength
        step = abs(pt.step_size)
        sn.metadata[:specials] = br.specials
        if br.status != :max_steps
            status = br.status
            break
        end
    end
    TorusBranch(sols,status,Dict{Symbol,Any}(:arclength=>arclength,:equilibrated_tangent=>equilibrated))
end

"""
    torus_surface_grid(sol; na=length(sol.segments), nb=32)

Return a state by na by nb array on a periodic rectangle. Test closure
at the omitted far edge before interpolating at negative rotation times
normalised time. The sample at either origin is stored only once.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> b = coupled_stuart_landau_torus();

julia> s = solve_torus_collocation(b.problem,b.segments,b.parameter; rotation=b.rotation);

julia> size(torus_surface_grid(s;na=8,nb=6)) == (4,8,6)
true
```
"""
function torus_surface_grid(sol::TorusCollocationSolution{T};na=length(sol.segments),nb=32) where T
    _check_positive_int("na",na)
    _check_positive_int("nb",nb)
    sol.converged || throw(ArgumentError("Cannot sample an unconverged torus."))
    n = length(sol.segments)
    X(t) = hcat([evaluate_orbit(s,t) for s in sol.segments]...)
    start = X(zero(T))
    closing = X(one(T))-start*transpose(fourier_shift_matrix(n,sol.rotation))
    norm(closing,Inf) <= max(2sol.residual_norm,T(64n)*eps(T)*max(one(T),norm(start,Inf))) ||
        throw(ArgumentError("Open torus seam. Check the endpoint rotation."))
    K = Array{T}(undef,size(start,1),na,nb)
    a = _tangle(T,na)
    for j in 1:nb
        t = T(j-1)/nb
        K[:,:,j] = X(t)*transpose(_tinterp(n,a .- _twopi(T)*sol.rotation*t))
    end
    K
end

# Propagate the variational solution at all base nodes with the same collocation polynomial.
function _tvariations(seg::OrbitSegment{T},rhs,jac,auto) where T
    mesh = seg.mesh
    d,nn = size(seg.values)
    m = mesh.degree
    op = collocation_matrices(T,m;base_nodes=seg.base_nodes)
    X = Array{T}(undef,d,d,nn)
    X[:,:,1] = Matrix{T}(I,d,d)
    for l in 1:n_intervals(mesh)
        i0 = (l-1)*m+1
        h = mesh.nodes[l+1]-mesh.nodes[l]
        A = zeros(T,d*m,d*(m+1))
        for q in 1:m
            t = mesh.nodes[l]+h*op.c[q]
            u = seg.values[:,i0:i0+m]*op.L[q,:]
            call(f,v) = auto ? f(v,seg.parameter) : f(v,seg.parameter,t)
            J = isnothing(jac) ? _tfd(v->call(rhs,v),u) : call(jac,u)
            for k in 1:m+1
                A[(q-1)*d+1:q*d,(k-1)*d+1:k*d] = op.D[q,k]/h*I-seg.period*op.L[q,k]*J
            end
        end
        B = A[:,d+1:end] \ (-A[:,1:d]*X[:,:,i0])
        for k in 1:m
            X[:,:,i0+k] = B[(k-1)*d+1:k*d,:]
        end
    end
    X
end

"""
    neimark_sacker_torus_seed(f, po, p; jacobian=nothing, n_angles=15,
        amplitude=1e-2, discretization=nothing, autonomous=true, t0=0,
        unit_tol=100sqrt(eps(T)))

Select a positive-angle complex critical pair of the parent return
and propagate its eigenfunction. Return segments, turns, normalised real
mode matrices and eigenpair evidence. The control p is the predicted
child control. The parent supplies its own control and physical period.
The crossing hypotheses are given by [Kuznetsov (2023)](@cite:Kuznetsov2023a), Theorem 4.6.

```jldoctest
julia> using ContinuationManifolds

julia> b = coupled_stuart_landau_torus(coupling=0);

julia> x = first(b.segments);

julia> values = copy(x.values); values[1:2,:] .= 0;

julia> parent = ContinuationManifolds.PeriodicOrbit(ContinuationManifolds.OrbitSegment(x.mesh,values,x.period,0.0));

julia> flow(u,p) = [p*u[1]-0.37u[2],0.37u[1]+p*u[2],b.f(u,0.37)[3:4]...];

julia> seed = neimark_sacker_torus_seed(flow,parent,0.001;n_angles=5,unit_tol=1e-4);

julia> abs(seed.rotation-0.37)<1e-4
true
```
"""
function neimark_sacker_torus_seed(f,po::PeriodicOrbit{T},p;jacobian=nothing,n_angles=15,
        amplitude=1//100,discretization=nothing,autonomous=true,t0=0,
        unit_tol=100sqrt(eps(T))) where T
    n = _todd(n_angles)
    a = T(_check_positive_real("amplitude",amplitude))
    s = isnothing(discretization) ? po.segment : resample_segment(po.segment,
        discretization.mesh;base_nodes=discretization.base_nodes)
    wrap(g) = autonomous || isnothing(g) ? g : ((x,p,t)->g(x,p,T(t0)+s.period*t))
    X = _tvariations(s,wrap(f),wrap(jacobian),autonomous)
    E = _generic_eigen(X[:,:,end])
    candidates = findall(λ -> imag(λ)>sqrt(eps(T)) && abs(abs(λ)-1)<=unit_tol,E.values)
    length(candidates)==1 || throw(ArgumentError("Expected one simple critical complex pair."))
    i = only(candidates)
    λ,v = E.values[i],E.vectors[:,i]
    all(k->abs(λ^k-1)>sqrt(eps(T)),1:4) || throw(ArgumentError("Strong resonance at startup."))
    r = angle(λ)/_twopi(T)
    V = hcat([X[:,:,j]*v for j in axes(X,3)]...)
    modes = [real.(cis(θ).*V) for θ in _tangle(T,n)]
    scale = sqrt(sum(sum(abs2,m[:,1]) for m in modes)/n)
    foreach(m->m ./= scale,modes)
    guesses = [OrbitSegment(s.mesh,s.values+a*m,s.period,T(p);base_nodes=s.base_nodes) for m in modes]
    (;segments_guess=guesses,rotation=r,V_modes=modes,
        info=(multiplier=λ,eigenvector=v/scale,defect=norm(X[:,:,end]*v-λ*v),period=s.period))
end


# Direct Fourier collocation. The lift is removed before each Fourier transform.
"""
    MapTorusProblem(f; state_dim, n_angles=nothing, jacobian=nothing,
        winding=zeros(Int,state_dim), lift_period=1, unfolding=nothing,
        actions=nothing, targets=[], symplectic=false)

Represent a real map `f(x,p)` in lifted coordinates. Each winding counts
lift periods per revolution. Use a constant matrix or a function of x
for unfolding columns. The symplectic option adds an action translation
in the unique nonwinding coordinate of a planar twist map.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> MapTorusProblem((x,p)->x; state_dim=2).winding == [0,0]
true
```
"""
struct MapTorusProblem{F,J,W,U,A,S} <: AbstractTorusProblem
    f::F
    state_dim::Int
    n_angles::Union{Nothing,Int}
    jacobian::J
    winding::Vector{Int}
    lift_period::W
    unfolding::U
    actions::A
    targets::S
end
function MapTorusProblem(f;state_dim,n_angles=nothing,jacobian=nothing,
        winding=zeros(Int,state_dim),lift_period=1,unfolding=nothing,actions=nothing,
        targets=[],symplectic=false)
    d = _check_positive_int("state_dim",state_dim)
    length(winding)==d || throw(DimensionMismatch("Give one winding per component."))
    _check_positive_real("lift_period",lift_period)
    if symplectic && isnothing(unfolding)
        d==2 && count(iszero,winding)==1 || throw(ArgumentError("Give an explicit unfolding for this winding."))
        unfolding = Int.(iszero.(winding))
    end
    MapTorusProblem(f,d,isnothing(n_angles) ? nothing : _todd(n_angles),jacobian,
        Vector{Int}(winding),lift_period,unfolding,actions,targets)
end
MapTorusProblem(f,d::Integer;kw...) = MapTorusProblem(f;state_dim=d,kw...)

"""
    FlowTorusProblem(f; state_dim, n_angles=nothing, jacobian=nothing,
        unfolding=nothing, actions=nothing, targets=[])

Represent an autonomous field `f(x,p)` on two odd angular grids.
The columns of `unfolding(x)` multiply constant rates. The means of
`actions(x)` are prescribed by `targets` to select invariant levels.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> FlowTorusProblem((x,p)->x; state_dim=4).state_dim == 4
true
```
"""
struct FlowTorusProblem{F,J,U,A,S} <: AbstractTorusProblem
    f::F
    state_dim::Int
    n_angles::Union{Nothing,Tuple{Int,Int}}
    jacobian::J
    unfolding::U
    actions::A
    targets::S
end
function FlowTorusProblem(f;state_dim,n_angles=nothing,jacobian=nothing,
        unfolding=nothing,actions=nothing,targets=[])
    grid = isnothing(n_angles) ? nothing : n_angles isa Integer ?
        (_todd(n_angles),_todd(n_angles)) : Tuple(_todd.(n_angles))
    FlowTorusProblem(f,_check_positive_int("state_dim",state_dim),grid,jacobian,
        unfolding,actions,targets)
end
FlowTorusProblem(f,d::Integer;kw...) = FlowTorusProblem(f;state_dim=d,kw...)

"""
    FourierTorusSolution{T}

Store `kind`, lifted `values` and normalised complex `modes` of the periodic
part. The first index denotes the state component. The `frequencies` use
radians per unit time or per map iteration and `rotation` uses turns per
return. The other fields are `parameter`, `unfolding`, `residual_norm`,
`converged` and `metadata`. For angular resolution call
`torus_spectral_diagnostics` separately.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> FourierTorusSolution{Float32} <: AbstractTorusSolution{Float32}
true
```
"""
struct FourierTorusSolution{T<:AbstractFloat} <: AbstractTorusSolution{T}
    kind::Symbol
    values::Array{T}
    modes::Array{Complex{T}}
    frequencies::Vector{T}
    rotation::T
    parameter::T
    unfolding::Vector{T}
    residual_norm::T
    converged::Bool
    metadata::Dict{Symbol,Any}
end

function _tmodes(K::AbstractArray{T}) where T
    A = Complex{T}.(K)
    for j in axes(A,3), i in axes(A,1)
        A[i,:,j] = _generic_fft(A[i,:,j])
    end
    if ndims(A)==3
        for j in axes(A,2), i in axes(A,1)
            A[i,j,:] = _generic_fft(A[i,j,:])
        end
    end
    A
end

function _tcolumns(P,x::AbstractVector{T}) where T
    u = P.unfolding
    isnothing(u) && return zeros(T,length(x),0)
    C = u isa AbstractArray ? u : u(x)
    reshape(T.(C),length(x),:)
end
function _tfield_jac(P,x,p,λ)
    if all(iszero,λ) || P.unfolding isa AbstractArray
        return isnothing(P.jacobian) ? _tfd(z->P.f(z,p),x) : P.jacobian(x,p)
    end
    _tfd(z->P.f(z,p)+_tcolumns(P,z)*λ,x)
end

# The physical action constraints and the frozen translation gauges share a border.
function _tfourier(P,K0::AbstractArray{T},p,ω,free,pad,tol,maxiter) where T
    ismap = P isa MapTorusProblem
    d,n,m = size(K0,1),size(K0,2),size(K0,3)
    d==P.state_dim || throw(DimensionMismatch("Wrong state dimension."))
    _todd(n)
    ismap || _todd(m)
    grid = ismap ? n : (n,m)
    isnothing(P.n_angles) || P.n_angles==grid || throw(DimensionMismatch("Unexpected angular grid."))
    pad isa Integer && pad>=0 || throw(ArgumentError("Use a nonnegative padding count."))
    all(isfinite,ω) || throw(ArgumentError("Frequencies must be finite."))
    N = n*m
    nvar = d*N
    np,mp = n+2pad,ismap ? 1 : m+2pad
    E = if pad==0
        nothing
    else
        a = _tinterp(n,_tangle(T,np))
        ismap ? a : kron(_tinterp(m,_tangle(T,mp)),a)
    end
    scale = T(N)/T(np*mp)
    W = ismap ? T(P.lift_period).*P.winding : zeros(T,d)
    lift = W*transpose(T.(0:n-1)./n)
    X0 = reshape(copy(K0),d,N)
    ismap && (X0 .-= lift)
    D1 = ismap ? _tdiff(T,n) : kron(Matrix{T}(I,m,m),_tdiff(T,n))
    D2 = ismap ? nothing : kron(_tdiff(T,m),Matrix{T}(I,n,n))
    V = X0*transpose(D1) .+ W/_twopi(T)
    tangents = ismap ? reshape(vec(V),:,1) : hcat(vec(V),vec(X0*transpose(D2)))
    gauge = transpose(first(_metric_orthonormalize(tangents)))
    na = length(P.targets)
    (na==0)==isnothing(P.actions) || throw(ArgumentError("Provide both actions and their targets."))
    nu = size(_tcolumns(P,K0[:,1,1]),2)
    idx = findall(identity,collect(free))
    nf = length(idx)
    neq = nvar+size(gauge,1)+na
    x0 = vcat(vec(X0),ω[idx],zeros(T,nu))
    neq>=length(x0) || throw(ArgumentError("Each additional unfolding requires a constraint."))
    function parts(x)
        K = reshape(view(x,1:nvar),d,N)
        freq = copy(ω)
        freq[idx] = x[nvar+1:nvar+nf]
        λ = x[nvar+nf+1:end]
        Y = isnothing(E) ? copy(K) : K*transpose(E)
        ismap && (Y .+= W*transpose(T.(0:np-1)./np))
        L = ismap ? -fourier_shift_matrix(n,freq[1]) : -freq[1]*D1-freq[2]*D2
        K,freq,λ,Y,L
    end
    function residual(x)
        K,freq,λ,Y,L = parts(x)
        F = similar(Y)
        for j in axes(Y,2)
            v = Y[:,j]
            F[:,j] = P.f(v,p)+_tcolumns(P,v)*λ
            ismap && (F[:,j] .-= W.*(T(j-1)/np+freq[1]))
        end
        R = (isnothing(E) ? F : (F*E)*scale)+K*transpose(L)
        phase = gauge*vec(K-X0)
        action = T[-T(v) for v in P.targets]
        if na>0
            for j in 1:N
                v = ismap ? K[:,j]+lift[:,j] : K[:,j]
                action .+= P.actions(v)./N
            end
        end
        vcat(vec(R),phase,action)
    end
    function jac(x)
        K,freq,λ,Y,L = parts(x)
        A = zeros(T,neq,length(x))
        A[1:nvar,1:nvar] = kron(L,Matrix{T}(I,d,d))
        block(j) = (j-1)*d+1:j*d
        for j in axes(Y,2)
            v = Y[:,j]
            J,C = _tfield_jac(P,v,p,λ),_tcolumns(P,v)
            if isnothing(E)
                A[block(j),block(j)] .+= J
                A[block(j),end-nu+1:end] = C
            else
                for i in 1:N
                    fac = scale*E[j,i]
                    A[block(i),end-nu+1:end] .+= fac.*C
                    for l in 1:N
                        A[block(i),block(l)] .+= (fac*E[j,l]).*J
                    end
                end
            end
        end
        for (l,k) in enumerate(idx)
            deriv = ismap ? -K*transpose(fourier_shift_derivative(n,freq[1])) .- W :
                -K*transpose(k==1 ? D1 : D2)
            A[1:nvar,nvar+l] = vec(deriv)
        end
        A[nvar+1:neq-na,1:nvar] = gauge
        if na>0
            for j in 1:N
                v = ismap ? K[:,j]+lift[:,j] : K[:,j]
                A[end-na+1:end,block(j)] = _tfd(P.actions,v)/N
            end
        end
        A
    end
    τ = _ttol(T,tol)
    result = _tnewton(residual,jac,x0,τ,maxiter)
    K,freq,λ,_,_ = parts(result.x)
    modes = _tmodes(reshape(K,size(K0)))
    values = ismap ? K+lift : reshape(copy(K),size(K0))
    !ismap && iszero(freq[2]) && throw(ArgumentError("The return frequency must be nonzero."))
    rotation = ismap ? freq[1] : freq[1]/freq[2]
    ismap && (freq[1] *= _twopi(T))
    physical = max(result.norm,norm(λ,Inf))
    meta = Dict{Symbol,Any}(:lift=>W,:iterations=>result.iterations,:tolerance=>τ,
        :augmented_residual=>result.norm,:free=>free,:dealias_pad=>pad)
    FourierTorusSolution(ismap ? :map : :flow,values,modes,freq,rotation,T(p),λ,
        physical,result.converged && physical<=τ,meta)
end

"""
    solve_map_torus(prob, K_guess, p; rotation, free_rotation=false,
        tol=nothing, max_iter=25, dealias_pad=0)

Correct a state by angle array on an odd grid. Supply lifted samples,
including the affine winding. Padding adds modes on either side before
projecting the nonlinear term. Convergence requires vanishing unfolding.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> b = standard_map();

julia> solve_map_torus(b.problem,b.guess,0.0;rotation=b.rotation).converged
true
```
"""
function solve_map_torus(prob::MapTorusProblem,K_guess::AbstractMatrix{T},p;
        rotation,free_rotation=false,tol=nothing,max_iter=25,dealias_pad=0) where T<:AbstractFloat
    _tfourier(prob,K_guess,T(p),T[rotation],(free_rotation,),dealias_pad,tol,max_iter)
end

"""
    continue_map_torus(prob, sol0, params; free_rotation=..., kwargs...)

Correct each parameter using the previous solution and stop at the
first failure. The result includes the initial solution.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> b = standard_map();

julia> s = solve_map_torus(b.problem,b.guess,0.0;rotation=b.rotation);

julia> length(continue_map_torus(b.problem,s,[0.01])) == 2
true
```
"""
function continue_map_torus(prob::MapTorusProblem,sol0::FourierTorusSolution,params;
        free_rotation=first(sol0.metadata[:free]),kwargs...)
    sol0.kind==:map && sol0.converged || throw(ArgumentError("Start from a corrected map."))
    branch = [sol0]
    for p in params
        s = last(branch)
        sn = solve_map_torus(prob,s.values,p;rotation=s.rotation,free_rotation=free_rotation,kwargs...)
        push!(branch,sn)
        sn.converged || break
    end
    branch
end

"""
    solve_flow_torus(prob, K_guess, p; omega, free_omega=(true,true),
        tol=nothing, max_iter=25, dealias_pad=0)

Correct a state by angle by angle array. Both angular frequencies
are in radians per unit time. Supply the physical action targets for
a Hamiltonian family before freeing both frequencies.
The Fourier equations follow [Huguet et al. (2012)](@cite:Huguet2012), Section 3.

```jldoctest
julia> using ContinuationManifolds

julia> b = crossing_mnls_torus();

julia> solve_flow_torus(b.problem,b.guess,0.0;omega=b.omega).converged
true
```
"""
function solve_flow_torus(prob::FlowTorusProblem,K_guess::AbstractArray{T,3},p;
        omega,free_omega=(true,true),tol=nothing,max_iter=25,dealias_pad=0) where T<:AbstractFloat
    length(omega)==length(free_omega)==2 || throw(DimensionMismatch("Two frequencies required."))
    _tfourier(prob,K_guess,T(p),T[omega...],free_omega,dealias_pad,tol,max_iter)
end

function _twidth(shell,inds,T)
    floor = 32eps(T)*maximum(shell)
    k = [i for i in inds if shell[i+1]>floor]
    length(k)>=3 || return T(NaN)
    a = T.(k)
    b = log.(shell[k.+1])
    a .-= sum(a)/length(a)
    -dot(a,b)/dot(a,a)
end

"""
    torus_spectral_diagnostics(sol; sobolev_order=2, strip_width=0.1)

Return `shell_norms`, `sobolev_tail`, `analytic_norm` and `analytic_tail`
with tails outside the inner two thirds. The two decay fits in `strip_widths`
give `delta` from the second fit or, if unavailable, the first. Missing fits
give `NaN`. The minimum sampled tangent singular value `sigma_min` is zero
for a scalar state with two angles because immersion is impossible.
The numerical `status` is `:resolved` or `:unresolved`. Resolution requires
convergence, independent tangents and a small Sobolev tail. No finite grid
certifies analytic persistence.
The representation uses [Haro and de la Llave (2006)](@cite:Haro2006a), Section 2.

```jldoctest
julia> using ContinuationManifolds

julia> b = standard_map();

julia> s = solve_map_torus(b.problem,b.guess,0.0;rotation=b.rotation);

julia> torus_spectral_diagnostics(s).sigma_min > 0
true
```
"""
function torus_spectral_diagnostics(sol::FourierTorusSolution{T};sobolev_order=2,strip_width=1//10) where T
    σ = T(_check_nonneg_real("strip_width",strip_width))
    s = T(_check_nonneg_real("sobolev_order",sobolev_order))
    C = sol.modes
    d,n,m = size(C,1),size(C,2),size(C,3)
    K = reshape(copy(sol.values),d,:)
    W = sol.metadata[:lift]
    m==1 && (K .-= W*transpose(T.(0:n-1)./n))
    M = max(n,m)÷2
    cut = 2M÷3
    A = _acc_type(T)
    shell = zeros(A,M+1)
    hs = an = tail = zero(A)
    for j in 0:m-1,i in 0:n-1
        k,l = min(i,n-i),min(j,m-j)
        q = max(k,l)
        v = norm(C[:,i+1,j+1])
        shell[q+1] += A(v)^2
        term = iszero(v) ? zero(A) : exp(A(σ)*(k+l))*A(v)
        an += term
        if k>2*(n÷2)÷3 || l>2*(m÷2)÷3
            hs += (one(A)+k*k+l*l)^A(s)*A(v)^2
            tail += term
        end
    end
    E = T.(sqrt.(shell))
    widths = (_twidth(E,max(1,M÷4):max(1,cut),T),_twidth(E,max(1,M÷2):M,T))
    val = T(Inf)
    D = _tdiff(T,n)
    if m==1
        V = K*transpose(D) .+ W/_twopi(T)
        val = minimum(norm,eachcol(V))
    elseif d<2
        val = zero(T)
    else
        V = K*transpose(kron(Matrix{T}(I,m,m),D))
        U = K*transpose(kron(_tdiff(T,m),Matrix{T}(I,n,n)))
        for j in axes(K,2)
            val = min(val,last(_generic_svd(hcat(V[:,j],U[:,j])).S))
        end
    end
    ok = sol.converged && val>sqrt(eps(T)) && sqrt(hs)<=sqrt(eps(T))*max(one(T),norm(E))
    (;shell_norms=E,sobolev_tail=T(sqrt(hs)),analytic_norm=T(an),analytic_tail=T(tail),
        strip_widths=widths,delta=isfinite(widths[2]) ? widths[2] : widths[1],
        sigma_min=val,status=ok ? :resolved : :unresolved)
end


# Exact benchmarks with numerical seeds on the same grids as the solvers.
function _torus_guess(K,disc,n,r,Tret,p)
    T = typeof(Tret)
    grid = mesh_base_grid(disc.mesh;base_nodes=disc.base_nodes)
    [OrbitSegment(disc.mesh,hcat([K(θ+_twopi(T)*r*t,_twopi(T)*t) for t in grid]...),
        Tret,p;base_nodes=disc.base_nodes) for θ in _tangle(T,n)]
end

"""
    coupled_stuart_landau_torus(; omega1=sqrt(2)-1, omega2=1, coupling=1/4,
        T=Float64, n_angles=5, discretization=CollocationDiscretization(5,4;T=T))

Return a manufactured pair of coupled cubic oscillators. The first
frequency is the control and the second control is radial coupling.
The radial rates in `exponents` correspond to opposite and equal
perturbations, respectively. The result also contains `f`, `jacobian`,
`param_jacobian`, `K`, `omega`, `coupling`, `parameter`, `period`, `rotation`,
`multipliers`, the one-control `problem`, the two-control `problem2p`
and the seed `segments`.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> coupled_stuart_landau_torus().exponents == [-1.5,-2.5]
true
```
"""
function coupled_stuart_landau_torus(;T=Float64,omega1=sqrt(T(2))-1,omega2=1,coupling=1//4,
        n_angles=5,discretization=CollocationDiscretization(5,4;T=T))
    u,v,c = T(omega1),T(_check_positive_real("omega2",omega2)),T(coupling)
    _check_finite_real("omega1",u)
    _check_finite_real("coupling",c)
    function f(x,p)
        a,b = p isa Real ? (p,c) : p
        x1,y1,x2,y2 = x
        r = 1-x1^2-y1^2
        s = 1-x2^2-y2^2
        g,h = r+b*s,s+b*r
        [g*x1-a*y1,g*y1+a*x1,h*x2-v*y2,h*y2+v*x2]
    end
    function jacobian(x,p)
        a,b = p isa Real ? (p,c) : p
        r,s = 1-sum(abs2,x[1:2]),1-sum(abs2,x[3:4])
        g,h = r+b*s,s+b*r
        J = T[g -a 0 0; a g 0 0; 0 0 h -v; 0 0 v h]
        for j in 1:4,i in 1:4
            J[i,j] -= 2x[i]*x[j]*((i<=2)==(j<=2) ? one(T) : b)
        end
        J
    end
    fp(x,p) = T[-x[2],x[1],0,0]
    K(a,b) = T[cos(a),sin(a),cos(b),sin(b)]
    period,rotation = _twopi(T)/v,u/v
    exponents = T[-2(1-c),-2(1+c)]
    kw = (;state_dim=4,n_angles,discretization,jacobian,param_jacobian=fp)
    problem = TorusCollocationProblem(f;kw...)
    problem2p = TorusCollocationProblem(f;kw...,extra_param=c)
    segments = _torus_guess(K,discretization,n_angles,rotation,period,u)
    (;f,jacobian,param_jacobian=fp,K,omega=T[u,v],coupling=c,parameter=u,period,rotation,
        exponents,multipliers=exp.(period.*exponents),problem,problem2p,segments)
end

"""
    langford_torus_system(; omega=3.5, b=0.35, eps_force=0, T=Float64)

Return the Langford field with physical control b or pair (b,epsilon).
The reduced field describes the symmetric radial and vertical motion.
The nominal reduced period 5.3 is an initial guess.
The strip follows [Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2.

```jldoctest
julia> using ContinuationManifolds

julia> langford_torus_system().reduced([1.0,0.7],0.35)[1] == 0
true
```
"""
function langford_torus_system(;omega=7//2,b=7//20,eps_force=0,T=Float64)
    w,β,e = T(omega),T(b),T(eps_force)
    function f(u,p=β)
        x,y,z = u
        c,ε = p isa Real ? (p,e) : p
        h = z-T(7)/10
        [h*x-w*y,w*x+h*y,T(3)/5+z-z^3/3-(x^2+y^2)*(1+c*z)+ε*z*x^3]
    end
    reduced(u,p=β) = [u[1]*(u[2]-T(7)/10),T(3)/5+u[2]-u[2]^3/3-u[1]^2*(1+p*u[2])]
    (;f,reduced,omega=w,b=β,eps_force=e,parameter=β,period=_twopi(T)/w,period_guess=T(53)/10)
end

"""
    delayed_logistic_map(; T=Float64)

Return the delayed logistic `map` (also `f`), `jacobian` and fixed-point
`center` for growth `r` and additive migration `e`. At zero migration
the growth estimates `r_low` and `r_up` come from `lower` and `upper`,
the enclosed period-seven fold centres in order `[x,y,r]`. Select
the phase of maximum first coordinate.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> delayed_logistic_map().map([0.5,0.5],2.0) == [0.5,0.5]
true
```
"""
function delayed_logistic_map(;T=Float64)
    f(z,p) = p isa Real ? [p*z[1]*(1-z[2]),z[1]] : [p[1]*z[1]*(1-z[2])+p[2],z[1]]
    jacobian(z,p) = [(p isa Real ? p : p[1])*(1-z[2]) -(p isa Real ? p : p[1])*z[1]; one(T) zero(T)]
    center(z) = T[T(parse(BigFloat,x)) for x in z]
    lo = center(("0.901860718642724633660817104498","0.723862509213932161472808541046","2.176398114442170257708135884717"))
    hi = center(("0.872678215190844326755718374576","0.572542454768548677961767238088","2.200660929288445412778029424575"))
    (;map=f,f,jacobian,r_low=lo[3],r_up=hi[3],lower=lo,upper=hi,
        center=p->begin
            r,e = p
            a = (r-1+sqrt((r-1)^2+4r*e))/(2r)
            [a,a]
        end)
end

"""
    arnold_circle_map(; T=Float64)

Return the lifted radian map with controls (a,epsilon).
The zero-rotation boundaries are exactly plus and minus epsilon
for orientation-preserving small forcing.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> arnold_circle_map().map([0.0],[0.1,0.1]) == [0.2]
true
```
"""
function arnold_circle_map(;T=Float64)
    f(x,p) = [x[1]+p[1]+p[2]*cos(x[1])]
    jacobian(x,p) = reshape([one(T)-p[2]*sin(x[1])],1,1)
    (;map=f,f,jacobian,period=_twopi(T))
end

"""
    standard_map(; T=Float64, n_angles=33)

Return the lifted Chirikov–Taylor standard map in angle and action
coordinates measured in turns. The kick is positive in this convention,
`y′ = y + κ sin(2πx)/(2π)` and `x′ = x + y′`, without reduction modulo one.
The fields are `map` (also `f`), `jacobian`, `rotation`, `K`, `guess` and
`problem`. The golden rotation seed `K` takes an angle in radians and is
exact at zero kick. A constant action translation tests solvability.
The earlier 2009 draft of [Huguet et al. (2012)](@cite:Huguet2012) uses this convention in Section 12.1.

```jldoctest
julia> using ContinuationManifolds

julia> standard_map().guess[1,1] == 0
true
```
"""
function standard_map(;T=Float64,n_angles=33)
    n = _todd(n_angles)
    w = _twopi(T)
    function f(x,p)
        y = x[2]+p*sin(w*x[1])/w
        [x[1]+y,y]
    end
    function jacobian(x,p)
        a = p*cos(w*x[1])
        [1+a one(T); a one(T)]
    end
    rotation = (sqrt(T(5))-1)/2
    K(a) = T[a/w,rotation]
    guess = hcat(K.(_tangle(T,n))...)
    problem = MapTorusProblem(f,2;winding=[1,0],symplectic=true,jacobian)
    (;map=f,f,jacobian,rotation,K,guess,problem)
end

function _twave(f,K,omega,actions,targets,T,n)
    U(x) = [x[1] zero(T);x[2] zero(T);zero(T) x[3];zero(T) x[4]]
    problem = FlowTorusProblem(f,4;unfolding=U,actions,targets)
    g = _tangle(T,_todd(n))
    guess = reshape(hcat([K(a,b) for b in g for a in g]...),4,n,n)
    (;f,K,omega,rotation=omega[1]/omega[2],period=_twopi(T)/omega[2],
        actions,targets,unfolding=U,guess,problem)
end

"""
    crossing_mnls_torus(; s=1/25, T=Float64, n_angles=5)

Return two uniform crossing gravity-wave envelopes with amplitudes
s and twice s, for perpendicular unit carriers and unit gravity.
The real pairs represent complex envelopes with negative phase.
The benchmark excludes spatial sidebands. The fields are `f`, `K`,
`omega`, `rotation`, `period`, `actions`, `targets`, `unfolding`, `guess`,
`problem`, the coupling `E` and the first amplitude `s`.
The reduction uses [Gramstad and Trulsen (2011)](@cite:Gramstad2011a), equations (10a), (27) and (A1a).

```jldoctest
julia> using ContinuationManifolds

julia> crossing_mnls_torus().E > 0
true
```
"""
function crossing_mnls_torus(;s=1//25,T=Float64,n_angles=5)
    a = T(_check_positive_real("s",s))
    E = (4sqrt(T(2))-5)/14
    omega = a^2 .* T[1+4E,4+E]
    actions(x) = [x[1]^2+x[2]^2,x[3]^2+x[4]^2]
    function f(x,p)
        u,v = actions(x)
        h,k = u+E*v,v+E*u
        [h*x[2],-h*x[1],k*x[4],-k*x[3]]
    end
    K(t,b) = T[a*cos(t),-a*sin(t),2a*cos(b),-2a*sin(b)]
    (;_twave(f,K,omega,actions,T[a^2,4a^2],T,n_angles)...,E,s=a)
end

"""
    bichromatic_gravity_wave_torus(; a1=0.05, a2=0.03, T=Float64, n_angles=5)

Return two linear finite-depth standing gravity modes in elevation
and potential pairs at depth atanh(1/2). The spatial wavenumbers
are one and two. Gravity is unity. The result contains `f`, `K`, `omega`,
`rotation`, `period`, `actions`, `targets`, `unfolding`, `guess`, `problem`
and `depth`.
The linear solutions follow [Baldi et al. (2018)](@cite:Baldi2018), equations (1.18) and (1.19).

```jldoctest
julia> using ContinuationManifolds

julia> bichromatic_gravity_wave_torus().rotation ≈ sqrt(5)/4
true
```
"""
function bichromatic_gravity_wave_torus(;a1=1//20,a2=3//100,T=Float64,n_angles=5)
    a,b = T(_check_positive_real("a1",a1)),T(_check_positive_real("a2",a2))
    ω = sqrt.(T[one(T)/2,T(8)/5])
    f(x,p) = [ω[1]^2*x[2],-x[1],ω[2]^2*x[4],-x[3]]
    actions(x) = [x[1]^2+(ω[1]*x[2])^2,x[3]^2+(ω[2]*x[4])^2]
    K(t,u) = T[a*cos(t),-a*sin(t)/ω[1],b*cos(u),-b*sin(u)/ω[2]]
    (;_twave(f,K,ω,actions,T[a^2,b^2],T,n_angles)...,depth=atanh(one(T)/2))
end


# Cyclic shooting with one lifted closing edge for scalar circle maps.
"""
    ArnoldTongueProblem(f, p, q; jacobian=nothing, center=nothing,
        period=nothing, angle_fn=nothing)

Use a map f(z,beta) or a fixed-clock return with two controls, reduced
winding p and positive period q. Scalar lifts use period radians per
turn, defaulting to two pi. For planar motion supply a centre or a
function of beta. Otherwise use the orbit centroid. Higher dimensional
cycles need an angle function of the state in radians.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> ArnoldTongueProblem(arnold_circle_map().map,0,1).q == 1
true
```
"""
struct ArnoldTongueProblem{F,J,C,H,A} <: AbstractTorusProblem
    f::F
    p::Int
    q::Int
    jacobian::J
    center::C
    period::H
    angle_fn::A
end
function ArnoldTongueProblem(f,p::Integer,q::Integer;jacobian=nothing,center=nothing,
        period=nothing,angle_fn=nothing)
    _check_positive_int("q",q)
    gcd(p,q)==1 || throw(ArgumentError("Use a reduced resonance p/q."))
    isnothing(period) || _check_positive_real("period",period)
    ArnoldTongueProblem(f,Int(p),Int(q),jacobian,center,period,angle_fn)
end
ArnoldTongueProblem(f;p,q,kw...) = ArnoldTongueProblem(f,p,q;kw...)

"""
    ResonanceFoldCurve{T}

Store one representative state per corrected cycle, its control pair,
cyclic null vector, return multipliers and local slope evidence.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> ResonanceFoldCurve{Float64} isa DataType
true
```
"""
struct ResonanceFoldCurve{T<:AbstractFloat}
    p::Int
    q::Int
    states::Vector{Vector{T}}
    parameters::Vector{Vector{T}}
    null_vectors::Vector{Vector{T}}
    multipliers::Vector{Vector{Complex{T}}}
    side::Symbol
    converged::Bool
    metadata::Dict{Symbol,Any}
end

_tcycleperiod(P,T) = isnothing(P.period) ? _twopi(T) : T(P.period)
function _tcycle_init(P,z0,β)
    length(β)==2 || throw(DimensionMismatch("The tongue needs two controls."))
    T = float(eltype(z0))
    beta = T[β...]
    X = if ndims(z0)==2
        size(z0,2)==P.q || throw(DimensionMismatch("Expected q columns."))
        Matrix{T}(z0)
    else
        X0 = Matrix{T}(undef,length(z0),P.q)
        X0[:,1] = z0
        for j in 2:P.q
            X0[:,j] = P.f(X0[:,j-1],beta)
        end
        X0
    end
    all(isfinite,X) && all(isfinite,beta) || throw(ArgumentError("Nonfinite cycle seed."))
    vec(X),beta
end
function _tcycle(P,x,β)
    X = reshape(x,:,P.q)
    R = similar(X)
    for j in 1:P.q
        R[:,j] = P.f(X[:,j],β)-X[:,mod1(j+1,P.q)]
    end
    size(X,1)==1 && (R[1,end] -= P.p*_tcycleperiod(P,eltype(x)))
    vec(R)
end
function _tcycle_jac(P,x::Vector{T},β) where T
    X = reshape(x,:,P.q)
    d = size(X,1)
    J = zeros(T,length(x),length(x))
    A = Matrix{T}(I,d,d)
    for j in 1:P.q
        z = X[:,j]
        D = isnothing(P.jacobian) ? _tfd(u->P.f(u,β),z) : P.jacobian(z,β)
        b = (j-1)*d
        J[b+1:b+d,b+1:b+d] = D
        for k in 1:d
            J[b+k,mod(j,P.q)*d+k] -= one(T)
        end
        A = D*A
    end
    J,A
end

function _tcycle_winding(P,X::AbstractMatrix{T},β,tol) where T
    τ = max(32eps(T),8tol)
    total = zero(T)
    if isnothing(P.angle_fn)
        size(X,1)==2 || throw(ArgumentError("Supply angle_fn to measure winding in higher dimensions."))
        center = isnothing(P.center) ? vec(sum(X,dims=2))/P.q :
            P.center isa Union{Tuple,AbstractVector} ? P.center : P.center(β)
        length(center)==2 || throw(DimensionMismatch("Give two planar centre coordinates."))
        V = X .- T[center...]
        radii = norm.(eachcol(V))
        scale = maximum(radii)
        isfinite(scale) && minimum(radii)>τ*scale || return T(NaN)
        V ./= transpose(radii)
        for i in axes(V,2)
            j = mod1(i+1,P.q)
            s = V[1,i]*V[2,j]-V[2,i]*V[1,j]
            c = V[1,i]*V[1,j]+V[2,i]*V[2,j]
            c<=0 && abs(s)<=τ && return T(NaN)
            total += atan(s,c)
        end
    else
        θ = T[P.angle_fn(z) for z in eachcol(X)]
        for i in eachindex(θ)
            δ = θ[mod1(i+1,P.q)]-θ[i]
            isfinite(δ) || return T(NaN)
            s,c = sincos(δ)
            c<=0 && abs(s)<=τ && return T(NaN)
            total += atan(s,c)
        end
    end
    total/_twopi(T)
end

function _tcycle_info(P,x::Vector{T},β,tol) where T
    X = reshape(x,:,P.q)
    d = size(X,1)
    h = _tcycleperiod(P,T)
    primitive = true
    for k in 1:div(P.q,2)
        P.q%k==0 || continue
        δ = X[:,k+1]-X[:,1]
        d==1 && (δ[1] -= round(δ[1]/h)*h)
        norm(δ,Inf)>max(32eps(T),8tol)*max(one(T),norm(X,Inf)) || (primitive=false)
    end
    if d==1
        laststep = P.f(X[:,end],β)[1]
        turns = (laststep-X[1,1])/h
    else
        turns = _tcycle_winding(P,X,β,tol)
    end
    J,A = _tcycle_jac(P,x,β)
    residual_norm = norm(_tcycle(P,x,β),Inf)
    winding_ok = isfinite(turns) && abs(turns-P.p)<=max(T(100P.q)*eps(T),T(8)*tol)
    (;state=X[:,1],cycle=X,beta=β,primitive,winding=turns,winding_ok,
        multipliers=_generic_eigen(A).values,monodromy=A,residual_norm,
        converged=primitive && winding_ok && residual_norm<=tol)
end

"""
    solve_resonant_cycle(prob,z0,beta; tol=nothing,max_iter=25)

Correct a representative state or a state by q array using cyclic
shooting. The convergence flag includes winding and minimal period.
Angular increments must lie strictly between minus pi and pi. A planar
vertex at the centre or an ambiguous half turn gives `winding=NaN` with
`winding_ok=false` and `converged=false`.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> b = arnold_circle_map();

julia> p = ArnoldTongueProblem(b.map,0,1;jacobian=b.jacobian);

julia> solve_resonant_cycle(p,[1.5],[0.0,0.1]).converged
true
```
"""
function solve_resonant_cycle(P::ArnoldTongueProblem,z0,β;tol=nothing,max_iter=25)
    x,b = _tcycle_init(P,z0,β)
    τ = _ttol(eltype(x),tol)
    out = _tnewton(y->_tcycle(P,y,b),y->first(_tcycle_jac(P,y,b)),x,τ,max_iter)
    _tcycle_info(P,out.x,b,τ)
end

function _tfold_border(P,c,z,β)
    n = length(c)
    x,v = z[1:n],z[n+1:2n]
    J,_ = _tcycle_jac(P,x,β)
    vcat(_tcycle(P,x,β),J*v,dot(c,v)-1)
end

function _tfold_info(P,c,z,β,tol)
    n = length(c)
    T = eltype(z)
    x,v = z[1:n],z[n+1:2n]
    J,_ = _tcycle_jac(P,x,β)
    F = _generic_svd(transpose(J))
    w = F.Vt[end,:]
    b = transpose(_tfd(t->_tcycle(P,x,t),β))*w
    h = cbrt(eps(T))*max(one(T),norm(x))/norm(v)
    dv = (first(_tcycle_jac(P,x+h*v,β))-first(_tcycle_jac(P,x-h*v,β)))/(2h)
    curvature = dot(w,dv*v)
    a = _tcycle_info(P,x,β,tol)
    err = norm(_tfold_border(P,c,z,β),Inf)
    threshold = max(sqrt(eps(T)),sqrt(tol))
    simple = count(λ->abs(λ-1)<threshold*10,a.multipliers)==1 &&
        (n==1 || F.S[end-1]>threshold*max(one(T),F.S[1]))
    nondegenerate = simple && norm(b)>threshold && abs(curvature)>threshold
    slope = abs(b[1])>threshold ? -b[2]/b[1] : T(Inf)
    side = abs(b[1])<=threshold ? :vertical : curvature*b[1]<0 ? :lower : :upper
    (;a...,null_vector=v,left_null_vector=w,transversality=b,curvature,slope,
        simple,nondegenerate,side,residual_norm=err,
        converged=a.converged && err<=tol && nondegenerate)
end

"""
    locate_resonance_fold(prob,z0,beta0; fix_index=2,tol=nothing,max_iter=25)

Hold one control fixed and correct the cycle, a right null vector
and the other control. Check a simple unit multiplier, transversality
and quadratic nondegeneracy. The slope measures the first control
against the second. The side names the local interior direction.
The resonance example of [Kuznetsov (2023)](@cite:Kuznetsov2023a), Section 7.3, illustrates the convention.

```jldoctest
julia> using ContinuationManifolds

julia> b = arnold_circle_map();

julia> p = ArnoldTongueProblem(b.map,0,1;jacobian=b.jacobian);

julia> locate_resonance_fold(p,[0.01],[-0.1,0.1]).converged
true
```
"""
function locate_resonance_fold(P::ArnoldTongueProblem,z0,beta0;fix_index=2,tol=nothing,max_iter=25)
    fix_index in (1,2) || throw(ArgumentError("Choose control one or two."))
    x,b = _tcycle_init(P,z0,beta0)
    T = eltype(x)
    τ = _ttol(T,tol)
    c = _generic_svd(first(_tcycle_jac(P,x,b))).Vt[end,:]
    β(y) = fix_index==2 ? T[y[end],b[2]] : T[b[1],y[end]]
    G(y) = _tfold_border(P,c,y,β(y))
    out = _tnewton(G,y->_tfd(G,y),vcat(x,c,b[3-fix_index]),τ,max_iter)
    _tfold_info(P,c,out.x,β(out.x),τ)
end

"""
    continue_arnold_tongue(prob,fold_state,fold_beta; direction=1,step=0.02,
        max_steps=60,tol=nothing)

Trace one saddle-node boundary by pseudo-arclength, using the second
control to orient the initial tangent. Start separately at the other
fold. Stop before a failed cycle or degeneracy test.
The arclength constraint follows [Keller (1986)](@cite:Keller1986), Section 4.5.

```jldoctest
julia> using ContinuationManifolds

julia> b = arnold_circle_map();

julia> p = ArnoldTongueProblem(b.map,0,1;jacobian=b.jacobian);

julia> length(continue_arnold_tongue(p,[0.0],[-0.1,0.1];max_steps=1).states) == 2
true
```
"""
function continue_arnold_tongue(P::ArnoldTongueProblem,fold_state,fold_beta;
        direction=1,step=1//50,max_steps=60,tol=nothing)
    a = locate_resonance_fold(P,fold_state,fold_beta;tol)
    a.converged || throw(ArgumentError("The initial fold failed its nondegeneracy or winding check."))
    T = eltype(a.beta)
    τ = _ttol(T,tol)
    c = a.null_vector/dot(a.null_vector,a.null_vector)
    G(z,t) = _tfold_border(P,c,z,T[z[end],t])
    jac(z,t) = (_tfd(y->G(y,t),z),vec(_tfd(v->G(z,v[1]),T[t])))
    alg = PALC(;direction,step=T(step),min_step=min(T(step)/32,T(1)/10^6),
        max_step=T(step),max_steps,newton_tol=τ,step_tol=τ,
        detect_folds=false,detect_branch_points=false)
    z0 = vcat(vec(a.cycle),a.null_vector,a.beta[1])
    br = _tpath(G,jac,z0,a.beta[2],ones(T,length(z0)),alg,nothing,:beta2)
    points = typeof(a)[]
    for pt in br.points
        v = _tfold_info(P,c,pt.state,T[pt.state[end],pt.parameter],τ)
        pt.valid && v.converged || break
        push!(points,v)
    end
    ResonanceFoldCurve{T}(P.p,P.q,[v.state for v in points],[v.beta for v in points],
        [v.null_vector for v in points],[v.multipliers for v in points],a.side,
        length(points)==max_steps+1,Dict{Symbol,Any}(:slopes=>[v.slope for v in points],
            :status=>br.status,:branch=>br))
end


# Transfer, growth, and reduction act on the normal quotient.
function _tblocks(A)
    B = A isa AbstractArray{<:Real,3} ? collect(eachslice(A;dims=3)) : A
    _todd(length(B))
    d = size(first(B),1)
    d>0 && all(x->size(x)==(d,d) && all(isfinite,x),B) ||
        throw(DimensionMismatch("Supply finite square matrices of one size."))
    T = float(eltype(first(B)))
    [Matrix{T}(v) for v in B]
end

"""
    torus_transfer_matrix(A_samples, rho)

Push a perturbation through each fibre and then translate backwards
by `rho` turns. Pass a vector of square matrices or a three-dimensional
array with the sample axis last.
The transfer equation follows [Haro and de la Llave (2006)](@cite:Haro2006a), Section 2.

```jldoctest
julia> using ContinuationManifolds

julia> size(torus_transfer_matrix(fill(ones(1,1),5),0.2)) == (5,5)
true
```
"""
function torus_transfer_matrix(A_samples,rho)
    A = _tblocks(A_samples)
    T = eltype(first(A))
    n,d = length(A),size(first(A),1)
    F = fourier_shift_matrix(n,-T(rho))
    M = zeros(T,n*d,n*d)
    for j in 1:n,i in 1:n
        M[(i-1)*d+1:i*d,(j-1)*d+1:j*d] .= F[i,j].*A[j]
    end
    M
end

"""
    torus_transfer_spectrum(A_samples,rho; n_modes_check=true)

Return all eigenpairs and a separate list of retained low-tail modes.
The radii group numerically coincident moduli. Circular spectra alone
do not imply reducibility.
The mode check follows [Jorba (2001)](@cite:Jorba2001), Section 3.2.

```jldoctest
julia> using ContinuationManifolds

julia> all(x->abs(abs(x)-1)<1e-10,torus_transfer_spectrum(fill(ones(1,1),5),0.2).eigenvalues)
true
```
"""
function torus_transfer_spectrum(A_samples,rho;n_modes_check=true)
    A = _tblocks(A_samples)
    M = torus_transfer_matrix(A,rho)
    E = _generic_eigen(M)
    T = eltype(M)
    n,d = length(A),size(first(A),1)
    tails = zeros(T,d*n)
    if n_modes_check
        for j in 1:n*d
            V = reshape(view(E.vectors,:,j),d,n)
            for i in 1:d
                c = _generic_fft(V[i,:])
                tails[j] += sum(abs2(c[k+1]) for k in 0:n-1 if min(k,n-k)>n÷3;init=zero(T))
            end
            tails[j] = sqrt(n*tails[j])/max(norm(V),eps(T))
        end
    end
    keep = findall(<=(T(1)/10),tails)
    radii = T[]
    for r in sort(abs.(E.values[keep]);rev=true)
        if isempty(radii) || abs(r-last(radii))>sqrt(eps(T))*max(one(T),r)
            push!(radii,r)
        end
    end
    (;eigenvalues=E.values,eigenvectors=E.vectors,retained=keep,mode_tails=tails,
        filtered_eigenvalues=E.values[keep],radii)
end

"""
    torus_lyapunov_exponents(A_fn,rho; n_steps=2000,transient=200,period=1,T=Float64)

Multiply along a rotating base with repeated QR factorisation.
The function takes radians. Return growth per physical time and
the range of block estimates after the transient.
The product follows [Haro and de la Llave (2006)](@cite:Haro2006a), equation (92).

```jldoctest
julia> using ContinuationManifolds

julia> isapprox(only(torus_lyapunov_exponents(x->ones(1,1),0.12;n_steps=8,transient=0).exponents),0;atol=1e-12)
true
```
"""
function torus_lyapunov_exponents(A_fn,rho;n_steps=2000,transient=200,period=1,T=Float64)
    _check_positive_int("n_steps",n_steps)
    transient isa Integer && transient>=0 || throw(ArgumentError("Give a nonnegative transient."))
    τ = T(_check_positive_real("period",period))
    θ = zero(T)
    d = size(A_fn(θ),1)
    Q = Matrix{T}(I,d,d)
    nb = min(10,n_steps)
    S = zeros(_acc_type(T),d,nb)
    count = zeros(Int,nb)
    α = _twopi(T)*rem(T(_check_finite_real("rho",rho)),one(T))
    for j in 1-transient:n_steps
        Q,R = _generic_qr_thin(Matrix{T}(A_fn(θ))*Q)
        if j>0
            k = 1+div((j-1)*nb,n_steps)
            for i in 1:d
                S[i,k] += log(abs(R[i,i]))
            end
            count[k] += 1
        end
        θ = mod(θ+α,_twopi(T))
    end
    exps = T.(vec(sum(S,dims=2))./(n_steps*τ))
    blocks = T.(S ./ transpose(count) ./ τ)
    spreads = [minimum(r)==maximum(r) ? zero(T) : maximum(r)-minimum(r) for r in eachrow(blocks)]
    order = sortperm(exps;rev=true)
    (;exponents=exps[order],spreads=spreads[order],blocks=blocks[order,:])
end

"""
    reduce_torus_bundle(A_samples,rho; tol=nothing,max_iter=20,detect_rotation_model=true)

Fit a periodic complex frame with a constant diagonal return. The
defect is measured on the supplied nodes. Unresolved divisors or
singular frames stop the iteration. A match to the sampled matrices
`Rot(θ)` gives `:nonreducible` by [Jorba (2001)](@cite:Jorba2001),
Proposition 5.1, assuming the underlying smooth cocycle really is this
rotation. The result records `metadata[:rotation_model_assumption]=true`
only on this branch. Different smooth functions can agree at all nodes.
Use `detect_rotation_model=false` to report such a match as `:unresolved`.
Frame corrections follow [Haro and de la Llave (2006)](@cite:Haro2006a), Algorithm 3.9.

```jldoctest
julia> using ContinuationManifolds

julia> reduce_torus_bundle(fill(ones(1,1),7),0.27).reducible == :reduced
true
```
"""
function reduce_torus_bundle(A_samples,rho;tol=nothing,max_iter=20,detect_rotation_model::Bool=true)
    A = _tblocks(A_samples)
    n,d = length(A),size(A[1],1)
    T = eltype(A[1])
    C = Complex{T}
    r = T(rho)
    F = fourier_shift_matrix(n,r)
    τ = _ttol(T,tol)
    _check_positive_int("max_iter",max_iter)
    θ = _tangle(T,n)
    metadata = Dict{Symbol,Any}(:rotation_model_assumption=>false)
    fail(kind,why,err=T(Inf)) = (;reducible=kind,defect=err,reduced_matrix=nothing,
        frame=nothing,reason=why,metadata)
    if d==2 && all(i->norm(A[i]-[cos(θ[i]) -sin(θ[i]);sin(θ[i]) cos(θ[i])])<64eps(T),1:n)
        detect_rotation_model || return fail(:unresolved,:ambiguous_rotation_samples)
        metadata[:rotation_model_assumption] = true
        return fail(:nonreducible,:jorba_rotation)
    end
    E = _generic_eigen(sum(A)/n)
    B = [copy(E.vectors) for _ in A]
    λ = E.values
    err = T(Inf)
    for iter in 0:max_iter
        shifted = reshape(hcat(vec.(B)...)*transpose(F),d,d,n)
        S = zeros(C,d,d,n)
        err = zero(T)
        for j in 1:n
            H = shifted[:,:,j]
            fac = lu(H;check=false)
            issuccess(fac) || return fail(:unresolved,:singular_frame)
            norm(fac \ Matrix{C}(I,d,d))*norm(H) < inv(sqrt(eps(T))) ||
                return fail(:unresolved,:ill_conditioned)
            V = A[j]*B[j]-H*Diagonal(λ)
            S[:,:,j] = fac \ V
            err = max(err,norm(V)/max(norm(B[j]),eps(T)))
        end
        if err <= τ
            return (;reducible=:reduced,defect=err,reduced_matrix=Matrix(Diagonal(λ)),
                frame=B,reason=:sampled_defect,metadata)
        end
        iter==max_iter && break
        Q = zeros(C,d,d,n)
        δ = zeros(C,d)
        for i in 1:d,j in 1:d
            h = _generic_fft(S[i,j,:])
            for l in 1:n
                k = l-1<=n÷2 ? l-1 : l-1-n
                if k==0 && i==j
                    δ[i] = h[l]
                    h[l] = zero(C)
                else
                    den = λ[i]-cis(_twopi(T)*k*r)*λ[j]
                    if abs(den) <= 64eps(T)*max(one(T),abs(λ[i]),abs(λ[j]))
                        abs(h[l])<=τ || return fail(:unresolved,:resonance,err)
                        h[l] = zero(C)
                    else
                        h[l] = -h[l]/den
                    end
                end
            end
            Q[i,j,:] = _generic_ifft(h)
        end
        for j in 1:n
            B[j] = B[j]*(I+Q[:,:,j])
        end
        λ = λ+δ
    end
    fail(:unresolved,:iteration_limit,err)
end

"""
    TorusStabilityResult{T}

Store the sampled normal spectrum, trajectory growth per unit time,
spread across blocks, reduction evidence and a candidate event.
An empty growth vector means that the product calculation was skipped.
The transfer equation follows [Haro and de la Llave (2006)](@cite:Haro2006a), Section 2.

```jldoctest
julia> using ContinuationManifolds

julia> TorusStabilityResult{Float64} isa DataType
true
```
"""
struct TorusStabilityResult{T<:AbstractFloat}
    transfer_eigenvalues::Vector{Complex{T}}
    transfer_eigenvectors::Matrix{Complex{T}}
    lyapunov_exponents::Vector{T}
    lyapunov_spreads::Vector{T}
    dominant_radii::Vector{T}
    reducible::Symbol
    reduction_defect::T
    reduced_matrix::Union{Nothing,Matrix{Complex{T}}}
    bifurcation_candidate::Symbol
    metadata::Dict{Symbol,Any}
end

"""
    detect_torus_bifurcation(result; tol=nothing)

Identify candidate unit crossings from a reduced normal matrix.
A radius near one without a frame yields only a neutral candidate.
A label requires subsequent branch and nondegeneracy checks.
The transfer equation follows [Haro and de la Llave (2006)](@cite:Haro2006a), Section 2.

```jldoctest
julia> using ContinuationManifolds

julia> detect_torus_bifurcation([1.0]) == :fold
true
```
"""
function detect_torus_bifurcation(λ::AbstractVector;tol=nothing)
    T = float(real(eltype(λ)))
    τ = isnothing(tol) ? 32sqrt(eps(T)) : T(_check_positive_real("tol",tol))
    any(x->abs(x-1)<=τ,λ) && return :fold
    any(x->abs(x+1)<=τ,λ) && return :doubling
    any(x->abs(abs(x)-1)<=τ,λ) ? :neimark_sacker : :none
end
function detect_torus_bifurcation(s::TorusStabilityResult{T};tol=nothing) where T
    if !isnothing(s.reduced_matrix)
        return detect_torus_bifurcation(_generic_eigen(s.reduced_matrix).values;tol)
    end
    detect_torus_bifurcation(s.dominant_radii;tol)==:none ? :none : :neutral
end

function _treturns(s::TorusCollocationSolution{T},P,steps) where T
    e = get(s.metadata,:extra_param,P.extra_param)
    spec = _torus_spec(P,T,e)
    bvp = OrbitBVPProblem(spec.rhs;state_dim=P.state_dim,jacobian=spec.jacobian,
        nonautonomous=spec.nonautonomous,fixed_period=s.period)
    A = [monodromy_matrix(bvp,v) for v in s.segments]
    X = hcat([v.values[:,1] for v in s.segments]...)
    G = X*transpose(_tdiff(T,P.n_angles))
    V = [P.autonomous ? hcat(G[:,j],spec.rhs(X[:,j],s.parameter)) :
        reshape(G[:,j],:,1) for j in axes(X,2)]
    A,V,s.period
end

function _treturns(s::FourierTorusSolution{T},P::MapTorusProblem,steps) where T
    s.kind==:map || throw(ArgumentError("Expected a map solution."))
    X = s.values
    n = size(X,2)
    W = s.metadata[:lift]
    Y = X-W*transpose(T.(0:n-1)./n)
    G = Y*transpose(_tdiff(T,n)) .+ W/_twopi(T)
    λ = zeros(T,length(s.unfolding))
    A = [_tfield_jac(P,X[:,i],s.parameter,λ) for i in 1:n]
    A,[reshape(G[:,i],:,1) for i in 1:n],one(T)
end

# Integrate the state derivative along the Fourier embedding. Time runs
# forward for a positive second frequency, as in the section convention.
function _treturns(s::FourierTorusSolution{T},P::FlowTorusProblem,steps) where T
    s.kind==:flow && s.frequencies[2]>0 || throw(ArgumentError("Expected a positive return frequency."))
    d,n,m = size(s.values)
    X = s.values[:,:,1]
    G = X*transpose(_tdiff(T,n))
    H = reshape(s.values,d*n,m)*_tdiff(T,m)[1,:]
    V = [hcat(G[:,j],reshape(H,d,n)[:,j]) for j in 1:n]
    period = _twopi(T)/s.frequencies[2]
    A = [Matrix{T}(I,d,d) for j in 1:n]
    h = period/_check_positive_int("flow_steps",steps)
    angles = _tangle(T,n)
    function derivative(t)
        Y = reshape(reshape(s.values,d*n,m)*vec(_tinterp(m,T[t*s.frequencies[2]])),d,n)
        Z = Y*transpose(_tinterp(n,angles .+ t*s.frequencies[1]))
        [_tfield_jac(P,Z[:,j],s.parameter,zeros(T,length(s.unfolding))) for j in 1:n]
    end
    J0 = derivative(zero(T))
    for l in 1:steps
        Jm = derivative((l-T(1)/2)*h)
        J1 = derivative(l*h)
        for j in 1:n
            k1 = J0[j]*A[j]
            k2 = Jm[j]*(A[j]+h/2*k1)
            k3 = Jm[j]*(A[j]+h/2*k2)
            k4 = J1[j]*(A[j]+h*k3)
            A[j] += h/6*(k1+2k2+2k3+k4)
        end
        J0 = J1
    end
    A,V,period
end

function _tnormal(A,G,r)
    n = length(A)
    d,k = size(G[1])
    d>k || throw(ArgumentError("The tangent space fills the entire state space."))
    T = eltype(A[1])
    Q = Matrix{T}[]
    for g in G
        f = _generic_qr_pivoted(g)
        f.rank==k || throw(ArgumentError("Torus tangent rank deficient."))
        B = f.Q[:,k+1:d]
        if !isempty(Q)
            S = _generic_svd(transpose(B)*last(Q))
            B = B*S.U*S.Vt
        end
        push!(Q,B)
    end
    F = fourier_shift_matrix(n,r)
    Qp = reshape(hcat(vec.(Q)...)*transpose(F),d,d-k,n)
    Gp = reshape(hcat(vec.(G)...)*transpose(F),d,k,n)
    normals = Matrix{T}[]
    defect = zero(T)
    for j in 1:n
        R = first(_generic_qr_thin(Gp[:,:,j]))
        B = Qp[:,:,j]-R*(transpose(R)*Qp[:,:,j])
        B = first(_metric_orthonormalize(B))
        defect = max(defect,norm(transpose(B)*A[j]*G[j]))
        push!(normals,transpose(B)*A[j]*Q[j])
    end
    normals,defect
end

"""
    torus_stability(sol,prob; compute_lyapunov=true, attempt_reduction=false,
        n_steps=2000, transient=200, flow_steps=128, tol=nothing, detect_rotation_model=true)

Remove the circle tangent and the autonomous flow tangent where
applicable. Compute the normal transfer spectrum and optionally growth
and reduction. For a direct flow, double `flow_steps` to check the
variational integration separately from angular resolution. The option
`detect_rotation_model` is passed to `reduce_torus_bundle`.
The transfer equation follows [Haro and de la Llave (2006)](@cite:Haro2006a), Section 2.

```jldoctest
julia> using ContinuationManifolds

julia> b = standard_map(n_angles=9);

julia> s = solve_map_torus(b.problem,b.guess,0.0;rotation=b.rotation);

julia> length(torus_stability(s,b.problem;compute_lyapunov=false).transfer_eigenvalues)==9
true
```
"""
function torus_stability(s::AbstractTorusSolution{T},P::AbstractTorusProblem;
        compute_lyapunov=true,attempt_reduction=false,n_steps=2000,transient=200,
        flow_steps=128,tol=nothing,detect_rotation_model::Bool=true) where T
    s.converged || throw(ArgumentError("Correct the torus before computing stability."))
    A,G,period = _treturns(s,P,flow_steps)
    r = s.rotation
    B,defect = _tnormal(A,G,r)
    spec = torus_transfer_spectrum(B,r)
    n,d = length(B),size(B[1],1)
    C = hcat(vec.(B)...)
    interp(θ) = reshape(C*vec(_tinterp(n,T[θ])),d,d)
    ly = compute_lyapunov ? torus_lyapunov_exponents(interp,r;n_steps,transient,period,T) :
        (exponents=T[],spreads=T[])
    red = attempt_reduction ? reduce_torus_bundle(B,r;tol,detect_rotation_model) :
        (reducible=:not_attempted,defect=T(NaN),reduced_matrix=nothing)
    radii = compute_lyapunov ? exp.(period.*ly.exponents) : spec.radii
    candidate = isnothing(red.reduced_matrix) ?
        (detect_torus_bifurcation(radii;tol)==:none ? :none : :neutral) :
        detect_torus_bifurcation(_generic_eigen(red.reduced_matrix).values;tol)
    TorusStabilityResult{T}(spec.eigenvalues,spec.eigenvectors,ly.exponents,ly.spreads,
        radii,red.reducible,red.defect,red.reduced_matrix,candidate,
        Dict{Symbol,Any}(:normal_samples=>B,:tangent_defect=>defect,:retained=>spec.retained,
            :reduction=>red,:period=>period,:mode_tails=>spec.mode_tails))
end

# Cache the common dense continuation and normal-analysis kernels independently
# of the user field. These signatures contain no problem data or sample orbits.
let T = Float64, V = Vector{Float64}, A = Vector{Matrix{Float64}}
    alg = typeof(PALC(newton_tol=eps(T),step_tol=eps(T)))
    for tangent in (Nothing,Tuple{V,T})
        precompile(_tpath_impl,(_TorusResidual,_TorusDerivative,V,T,V,alg,tangent,Symbol))
    end
    precompile(_tnormal,(A,A,T))
    precompile(_tmodes,(Matrix{T},))
    precompile(_tmodes,(Array{T,3},))
    precompile(_torus_phase,(TorusCollocationProblem,Vector{OrbitSegment{T}},T))
    precompile(torus_surface_grid,(TorusCollocationSolution{T},))
    precompile(torus_transfer_spectrum,(A,T))
    precompile(reduce_torus_bundle,(A,T))
    precompile(torus_spectral_diagnostics,(FourierTorusSolution{T},))
end
