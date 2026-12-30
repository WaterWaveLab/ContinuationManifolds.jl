# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export MultiIndexTable, index_of, EquilibriumManifoldChart,
       parameterize_equilibrium_manifold, verify_chart_contraction,
       FloquetNormalForm, floquet_normal_form, PeriodicManifoldChart,
       parameterize_periodic_manifold, evaluate_chart, chart_tangent,
       invariance_defect, ManifoldConnectionProblem, ManifoldConnection,
       solve_manifold_connection, lorenz_system, curved_graph_system,
       rotating_paraboloid_system, twisted_cycle_system, resonant_counterexample_system,
       cycle_heteroclinic_system, eq_to_cycle_system

"""
    MultiIndexTable(m, N)

List all nonnegative powers through total degree `N` in `m` variables.
The columns of `indices` use decreasing lexicographic order within
each degree. The list `partners[j]` stores every ordered Cauchy pair for
column `j` as used by [Reinhardt and Mireles James (2019)](@cite:Reinhardt2019).

```jldoctest
julia> using ContinuationManifolds

julia> size(MultiIndexTable(2,3).indices)
(2, 10)
```
"""
struct MultiIndexTable
    m::Int
    order::Int
    indices::Matrix{Int}
    degrees::Vector{Int}
    lookup::Dict{Tuple,Int}
    partners::Vector{Vector{Tuple{Int,Int}}}
    conjugates::Vector{Int}
end
function MultiIndexTable(m::Integer,N::Integer;rates=nothing)
    m = _check_positive_int("m",m)
    N = _check_positive_int("order",N;min_val=0)
    count = binomial(m+N,m)
    A = zeros(Int,m,count)
    a = zeros(Int,m)
    lookup = Dict{Tuple,Int}()
    function add(j,n)
        if j==m
            a[m]=n
            k=length(lookup)+1
            A[:,k]=a
            lookup[Tuple(a)]=k
        else
            for z in n:-1:0
                a[j]=z
                add(j+1,n-z)
            end
        end
    end
    for n in 0:N
        add(1,n)
    end
    partners = [Tuple{Int,Int}[] for _ in 1:count]
    for (i,α) in enumerate(eachcol(A))
        pairs = partners[i]
        sizehint!(pairs,prod(a->a+1,α))
        if m==1
            for j in 1:i
                push!(pairs,(j,i-j+1))
            end
        elseif m==2
            # In two variables a degree-n block starts at n(n+1)/2+1.
            # Avoid allocating millions of temporary tuples for a full tail.
            n = sum(α)
            for b in 0:α[2], r in 0:α[1]
                j = r+b
                push!(pairs,(j*(j+1)÷2+b+1,(n-j)*(n-j+1)÷2+α[2]-b+1))
            end
        else
            for β in Iterators.product((0:z for z in α)...)
                push!(pairs,(lookup[β],lookup[Tuple(α.-β)]))
            end
        end
    end
    conjugates = Int[]
    if !isnothing(rates) && !all(isreal,rates)
        perm = [isreal(z) ? i : argmin(abs.(rates.-conj(z))) for (i,z) in enumerate(rates)]
        all(i->perm[perm[i]]==i && (isreal(rates[i]) || perm[i]!=i),1:m) ||
            throw(ArgumentError("Select distinct conjugate pairs for the real slice."))
        conjugates = [lookup[Tuple(A[perm,j])] for j in 1:count]
    end
    MultiIndexTable(m,N,A,vec(sum(A;dims=1)),lookup,partners,conjugates)
end

"""
    index_of(table, α)

Find the one-based column of a Taylor power in the convention of
[van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016),
Section 2. An absent power raises a key error.

```jldoctest
julia> using ContinuationManifolds

julia> index_of(MultiIndexTable(2,2),(1,0))
2
```
"""
index_of(t::MultiIndexTable,α) = t.lookup[Tuple(α)]
Base.length(t::MultiIndexTable) = length(t.degrees)

struct _BranchDetected <: Exception end
struct _InexactDetected <: Exception end

# A scalar without a table represents a constant in any number of variables.
struct MultiJet{S<:Number} <: Number
    c::Vector{S}
    table::Union{Nothing,MultiIndexTable}
end
Base.convert(::Type{MultiJet{S}},x::MultiJet{S}) where S = x
function Base.convert(::Type{MultiJet{S}},x::MultiJet{R}) where {S,R}
    # Guard the actual coefficient pass as well as the symbolic degree pass.
    (R==Rational{BigInt} || S==Rational{BigInt}) && throw(_InexactDetected())
    MultiJet(S.(x.c),x.table)
end
function Base.convert(::Type{MultiJet{S}},x::Number) where S
    S==Rational{BigInt} && !(x isa Union{Integer,Rational}) && throw(_InexactDetected())
    MultiJet(S[x],nothing)
end
Base.promote_rule(::Type{MultiJet{S}},::Type{MultiJet{R}}) where {S,R} =
    MultiJet{promote_type(S,R)}
Base.promote_rule(::Type{MultiJet{S}},::Type{R}) where {S,R<:Union{Real,Complex}} =
    MultiJet{promote_type(S,R)}
Base.zero(::Type{MultiJet{S}}) where S = MultiJet(S[0],nothing)
Base.one(::Type{MultiJet{S}}) where S = MultiJet(S[1],nothing)
Base.iszero(x::MultiJet) = all(iszero,x.c)
Base.iszero(::MultiJet{Rational{BigInt}}) = throw(_BranchDetected())
Base.isfinite(x::MultiJet) = all(isfinite,x.c)
Base.:+(x::MultiJet) = x
Base.:-(x::MultiJet) = MultiJet(-x.c,x.table)
Base.:-(x::MultiJet,y::MultiJet) = x+(-y)
# Conjugating a physical value on a real slice also exchanges the
# corresponding parameter powers. Unpaired real variables stay fixed.
function Base.conj(x::MultiJet)
    t = x.table
    v = isnothing(t) || isempty(t.conjugates) ? x.c : x.c[t.conjugates]
    MultiJet(conj.(v),t)
end
function Base.real(x::MultiJet)
    !isnothing(x.table) && !isempty(x.table.conjugates) && return (x+conj(x))/2
    MultiJet(real.(x.c),x.table)
end
function Base.imag(x::MultiJet)
    !isnothing(x.table) && !isempty(x.table.conjugates) && return (x-conj(x))/(2im)
    MultiJet(imag.(x.c),x.table)
end
Base.abs2(x::MultiJet) = real(x*conj(x))
Base.abs(x::MultiJet) = sqrt(abs2(x))
_im_coeff(x::MultiJet,i) = i<=length(x.c) ? x.c[i] : zero(eltype(x.c))
_im_table(x,y) = isnothing(x.table) ? y.table : isnothing(y.table) || x.table===y.table ?
    x.table : throw(DimensionMismatch("Taylor tables differ."))
function Base.:+(x::MultiJet,y::MultiJet)
    t = _im_table(x,y)
    c = [_im_coeff(x,j)+_im_coeff(y,j) for j in 1:max(length(x.c),length(y.c))]
    MultiJet(c,t)
end
function Base.:*(x::MultiJet,y::MultiJet)
    t = _im_table(x,y)
    isnothing(x.table) && return MultiJet(x.c[1]*y.c,t)
    isnothing(y.table) && return MultiJet(y.c[1]*x.c,t)
    c = zeros(promote_type(eltype(x.c),eltype(y.c)),length(t))
    @inbounds for i in eachindex(c), (a,b) in t.partners[i]
        c[i] += x.c[a]*y.c[b]
    end
    MultiJet(c,t)
end
function Base.:/(x::MultiJet,y::MultiJet)
    t = _im_table(x,y)
    iszero(y.c[1]) && throw(DomainError(y.c[1],"Singular Taylor quotient."))
    isnothing(y.table) && return MultiJet(x.c/y.c[1],t)
    c = zeros(typeof(x.c[1]/y.c[1]),length(t))
    @inbounds for i in eachindex(c)
        v = _im_coeff(x,i)
        for (a,b) in t.partners[i]
            b==1 || (v -= c[a]*y.c[b])
        end
        c[i] = v/y.c[1]
    end
    MultiJet(c,t)
end
Base.inv(x::MultiJet) = one(x)/x
Base.:^(x::MultiJet,n::Integer) = n<0 ? Base.power_by_squaring(inv(x),-n) :
    Base.power_by_squaring(x,n)
Base.:^(x::MultiJet,n::Bool) = n ? x : one(x)

# Compose analytic scalar functions by Horner evaluation of their univariate
# jet at the zero-constant part of the multivariate argument.
function _im_compose(g,x::MultiJet)
    t = x.table
    if isnothing(t) || t.order==0
        return MultiJet([g(x.c[1])],t)
    end
    u = x-x.c[1]
    a = g(ContinuationJet(x.c[1],one(x.c[1]),t.order))
    y = jet_coeff(a,t.order)*one(x)
    for j in t.order-1:-1:0
        y = y*u+jet_coeff(a,j)
    end
    MultiJet(y.c,t)
end
for op in (:sqrt,:exp,:log,:sin,:cos,:tan,:sinh,:cosh,:tanh)
    @eval Base.$op(x::MultiJet) = _im_compose($op,x)
end
Base.sincos(x::MultiJet) = (sin(x),cos(x))
Base.:^(x::MultiJet,r::Real) = _im_compose(y->y^r,x)
Base.:^(x::MultiJet,r::Rational) = _im_compose(y->y^r,x)
Base.expm1(x::MultiJet) = exp(x)-1
Base.log1p(x::MultiJet) = log(1+x)

# A degree carries no sample value. In particular a coordinate at a zero
# equilibrium cannot be mistaken for the zero polynomial. The strict pass
# also checks scalar promotion before any polynomial cancellations occur.
struct _IMDegree{Strict} <: Number
    degree::Int
    _IMDegree{Strict}(degree::Int) where {Strict} = new{Strict}(degree)
end
Base.convert(::Type{D},x::D) where {D<:_IMDegree} = x
function Base.convert(::Type{_IMDegree{S}},x::Number) where S
    S && !(x isa Union{Integer,Rational}) && throw(_InexactDetected())
    _IMDegree{S}(0)
end
Base.promote_rule(::Type{D},::Type{R}) where {D<:_IMDegree,R<:Union{Real,Complex}} = D
Base.zero(::Type{D}) where {D<:_IMDegree} = D(0)
Base.one(::Type{D}) where {D<:_IMDegree} = D(0)
Base.:-(x::_IMDegree) = x
Base.:+(x::D,y::D) where {D<:_IMDegree} =
    D(min(x.degree,y.degree)<0 ? -1 : max(x.degree,y.degree))
Base.:-(x::D,y::D) where {D<:_IMDegree} = x+y
Base.:*(x::D,y::D) where {D<:_IMDegree} =
    D(min(x.degree,y.degree)<0 ? -1 : Base.checked_add(x.degree,y.degree))
Base.:/(x::D,y::D) where {D<:_IMDegree} = iszero(y.degree) ? x : D(-1)
Base.:^(x::D,n::Integer) where {D<:_IMDegree} =
    D(n<0 || x.degree<0 ? -1 : Base.checked_mul(x.degree,Int(n)))
Base.:^(x::_IMDegree,n::Bool) = n ? x : one(x)
Base.abs2(x::_IMDegree) = x*x
Base.conj(x::_IMDegree) = x
Base.real(x::_IMDegree) = x
Base.imag(x::_IMDegree) = x
Base.inv(x::_IMDegree) = one(x)/x
Base.iszero(::_IMDegree) = throw(_BranchDetected())
Base.isone(::_IMDegree) = throw(_BranchDetected())
Base.isfinite(::_IMDegree) = throw(_BranchDetected())
for op in (:(==), :isless, :<, :<=)
    @eval Base.$op(::_IMDegree,::_IMDegree) = throw(_BranchDetected())
    @eval Base.$op(::_IMDegree,::Real) = throw(_BranchDetected())
    @eval Base.$op(::Real,::_IMDegree) = throw(_BranchDetected())
end
function _im_degree(f,p,x;strict=false)
    D = _IMDegree{strict}
    try
        vals = f(fill(D(1),length(x)),p)
        degrees = [convert(D,v).degree for v in vals]
        minimum(degrees)<0 ? -1 : maximum(degrees)
    catch err
        # An unsupported scalar operation or branch leaves the tail open.
        err isa Union{_BranchDetected,_InexactDetected,MethodError} || rethrow()
        -1
    end
end
function _im_comp(f,p,C,t)
    out = similar(C)
    if t.m==1 && eltype(C) != Rational{BigInt}
        y = f([ContinuationJet(collect(row)) for row in eachrow(C)],p)
        for j in axes(C,2), i in axes(C,1)
            out[i,j] = jet_coeff(y[i],j-1)
        end
    else
        y = f([MultiJet(collect(row),t) for row in eachrow(C)],p)
        for j in axes(C,2), i in axes(C,1)
            z = y[i]
            v = z isa MultiJet ? _im_coeff(z,j) : j==1 ? z : zero(z)
            eltype(C)==Rational{BigInt} && !(v isa Union{Integer,Rational}) &&
                throw(_InexactDetected())
            out[i,j] = v
        end
    end
    out
end
function _im_powers(t,z)
    [prod(z[i]^a[i] for i in eachindex(z)) for a in eachcol(t.indices)]
end
function _im_dpowers(t,z)
    M = zeros(eltype(z),length(t),t.m)
    for (j,a) in enumerate(eachcol(t.indices)), i in eachindex(z)
        a[i]==0 && continue
        M[j,i] = a[i]*prod(z[k]^(a[k]-(i==k)) for k in eachindex(z))
    end
    M
end

# Work in real parameter coordinates, with two adjacent coordinates for
# each pair of conjugate eigenvectors. Explicit complex arguments are raw.
function _im_realmap(λ::Vector{Complex{T}},scales) where T
    m = length(λ)
    B = Matrix{Complex{T}}(I,m,m)
    for j in 1:m
        isreal(λ[j]) && continue
        k = argmin(abs.(λ.-conj(λ[j])))
        j!=k && abs(λ[k]-conj(λ[j])) <= sqrt(eps(T))*max(one(T),abs(λ[j])) ||
            throw(ArgumentError("Select the conjugate direction as well."))
        scales[j]==scales[k] || throw(ArgumentError("Conjugate scales must agree."))
        imag(λ[j])>0 || continue
        B[j,j]=B[k,j]=1
        B[j,k]=im
        B[k,k]=-im
    end
    B
end
function _im_scales(scales,m,::Type{T}) where T
    z = isnothing(scales) ? ones(T,m) : scales isa Real ? fill(T(scales),m) : T[scales...]
    length(z)==m && all(x -> isfinite(x) && x!=0,z) ||
        throw(ArgumentError("Give one finite nonzero scale per direction."))
    z
end
function _im_balance(C,tab,auto,goal)
    T = real(eltype(C))
    auto || return one(T)
    n = tab.order
    n<3 && return one(T)
    factor = one(T)
    for k in n-1:n
        tail = sum(abs,view(C,:,findall(==(k),tab.degrees)))
        tail>goal && (factor=min(factor,(goal/tail)^(one(T)/k)))
    end
    factor
end

"""
    EquilibriumManifoldChart{T}

Represent an equilibrium chart and its reduced polynomial vector field in
ordinary Taylor coefficients as in [Cabré, Fontich and de la Llave (2005)](@cite:Cabre2005),
Theorem 3.2. The fields `x0`, `side`, `order` and `scales` identify the chart.
The columns of `coefficients` and `internal_poly` follow `multi_indices`.
The `eigenvalues` and scaled `eigenvectors` determine the linear part.
A conjugate pair occupies two real parameter coordinates. Each entry of
`resonances` records the power `alpha`, direction `index`, reduced coefficient
`tau` and compatibility flag `compatible`. The fields `defect`, `is_real` and
`metadata` give the numerical error, coefficient reality and auxiliary data.

```jldoctest
julia> using ContinuationManifolds

julia> EquilibriumManifoldChart{Float64} <: AbstractManifoldChart{Float64}
true
```
"""
struct EquilibriumManifoldChart{T<:AbstractFloat} <: AbstractManifoldChart{T}
    x0::Vector{T}
    eigenvalues::Vector{Complex{T}}
    eigenvectors::Matrix{Complex{T}}
    side::Symbol
    order::Int
    multi_indices::MultiIndexTable
    coefficients::Matrix{Complex{T}}
    internal_poly::Matrix{Complex{T}}
    scales::Vector{T}
    resonances::Vector{NamedTuple}
    defect::T
    is_real::Bool
    metadata::Dict{Symbol,Any}
end

# Real repeated roots require care: a single Jordan chain needs one
# generalized column and a superdiagonal entry in the internal field.
function _im_eigenframe(A,B,tol)
    T = eltype(A)
    F = _generic_eigen(B'*A*B)
    order = sortperm(F.values;by=z->(abs(real(z)),-imag(z)))
    λ,V = F.values[order],B*F.vectors[:,order]
    m = length(λ)
    J = zeros(Complex{T},m,m)
    for j in 1:m
        v = view(V,:,j)
        _im_phase!(v)
        if abs(imag(λ[j]))<=tol
            λ[j]=real(λ[j])
            v .= real.(v)
        elseif imag(λ[j])<0
            k = argmin(abs.(λ.-conj(λ[j])))
            v .= conj.(V[:,k])
        end
        j==1 && continue
        if isreal(λ[j]) && abs(λ[j]-λ[j-1])<=tol &&
           abs(dot(V[:,j-1],v))>1-sqrt(eps(T))
            D = real(λ[j])*I-A
            Fd = _generic_svd(D)
            v .= -(Fd.Vt'*(map(x->x>tol ? inv(x) : zero(T),Fd.S).*(Fd.U'*V[:,j-1])))
            norm(D*v+V[:,j-1]) <= 100tol || throw(ArgumentError("Unresolved Jordan chain."))
            J[j-1,j]=1
        end
    end
    norm(A*V-V*(Diagonal(λ)+J))<=100tol*max(one(T),norm(V)) ||
        throw(ArgumentError("The spectral frame is unresolved."))
    λ,V,J
end

# Return the contribution of DW h with the diagonal part of h removed.
function _im_extra(C,h,t,α)
    z = zeros(eltype(C),size(C,1))
    for j in 1:t.m, k in 2:size(h,2)
        iszero(h[j,k]) && continue
        β = α-t.indices[:,k]
        β[j]+=1
        minimum(β)>=0 && β[j]>0 || continue
        l = index_of(t,β)
        z .+= (β[j]*h[j,k]).*view(C,:,l)
    end
    z
end

"""
    parameterize_equilibrium_manifold(f, x0, p; order=8, side=:unstable,
        jacobian=nothing, scales=nothing, resonance_tol=nothing,
        auto_rescale=true, target_tail=nothing)

Solve the coefficient equations of [van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016),
Section 2, with the shift `νI−A` implied by (19)–(20), correcting the sign
printed in (17) and (29). Supply a field admitting Taylor arithmetic.
Internal resonances are bordered using the left eigenvectors. Turn off
automatic rescaling to prescribe the exact parameter units.
The keyword `scales` sets a common nonzero eigenvector factor or one per
direction, equal on conjugate pairs. The absolute threshold `resonance_tol`
controls the divisor test. The positive `target_tail` bounds the sums of
coefficient magnitudes at the last two degrees after automatic shrinking
from order three onwards. Its default is the square root of machine epsilon.

```jldoctest
julia> using ContinuationManifolds

julia> s = curved_graph_system();

julia> w = parameterize_equilibrium_manifold(s.f,s.x0,s.p;order=4,auto_rescale=false);

julia> evaluate_chart(w,0.25)[2] ≈ 15/256
true
```
"""
function parameterize_equilibrium_manifold(f,x0,p;order=8,side=:unstable,
        jacobian=nothing,scales=nothing,resonance_tol=nothing,auto_rescale=true,target_tail=nothing)
    F,J = _im_bind(f,p,jacobian)
    x = float.(collect(x0))
    T = eltype(x)
    A,B = _im_equilibrium(F,x,nothing,J,side,zero(T))
    _im_equilibrium_chart(F,x,A,B,side,order,_im_scales(scales,size(B,2),T),
                          resonance_tol,auto_rescale,target_tail)
end
function _im_equilibrium_chart(f,x::Vector{T},A,B,side,order,scale,resonance_tol,
                               auto_rescale,target_tail) where T
    p = nothing
    tol = isnothing(resonance_tol) ? _im_tol(T)*max(one(T),norm(A)) :
          T(_check_positive_real("resonance_tol",resonance_tol))
    λ,V,J = _im_eigenframe(A,B,tol)
    d,m = size(V)
    t = MultiIndexTable(m,_check_positive_int("order",order);rates=λ)
    J = Diagonal(inv.(scale))*J*Diagonal(scale)
    V = V*Diagonal(scale)
    C = zeros(Complex{T},d,length(t))
    C[:,1] = x
    C[:,2:m+1] = V
    h = zeros(Complex{T},m,length(t))
    h[:,2:m+1] = J
    res = NamedTuple[]
    for n in 2:order
        nn = binomial(m+n,n)
        bn = _im_comp(f,p,C[:,1:nn],MultiIndexTable(m,n;rates=λ))
        for k in findall(==(n),t.degrees)
            α = t.indices[:,k]
            ν = sum(α.*λ)
            L = ν*I-A
            b = bn[:,k]-_im_extra(C,h,t,α)
            idx = findall(z->abs(ν-z)<=tol,λ)
            if isempty(idx)
                C[:,k] = L\b
            else
                # The dual columns are normalized only by the gauge equations.
                F = _generic_eigen(Matrix(L'))
                nulls = findall(z->abs(z)<=10tol,F.values)
                length(nulls)==length(idx) || throw(ArgumentError("Defective resonant block."))
                W = F.vectors[:,nulls]
                sol = [L V[:,idx]; W' zeros(Complex{T},length(idx),length(idx))] \
                      vcat(b,zeros(Complex{T},length(idx)))
                C[:,k] = sol[1:d]
                h[idx,k] = sol[d+1:end]
                for j in idx
                    push!(res,(;alpha=α,index=j,tau=h[j,k],compatible=abs(h[j,k])<=tol))
                end
            end
        end
    end
    h[:,2:m+1] += Diagonal(λ)
    goal = isnothing(target_tail) ? sqrt(eps(T)) : T(_check_positive_real("target_tail",target_tail))
    factor = _im_balance(C,t,auto_rescale,goal)
    scale .*= factor
    for k in eachindex(t.degrees)
        C[:,k] .*= factor^t.degrees[k]
        h[:,k] .*= factor^(t.degrees[k]-1)
    end
    for (i,r) in pairs(res)
        res[i] = merge(r,(tau=h[r.index,index_of(t,r.alpha)],))
    end
    meta = Dict{Symbol,Any}(:realmap=>_im_realmap(λ,scale),:jacobian=>A,:field=>f.field,:parameters=>f.parameters)
    chart(err) = EquilibriumManifoldChart(x,λ,C[:,2:m+1],side,order,t,C,h,scale,res,err,
                                           all(isreal,C),meta)
    y = chart(zero(T))
    chart(_im_eqdefect(y,f,p,ones(T,m)).total)
end

"""
    lorenz_system(; sigma=10, rho=28, beta=8//3, T=Float64)

Return the field, Jacobian and equilibria of [Lorenz (1963)](@cite:Lorenz1963),
equations (25)–(27). The nonzero equilibria exist for `rho > 1`.

```jldoctest
julia> using ContinuationManifolds

julia> s = lorenz_system(); s.f(s.x0,s.p) == zeros(3)
true
```
"""
function lorenz_system(;sigma=10,rho=28,beta=8//3,T=Float64)
    p = (sigma=T(sigma),rho=T(rho),beta=T(beta))
    f(u,p) = [p.sigma*(u[2]-u[1]),p.rho*u[1]-u[2]-u[1]*u[3],u[1]*u[2]-p.beta*u[3]]
    jacobian(u,p) = [-p.sigma p.sigma 0; p.rho-u[3] -one(T) -u[1]; u[2] u[1] -p.beta]
    r = p.rho-1
    v = r>0 ? sqrt(p.beta*r) : zero(T)
    (;f,p,jacobian,x0=zeros(T,3),plus=r>0 ? T[v,v,r] : nothing,
      minus=r>0 ? T[-v,-v,r] : nothing)
end

"""
    curved_graph_system(; T=Float64)

Return an analytic graph test for the radii argument in
[van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016),
Section 4. The exact unstable graph is `y=x²/(1+x²)`. Its fourth-order
truncation has real uniform error `1/4352` on the interval of radius `1/4`.

```jldoctest
julia> using ContinuationManifolds

julia> curved_graph_system().graph(1//4)
1//17
```
"""
function curved_graph_system(;T=Float64)
    f(u,p) = [u[1],2u[2]*(1-u[2])+3*(u[1]^2-(1+u[1]^2)*u[2])]
    jacobian(u,p) = [one(T) zero(T); 6u[1]*(1-u[2]) -1-4u[2]-3u[1]^2]
    graph(x) = x^2/(1+x^2)
    (;f,p=nothing,x0=zeros(T,2),jacobian,graph,exact=graph)
end

"""
    rotating_paraboloid_system(; b=10, T=Float64)

Return a rotating saddle-focus for the level sets in
[Krauskopf and Osinga (2007)](@cite:Krauskopf2007), Section 4.3.2.
The unstable surface has height `r²`. Integrating the meridian speed
`√(1+4r²)` gives the exact geodesic radius.

```jldoctest
julia> using ContinuationManifolds

julia> rotating_paraboloid_system().geodesic_radius(0.0)
0.0
```
"""
function rotating_paraboloid_system(;b=10,T=Float64)
    f(u,b) = [u[1]-b*u[2],u[2]+b*u[1],-u[3]+3*(u[1]^2+u[2]^2)]
    jacobian(u,b) = [one(T) -b 0; b one(T) 0; 6u[1] 6u[2] -one(T)]
    geodesic_radius(r) = r*sqrt(1+4r^2)/2+asinh(2r)/4
    (;f,p=T(b),x0=zeros(T,3),jacobian,geodesic_radius,height=r->r^2)
end

# The benchmark cycles have an exact first harmonic in physical time.
function _im_circle(::Type{T},ω,z) where T
    P = _im_twopi(T)/ω
    hbm = HBMSolution(1,T[0,0,z],reshape(T[1,0,0],3,1),reshape(T[0,1,0],3,1),ω,zero(T);
                      converged=true)
    disc = CollocationDiscretization(48,6;T)
    vals = hcat([hbm_evaluate(hbm,P*t) for t in _im_grid(disc)]...)
    po = PeriodicOrbit(OrbitSegment(disc.mesh,vals,P,zero(T);converged=true))
    (;hbm,po,period=P)
end

"""
    twisted_cycle_system(; a=0.25, b=0.25, orientable=false, T=Float64)

Return a periodic orbit with exactly known normal transport to test the
cover of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
Remark 2.3. In radial and vertical coordinates the eigenframe rotates by a
half-turn in one period. The orientable control has a constant eigenframe.

```jldoctest
julia> using ContinuationManifolds

julia> twisted_cycle_system().multipliers[1] < 0
true
```
"""
function twisted_cycle_system(;a=1//4,b=1//4,orientable=false,T=Float64)
    p = (T(_check_positive_real("a",a)),T(_check_positive_real("b",b)),orientable)
    function f(u,p)
        x,y,z = u
        a,b,plain = p
        r = sqrt(x^2+y^2)
        c,s,w = plain ? (one(r),zero(r),zero(T)) : (x/r,y/r,one(T)/2)
        m,k = (b-a)/2,(a+b)/2
        v = ((m-k*c)*(r-1)-(k*s+w)*z)/r
        [x*v-y,y*v+x,(w-k*s)*(r-1)+(m+k*c)*z]
    end
    q = _im_circle(T,one(T),zero(T))
    μ = (orientable ? 1 : -1).*exp.(q.period.*T[-a,b])
    (;f,p,q...,multipliers=μ,jacobian=(u,p)->_im_jac(f,u,p,nothing))
end

"""
    resonant_counterexample_system(; T=Float64)

Test the singular equation of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
preprint Lemma 2.10. The radial coordinate `s=r−1/r` decays at rate one
and height at rate two. The resonant forcing vanishes and the inverse
`r=(s+√(s²+4))/2` gives an analytic chart.

```jldoctest
julia> using ContinuationManifolds

julia> resonant_counterexample_system().radius(0.0)
1.0
```
"""
function resonant_counterexample_system(;T=Float64)
    function f(u,p)
        x,y,z = u
        a = (1-x^2-y^2)/(1+x^2+y^2)
        [a*x-y,x+a*y,-2z]
    end
    radius(s) = (s+sqrt(s*s+4))/2
    (;f,p=nothing,_im_circle(T,one(T),zero(T))...,radius,
      jacobian=(u,p)->_im_jac(f,u,p,nothing))
end

"""
    cycle_heteroclinic_system(; T=Float64)

Return two cycles testing the matching equation of
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), (35).
The height follows the logistic equation. The section gap in height speed
times log radius is `I sin φ`, where `I` integrates the squared speed
against `cos(t/2)`. The two transverse connections have middle phases zero
and π. The returned profile uses time measured from height one half.
At other phases the outgoing trace for `t ⩽ 0` and the incoming trace
for `t > 0` generally have distinct one-sided limits at zero.

```jldoctest
julia> using ContinuationManifolds

julia> cycle_heteroclinic_system().flight ≈ 2log(3)
true
```
"""
function cycle_heteroclinic_system(;T=Float64)
    function f(u,p)
        x,y,z = u
        r = sqrt(x*x+y*y)
        v = (2z-1)*log(r)+z*(1-z)*y/r
        [v*x-y/2,v*y+x/2,z*(1-z)]
    end
    a,b = _im_circle(T,one(T)/2,zero(T)),_im_circle(T,one(T)/2,one(T))
    # Integrate the decaying half-line from the nearest asymptotic cycle.
    function profile(time,φ=zero(T))
        t = T(time)
        s = t<=0 ? 1 : -1
        θ = T(φ)+t/2
        σ = exp(-abs(t))
        z = (t<=0 ? σ : one(T))/(1+σ)
        # Cancel σ² against the common factor σ in g before quadrature.
        # The remaining integrand decays as exp(-2v) on unit panels.
        nodes,w = gauss_legendre(T,max(12,cld(precision(T),5)))
        integral = zero(T)
        for k in 0:ceil(Int,-log(eps(T))/2)
            for j in eachindex(w)
                v = k+nodes[j]
                y = exp(-v)
                integral += w[j]*(y/(1+σ*y)^2)^2*sin(θ-s*v/2)
            end
        end
        r = exp(s*σ*(1+σ)^2*integral)
        T[r*cos(θ),r*sin(θ),z]
    end
    (;f,p=nothing,po_out=a.po,po_in=b.po,hbm_out=a.hbm,hbm_in=b.hbm,
      period=a.period,flight=2log(T(3)),profile,
      gap_amplitude=5T(π)/(48sinh(T(π)/2)),jacobian=(u,p)->_im_jac(f,u,p,nothing))
end

"""
    eq_to_cycle_system(; T=Float64)

Return an equilibrium and a unit cycle for the shell matching construction
of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), (35).
The section gap is proportional to `cos(2φ)`. Its four simple zeros select
four transverse connections at the stated shell flight.

```jldoctest
julia> using ContinuationManifolds

julia> length(eq_to_cycle_system().phases)
4
```
"""
function eq_to_cycle_system(;T=Float64)
    function f(u,p)
        x,y,z = u
        a = x^2+y^2
        [(1-a)*x-y/4,(1-a)*y+x/4,(2a-1)*z+(x^2-y^2)*(1-a)]
    end
    (;f,p=nothing,x0=zeros(T,3),_im_circle(T,one(T)/4,zero(T))...,
      phases=T[(2j+1)*T(π)/4 for j in 0:3],flight=2log(T(3)),
      jacobian=(u,p)->_im_jac(f,u,p,nothing))
end

function _im_eqres(C,h,t,f,p,deg,rates=nothing)
    q = deg<0 ? t.order+4 : max(1,deg)*t.order
    hdeg = maximum((t.degrees[k] for k in 1:length(t) if !iszero(view(h,:,k)));init=1)
    full = MultiIndexTable(t.m,max(q,t.order+hdeg-1);rates)
    W = zeros(eltype(C),size(C,1),length(full))
    W[:,1:length(t)] = C
    E = -_im_comp(f,p,W,full)
    for i in 1:t.m, j in 2:length(t)
        β = t.indices[:,j]
        β[i]>0 || continue
        β[i]-=1
        for k in 2:length(t)
            iszero(h[i,k]) && continue
            l = index_of(full,β+t.indices[:,k])
            E[:,l] .+= (t.indices[i,j]*h[i,k]).*view(C,:,j)
        end
    end
    E,full
end

function _im_defect_parts(E,t,n,K,ρ,η,complete)
    T = real(eltype(E))
    vals = zeros(_acc_type(T),5)
    w = _im_powers(t,ρ)
    for k in axes(E,2), j in eachindex(w)
        mode = _im_freq(k,size(E,2))
        m = t.degrees[j]
        cat = m>n ? 4 : abs(mode)>K ? 5 : m==0 ? 1 : m==1 ? 2 : 3
        vals[cat] += sum(abs,view(E,:,k,j))*w[j]*exp(η*abs(mode))
    end
    (;orbit=T(vals[1]),frame=T(vals[2]),interior=T(vals[3]),
      omitted_taylor=T(vals[4]),omitted_fourier=T(vals[5]),total=T(sum(vals)),complete)
end
function _im_eqdefect(c,f,p,ρ)
    deg = _im_degree(f,p,c.x0)
    E,t = _im_eqres(c.coefficients,c.internal_poly,c.multi_indices,f,p,deg,c.eigenvalues)
    _im_defect_parts(reshape(E,size(E,1),1,:),t,c.order,0,ρ,zero(eltype(ρ)),deg>=0)
end

_im_freq(i,n) = i-1<=n÷2 ? i-1 : i-1-n
_im_slot(k,n) = mod(k,n)+1

function _im_radii(r,m,::Type{T}) where T
    R = _im_scales(r,m,T)
    all(>(0),R) || throw(ArgumentError("Radii must be positive."))
    R
end

# In a diagonal real polynomial problem recompute the entire residual over
# rational numbers. Only independent linear coordinates with identically
# zero residual can be held fixed in the correction.
function _im_exact_graph(c,f,p,A,degree,ρ)
    t = c.multi_indices
    S = Rational{BigInt}
    C = S.(real.(c.coefficients))
    h = S.(real.(c.internal_poly))
    E,b = _im_eqres(C,h,t,f,p,degree)
    d = length(c.x0)
    v = MultiIndexTable(d,degree)
    X = zeros(S,d,length(v))
    X[:,1] = S.(c.x0)
    X[:,2:d+1] = Matrix{S}(I,d,d)
    field = _im_comp(f,p,X,v)
    all(iszero,field[:,1]) && field[:,2:d+1]==S.(A) ||
        throw(ArgumentError("The field does not agree with the base linearization."))
    active = [i for i in 1:d if !iszero(field[i,d+2:end]) || !iszero(E[i,:])]
    isempty(active) && (active=collect(1:d))
    λ = S.(real.(c.eigenvalues))
    a = S[A[j,j] for j in active]
    gap = minimum(abs,λ)
    weights = _im_powers(b,S.(ρ))
    Y = zero(S)
    iszero(E[:,1:t.m+1]) || throw(ArgumentError("The constant or linear defect is nonzero."))
    for j in t.m+2:length(b)
        ν = sum(λ.*b.indices[:,j])
        for (l,i) in enumerate(active)
            ν==a[l] && throw(ArgumentError("Singular homological operator."))
            Y += abs(E[i,j]/(ν-a[l]))*weights[j]
        end
    end
    # Beyond this degree the real gap exceeds the minimum already seen.
    stop = 2+ceil(Int,2maximum(abs,a)/gap)
    tbl = MultiIndexTable(t.m,stop)
    sep = minimum(abs(sum(λ.*α)-v) for α in eachcol(tbl.indices) if sum(α)>=2 for v in a)
    sep>0 || throw(ArgumentError("Singular homological operator."))
    Y,inv(sep),active
end

"""
    verify_chart_contraction(chart, f, p; radius, df_bound, jacobian=nothing,
                             domain=1, r=nothing)

Check the ball inequality of [van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016),
Section 4. Use `radius` for the correction ball and `domain` for parameter
radii, or pass `radius` for the domain and `r` for the ball. Supply a number
or function of the ball radius bounding the nonlinear derivative in the
weighted coefficient norm on the active coordinates. Exact rational arithmetic
requires a real diagonal polynomial field with integer or rational coefficients,
exact scalar operations and no state-dependent branching. A detected branch or
floating-point coefficient prevents verification. The caller must ensure the
callback represents the same polynomial for all scalar types and supply a valid
derivative bound. Other cases give estimates only. Nonlinear internal dynamics
are excluded.

```jldoctest
julia> using ContinuationManifolds

julia> s=curved_graph_system(); w=parameterize_equilibrium_manifold(s.f,s.x0,s.p;order=4,auto_rescale=false);

julia> b=verify_chart_contraction(w,s.f,s.p;radius=1//3000,domain=1//4,df_bound=10907//24000);

julia> (b.verified,b.Y==73//294912)
(true, true)
```
"""
function verify_chart_contraction(c::EquilibriumManifoldChart{T},f,p;
        radius,df_bound,jacobian=nothing,domain=1,r=nothing) where T
    ball = _check_positive_real("correction radius",isnothing(r) ? radius : r)
    dom = isnothing(r) ? domain : radius
    t = c.multi_indices
    ρ = _im_radii(dom,t.m,T)
    h = copy(c.internal_poly)
    h[:,2:t.m+1] -= Diagonal(c.eigenvalues)
    iszero(h) || throw(ArgumentError("The inverse bound assumes diagonal reduced dynamics."))
    A = isnothing(jacobian) ? c.metadata[:jacobian] : _im_jac(f,c.x0,p,jacobian)
    deg = _im_degree(f,p,c.x0)
    bound = _check_nonneg_real("df_bound",df_bound isa Real ? df_bound : df_bound(ball))
    ρexact = dom isa Real ? fill(dom,t.m) : collect(dom)
    exact = deg>0 && c.is_real && A==Diagonal([A[i,i] for i in axes(A,1)]) &&
        _im_degree(f,p,c.x0;strict=true)==deg
    if exact
        try
            Y,C,active = _im_exact_graph(c,f,p,A,deg,ρexact)
            q = C*Rational{BigInt}(bound)
            margin = Y+Rational{BigInt}(ball)*(q-1)
            return (;Y,C,q,margin,radius=ball,domain=dom,active,exact,
                    contractive=margin<0,verified=margin<0)
        catch err
            err isa Union{_InexactDetected,_BranchDetected} || rethrow()
        end
    end
    E,full = _im_eqres(c.coefficients,c.internal_poly,t,f,p,deg,c.eigenvalues)
    gap = minimum(abs,real.(c.eigenvalues))
    K = max(full.order,ceil(Int,2opnorm(A,1)/gap))
    tab = MultiIndexTable(t.m,K)
    C = inv((K+1)*gap-opnorm(A,1))
    Y = zero(T)
    active = collect(axes(A,1))
    w = _im_powers(full,ρ)
    for j in t.m+2:length(tab)
        L = sum(tab.indices[:,j].*c.eigenvalues)*I-A
        C = max(C,opnorm(inv(L),1))
        j<=length(full) && (Y+=norm(L\E[:,j],1)*w[j])
    end
    q = C*T(bound)
    margin = Y+T(ball)*(q-1)
    (;Y,C,q,margin,radius=ball,domain=dom,active,exact=false,
      contractive=margin<0,verified=false)
end

"""
    FloquetNormalForm{T}

Store the reduction of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
equations (2) and (19). The period refers to a single turn. The angular
frequency covers `cover` turns. Modes are in transform order, starting at
zero. The transition at time `t` is `Q(omega*t) exp(tR)`.

```jldoctest
julia> using ContinuationManifolds

julia> :seam_signs in fieldnames(FloquetNormalForm{Float64})
true
```
"""
struct FloquetNormalForm{T<:AbstractFloat}
    period::T
    cover::Int
    omega::T
    n_modes::Int
    orbit_modes::Matrix{Complex{T}}
    Q_modes::Array{Complex{T},3}
    Qinv_modes::Array{Complex{T},3}
    R::Matrix{Complex{T}}
    exponents::Vector{Complex{T}}
    multipliers::Vector{Complex{T}}
    V::Matrix{Complex{T}}
    Vinv::Matrix{Complex{T}}
    seam_signs::Vector{Int}
    frame_residual::T
    seam_residual::T
    inverse_residual::T
    transitions::Array{Complex{T},3}
end

# Fourier transforms act along the last axis, independently on each row.
function _im_transform(A,inverse=false)
    X = reshape(A,:,size(A,ndims(A)))
    Y = similar(X)
    for i in axes(X,1)
        Y[i,:] = inverse ? _generic_ifft(view(X,i,:)) : _generic_fft(view(X,i,:))
    end
    reshape(Y,size(A))
end
function _im_eval(A::AbstractMatrix{Complex{T}},θ,deriv=0) where T
    n = size(A,2)
    z = zeros(Complex{T},size(A,1))
    for i in 1:n
        k = _im_freq(i,n)
        z .+= (cis(T(k)*θ)*(im*k)^deriv).*view(A,:,i)
    end
    z
end
function _im_pad(A,n)
    m = size(A,ndims(A))
    n==m && return A
    out = zeros(eltype(A),size(A)[1:end-1]...,n)
    for k in -min(n,m)÷2:min(n,m)÷2
        selectdim(out,ndims(A),_im_slot(k,n)) .= selectdim(A,ndims(A),_im_slot(k,m))
    end
    out
end
_im_sample(A,n) = _im_transform(_im_pad(A,n),true)

function _im_po_data(po::PeriodicOrbit{T},disc) where T
    seg = po.segment
    at(t) = evaluate_orbit(seg,mod(t,seg.period)/seg.period)
    isnothing(disc) && return seg,at
    vals = hcat([at(τ*seg.period) for τ in _im_grid(disc)]...)
    _im_guess(disc,vals,zero(T),T[];period=seg.period),at
end
function _im_po_data(sol::HBMSolution{T},disc) where T
    d = isnothing(disc) ? CollocationDiscretization(max(32,4sol.harmonics),5;T) : disc
    at(t) = hbm_evaluate(sol,t)
    vals = hcat([at(τ*sol.period) for τ in _im_grid(d)]...)
    _im_guess(d,vals,zero(T),T[];period=sol.period),at
end

# Solve ωv' + λv = Av in Fourier coordinates. This periodic correction
# avoids amplifying roundoff by exp((λmax−λmin)P) in a small multiplier.
function _im_frame_column(Ahat,ω,λ,orient,q,count)
    T = typeof(ω)
    d,_,n = size(Ahat)
    K = n÷2
    modes = [k for k in -K:K if q==1 || (iseven(k) ? 1 : -1)==orient]
    N = d*length(modes)
    L = zeros(Complex{T},N,N)
    rows(i) = (i-1)*d+1:i*d
    for (i,k) in enumerate(modes), (j,l) in enumerate(modes)
        L[rows(i),rows(j)] = -view(Ahat,:,:,_im_slot(k-l,n))
        if i==j
            for r in rows(i)
                L[r,r] += λ+im*k*ω
            end
        end
    end
    # A largest column of the shifted inverse approximates the right kernel.
    invL = _im_frame_inverse(L+sqrt(eps(T))*I)
    count>1 && return _im_frame_block(L,invL,λ,modes,d,n,count)
    v = invL[:,argmax(norm.(eachcol(invL)))]
    j = argmax(abs.(v))
    v /= v[j]
    for _ in 1:5
        r = L*v
        norm(r,Inf)<=_im_tol(T)*max(one(T),norm(L,Inf)) && break
        D = copy(L)
        D[:,j] = v
        fact = lu(D;check=false)
        issuccess(fact) || throw(ArgumentError("Unresolved Floquet direction. Check for a defective multiplier."))
        z = fact\r
        λ -= z[j]
        L -= z[j]*I
        z[j] = zero(T)
        v -= z
    end
    C = zeros(Complex{T},d,n)
    for (i,k) in enumerate(modes)
        C[:,_im_slot(k,n)] = v[rows(i)]
    end
    w = vec(sum(C;dims=2))
    i = argmax(abs.(w))
    norm(w)>sqrt(eps(T)) || throw(ArgumentError("Degenerate Floquet column."))
    C .*= conj(w[i])/(abs(w[i])*norm(w))
    reshape(_im_transform(C,true),d,1,n),λ
end

# Use all independent directions of a repeated, semisimple rate. Evaluate
# the shifted inverse at phase zero and use its adjoint to seed the block.
# This pairs opposite frequencies for a real rate. Orthogonalize at phase
# zero, applying the same change of basis to the full periodic functions.
function _im_frame_block(L,R,λ,modes,d,n,count)
    T = real(eltype(L))
    phase(X) = dropdims(sum(reshape(X,d,length(modes),:);dims=2);dims=2)
    X = R*phase(R)'
    err = ArgumentError("Defective or unresolved Floquet block. Refine the orbit and increase n_modes.")
    for iter in 1:4
        P = phase(X)
        scale = maximum(norm,eachcol(P))
        for j in 1:count
            k = argmax(norm.(eachcol(P[:,j:end])))+j-1
            v = norm(P[:,k])
            v > sqrt(eps(T))*scale || throw(err)
            if k!=j
                X[:,[j,k]] = X[:,[k,j]]
                P[:,[j,k]] = P[:,[k,j]]
            end
            X[:,j] ./= v
            P[:,j] ./= v
            for i in j+1:size(P,2)
                a = dot(P[:,j],P[:,i])
                X[:,i] .-= a.*view(X,:,j)
                P[:,i] .-= a.*view(P,:,j)
            end
        end
        iter==4 || (X = R*X[:,1:count])
    end
    V = X[:,1:count]
    B = L*V
    shift = dot(V,B)/sum(abs2,V)
    norm(B-shift*V,Inf)<=10*_im_tol(T)*max(one(T),norm(L,Inf))*norm(V) || throw(err)
    C = zeros(eltype(L),d,count,n)
    for (i,k) in enumerate(modes)
        C[:,:,_im_slot(k,n)] = V[(i-1)*d+1:i*d,:]
    end
    _im_transform(C,true),λ-shift
end
function _im_frame_inverse(X)
    D = lu(X;check=false)
    issuccess(D) || throw(ArgumentError("Singular Floquet frame. Check multiplicities and increase n_modes."))
    inv(D)
end

"""
    floquet_normal_form(f, po, p; jacobian=nothing, n_modes=33,
                        double_cover=:auto, discretization=nothing)

Compute one-turn multipliers of a periodic orbit or harmonic solution and
correct its periodic variational frame in an odd number of Fourier modes.
The sign in `ωQ′ = A Q − Q R` follows [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
equation (19). A negative real multiplier requires two turns. The residuals
measure the frame equation, one-turn transport and inverse on the phase grid.
Use a regular autonomous orbit with a simple tangent multiplier.

```jldoctest
julia> using ContinuationManifolds

julia> s = twisted_cycle_system();

julia> floquet_normal_form(s.f,s.hbm,s.p;n_modes=13).cover
2
```
"""
function floquet_normal_form(f,po::Union{PeriodicOrbit{T},HBMSolution{T}},p;
        jacobian=nothing,n_modes=33,double_cover=:auto,discretization=nothing) where T
    n = _check_positive_int("n_modes",n_modes;min_val=5)
    isodd(n) || throw(ArgumentError("Use an odd mode count to pair frequencies."))
    double_cover in (:auto,true,false) || throw(ArgumentError("Choose :auto, true or false."))
    seg,at = _im_po_data(po,discretization)
    F,J = _im_bind(f,p,jacobian)
    _im_floquet(F,seg,_IMCallback(at),J,n,double_cover)
end
function _im_floquet(f,seg::OrbitSegment{T},at,jacobian,n,double_cover) where T
    p = nothing
    P = seg.period
    d = size(seg.values,1)
    jac(x) = _im_jac(f,x,p,jacobian)
    B = PeriodicOrbitProblem(_IMCallback((u,a)->f(u,p));state_dim=d,
        jacobian=_IMCallback((u,a)->jac(u)),free_period=false,fixed_period=P)
    μ = floquet_multipliers(B,seg;method=:periodic_qr)
    all(z->isfinite(z) && !iszero(z),μ) || throw(ArgumentError("Unresolved multiplier."))
    neutral = argmin(abs.(μ.-one(T)))
    abs(μ[neutral]-1)<max(T(1)/100,100sqrt(eps(T))) ||
        throw(ArgumentError("The tangent multiplier is unresolved. Refine the orbit."))
    signs = [abs(imag(z))<=_im_tol(T)*abs(z) && real(z)<0 ? -1 : 1 for z in μ]
    q = double_cover===true || (-1 in signs) ? 2 : 1
    q==2 && double_cover===false && throw(ArgumentError("A negative line needs two turns."))
    ω = _im_twopi(T)/(q*P)
    γ = hcat([at(P*T(mod(q*j,n))/n) for j in 0:n-1]...)
    A = cat([jac(collect(x)) for x in eachcol(γ)]...;dims=3)
    Ahat = _im_transform(complex.(A))
    F = zeros(Complex{T},d,d,n)
    λ = similar(μ)
    guesses = [signs[j]<0 ? complex(log(abs(z))/P) : log(z)/P for (j,z) in pairs(μ)]
    done = falses(d)
    for j in 1:d
        done[j] && continue
        if j==neutral
            v = norm(f(γ[:,1],p))
            v>eps(T) || throw(ArgumentError("The periodic orbit is stationary."))
            for i in 1:n
                F[:,j,i] = f(γ[:,i],p)/v
            end
            λ[j]=0
            μ[j]=1
        else
            z = guesses[j]
            group = [k for k in j:d if k!=neutral && !done[k] && signs[k]==signs[j] &&
                     abs(guesses[k]-z)<=8sqrt(eps(T))*max(one(T),abs(z))]
            frame,rate = _im_frame_column(Ahat,ω,z,signs[j],q,length(group))
            if abs(imag(z))<_im_tol(T)
                rate=complex(real(rate))
                frame .= real.(frame)
            end
            abs(real(rate)) > _im_tol(T) || throw(ArgumentError("Nonhyperbolic cycle."))
            abs(z-rate) < ω/2 || throw(ArgumentError("Unresolved logarithm branch."))
            λ[group] .= rate
            μ[group] .= signs[j]*exp(rate*P)
            F[:,group,:] = frame
            done[group] .= true
        end
    end
    V = F[:,:,1]
    Vi = _im_frame_inverse(V)
    R = V*Diagonal(λ)*Vi
    Q,Qi,Φ = similar(F),similar(F),similar(F)
    for j in 1:n
        Q[:,:,j] = F[:,:,j]*Vi
        Qi[:,:,j] = _im_frame_inverse(Q[:,:,j])
        Φ[:,:,j] = F[:,:,j]*Diagonal(exp.(λ*(q*P*(j-1)/n)))*Vi
    end
    Qhat,Ihat = _im_transform(Q),_im_transform(Qi)
    deriv = copy(Qhat)
    shifted = copy(Qhat)
    for j in 1:n
        k = _im_freq(j,n)
        deriv[:,:,j] .*= im*k*ω
        shifted[:,:,j] .*= q==2 && isodd(k) ? -one(T) : one(T)
    end
    D,Q1 = _im_transform(deriv,true),_im_transform(shifted,true)
    err = seam = inverse = zero(T)
    for i in 1:n
        W = Q[:,:,i]
        err = max(err,norm(D[:,:,i]-A[:,:,i]*W+W*R,Inf))
        seam = max(seam,norm(Q1[:,:,i]*V-F[:,:,i]*Diagonal(signs),Inf))
        inverse = max(inverse,norm(W*Qi[:,:,i]-I,Inf))
    end
    FloquetNormalForm(P,q,ω,n,_im_transform(complex.(γ)),Qhat,Ihat,R,
                      λ,μ,V,Vi,signs,err,seam,inverse,Φ)
end
_im_selected(nf,side) = sort(findall(x->_im_sign(side)*real(x)>0,nf.exponents);
                             by=i->(abs(real(nf.exponents[i])),-imag(nf.exponents[i])))

"""
    PeriodicManifoldChart{T}

Store the modes and ordinary Taylor coefficients in the order state,
frequency and multi-index. The one-turn transition is encoded in
`parity_signs`, using the cover of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
Remark 2.16. Phase is always in radians on that cover.

```jldoctest
julia> using ContinuationManifolds

julia> PeriodicManifoldChart{Float64} <: AbstractManifoldChart{Float64}
true
```
"""
struct PeriodicManifoldChart{T<:AbstractFloat} <: AbstractManifoldChart{T}
    normal_form::FloquetNormalForm{T}
    side::Symbol
    selected_indices::Vector{Int}
    selected_exponents::Vector{Complex{T}}
    order::Int
    n_modes::Int
    multi_indices::MultiIndexTable
    coefficients::Array{Complex{T},3}
    scales::Vector{T}
    parity_signs::Vector{Int}
    parity_leakage::T
    resonances::Vector{NamedTuple}
    defect::T
    metadata::Dict{Symbol,Any}
end

# Symmetrize on the real slice, including negative Fourier modes.
function _im_symmetry!(C,λ,t,cols)
    conjidx = [isreal(z) ? i : argmin(abs.(λ.-conj(z))) for (i,z) in enumerate(λ)]
    n = size(C,2)
    for j in cols
        l = index_of(t,t.indices[conjidx,j])
        j>l && continue
        for i in 1:n
            k = _im_slot(1-i,n)
            i>k && j==l && continue
            a = (C[:,i,j]+conj.(C[:,k,l]))/2
            C[:,i,j]=a
            C[:,k,l]=conj.(a)
        end
    end
end

function _im_periodic_defect(c,f,p,ρ,η,n_test)
    nf = c.normal_form
    T = typeof(nf.period)
    t = c.multi_indices
    degree = _im_degree(f,p,real.(_im_eval(nf.orbit_modes,zero(T))))
    n = c.n_modes
    K = n÷2
    # For a polynomial, keep the entire support, including mixed tails.
    N = degree<0 ? t.order+3 : max(1,degree)*t.order
    full = MultiIndexTable(t.m,N;rates=c.selected_exponents)
    M = max(2K*(degree<0 ? 3 : max(1,degree))+1,n_test+iseven(n_test))
    d = size(c.coefficients,1)
    E = zeros(Complex{T},d,M,length(full))
    for j in 1:length(t)
        E[:,:,j] = _im_sample(c.coefficients[:,:,j],M)
    end
    for l in 1:M
        E[:,l,:] = -_im_comp(f,p,E[:,l,:],full)
    end
    E = permutedims(_im_transform(permutedims(E,(1,3,2))),(1,3,2))
    for j in 1:length(t)
        ν = sum(t.indices[:,j].*c.selected_exponents)
        for k in -K:K
            E[:,_im_slot(k,M),j] .+= (ν+im*k*nf.omega).*view(c.coefficients,:,_im_slot(k,n),j)
        end
    end
    _im_defect_parts(E,full,c.order,K,ρ,η,degree>=0)
end

"""
    parameterize_periodic_manifold(f, nf, p; order=10, side=:unstable,
        selected=nothing, scales=nothing, resonance_tol=nothing,
        auto_rescale=true, target_tail=nothing)

Solve the transformed homological equations of
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), (19)–(22),
against all ambient exponents. The selected indices refer to the full frame.
A compatible singular equation uses the zero kernel coefficient. Incompatible
forcing raises an error. Polynomial products use padded transforms. For a
nonpolynomial field check convergence by repeating with more modes and orders.
The keyword `scales` sets a common nonzero factor or one per selected line,
equal on conjugate pairs. The threshold `resonance_tol` controls the shifted
divisor and compatibility tests. The positive `target_tail` controls automatic
shrinking of the last two degrees from order three onwards. Its default
is the square root of machine epsilon.

```jldoctest
julia> using ContinuationManifolds

julia> s=twisted_cycle_system(); nf=floquet_normal_form(s.f,s.hbm,s.p;n_modes=13);

julia> parameterize_periodic_manifold(s.f,nf,s.p;order=2).parity_signs
1-element Vector{Int64}:
 -1
```
"""
function parameterize_periodic_manifold(f,nf::FloquetNormalForm{T},p;order=10,
        side=:unstable,selected=nothing,scales=nothing,resonance_tol=nothing,
        auto_rescale=true,target_tail=nothing) where T
    candidates = _im_selected(nf,side)
    ind = isnothing(selected) ? candidates : selected isa Integer ? [Int(selected)] : Int[selected...]
    !isempty(ind) && all(in(candidates),ind) && allunique(ind) ||
        throw(ArgumentError("Select distinct transverse directions on the requested side."))
    _im_periodic_chart(_IMField(f,p,nothing),nf,ind,side,order,_im_scales(scales,length(ind),T),
                       resonance_tol,auto_rescale,target_tail)
end
function _im_periodic_chart(f,nf::FloquetNormalForm{T},ind,side,order,scale,resonance_tol,
                            auto_rescale,target_tail) where T
    p = nothing
    λ = nf.exponents[ind]
    signs = nf.seam_signs[ind]
    m = length(ind)
    n = nf.n_modes
    K = n÷2
    d = size(nf.V,1)
    tab = MultiIndexTable(m,_check_positive_int("order",order);rates=λ)
    realmap = _im_realmap(λ,scale)
    tol = isnothing(resonance_tol) ? max(_im_tol(T)*max(one(T),norm(nf.R)),4nf.frame_residual) :
        T(_check_positive_real("resonance_tol",resonance_tol))
    degree = _im_degree(f,p,real.(_im_eval(nf.orbit_modes,zero(T))))
    M = 2K*(max(2,degree)+2)+1
    Q = _im_sample(nf.Q_modes,M)
    Qi = _im_sample(nf.Qinv_modes,M)
    for i in 1:M
        Q[:,:,i] = Q[:,:,i]*nf.V
        Qi[:,:,i] = nf.Vinv*Qi[:,:,i]
    end
    C = zeros(Complex{T},d,n,length(tab))
    C[:,:,1] = nf.orbit_modes
    for (j,l) in enumerate(ind), k in 1:n
        C[:,k,j+1] = scale[j]*(nf.Q_modes[:,:,k]*nf.V[:,l])
    end
    X = zeros(Complex{T},d,M,length(tab))
    res = NamedTuple[]
    leakage = zero(T)
    for r in 0:order
        cols = findall(==(r),tab.degrees)
        if r>=2
            t = MultiIndexTable(m,r;rates=λ)
            Y = zeros(Complex{T},d,M,length(cols))
            for i in 1:M
                forcing = _im_comp(f,p,X[:,i,1:length(t)],t)
                Y[:,i,:] = Qi[:,:,i]*forcing[:,cols]
            end
            for (l,j) in enumerate(cols)
                α = tab.indices[:,j]
                ν = sum(α.*λ)
                Z = _im_transform(Y[:,:,l])
                sign = prod(signs.^α)
                for a in 1:d
                    # Detect a possible resonance outside the resolved frequencies.
                    k0 = round(Int,imag(nf.exponents[a]-ν)/nf.omega)
                    allowed = nf.cover==1 || (iseven(k0) ? 1 : -1)==sign*nf.seam_signs[a]
                    if allowed && abs(ν+im*k0*nf.omega-nf.exponents[a])<=tol && abs(k0)>M÷2
                        throw(ArgumentError("Increase the mode count to test a resonance."))
                    end
                    for i in 1:M
                        k = _im_freq(i,M)
                        gap = im*k*nf.omega+ν-nf.exponents[a]
                        if abs(gap)>tol
                            Z[a,i] /= gap
                        elseif nf.cover==2 && (iseven(k) ? 1 : -1)!=sign*nf.seam_signs[a]
                            Z[a,i]=0
                        else
                            b = Z[a,i]
                            abs(b)<=tol*max(one(T),norm(Y[:,:,l],Inf)) ||
                                throw(ArgumentError("Incompatible resonance at mode $k, index $α, column $a."))
                            push!(res,(;alpha=α,mode=k,index=a,forcing=b,compatible=true))
                            Z[a,i]=0
                        end
                    end
                end
                Z = _im_transform(Z,true)
                for i in 1:M
                    Z[:,i] = Q[:,:,i]*Z[:,i]
                end
                C[:,:,j] = _im_pad(_im_transform(Z),n)
            end
        end
        _im_symmetry!(C,λ,tab,cols)
        for j in cols
            if nf.cover==2
                sign = prod(signs.^tab.indices[:,j])
                for i in 1:n
                    (iseven(_im_freq(i,n)) ? 1 : -1)==sign && continue
                    leakage = max(leakage,norm(C[:,i,j]))
                    C[:,i,j] .= 0
                end
            end
            X[:,:,j] = _im_sample(C[:,:,j],M)
        end
    end
    goal = isnothing(target_tail) ? sqrt(eps(T)) : T(_check_positive_real("target_tail",target_tail))
    factor = _im_balance(reshape(C,:,length(tab)),tab,auto_rescale,goal)
    scale .*= factor
    for j in eachindex(tab.degrees)
        C[:,:,j] .*= factor^tab.degrees[j]
    end
    meta = Dict{Symbol,Any}(:realmap=>realmap,:field=>f.field,:parameters=>f.parameters)
    chart(err) = PeriodicManifoldChart(nf,side,ind,λ,order,n,tab,C,scale,signs,leakage,res,err,meta)
    c = chart(zero(T))
    chart(_im_periodic_defect(c,f,p,ones(T,m),zero(T),n).total)
end

function _im_parameters(c::AbstractManifoldChart{T},σ) where T
    x = σ isa Number ? [σ] : collect(σ)
    length(x)==c.multi_indices.m || throw(DimensionMismatch("Wrong number of coordinates."))
    realinput = eltype(x)<:Real
    z = realinput ? c.metadata[:realmap]*T.(x) : Complex{T}.(x)
    z,realinput
end
function _im_slice(c::PeriodicManifoldChart{T},θ,r=0) where T
    d,n,l = size(c.coefficients)
    H = reshape(permutedims(c.coefficients,(1,3,2)),d*l,n)
    reshape(_im_eval(H,T(θ),r),d,l)
end

"""
    evaluate_chart(chart, σ)
    evaluate_chart(chart, θ, σ)

Evaluate a Taylor chart or a Fourier–Taylor chart at phase `θ` in radians.
Real coordinates use the conjugate slice of
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), Remark 2.15.
Complex coordinates address the raw eigenvector basis directly.

```jldoctest
julia> using ContinuationManifolds

julia> s=curved_graph_system(); c=parameterize_equilibrium_manifold(s.f,s.x0,s.p);

julia> evaluate_chart(c,0)
2-element Vector{Float64}:
 0.0
 0.0
```
"""
function evaluate_chart(c::EquilibriumManifoldChart,σ)
    z,r = _im_parameters(c,σ)
    y = c.coefficients*_im_powers(c.multi_indices,z)
    r ? real.(y) : y
end
function evaluate_chart(c::PeriodicManifoldChart,θ,σ)
    z,r = _im_parameters(c,σ)
    y = _im_slice(c,θ)*_im_powers(c.multi_indices,z)
    r ? real.(y) : y
end

"""
    chart_tangent(chart, σ)
    chart_tangent(chart, θ, σ)

Return the differential of the parameterization defined by
[Cabré, Fontich and de la Llave (2005)](@cite:Cabre2005), equation (3.3).
A periodic chart places the angular derivative before the fiber columns.

```jldoctest
julia> using ContinuationManifolds

julia> s=curved_graph_system(); c=parameterize_equilibrium_manifold(s.f,s.x0,s.p);

julia> size(chart_tangent(c,0))
(2, 1)
```
"""
function chart_tangent(c::EquilibriumManifoldChart,σ)
    z,r = _im_parameters(c,σ)
    D = c.coefficients*_im_dpowers(c.multi_indices,z)
    r ? real.(D*c.metadata[:realmap]) : D
end
function chart_tangent(c::PeriodicManifoldChart,θ,σ)
    z,r = _im_parameters(c,σ)
    y = _im_slice(c,θ,1)*_im_powers(c.multi_indices,z)
    D = _im_slice(c,θ)*_im_dpowers(c.multi_indices,z)
    r ? real.(hcat(y,D*c.metadata[:realmap])) : hcat(y,D)
end

function _im_conjugacy(c::AbstractManifoldChart{T},f,p,ρ,n) where T
    tab = c.multi_indices
    periodic = c isa PeriodicManifoldChart
    rate = periodic ? c.selected_exponents : c.eigenvalues
    dt = -_im_sign(c.side)/(T(32)*max(one(T),maximum(abs,rate)))
    err = zero(T)
    for j in 1:n
        θ = _im_twopi(T)*(j-1)/n
        σ = T[ρ[i]*cos(i*θ)/2 for i in 1:tab.m]
        z = c.metadata[:realmap]*σ
        if periodic
            y = evaluate_chart(c,θ,σ)
            goal = real.(evaluate_chart(c,θ+c.normal_form.omega*dt,exp.(dt*rate).*z))
        else
            y = evaluate_chart(c,σ)
            h = (w,p)->c.internal_poly*_im_powers(tab,w)
            goal = real.(evaluate_chart(c,_im_flow(h,z,nothing,dt,8)))
        end
        err = max(err,norm(_im_flow(f,y,p,dt,8)-goal,Inf))
    end
    err
end

"""
    invariance_defect(chart, f, p; radius=1, eta=0, n_test=65)

Measure the weighted coefficient residual of
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), equation
(28), using angular strip half-width `eta`. Terms beyond both cutoffs count
once in the Taylor tail. The flag `complete` indicates full polynomial support.
Analytic nonpolynomial tails need an additional remainder bound. The independent
short-flow comparison `flow_error` includes time integration error.

```jldoctest
julia> using ContinuationManifolds

julia> s=curved_graph_system(); c=parameterize_equilibrium_manifold(s.f,s.x0,s.p;order=4,auto_rescale=false);

julia> invariance_defect(c,s.f,s.p;radius=0.25).total ≈ 7/4^6+2/4^8
true
```
"""
function invariance_defect(c::AbstractManifoldChart{T},f,p;radius=1,eta=0,n_test=65) where T
    ρ = _im_radii(radius,c.multi_indices.m,T)
    η = T(_check_nonneg_real("eta",eta))
    n = _check_positive_int("n_test",n_test)
    a = c isa EquilibriumManifoldChart ? _im_eqdefect(c,f,p,ρ) :
        _im_periodic_defect(c,f,p,ρ,η,n)
    err = _im_conjugacy(c,f,p,ρ,n)
    (;a...,defect=a.total,flow_error=err,conjugacy_error=err)
end

"""
    ManifoldConnectionProblem(f, outgoing, incoming, p; shell_out, shell_in)

Specify chart boundaries as in [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
equation (35). A signed scalar fixes the coordinate on a line. In higher
dimensions it is the sphere radius. Alternatively provide a map from
the angular coordinates to the fiber vector. Use a phase in radians as
the first free coordinate of each periodic boundary.

```jldoctest
julia> using ContinuationManifolds

julia> :shell_out in fieldnames(ManifoldConnectionProblem)
true
```
"""
struct ManifoldConnectionProblem{F,U,S,P,A,B}
    f::F
    outgoing::U
    incoming::S
    p::P
    shell_out::A
    shell_in::B
end
function ManifoldConnectionProblem(f,outgoing,incoming,p;shell_out,shell_in)
    outgoing.side==:unstable && incoming.side==:stable ||
        throw(ArgumentError("Use outgoing unstable and incoming stable charts."))
    ManifoldConnectionProblem(f,outgoing,incoming,p,shell_out,shell_in)
end

"""
    ManifoldConnection{T}

Store a physical-time segment coupled to two local shells, as in
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), (35)–(36).
The mismatch includes both endpoints. The minimum singular value measures
the linearized matching map in the supplied state and shell units.
A dimension deficit gives zero by convention and leaves the gap in `metadata`.

```jldoctest
julia> using ContinuationManifolds

julia> :flight_time in fieldnames(ManifoldConnection{Float64})
true
```
"""
struct ManifoldConnection{T<:AbstractFloat}
    segment::OrbitSegment{T}
    xi::Vector{T}
    zeta::Vector{T}
    phase_out::Union{Nothing,T}
    phase_in::Union{Nothing,T}
    flight_time::T
    mismatch::T
    min_singular_value::T
    converged::Bool
    metadata::Dict{Symbol,Any}
end

function _im_shell(c,r,x)
    periodic = c isa PeriodicManifoldChart
    m = c.multi_indices.m
    length(x)==m-1+periodic || throw(DimensionMismatch("Wrong number of shell angles."))
    a = x[1+periodic:end]
    if r isa Real
        _check_positive_real("shell radius",abs(r))
        w = eltype(x)(r)
        σ = similar(x,m)
        for i in eachindex(a)
            σ[i] = w*cos(a[i])
            w *= sin(a[i])
        end
        σ[m]=w
    else
        σ = r(a)
    end
    periodic ? evaluate_chart(c,x[1],σ) : evaluate_chart(c,σ)
end

function _im_shell_diff(g,x::Vector{T},d) where T
    D = zeros(T,d,length(x))
    for j in eachindex(x)
        h = cbrt(eps(T))*max(one(T),abs(x[j]))
        l,r = copy(x),copy(x)
        l[j]-=h
        r[j]+=h
        D[:,j] = (g(r)-g(l))/(r[j]-l[j])
    end
    D
end
_im_coords(x,T) = isnothing(x) ? T[] : x isa Real ? T[x] : T[x...]

"""
    solve_manifold_connection(f, outgoing, incoming, p; shell_out, shell_in,
        flight_guess, xi_guess, zeta_guess, profile_guess=nothing,
        jacobian=nothing, discretization=nothing, tol=nothing, maxiter=25)
    solve_manifold_connection(problem::ManifoldConnectionProblem; flight_guess,
        xi_guess, zeta_guess, profile_guess=nothing, jacobian=nothing,
        discretization=nothing, tol=nothing, maxiter=25)

Solve the chart boundary problem of [Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a),
equation (36), with positive flight time. Shell angles count one less
than the fiber dimension, plus a phase at each cycle. Give an empty vector
for a one-dimensional equilibrium side. Provide a profile matrix, segment
or function of normalized time to select a nonlocal excursion.
An underdetermined family needs additional slices. For a dimension deficit
the solver retains a matching gap and tests it after correction.
In that case the minimum singular value is zero by convention. Inspect the
endpoint mismatch and `converged` to judge the solve.

```jldoctest
julia> using ContinuationManifolds

julia> f=(u,p)->[u[1]*(1-u[1])];

julia> U=parameterize_equilibrium_manifold(f,[0.0],nothing;order=12,auto_rescale=false);

julia> S=parameterize_equilibrium_manifold(f,[1.0],nothing;side=:stable,order=12,auto_rescale=false);

julia> c=solve_manifold_connection(f,U,S,nothing;shell_out=1/8,shell_in=-1/8,flight_guess=4,xi_guess=[],zeta_guess=[]);

julia> c.converged && c.flight_time ≈ 2log(8)
true
```
"""
function solve_manifold_connection(f,outgoing::AbstractManifoldChart,incoming::AbstractManifoldChart,p;
                                    shell_out,shell_in,kwargs...)
    problem = ManifoldConnectionProblem(f,outgoing,incoming,p;shell_out,shell_in)
    solve_manifold_connection(problem;kwargs...)
end
function solve_manifold_connection(problem::ManifoldConnectionProblem;flight_guess,
        xi_guess,zeta_guess,profile_guess=nothing,jacobian=nothing,discretization=nothing,
        tol=nothing,maxiter=25)
    (;f,p,outgoing,incoming,shell_out,shell_in) = problem
    T = eltype(outgoing.scales)
    eltype(incoming.scales)==T || throw(ArgumentError("Use equal chart precisions."))
    H = T(_check_positive_real("flight_guess",flight_guess))
    ξ,ζ = _im_coords(xi_guess,T),_im_coords(zeta_guess,T)
    U(x) = _im_shell(outgoing,shell_out,x)
    S(x) = _im_shell(incoming,shell_in,x)
    a,b = U(ξ),S(ζ)
    d = length(a)
    d==length(b) || throw(DimensionMismatch("The chart dimensions differ."))
    k,l = length(ξ),length(ζ)
    gap = d-k-l-1
    gap>=0 || throw(ArgumentError("Free coordinates exceed the matching dimension. Add a slice."))
    disc = isnothing(discretization) ? CollocationDiscretization(16,4;T) : discretization
    ts = _im_grid(disc)
    Y = if isnothing(profile_guess)
        _im_profile(f,a,p,H,disc)
    elseif profile_guess isa AbstractMatrix
        Matrix{T}(profile_guess)
    elseif profile_guess isa OrbitSegment
        hcat([evaluate_orbit(profile_guess,t) for t in ts]...)
    else
        hcat([profile_guess(t) for t in ts]...)
    end
    # A numerical gap direction complements the terminal matching columns.
    function rhs(x,t,args...)
        f(x,p)
    end
    jac(x,t,args...) = _im_jac(f,x,p,jacobian)
    guess = _im_guess(disc,Y,zero(T),vcat(ξ,ζ,zeros(T,gap));period=H)
    if gap>0
        ivp = _im_bvp(d,rhs,(x,y,h,t,q)->x-a,0;jac,free=true)
        bare = _im_guess(disc,Y,zero(T),T[];period=H)
        D = monodromy_matrix(ivp,bare)*_im_shell_diff(U,ξ,d)
        L = hcat(D,f(b,p),-_im_shell_diff(S,ζ,d))
        G = _generic_nullspace(Matrix(L');k_expected=gap)
    else
        G = zeros(T,d,0)
    end
    function bc(x,y,h,t,q...)
        v = isempty(q) ? T[] : q[1]
        vcat(x-U(v[1:k]),y-S(v[k+1:k+l])-G*v[k+l+1:end])
    end
    prob = _im_bvp(d,rhs,bc,d-1;jac,free=true)
    seg = solve_orbit(prob,guess,zero(T);disc,tol,maxiter)
    x,y = seg.values[:,1],seg.values[:,end]
    ξ,ζ = seg.aux_params[1:k],seg.aux_params[k+1:k+l]
    mismatch = max(norm(x-U(ξ),Inf),norm(y-S(ζ),Inf))
    transition = monodromy_matrix(prob,seg)
    J = hcat(transition*_im_shell_diff(U,ξ,d),f(y,p),-_im_shell_diff(S,ζ,d))
    σ = gap==0 ? minimum(_generic_svd(J).S) : zero(T)
    limit = isnothing(tol) ? _im_tol(T)*max(one(T),norm(seg.values,Inf)) : T(tol)
    meta = Dict{Symbol,Any}(:matching_jacobian=>J,:gap=>seg.aux_params[k+l+1:end],
                            :shell_out=>shell_out,:shell_in=>shell_in)
    ManifoldConnection(seg,ξ,ζ,outgoing isa PeriodicManifoldChart ? ξ[1] : nothing,
        incoming isa PeriodicManifoldChart ? ζ[1] : nothing,seg.period,mismatch,σ,
        seg.converged && mismatch<=limit && seg.period>limit,meta)
end

# The frame and homological systems have the same signatures for different
# physical fields. Cache the most common scalar type in the package image.
let T = Float64
    precompile(_im_exact_graph,(EquilibriumManifoldChart{T},typeof(curved_graph_system().f),
                                 Nothing,Matrix{T},Int,Vector{Rational{Int}}))
    precompile(_im_eqdefect,(EquilibriumManifoldChart{T},typeof(curved_graph_system().f),
                              Nothing,Vector{T}))
    precompile(_im_floquet,(_IMField,OrbitSegment{T},_IMCallback,Nothing,Int,Symbol))
    precompile(_im_equilibrium_chart,(_IMField,Vector{T},Matrix{T},Matrix{T},Symbol,
                                     Int,Vector{T},Nothing,Bool,Nothing))
    precompile(_im_periodic_chart,(_IMField,FloquetNormalForm{T},Vector{Int},Symbol,
                                  Int,Vector{T},Nothing,Bool,Nothing))
end

