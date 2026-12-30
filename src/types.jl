# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Core abstract types, validation helpers, generic-precision small-matrix
# linear algebra (Householder QR with pivoting, Jacobi SVD, Procrustes frame
# alignment, principal angles, complex Hessenberg QR eigensolver, and FFT /
# generic DFT transforms), and the shared ManifoldMesh container.

# ---------------------------------------------------------------------------
# Input validation and precision helpers
# ---------------------------------------------------------------------------

function _check_positive_int(name::AbstractString, n::Integer; min_val::Integer = 1)
    n isa Bool && throw(ArgumentError(lazy"Got $name = $n (Bool). Give an integer ⩾ $min_val."))
    n >= min_val || throw(ArgumentError(lazy"Got $name = $n. Give an integer ⩾ $min_val."))
    return Int(n)
end

function _check_positive_real(name::AbstractString, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite positive real number."))
    isfinite(x) && x > 0 ||
        throw(ArgumentError(lazy"Got $name = $x. Give a finite positive real number."))
    return x
end

function _check_nonneg_real(name::AbstractString, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite nonnegative real number."))
    isfinite(x) && x >= 0 ||
        throw(ArgumentError(lazy"Got $name = $x. Give a finite nonnegative real number."))
    return x
end

function _check_finite_real(name::AbstractString, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite real number."))
    isfinite(x) || throw(ArgumentError(lazy"Got $name = $x. Give a finite real number."))
    return x
end

@inline _scalar_float_type(::Type{T}) where {T<:AbstractFloat} = T
@inline _scalar_float_type(::Type{Complex{T}}) where {T<:AbstractFloat} = T
@inline _scalar_float_type(::Type{T}) where {T<:Real} = float(T)
@inline _scalar_float_type(::Type{Complex{T}}) where {T<:Real} = float(T)
@inline _acc_type(::Type{T}) where {T<:AbstractFloat} = accumulator_precision(T)
@inline _acc_type(::Type{Complex{T}}) where {T<:AbstractFloat} = accumulator_precision(T)
@inline _acc_type(::Type{T}) where {T<:Real} = accumulator_precision(float(T))

# ---------------------------------------------------------------------------
# Generic-precision linear algebra (Float32, Float64, Double64, BigFloat)
# ---------------------------------------------------------------------------

function _metric_weights_vector(metric::EuclideanMetric, n::Integer, ::Type{T}) where {T<:AbstractFloat}
    w = fill(T(metric.state_weight), n)
    n >= 1 && (w[end] = T(metric.param_weight))
    return w
end

function _metric_weights_vector(metric::WeightedMetric, n::Integer, ::Type{T}) where {T<:AbstractFloat}
    length(metric.state_weights) + 1 == n ||
        throw(DimensionMismatch(lazy"WeightedMetric has $(length(metric.state_weights)) state weights plus 1 parameter weight, expected total dimension $n."))
    w = Vector{T}(undef, n)
    @inbounds for i in 1:(n - 1)
        w[i] = T(metric.state_weights[i])
    end
    w[n] = T(metric.param_weight)
    return w
end

function _weighted_dot(u::AbstractVector{T}, v::AbstractVector{T},
                       w::Union{Nothing,AbstractVector{T}}) where {T<:AbstractFloat}
    A = _acc_type(T)
    acc = zero(A)
    if isnothing(w)
        @inbounds for i in eachindex(u, v)
            acc += A(u[i]) * A(v[i])
        end
    else
        @inbounds for i in eachindex(u, v, w)
            acc += A(w[i]) * A(u[i]) * A(v[i])
        end
    end
    return T(acc)
end

function _weighted_norm(u::AbstractVector{T},
                        w::Union{Nothing,AbstractVector{T}}) where {T<:AbstractFloat}
    s = _weighted_dot(u, u, w)
    return sqrt(max(zero(T), s))
end

# Column-pivoted Householder QR for arbitrary AbstractFloat matrices.
function _generic_qr_pivoted(A::AbstractMatrix{T}; rtol::Union{Nothing,Real} = nothing) where {T<:AbstractFloat}
    m, n = size(A)
    kmax = min(m, n)
    R = Matrix{T}(A)
    Q = Matrix{T}(I, m, m)
    perm = collect(1:n)
    col_norms = [norm(view(R, :, j)) for j in 1:n]
    max_norm = isempty(col_norms) ? zero(T) : maximum(col_norms)
    tol = isnothing(rtol) ? max(T(max(m, n)) * eps(T), eps(T)^(T(7) / T(8))) * max_norm : T(rtol) * max_norm
    r = 0
    for k in 1:kmax
        best_j = k
        best_val = zero(T)
        for j in k:n
            vnorm = norm(view(R, k:m, j))
            if vnorm > best_val
                best_val = vnorm
                best_j = j
            end
        end
        if best_j != k
            for i in 1:m
                R[i, k], R[i, best_j] = R[i, best_j], R[i, k]
            end
            perm[k], perm[best_j] = perm[best_j], perm[k]
        end
        x = view(R, k:m, k)
        nx = norm(x)
        if nx <= tol
            break
        end
        r = k
        α = x[1] >= zero(T) ? -nx : nx
        v = collect(x)
        v[1] -= α
        nv = norm(v)
        if nv > zero(T)
            v ./= nv
            for j in k:n
                τ = T(2) * dot(v, view(R, k:m, j))
                @inbounds for i in eachindex(v)
                    R[k - 1 + i, j] -= τ * v[i]
                end
            end
            for i in 1:m
                τ = T(2) * dot(view(Q, i, k:m), v)
                @inbounds for j in eachindex(v)
                    Q[i, k - 1 + j] -= τ * v[j]
                end
            end
        end
    end
    for i in 1:m, j in 1:min(i - 1, n)
        R[i, j] = zero(T)
    end
    return (; Q, R, perm, rank = r)
end

# Thin Householder QR for arbitrary real or complex AbstractFloat matrices.
function _generic_qr_thin(A::AbstractMatrix{S}) where {S<:Union{AbstractFloat,Complex{<:AbstractFloat}}}
    m, n = size(A)
    T = real(S)
    m >= n || throw(DimensionMismatch(lazy"Thin QR requires rows ($m) ⩾ columns ($n)."))
    R = Matrix{S}(A)
    Q = Matrix{S}(I, m, m)
    for k in 1:n
        x = view(R, k:m, k)
        nx = norm(x)
        nx == zero(T) && continue
        phase = x[1] == zero(S) ? one(S) : x[1] / abs(x[1])
        α = -phase * nx
        v = collect(x)
        v[1] -= α
        nv = norm(v)
        nv == zero(T) && continue
        v ./= nv
        for j in k:n
            τ = T(2) * dot(v, view(R, k:m, j))
            @inbounds for i in eachindex(v)
                R[k - 1 + i, j] -= τ * v[i]
            end
        end
        for i in 1:m
            acc = zero(S)
            @inbounds for j in eachindex(v)
                acc += Q[i, k - 1 + j] * v[j]
            end
            τ = T(2) * acc
            @inbounds for j in eachindex(v)
                Q[i, k - 1 + j] -= τ * conj(v[j])
            end
        end
    end
    Qt = Q[:, 1:n]
    Rt = R[1:n, 1:n]
    for i in 1:n, j in 1:(i - 1)
        Rt[i, j] = zero(S)
    end
    return (Qt, Rt)
end

# Generic-precision SVD (LAPACK for Float32/Float64, one-sided Jacobi for wider types).
function _generic_svd(A::AbstractMatrix{T}) where {T<:AbstractFloat}
    if T === Float32 || T === Float64
        F = svd(A)
        return (; U = Matrix{T}(F.U), S = Vector{T}(F.S), Vt = Matrix{T}(F.Vt))
    end
    m, n = size(A)
    if m < n
        Ft = _generic_svd(Matrix{T}(transpose(A)))
        return (; U = Matrix{T}(transpose(Ft.Vt)), S = Ft.S, Vt = Matrix{T}(transpose(Ft.U)))
    end
    B = Matrix{T}(A)
    V = Matrix{T}(I, n, n)
    tol = T(8) * eps(T)
    max_sweeps = max(40, 6 * n)
    for _ in 1:max_sweeps
        converged = true
        for p in 1:(n - 1), q in (p + 1):n
            bp = view(B, :, p)
            bq = view(B, :, q)
            α = dot(bp, bp)
            β = dot(bq, bq)
            γ = dot(bp, bq)
            if abs(γ) > tol * sqrt(α * β)
                converged = false
                ζ = (β - α) / (T(2) * γ)
                t = (ζ >= zero(T) ? one(T) : -one(T)) / (abs(ζ) + hypot(one(T), ζ))
                c = one(T) / hypot(one(T), t)
                s = c * t
                @inbounds for i in 1:m
                    x, y = B[i, p], B[i, q]
                    B[i, p] = c * x - s * y
                    B[i, q] = s * x + c * y
                end
                @inbounds for i in 1:n
                    x, y = V[i, p], V[i, q]
                    V[i, p] = c * x - s * y
                    V[i, q] = s * x + c * y
                end
            end
        end
        converged && break
    end
    S = Vector{T}(undef, n)
    U = zeros(T, m, n)
    for j in 1:n
        σ = norm(view(B, :, j))
        S[j] = σ
        if σ > zero(T)
            U[:, j] .= view(B, :, j) ./ σ
        end
    end
    order = sortperm(S; rev = true)
    S = S[order]
    U = U[:, order]
    V = V[:, order]
    # Complete zero singular vectors orthogonally when rank-deficient.
    for j in 1:n
        if S[j] == zero(T)
            best_v = zeros(T, m)
            best_n = -one(T)
            for e in 1:m
                cand = zeros(T, m)
                cand[e] = one(T)
                for l in 1:(j - 1)
                    cand .-= dot(view(U, :, l), cand) .* view(U, :, l)
                end
                nc = norm(cand)
                if nc > best_n
                    best_n = nc
                    best_v = cand ./ nc
                end
            end
            U[:, j] .= best_v
        end
    end
    return (; U, S, Vt = Matrix{T}(transpose(V)))
end

function _generic_nullspace(J::AbstractMatrix{T}; k_expected::Union{Nothing,Int} = nothing) where {T<:AbstractFloat}
    m, n = size(J)
    k = isnothing(k_expected) ? max(0, n - m) : k_expected
    F = _generic_qr_pivoted(Matrix{T}(transpose(J)))
    Q = F.Q
    # Last (n - rank) columns of Q span ker(J).
    if isnothing(k_expected)
        return Q[:, (F.rank + 1):n]
    end
    n - F.rank >= k ||
        throw(ArgumentError(lazy"Jacobian has rank $(F.rank) in dimension $n; expected nullity at least $k."))
    return Q[:, (n - k + 1):n]
end

# Metric-orthonormalize columns of V with double reorthogonalization in diagonal weight w.
function _metric_orthonormalize(V::AbstractMatrix{T},
                                w::Union{Nothing,AbstractVector{T}} = nothing) where {T<:AbstractFloat}
    n, k = size(V)
    Q = Matrix{T}(V)
    R = zeros(T, k, k)
    for j in 1:k
        v = Q[:, j]
        for _ in 1:2
            for i in 1:(j - 1)
                qi = view(Q, :, i)
                c = _weighted_dot(qi, v, w)
                R[i, j] += c
                v .-= c .* qi
            end
        end
        nv = _weighted_norm(v, w)
        nv > T(16) * eps(T) || throw(ArgumentError(lazy"Frame column $j is linearly dependent (norm $nv)."))
        R[j, j] = nv
        Q[:, j] .= v ./ nv
    end
    return (Q, R)
end

# Orthogonal Procrustes alignment: Q_aligned = U * V_2 * V_1' where V_1 * S * V_2' = svd(Q_ref' W U),
# correcting Allgower & Georg (2003), p. 236, Algorithm (15.3.1).
function _procrustes_align(Q_ref::AbstractMatrix{T}, U::AbstractMatrix{T};
                           w::Union{Nothing,AbstractVector{T}} = nothing,
                           min_overlap::Real = 0) where {T<:AbstractFloat}
    size(Q_ref) == size(U) ||
        throw(DimensionMismatch(lazy"Cannot align frames of sizes $(size(Q_ref)) and $(size(U))."))
    k = size(Q_ref, 2)
    M = zeros(T, k, k)
    for i in 1:k, j in 1:k
        M[i, j] = _weighted_dot(view(Q_ref, :, i), view(U, :, j), w)
    end
    F = _generic_svd(M)
    if minimum(F.S) <= T(min_overlap)
        throw(ArgumentError(lazy"Tangent overlap is nearly singular (minimum singular value $(minimum(F.S)))."))
    end
    R = transpose(F.Vt) * transpose(F.U)
    Q_aligned = U * R
    # Reorthogonalize once in metric for full machine precision.
    Q_aligned, _ = _metric_orthonormalize(Q_aligned, w)
    return (; Q = Q_aligned, rotation = R, singular_values = F.S, overlap = M)
end

# Principal angles between two W-orthonormal frames via atan(sin θ, cos θ).
function _principal_angles(Q1::AbstractMatrix{T}, Q2::AbstractMatrix{T};
                           w::Union{Nothing,AbstractVector{T}} = nothing) where {T<:AbstractFloat}
    size(Q1) == size(Q2) ||
        throw(DimensionMismatch(lazy"Frame sizes $(size(Q1)) and $(size(Q2)) must match."))
    n, k = size(Q1)
    M = zeros(T, k, k)
    for i in 1:k, j in 1:k
        M[i, j] = _weighted_dot(view(Q1, :, i), view(Q2, :, j), w)
    end
    Fc = _generic_svd(M)
    cos_vals = clamp.(reverse(Fc.S), zero(T), one(T))
    # Complementary projection (I - Q1 Q1' W) Q2 in scaled Euclidean coordinates.
    P = Q2 - Q1 * M
    if !isnothing(w)
        sw = sqrt.(w)
        P_scaled = sw .* P
    else
        P_scaled = P
    end
    Fs = _generic_svd(P_scaled)
    sin_vals = clamp.(Fs.S, zero(T), one(T))
    angles = Vector{T}(undef, k)
    for j in 1:k
        # Match largest sine with smallest cosine (angles ordered ascending).
        s = sin_vals[k + 1 - j]
        c = cos_vals[k + 1 - j]
        angles[j] = atan(s, c)
    end
    return sort!(angles)
end

# Complex 1D Fourier transform with 1/N forward normalization (FFTW for Float32/Float64,
# exact generic DFT for Double64/BigFloat).
function _generic_fft(x::AbstractVector{Complex{T}}) where {T<:AbstractFloat}
    N = length(x)
    if T === Float32 || T === Float64
        return Vector{Complex{T}}(fft(x) ./ T(N))
    end
    out = Vector{Complex{T}}(undef, N)
    two_pi = T(2) * T(π)
    invN = one(T) / T(N)
    for k in 0:(N - 1)
        acc = zero(Complex{T})
        for j in 0:(N - 1)
            θ = -two_pi * T(mod(k * j, N)) * invN
            acc += x[j + 1] * Complex{T}(cos(θ), sin(θ))
        end
        out[k + 1] = acc * invN
    end
    return out
end

function _generic_ifft(xhat::AbstractVector{Complex{T}}) where {T<:AbstractFloat}
    N = length(xhat)
    if T === Float32 || T === Float64
        return Vector{Complex{T}}(ifft(xhat) .* T(N))
    end
    out = Vector{Complex{T}}(undef, N)
    two_pi = T(2) * T(π)
    invN = one(T) / T(N)
    for j in 0:(N - 1)
        acc = zero(Complex{T})
        for k in 0:(N - 1)
            θ = two_pi * T(mod(k * j, N)) * invN
            acc += xhat[k + 1] * Complex{T}(cos(θ), sin(θ))
        end
        out[j + 1] = acc
    end
    return out
end

# Generic complex eigenvalues and right eigenvectors (LAPACK for Float32/Float64,
# shifted Hessenberg QR + shifted inverse iteration for Double64/BigFloat).
function _generic_eigen(A::AbstractMatrix{S}) where {S<:Union{AbstractFloat,Complex{<:AbstractFloat}}}
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch(lazy"Expected a square matrix, got $(size(A))."))
    T = real(S)
    if T === Float32 || T === Float64
        F = eigen(Matrix{S}(A))
        return (; values = Complex{T}.(F.values), vectors = Complex{T}.(F.vectors))
    end
    # Scale matrix before Hessenberg QR so subnormal/tiny norms do not prematurely deflate.
    H_raw = Complex{T}.(A)
    n == 0 && return (; values = Complex{T}[], vectors = Matrix{Complex{T}}(undef, 0, 0))
    mat_scale = maximum(abs, H_raw)
    if iszero(mat_scale)
        return (; values = zeros(Complex{T}, n), vectors = Matrix{Complex{T}}(I, n, n))
    end
    H = H_raw ./ mat_scale
    Q = Matrix{Complex{T}}(I, n, n)
    for k in 1:(n - 2)
        x = view(H, (k + 1):n, k)
        nx = norm(x)
        nx == zero(T) && continue
        phase = x[1] == zero(Complex{T}) ? one(Complex{T}) : x[1] / abs(x[1])
        v = collect(x)
        v[1] += phase * nx
        nv = norm(v)
        nv == zero(T) && continue
        v ./= nv
        for j in k:n
            τ = T(2) * dot(v, view(H, (k + 1):n, j))
            @inbounds for i in eachindex(v)
                H[k + i, j] -= τ * v[i]
            end
        end
        for i in 1:n
            acc = zero(Complex{T})
            @inbounds for j in eachindex(v)
                acc += H[i, k + j] * v[j]
            end
            τ = T(2) * acc
            @inbounds for j in eachindex(v)
                H[i, k + j] -= τ * conj(v[j])
            end
        end
        for i in 1:n
            acc = zero(Complex{T})
            @inbounds for j in eachindex(v)
                acc += Q[i, k + j] * v[j]
            end
            τ = T(2) * acc
            @inbounds for j in eachindex(v)
                Q[i, k + j] -= τ * conj(v[j])
            end
        end
    end
    # Shifted QR iteration to triangular Schur form T_mat = U' * A * U.
    tol = T(8) * eps(T)
    m = n
    iter = 0
    max_iter = 160 * max(n, 4)
    while m > 1 && iter < max_iter
        iter += 1
        # Deflate bottom subdiagonal if tiny.
        scale = abs(H[m - 1, m - 1]) + abs(H[m, m])
        if abs(H[m, m - 1]) <= tol * max(scale, eps(T))
            H[m, m - 1] = zero(Complex{T})
            m -= 1
            continue
        end
        # Find active subblock start l.
        l = m - 1
        while l > 1
            sc = abs(H[l - 1, l - 1]) + abs(H[l, l])
            if abs(H[l, l - 1]) <= tol * max(sc, eps(T))
                H[l, l - 1] = zero(Complex{T})
                break
            end
            l -= 1
        end
        # Wilkinson shift from bottom 2×2 block (exceptional shift every 15 iters).
        if mod(iter, 15) == 0
            μ = Complex{T}(abs(H[m, m - 1]) + abs(H[m - 1, m - 2 > 0 ? m - 2 : 1]), (T(37) / T(100)) * abs(H[m, m - 1]))
        else
            a, b, c, d = H[m - 1, m - 1], H[m - 1, m], H[m, m - 1], H[m, m]
            tr2 = (a + d) / T(2)
            disc = sqrt((a - d)^2 / T(4) + b * c)
            r1 = tr2 + disc
            r2 = tr2 - disc
            μ = abs(r1 - d) <= abs(r2 - d) ? r1 : r2
        end
        for i in l:m
            H[i, i] -= μ
        end
        # Givens QR step on H[l:m, l:m].
        cs = Vector{T}(undef, m - l)
        sn = Vector{Complex{T}}(undef, m - l)
        for i in l:(m - 1)
            a = H[i, i]
            b = H[i + 1, i]
            r = hypot(abs(a), abs(b))
            if r == zero(T)
                cs[i - l + 1] = one(T)
                sn[i - l + 1] = zero(Complex{T})
                continue
            end
            c_val = abs(a) / r
            s_val = (a == zero(Complex{T}) ? one(Complex{T}) : a / abs(a)) * conj(b) / r
            cs[i - l + 1] = c_val
            sn[i - l + 1] = s_val
            for j in i:n
                x = H[i, j]
                y = H[i + 1, j]
                H[i, j] = c_val * x + s_val * y
                H[i + 1, j] = -conj(s_val) * x + c_val * y
            end
            H[i + 1, i] = zero(Complex{T})
        end
        for i in l:(m - 1)
            c_val = cs[i - l + 1]
            s_val = sn[i - l + 1]
            for j in 1:min(i + 1, m)
                x = H[j, i]
                y = H[j, i + 1]
                H[j, i] = c_val * x + conj(s_val) * y
                H[j, i + 1] = -s_val * x + c_val * y
            end
            for j in 1:n
                x = Q[j, i]
                y = Q[j, i + 1]
                Q[j, i] = c_val * x + conj(s_val) * y
                Q[j, i + 1] = -s_val * x + c_val * y
            end
        end
        for i in l:m
            H[i, i] += μ
        end
    end
    m == 1 || throw(ErrorException("Generic QR eigensolver did not converge to Schur form."))
    vals_scaled = [H[i, i] for i in 1:n]
    # Back-substitution for upper-triangular Schur eigenvectors (matching LAPACK on Jordan blocks).
    vecs = zeros(Complex{T}, n, n)
    eig_tol = T(16) * eps(T)
    for j in 1:n
        y = zeros(Complex{T}, n)
        y[j] = one(Complex{T})
        λ = vals_scaled[j]
        for i in (j - 1):-1:1
            rhs = zero(Complex{T})
            for k in (i + 1):j
                rhs += H[i, k] * y[k]
            end
            denom = λ - H[i, i]
            scale_i = max(one(T), abs(λ), abs(H[i, i]))
            if abs(denom) > eig_tol * scale_i
                y[i] = rhs / denom
            elseif abs(rhs) <= eig_tol * scale_i
                y[i] = zero(Complex{T})
            else
                # Defective Jordan block: collapse onto the lower-index eigenvector so
                # (H - λI)y == 0 holds and vecs exposes rank deficiency like LAPACK.
                for k in (i + 1):j
                    y[k] = zero(Complex{T})
                end
                y[i] = one(Complex{T})
            end
        end
        v = Q * y
        nv = norm(v)
        vecs[:, j] .= nv > zero(T) ? v ./ nv : v
    end
    return (; values = vals_scaled .* mat_scale, vectors = vecs)
end

# ---------------------------------------------------------------------------
# Abstract type hierarchy
# ---------------------------------------------------------------------------

"""
    AbstractManifoldAlgorithm

Supertype for multi-dimensional continuation and invariant-manifold algorithms
in `ContinuationManifolds`, including [`Atlas2D`](@ref), [`AtlasKD`](@ref),
and [`KrauskopfOsingaAlgorithm`](@ref).

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractManifoldAlgorithm)
true
```
"""
abstract type AbstractManifoldAlgorithm end

"""
    AbstractManifoldAtlas{T<:AbstractFloat}

Supertype for multi-dimensional chart atlases covering implicit solution
manifolds `ℳ^k = { u ∈ ℝ^n : Φ(u) = 0 }` with scalar precision `T`, following
[Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Part III, and
Henderson in [Krauskopf, Osinga and Galán-Vioque (2007)](@cite:Krauskopf2007),
Chapter 3.

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractManifoldAtlas)
true
```
"""
abstract type AbstractManifoldAtlas{T<:AbstractFloat} end

"""
    AbstractInvariantManifold{T<:AbstractFloat}

Supertype for computed global two-dimensional invariant manifolds of equilibria
and periodic orbits in precision `T`, following Krauskopf and Osinga in
[Krauskopf, Osinga and Galán-Vioque (2007)](@cite:Krauskopf2007), Chapter 4.

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractInvariantManifold)
true
```
"""
abstract type AbstractInvariantManifold{T<:AbstractFloat} end

"""
    AbstractManifoldChart{T<:AbstractFloat}

Supertype for local Taylor and Fourier–Taylor manifold parameterizations of
equilibria and periodic orbits in precision `T`, following
[Cabré, Fontich and de la Llave (2005)](@cite:Cabre2005),
[Castelli, Lessard and Mireles James (2015)](@cite:Castelli2015a), and
[van den Berg, Mireles James and Reinhardt (2016)](@cite:VandenBerg2016).

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractManifoldChart)
true
```
"""
abstract type AbstractManifoldChart{T<:AbstractFloat} end

"""
    AbstractTorusProblem

Supertype for quasi-periodic invariant-torus and resonance-tongue problems
discretized by multi-segment Fourier collocation or direct Fourier invariance
equations ([Dankowicz and Schilder (2013)](@cite:Dankowicz2013), Section 9.2;
[Haro and de la Llave (2006)](@cite:Haro2006a)).

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractTorusProblem)
true
```
"""
abstract type AbstractTorusProblem end

"""
    AbstractTorusSolution{T<:AbstractFloat}

Supertype for computed quasi-periodic invariant tori in precision `T`.

```jldoctest
julia> using ContinuationManifolds

julia> isabstracttype(AbstractTorusSolution)
true
```
"""
abstract type AbstractTorusSolution{T<:AbstractFloat} end

# ---------------------------------------------------------------------------
# Unified surface and simplicial mesh container
# ---------------------------------------------------------------------------

const _CELL_ARITY = Dict{Symbol,Int}(
    :vertex => 1,
    :line => 2,
    :triangle => 3,
    :quad => 4,
    :tetra => 4,
)

"""
    ManifoldMesh(points, connectivity, offsets, kinds; normals = nothing,
                 vertex_fields = Dict(), cell_fields = Dict(),
                 metadata = Dict())

Store a three-dimensional embedded manifold mesh compliant with
`WaterWaveBase.MESH_EXPORT_SCHEMA` and `WaterWaveBase.VTU_SCHEMA`
([Schroeder, Avila and Hoffman (2000)](@cite:Schroeder2000), p. 25).
The matrix `points` has shape `(3, V)` with finite coordinates, `connectivity`
holds one-based vertex indices concatenated cell by cell, `offsets` gives
strictly increasing cumulative end positions in `connectivity`, and `kinds`
assigns each cell one of `:vertex`, `:line`, `:triangle`, `:quad`, or `:tetra`.

```jldoctest
julia> using ContinuationManifolds

julia> pts = [0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0];

julia> m = ManifoldMesh(pts, [1, 2, 3], [3], [:triangle]);

julia> (n_vertices(m), n_cells(m))
(3, 1)
```
"""
struct ManifoldMesh{T<:AbstractFloat}
    points::Matrix{T}
    connectivity::Vector{Int}
    offsets::Vector{Int}
    kinds::Vector{Symbol}
    normals::Union{Nothing,Matrix{T}}
    vertex_fields::Dict{Symbol,Vector{T}}
    cell_fields::Dict{Symbol,Vector{T}}
    metadata::Dict{Symbol,Any}
    function ManifoldMesh(points::AbstractMatrix{T},
                          connectivity::AbstractVector{<:Integer},
                          offsets::AbstractVector{<:Integer},
                          kinds::AbstractVector{Symbol};
                          normals::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
                          vertex_fields::AbstractDict{Symbol,<:AbstractVector{<:Real}} = Dict{Symbol,Vector{T}}(),
                          cell_fields::AbstractDict{Symbol,<:AbstractVector{<:Real}} = Dict{Symbol,Vector{T}}(),
                          metadata::AbstractDict{Symbol,Any} = Dict{Symbol,Any}()) where {T<:AbstractFloat}
        size(points, 1) == 3 ||
            throw(DimensionMismatch(lazy"Expected points of size (3, V), got $(size(points))."))
        pts_T = Matrix{T}(points)
        all(isfinite, pts_T) ||
            throw(ArgumentError(lazy"Mesh points must remain finite after conversion to $T."))
        nv = size(pts_T, 2)
        nc = length(kinds)
        length(offsets) == nc ||
            throw(DimensionMismatch(lazy"Expected $(nc) offsets matching kinds, got $(length(offsets))."))
        conn = Int[c for c in connectivity]
        offs = Int[o for o in offsets]
        kvec = Symbol[k for k in kinds]
        prev = 0
        for c in 1:nc
            k = kvec[c]
            haskey(_CELL_ARITY, k) ||
                throw(ArgumentError(lazy"Unsupported cell kind :$k. Choose among :vertex, :line, :triangle, :quad, :tetra."))
            expected_arity = _CELL_ARITY[k]
            o = offs[c]
            o - prev == expected_arity ||
                throw(DimensionMismatch(lazy"Cell $c of kind :$k has $(o - prev) vertices, expected $expected_arity."))
            o <= length(conn) ||
                throw(ArgumentError(lazy"Cell $c offset $o exceeds connectivity length $(length(conn))."))
            for idx in (prev + 1):o
                v = conn[idx]
                1 <= v <= nv ||
                    throw(ArgumentError(lazy"Cell $c references vertex index $v outside 1:$nv."))
            end
            prev = o
        end
        prev == length(conn) ||
            throw(DimensionMismatch(lazy"Connectivity has length $(length(conn)), but final offset is $prev."))
        norm_mat = if isnothing(normals)
            nothing
        else
            size(normals) == (3, nv) ||
                throw(DimensionMismatch(lazy"Expected normals of size (3, $nv), got $(size(normals))."))
            nm = Matrix{T}(normals)
            all(isfinite, nm) ||
                throw(ArgumentError(lazy"Mesh normals must remain finite after conversion to $T."))
            nm
        end
        vfields = Dict{Symbol,Vector{T}}()
        for (name, vals) in vertex_fields
            length(vals) == nv ||
                throw(DimensionMismatch(lazy"Vertex field :$name has length $(length(vals)), expected $nv."))
            vf = Vector{T}(vals)
            all(isfinite, vf) ||
                throw(ArgumentError(lazy"Vertex field :$name is nonfinite after conversion to $T."))
            vfields[name] = vf
        end
        cfields = Dict{Symbol,Vector{T}}()
        for (name, vals) in cell_fields
            length(vals) == nc ||
                throw(DimensionMismatch(lazy"Cell field :$name has length $(length(vals)), expected $nc."))
            cf = Vector{T}(vals)
            all(isfinite, cf) ||
                throw(ArgumentError(lazy"Cell field :$name is nonfinite after conversion to $T."))
            cfields[name] = cf
        end
        return new{T}(pts_T, conn, offs, kvec, norm_mat, vfields, cfields,
                      Dict{Symbol,Any}(metadata))
    end
end

function ManifoldMesh(points::AbstractMatrix{<:Real},
                      connectivity::AbstractVector{<:Integer},
                      offsets::AbstractVector{<:Integer},
                      kinds::AbstractVector{Symbol}; kwargs...)
    T = float(eltype(points))
    return ManifoldMesh(Matrix{T}(points), connectivity, offsets, kinds; kwargs...)
end

"""
    n_vertices(mesh::ManifoldMesh)

Return the number of vertices stored in `mesh`.

```jldoctest
julia> using ContinuationManifolds

julia> m = ManifoldMesh([0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0], [1, 2, 3], [3], [:triangle]);

julia> n_vertices(m)
3
```
"""
n_vertices(m::ManifoldMesh) = size(m.points, 2)

"""
    n_cells(mesh::ManifoldMesh)

Return the number of cells stored in `mesh`.

```jldoctest
julia> using ContinuationManifolds

julia> m = ManifoldMesh([0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0], [1, 2, 3], [3], [:triangle]);

julia> n_cells(m)
1
```
"""
n_cells(m::ManifoldMesh) = length(m.kinds)

"""
    cell_vertices(mesh::ManifoldMesh, idx::Integer)

Return a view of the one-based vertex indices belonging to cell `idx` of `mesh`.

```jldoctest
julia> using ContinuationManifolds

julia> m = ManifoldMesh([0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0], [1, 2, 3], [3], [:triangle]);

julia> collect(cell_vertices(m, 1))
3-element Vector{Int64}:
 1
 2
 3
```
"""
function cell_vertices(m::ManifoldMesh, idx::Integer)
    1 <= idx <= length(m.offsets) || throw(BoundsError(m.offsets, idx))
    lo = idx == 1 ? 1 : m.offsets[idx - 1] + 1
    return view(m.connectivity, lo:m.offsets[idx])
end

Base.show(io::IO, m::ManifoldMesh{T}) where {T} =
    print(io, "ManifoldMesh{", T, "}(vertices=", n_vertices(m), ", cells=", n_cells(m),
          ", has_normals=", !isnothing(m.normals), ")")
