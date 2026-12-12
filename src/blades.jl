# Blade and versor algorithms for CliffordAlgebras.jl

import Base: join
import LinearAlgebra: factorize

_rtol(::Type{T}) where {T} = sqrt(eps(float(real(T))))
_l1(x::MultiVector) = sum(abs, coefficients(x))

# ---------------------------------------------------------------------------------------
# Invariant decomposition of bivectors

"""
    bivector_split(B::MultiVector; rtol)

Splits the bivector `B` into commuting simple bivectors `bᵢ` with `B == sum(bᵢ)`,
`bᵢ * bⱼ == bⱼ * bᵢ` and scalar squares `bᵢ * bᵢ` (the invariant decomposition of Roelfs and
De Keninck). Returns a tuple of the components, ordered by decreasing magnitude of their
squares; a simple bivector is returned as `(B,)`. Then `exp(B) == prod(exp, bᵢ)`, e.g. a PGA
motor generator splits into a rotation and a translation along the rotation axis.

Throws a `DomainError` if the decomposition is not real (possible in some indefinite
signatures) or not unique (isoclinic bivectors, whose components have equal squares).
Coefficients below `rtol` relative to `B` are treated as zero.
"""
function bivector_split(B::MultiVector{CA,T}; rtol::Real = _rtol(T)) where {CA,T}
    B = float(B)
    nB = _l1(B)
    _l1(B - Λᵏ(B, 2)) <= rtol * nB || throw(ArgumentError("bivector_split requires a bivector."))
    B = Λᵏ(B, 2)
    iszero(nB) && return (B,)
    # wedge powers W_m = B^∧m / m!; their number is the number of components
    W = Any[B]
    while length(W) < order(CA) ÷ 2
        next = (W[end] ∧ B) / (length(W) + 1)
        _l1(next) <= rtol * nB^(length(W) + 1) && break
        push!(W, next)
    end
    k = length(W)
    k == 1 && return (B,)
    # the squares λᵢ are the roots of Σₘ (-1)ᵐ eₘ λ^(k-m) with eₘ = ⟨Wₘ Wₘ⟩₀
    e = [scalar(Wm ⋆ Wm) for Wm in W]
    λs = _split_roots(B, e, rtol)
    scale = maximum(abs, λs)
    for i in 1:k, j in i+1:k
        abs(λs[i] - λs[j]) > rtol * scale ||
            throw(DomainError(B, "the decomposition of an isoclinic bivector is not unique"))
    end
    # bᵢ = N(λᵢ) D(λᵢ)⁻¹ with N(λ) = Σ_odd m λ^(c-(m-1)/2) Wₘ and D(λ) = Σ_even m λ^(c-m/2) Wₘ
    c = k ÷ 2
    parts = map(λs[1:k-1]) do λ
        N = sum(λ^(c - (m - 1) ÷ 2) * W[m] for m in 1:2:k)
        D = λ^c + sum((λ^(c - m ÷ 2) * W[m] for m in 2:2:k); init = zero(B))
        Λᵏ(N * inv(D), 2)
    end
    (parts..., B - sum(parts))
end

function _split_roots(B, e, rtol)
    k = length(e)
    if k == 2
        disc = e[1]^2 - 4e[2]
        disc >= -rtol * e[1]^2 || throw(DomainError(B, "this bivector has no real decomposition"))
        r = sqrt(max(disc, zero(disc)))
        λs = [(e[1] + r) / 2, (e[1] - r) / 2]
    else
        C = zeros(eltype(e), k, k)
        for i in 1:k-1
            C[i+1, i] = 1
        end
        for m in 1:k
            C[k+1-m, k] = (-1)^(m + 1) * e[m]
        end
        z = LinearAlgebra.eigvals(C)
        maximum(abs ∘ imag, z) <= rtol * max(1, maximum(abs, z)) ||
            throw(DomainError(B, "this bivector has no real decomposition"))
        λs = real.(z)
    end
    sort!(λs, by = abs, rev = true)
end

# ---------------------------------------------------------------------------------------
# Closed-form logarithm of versors (exponentials of bivectors) with at most two components

# log(s + p) for a bivector p with scalar square λ (rotation, boost or translation part).
# Returns (ok, value); ok is false if there is no real logarithm.
@inline function _log_simple(s, p, λ)
    if iszero(λ)
        return s > 0, log(abs(s)) + inv(s) * p
    elseif λ < 0
        r = sqrt(-λ)
        return true, log(hypot(s, r)) + (atan(r, s) / r) * p
    else
        r = sqrt(λ)
        ok = s > r
        return ok, log(abs(s^2 - λ)) / 2 + (atanh(ok ? r / s : zero(r)) / r) * p
    end
end

# The layout of scalars and bivectors of an algebra, in which logarithms of versors live.
@generated function _scalar_bivector_type(::Type{CA}, ::Type{T}) where {CA,T}
    B = _basis(CA)
    BI = Tuple([i for i in 1:length(B.masks) if _basegrade(B, i) in (0, 2)])
    :(MultiVector{CA,T,$BI,$(length(BI))})
end

# (ok, log(x)) for an even x = R₁ R₂ (scaled) of commuting simple rotors, boosts or
# translators, in algebras with at most five generators. Pure arithmetic, so it also runs
# in GPU kernels; ok is false if x is not of this form.
function _log_versor(x::MultiVector{CA,Tx}) where {CA,Tx}
    T = float(Tx)
    L = _scalar_bivector_type(CA, T)
    s = convert(T, scalar(x))
    P = Λᵏ(x, Val(2))
    Q = Λᵏ(x, Val(4))
    nx = _l1(x)
    tol = _rtol(T) * max(nx, eps(real(T)))
    WP = (P ∧ P) / 2                 # p₁ p₂
    sP = scalar(P ⋆ P)               # μ₁ + μ₂ with μᵢ = pᵢ²
    if _l1(WP) <= tol * _l1(P)
        # simple bivector part: x = s + P
        ok, l = _log_simple(s, P, sP)
        return ok && _l1(Q) <= tol, _relayout(L, l)
    end
    wP = scalar(WP ⋆ WP)             # μ₁ μ₂
    disc = sP^2 - 4wP
    r = sqrt(max(disc, zero(disc)))
    μ1, μ2 = (sP + r) / 2, (sP - r) / 2
    ok = disc >= -tol^2 && r > tol * max(abs(sP), tol)
    p1 = _relayout(L, Λᵏ((μ1 - WP) * P, Val(2))) / (ok ? μ1 - μ2 : one(r))
    p2 = _relayout(L, P) - p1
    # s + pᵢ = cⱼ Rᵢ; use the plane whose complement has the larger scalar factor
    swap = abs(s^2 - μ2) > abs(s^2 - μ1)
    pa, μa = swap ? (p2, μ2) : (p1, μ1)
    na = s^2 - μa                    # (s + pa) reverse(s + pa)
    ok &= abs(na) > tol^2
    Y = ((s - pa) * x) / (ok ? na : one(na))   # (s + pa)⁻¹ x, simple in the other plane
    ok1, l1 = _log_simple(s, pa, μa)
    y2 = Λᵏ(Y, Val(2))
    ok2, l2 = _log_simple(scalar(Y), y2, scalar(y2 ⋆ y2))
    ok & ok1 & ok2, _relayout(L, l1) + _relayout(L, l2)
end

"""
    log_versor(x::MultiVector)

Logarithm of a rotor, motor, boost or other versor `x = exp(B)` (up to a positive scale) in
an algebra with at most five generators (e.g. Cl(3), PGA3D, STA, CGA3D), computed in closed
form from the [`bivector_split`](@ref) of its bivector part. Unlike `log`, it does not verify
the result or fall back to the general algorithm, so it runs in GPU kernels. Throws a
`DomainError` if `x` is not of this form, e.g. for rotations by exactly π or isoclinic double
rotations.
"""
function log_versor(x::MultiVector{CA}) where {CA}
    order(CA) <= 5 || throw(ArgumentError("log_versor supports algebras with at most five generators."))
    ok, l = _log_versor(x)
    ok || throw(DomainError(x, "not the exponential of a bivector with a closed-form logarithm"))
    l
end

# Whether x may be a versor with a closed-form log: even, real, at most five generators.
@generated function _versor_candidate(::Type{MultiVector{CA,T,BI,K}}) where {CA,T,BI,K}
    B = _basis(CA)
    order(CA) <= 5 && T <: Real && all(i -> iseven(_basegrade(B, i)), BI)
end

# log(x) through _log_versor if it applies and reproduces x, otherwise nothing.
function _try_log_versor(x::MultiVector)
    _versor_candidate(typeof(x)) || return nothing
    ok, l = _log_versor(x)
    ok && isapprox(exp(l), x; rtol = sqrt(_rtol(eltype(l)))) || return nothing
    l
end

# ---------------------------------------------------------------------------------------
# Subspaces: factorization, join and meet. Spans do not depend on the metric, so these work
# in a Euclidean copy of the algebra with the same basis, also for degenerate metrics.

@generated function _euclidean_type(::Type{MultiVector{CA,T,BI,K}}) where {CA,T,BI,K}
    E = typeof(CliffordAlgebra(order(CA), 0, 0, basesymbols(CA)))
    :(MultiVector{$E,T,BI,K})
end
_toeuclid(x::MultiVector) = _euclidean_type(typeof(x))(coefficients(x))
_fromeuclid(::Type{CA}, y::MultiVector{E,T,BI,K}) where {CA,E,T,BI,K} = MultiVector{CA,T,BI,K}(coefficients(y))

_enorm(y) = sqrt(sum(abs2, coefficients(y)))
_bladeinv(y) = reverse(y) / scalar(y ⋆ reverse(y))

# The grade of x if its components above rtol are homogeneous, otherwise -1.
function _homogeneous_grade(x::MultiVector{CA}, rtol) where {CA}
    tol = rtol * maximum(abs, coefficients(x))
    gs = unique(basegrade(CA, i) for (i, c) in zip(baseindices(x), coefficients(x)) if abs(c) > tol)
    length(gs) == 1 ? gs[1] : isempty(gs) ? 0 : -1
end

# Fontijne's factorization in the Euclidean copy: x = scale * f₁ ∧ … ∧ fₖ with unit fᵢ.
function _factorize_euclid(x::MultiVector{CA,T}, rtol) where {CA,T}
    y = _toeuclid(float(x))
    ny = _enorm(y)
    iszero(ny) && throw(ArgumentError("zero has no factorization."))
    k = _homogeneous_grade(x, rtol)
    k < 0 && throw(ArgumentError("a blade must be homogeneous in grade."))
    E = typeof(algebra(y))
    k == 0 && return scalar(y), typeof(Λᵏ(y, 1))[]
    y = Λᵏ(y, k)
    gens = _basis(CA).blades[baseindices(y)[argmax(map(abs, coefficients(y)))]]
    X = y / _enorm(y)
    fs = Any[]
    for j in gens[1:k-1]
        f = Λᵏ((basevector(E, j + 1) ⨼ X) ⨼ _bladeinv(X), 1)
        f = f / _enorm(f)
        push!(fs, f)
        X = Λᵏ(f ⨼ X, length(gens) - length(fs))
    end
    push!(fs, Λᵏ(X, 1) / _enorm(X))
    W = foldl(∧, fs)
    scalar(y ⋆ reverse(W)) / scalar(W ⋆ reverse(W)), fs
end

"""
    factorize(X::MultiVector; rtol) -> (scale, factors)

Factors the blade `X` as `scale * ∧(factors...)` into vectors (Fontijne's algorithm). The
factors span the same subspace as `X`, independent of the metric, so null blades of
degenerate algebras can be factored too. A scalar has no factors. Throws an `ArgumentError`
for zero or inhomogeneous multivectors; use [`isblade`](@ref) to test whether `X` is a blade.
"""
function factorize(x::MultiVector{CA,T}; rtol::Real = _rtol(T)) where {CA,T}
    scale, fs = _factorize_euclid(x, rtol)
    scale, Tuple(_fromeuclid(CA, f) for f in fs)
end

"""
    isblade(X::MultiVector; rtol)

Whether `X` is a blade, i.e. an outer product of vectors (scalars and zero included).
"""
function isblade(x::MultiVector{CA,T}; rtol::Real = _rtol(T)) where {CA,T}
    iszero(x) && return true
    _homogeneous_grade(x, rtol) < 0 && return false
    scale, fs = _factorize_euclid(x, rtol)
    y = _toeuclid(float(x))
    W = isempty(fs) ? one(y) : foldl(∧, fs)
    _enorm(y - scale * W) <= sqrt(rtol) * _enorm(y)
end

"""
    isversor(X::MultiVector; rtol)

Whether `X` is a versor, i.e. a geometric product of invertible vectors (rotors, motors,
reflections, ...): `X` is invertible, has a definite parity, and `grin(X) * v * inv(X)` is a
vector for every vector `v`.
"""
function isversor(x::MultiVector{CA,T}; rtol::Real = _rtol(T)) where {CA,T}
    x = float(x)
    n = _l1(x)
    iszero(n) && return false
    min(_l1(even(x)), _l1(odd(x))) <= rtol * n || return false
    xi = try
        inv(x)
    catch err
        err isa LinearAlgebra.SingularException || rethrow()
        return false
    end
    gx = grin(x)
    all(1:order(CA)) do i
        y = gx * basevector(CA, i + 1) * xi
        _l1(y - Λᵏ(y, 1)) <= rtol * max(_l1(y), n * _l1(xi))
    end
end

"""
    project(a::MultiVector, B::MultiVector)

Orthogonal projection `(a ⨼ B) ⨼ inv(B)` of `a` onto the subspace of the invertible blade
`B`, with respect to the metric of the algebra. For PGA, whose objects are represented
dually, project the duals: `dual(project(dual(a), dual(B)))`.
"""
function project(a::MultiVector{CA}, B::MultiVector{CA}) where {CA}
    n = scalar(B ⋆ reverse(B))
    iszero(n) && throw(ArgumentError("cannot project onto a null blade."))
    (a ⨼ B) ⨼ (reverse(B) / n)
end

"""
    reject(a::MultiVector, B::MultiVector)

The rejection `a - project(a, B)` of `a` from the subspace of the invertible blade `B`.
"""
reject(a::MultiVector{CA}, B::MultiVector{CA}) where {CA} = a - project(a, B)

function _join_euclid(a, b, rtol)
    _, fa = _factorize_euclid(a, rtol)
    _, fb = _factorize_euclid(b, rtol)
    E = typeof(algebra(_toeuclid(a)))
    J = isempty(fa) ? one(Λᵏ(_toeuclid(float(a)), 0)) : foldl(∧, fa)
    J = J / _enorm(J)
    for f in fb
        g = J ∧ f
        ng = _enorm(g)
        ng > sqrt(rtol) && (J = g / ng)
    end
    J
end

"""
    join(A::MultiVector, B::MultiVector; rtol)

The join of the blades `A` and `B`: a blade spanning the smallest subspace that contains both,
normalized to unit Euclidean norm (its scale and orientation are not meaningful). Equals
`A ∧ B` up to scale if the subspaces are independent. Works in any metric, including
degenerate ones.
"""
function join(a::MultiVector{CA,Ta}, b::MultiVector{CA,Tb}; rtol::Real = _rtol(promote_type(Ta, Tb))) where {CA,Ta,Tb}
    _fromeuclid(CA, _join_euclid(a, b, rtol))
end

"""
    meet(A::MultiVector, B::MultiVector; rtol)

The meet of the blades `A` and `B`: a blade spanning the intersection of their subspaces,
computed relative to their `join` (its scale is not meaningful). Unlike the
regressive product `A ∨ B`, it is also nonzero for blades that do not span the whole space
together, e.g. two intersecting lines in a 3D subspace of a larger algebra.
"""
function meet(a::MultiVector{CA,Ta}, b::MultiVector{CA,Tb}; rtol::Real = _rtol(promote_type(Ta, Tb))) where {CA,Ta,Tb}
    J = _join_euclid(a, b, rtol)
    A = _toeuclid(float(a))
    B = _toeuclid(float(b))
    _fromeuclid(CA, (B ⨼ _bladeinv(J)) ⨼ A)
end
