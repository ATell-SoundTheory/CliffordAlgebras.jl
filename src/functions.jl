#=
Elementary functions of multivectors: integer and real powers, logarithm, square root and
trigonometric / hyperbolic functions.

Any analytic function f of a multivector x is computed from the left-multiplication matrix
L(x), a faithful representation of the algebra: f(L(x)) = L(f(x)), so f(x) is the first
column of f(L(x)) (the image of the scalar 1). The representation is restricted to the
smallest basis that contains 1 and the basis elements of x and is closed under
multiplication, which keeps the matrices small (4×4 for 3D rotors, 8×8 for PGA motors).

Multivectors of the form s + v, where the blades of v pairwise anticommute and square to the
same value (complex numbers, quaternions/rotors, boosts, translators, ...), have closed
forms that are used instead.
=#

import Base: ^, log, sqrt, sin, cos, tan, sinh, cosh, tanh

# x re-expressed on the smallest basis containing 1 and baseindices(x) that is closed under
# multiplication (with coefficients converted to S).
@generated function _closed(x::MultiVector{CA,T,BI}, ::Type{S} = T) where {CA,T,BI,S}
    C = Tuple(_product_closure(_basis(CA), collect(BI)))
    args = map(C) do i
        k = findfirst(==(i), BI)
        k === nothing ? :(zero($S)) : :(convert($S, coefficients(x)[$k]))
    end
    :(MultiVector{$CA,$S,$C,$(length(C))}(($(args...),)))
end

# x re-expressed in the layout of MV (components outside of it are dropped).
@generated function _relayout(::Type{MultiVector{CA,T,BI,K}}, x::MultiVector{CA,S,BIx}) where {CA,T,BI,K,S,BIx}
    args = map(BI) do i
        k = findfirst(==(i), BIx)
        k === nothing ? :(zero($T)) : :(convert($T, coefficients(x)[$k]))
    end
    :(MultiVector{CA,T,BI,K}(($(args...),)))
end

# Index table of y ↦ x * y on the (multiplication-closed) basis BI: entry (i, j) of the
# matrix is sign[i, j] * c[coeff[i, j]], since exactly one blade of BI maps blade j to i.
@generated function _lmatrix_table(::Type{MultiVector{CA,T,BI,K}}) where {CA,T,BI,K}
    B = _basis(CA)
    coeff = ones(Int, K, K)
    sign = zeros(Int, K, K)
    for k in 1:K, j in 1:K
        idx, s = _baseproduct(B, BI[k], BI[j])
        iszero(s) && continue
        i = findfirst(==(idx), BI)
        i === nothing && error("internal error: basis $BI is not closed under multiplication")
        coeff[i, j] = k
        sign[i, j] = s
    end
    (coeff, sign)
end

# The matrix of y ↦ x * y on the (multiplication-closed) basis of x. Built without
# mutation so that reverse-mode AD can differentiate it.
function _lmatrix(x::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    coeff, sign = _lmatrix_table(typeof(x))
    c = coefficients(x)
    [iszero(sign[i, j]) ? zero(T) : sign[i, j] * c[coeff[i, j]] for i in 1:K, j in 1:K]
end

# Applies a primary matrix function. AD extensions add derivative rules for it.
_applymatfun(f, M::AbstractMatrix) = f(M)

# f(x) for a function f of square matrices, using the left-regular representation.
function _matrixfunction(f, x::MultiVector{CA,T}, name) where {CA,T}
    y = _closed(x, float(T))
    F = _applymatfun(f, _lmatrix(y))
    col = _realcolumn(T, x, F[:, 1], name)
    MultiVector{CA,eltype(col),baseindices(y),length(col)}(Tuple(col))
end

_realcolumn(::Type, x, col, name) = col
function _realcolumn(::Type{<:Real}, x, col::AbstractVector{<:Complex}, name)
    tol = sqrt(eps(real(eltype(col)))) * max(1, maximum(abs, col))
    maximum(abs ∘ imag, col) <= tol ||
        throw(DomainError(x, "$name of this multivector has no real value; use complex coefficients"))
    real.(col)
end

# Classifies multivectors s + v with blades of v pairwise anticommuting and squaring to the
# same value: :scalar (no v), :trig (v² = -|v|²), :hyp (v² = |v|²), :affine (v² = 0), or
# :general.
@generated function _simplekind(::Type{<:MultiVector{CA,T,BI}}) where {CA,T,BI}
    B = _basis(CA)
    G = [i for i in BI if i != 1]
    isempty(G) && return :(Val(:scalar))
    squares = [_baseproduct(B, i, i)[2] for i in G]
    anticommute = all(_baseproduct(B, i, j)[2] + _baseproduct(B, j, i)[2] == 0 for i in G, j in G if i < j)
    kind = !(anticommute && all(==(squares[1]), squares)) ? :general :
           squares[1] == -1 ? :trig : squares[1] == 1 ? :hyp : :affine
    # the closed forms below assume real coefficients
    T <: Complex && (kind = :general)
    :(Val($(QuoteNode(kind))))
end
_simplekind(x::MultiVector) = _simplekind(typeof(x))

# x with a scalar component (first) and floating-point coefficients; splits it into the
# scalar s, the coefficients of v and |v|.
@generated function _withscalar(x::MultiVector{CA,T,BI}) where {CA,T,BI}
    S = :(float($T))
    BIs = 1 in BI ? BI : (1, BI...)
    args = map(i -> (k = findfirst(==(i), BI); k === nothing ? :(zero($S)) : :(convert($S, coefficients(x)[$k]))), BIs)
    :(MultiVector{$CA,$S,$BIs,$(length(BIs))}(($(args...),)))
end
# Splits x into y = _withscalar(x), its scalar s, the other coefficients v, |v| and |v|².
# |v| is not differentiated at zero, where the closed forms below are smooth in v but
# sqrt is not.
function _split(x)
    y = _withscalar(x)
    c = coefficients(y)
    v = Base.tail(c)
    r2 = _sumabs2(v, c[1])
    y, c[1], v, iszero(r2) ? zero(r2) : sqrt(r2), r2
end
_sumabs2(::Tuple{}, s) = zero(abs2(s))
_sumabs2(v::Tuple, s) = sum(map(abs2, v))

# The multivector a + b * v in the layout of y, with the coefficient type promoted (e.g. to
# dual numbers when differentiating with respect to an exponent).
function _compose(y::MultiVector{CA,S,BI,K}, a, b, v) where {CA,S,BI,K}
    T = promote_type(S, typeof(a), typeof(b))
    MultiVector{CA,T,BI,K}(ntuple(i -> i == 1 ? convert(T, a) : convert(T, b * v[i-1]), Val(K)))
end

# z in the layout of y, keeping the (promoted) coefficient type of z.
_samelayout(y::MultiVector{CA,S,BI,K}, z::MultiVector{CA,T}) where {CA,S,BI,K,T} =
    _relayout(MultiVector{CA,promote_type(S, T),BI,K}, z)

"""
    log(x::MultiVector)

Principal logarithm of a multivector, the inverse of `exp`: `exp(log(x)) ≈ x`. Rotors,
motors, boosts and other versors are mapped to their generating bivectors, so for example
`exp(t * log(R))` interpolates a rotation. Throws a `DomainError` if the logarithm has no
real value (e.g. for negative scalars, or rotations by exactly π).
"""
log(x::MultiVector) = _log(_simplekind(x), x)
function _log(::Val{:general}, x)
    # versors (rotors, motors, boosts) have closed forms in algebras of up to five generators
    l = _try_log_versor(x)
    l === nothing || return _samelayout(_closed(x, float(eltype(x))), l)
    _matrixfunction(log, x, "log")
end
function _log(::Val{:scalar}, x)
    y, s = _split(x)
    s isa Real && !(s > 0) && throw(DomainError(x, "log of a non-positive scalar has no real value; use complex coefficients"))
    _compose(y, log(s), zero(s), ())
end
function _log(::Val{:trig}, x)
    y, s, v, r = _split(x)
    iszero(r) && s <= 0 && throw(DomainError(x, "log of a non-positive scalar has no real value"))
    iszero(r) && return _compose(y, log(s), inv(s), v)
    _compose(y, log(hypot(s, r)), atan(r, s) / r, v)
end
function _log(::Val{:hyp}, x)
    y, s, v, r, r2 = _split(x)
    s > r || throw(DomainError(x, "log has no real value unless the scalar part exceeds the magnitude of the rest"))
    _compose(y, log(s^2 - r2) / 2, iszero(r) ? inv(s) : atanh(r / s) / r, v)
end
function _log(::Val{:affine}, x)
    y, s, v = _split(x)
    s > 0 || throw(DomainError(x, "log has no real value unless the scalar part is positive"))
    _compose(y, log(s), inv(s), v)
end

"""
    sqrt(x::MultiVector)

Principal square root: `sqrt(x)^2 ≈ x`. For a rotor or motor this is the transformation
"half way". Throws a `DomainError` if there is no real square root.
"""
sqrt(x::MultiVector) = _sqrt(_simplekind(x), x)
function _sqrt(::Val{:general}, x)
    l = _try_log_versor(x)
    l === nothing || return _samelayout(_closed(x, float(eltype(x))), exp(l / 2))
    _matrixfunction(sqrt, x, "sqrt")
end
_sqrt(k::Val, x) = _samelayout(_withscalar(x), exp(log(x) / 2))
function _sqrt(::Val{:scalar}, x)
    y, s = _split(x)
    s isa Real && s < 0 && throw(DomainError(x, "sqrt of a negative scalar has no real value; use complex coefficients"))
    _compose(y, sqrt(s), zero(s), ())
end

"""
    x^n
    x^t

Integer powers by repeated squaring (negative powers use `inv`), and real powers as the
principal value `exp(t * log(x))`, so that for a rotor or motor `R^t` is the same
transformation scaled by `t`.

The result of an integer power is expressed on the smallest basis that contains `x` and is
closed under multiplication, so its type does not depend on `n` (for integer coefficients,
negative powers are floating point).
"""
function ^(x::MultiVector{CA,T}, n::Integer) where {CA,T}
    # the inverse lies in the subalgebra generated by x, so it fits the same closed basis
    n >= 0 && return _power_by_squaring(_closed(x), n)
    base = _closed(x, typeof(inv(one(T))))
    _power_by_squaring(_relayout(typeof(base), inv(x)), -n)
end

# Literal powers like x^-2 would otherwise be rewritten as inv(x)^2.
Base.literal_pow(::typeof(^), x::MultiVector, ::Val{p}) where {p} = x^p

function _power_by_squaring(base::MultiVector, n::Integer)
    result = _relayout(typeof(base), one(base))
    while true
        isodd(n) && (result = _relayout(typeof(base), result * base))
        n >>= 1
        iszero(n) && return result
        base = _relayout(typeof(base), base * base)
    end
end
^(x::MultiVector, t::Real) = _power(_simplekind(x), x, t)
^(x::MultiVector, t::Complex) = _matrixfunction(_MatPow(t), complex(x), "x^t")
function _power(::Val{:general}, x, t)
    l = _try_log_versor(x)
    l === nothing || return _samelayout(_closed(x, float(eltype(x))), exp(t * l))
    _matrixfunction(_MatPow(t), x, "x^t")
end
_power(::Val, x, t) = _samelayout(_withscalar(x), exp(t * log(x)))

# M ↦ M^t as a callable struct, so that AD rules can differentiate with respect to t.
struct _MatPow{T}
    t::T
end
(p::_MatPow)(M) = M^p.t
function _power(::Val{:scalar}, x, t)
    y, s = _split(x)
    s isa Real && !(s > 0 || isinteger(t)) && throw(DomainError(x, "a negative scalar has no real power $t; use complex coefficients"))
    _compose(y, s^t, zero(s), ())
end

"""
    cosh(x::MultiVector)

Hyperbolic cosine, `(exp(x) + exp(-x)) / 2`.
"""
cosh(x::MultiVector) = (exp(x) + exp(-x)) / 2

"""
    sinh(x::MultiVector)

Hyperbolic sine, `(exp(x) - exp(-x)) / 2`.
"""
sinh(x::MultiVector) = (exp(x) - exp(-x)) / 2

"""
    tanh(x::MultiVector)

Hyperbolic tangent, by its power series.
"""
tanh(x::MultiVector) = _matrixfunction(tanh, x, "tanh")

"""
    cos(x::MultiVector)

Cosine, by its power series.
"""
cos(x::MultiVector) = _matrixfunction(cos, x, "cos")

"""
    sin(x::MultiVector)

Sine, by its power series.
"""
sin(x::MultiVector) = _matrixfunction(sin, x, "sin")

"""
    tan(x::MultiVector)

Tangent, by its power series.
"""
tan(x::MultiVector) = _matrixfunction(tan, x, "tan")
