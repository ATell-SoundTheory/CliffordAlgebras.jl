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

# The matrix of y ↦ x * y on the (multiplication-closed) basis of x.
@generated function _lmatrix(x::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    B = _basis(CA)
    stmts = Expr[:(M = zeros(T, $K, $K)), :(c = coefficients(x))]
    for k in 1:K, j in 1:K
        idx, s = _baseproduct(B, BI[k], BI[j])
        iszero(s) && continue
        i = findfirst(==(idx), BI)
        i === nothing && error("internal error: basis $BI is not closed under multiplication")
        push!(stmts, s > 0 ? :(M[$i, $j] += c[$k]) : :(M[$i, $j] -= c[$k]))
    end
    Expr(:block, stmts..., :M)
end

# f(x) for a function f of square matrices, using the left-regular representation.
function _matrixfunction(f, x::MultiVector{CA,T}, name) where {CA,T}
    y = _closed(x, float(T))
    F = f(_lmatrix(y))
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
    S = float(T)
    BIs = 1 in BI ? BI : (1, BI...)
    args = map(i -> (k = findfirst(==(i), BI); k === nothing ? :(zero($S)) : :(convert($S, coefficients(x)[$k]))), BIs)
    :(MultiVector{$CA,$S,$BIs,$(length(BIs))}(($(args...),)))
end
function _split(x)
    y = _withscalar(x)
    c = coefficients(y)
    v = Base.tail(c)
    y, c[1], v, sqrt(sum(abs2, v; init = zero(c[1])))
end
_compose(y, a, b, v) = typeof(y)((a, map(t -> b * t, v)...))

"""
    log(x::MultiVector)

Principal logarithm of a multivector, the inverse of `exp`: `exp(log(x)) ≈ x`. Rotors,
motors, boosts and other versors are mapped to their generating bivectors, so for example
`exp(t * log(R))` interpolates a rotation. Throws a `DomainError` if the logarithm has no
real value (e.g. for negative scalars, or rotations by exactly π).
"""
log(x::MultiVector) = _log(_simplekind(x), x)
_log(::Val{:general}, x) = _matrixfunction(log, x, "log")
function _log(::Val{:scalar}, x)
    y, s = _split(x)
    s isa Real && !(s > 0) && throw(DomainError(x, "log of a non-positive scalar has no real value; use complex coefficients"))
    _compose(y, log(s), zero(s), ())
end
function _log(::Val{:trig}, x)
    y, s, v, r = _split(x)
    iszero(r) && s <= 0 && throw(DomainError(x, "log of a non-positive scalar has no real value"))
    _compose(y, log(hypot(s, r)), iszero(r) ? inv(s) : atan(r, s) / r, v)
end
function _log(::Val{:hyp}, x)
    y, s, v, r = _split(x)
    s > r || throw(DomainError(x, "log has no real value unless the scalar part exceeds the magnitude of the rest"))
    _compose(y, log(s^2 - r^2) / 2, iszero(r) ? inv(s) : atanh(r / s) / r, v)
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
_sqrt(::Val{:general}, x) = _matrixfunction(sqrt, x, "sqrt")
_sqrt(k::Val, x) = _relayout(typeof(_withscalar(x)), exp(log(x) / 2))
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
^(x::MultiVector, t::Complex) = _matrixfunction(M -> M^t, complex(x), "x^t")
_power(::Val{:general}, x, t) = _matrixfunction(M -> M^t, x, "x^t")
_power(::Val, x, t) = _relayout(typeof(_withscalar(x)), exp(t * log(x)))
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
