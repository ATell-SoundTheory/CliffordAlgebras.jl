#=
Integration with Julia's number types: promotion and conversion between multivector layouts
and with scalars, magnitudes, normalization, float conversion and fused multiply-add.
=#

import Base: promote_rule, convert, abs, abs2, float, muladd
import LinearAlgebra: normalize

# Multivectors of the same algebra promote to the union of their basis indices, so that
# e.g. `[e1, e1e2]` is a concretely typed vector.
@generated function promote_rule(::Type{MultiVector{CA,T1,B1,K1}}, ::Type{MultiVector{CA,T2,B2,K2}}) where {CA,T1,B1,K1,T2,B2,K2}
    BI = Tuple(sort!(union(collect(B1), collect(B2))))
    :(MultiVector{CA,promote_type(T1, T2),$BI,$(length(BI))})
end
promote_rule(::Type{MultiVector{CA,T,BI,K}}, ::Type{S}) where {CA,T,BI,K,S<:_Scalar} =
    promote_rule(MultiVector{CA,T,BI,K}, MultiVector{CA,S,(1,),1})

"""
    convert(::Type{<:MultiVector}, x)

Converts a multivector of the same algebra (or a scalar) to the given layout and coefficient
type. Throws an `InexactError` if `x` has nonzero components that the target layout cannot
store.
"""
function convert(::Type{MultiVector{CA,T,BI,K}}, x::MultiVector{CA}) where {CA,T,BI,K}
    _fits(x, Val(BI)) || throw(InexactError(:convert, MultiVector{CA,T,BI,K}, x))
    _relayout(MultiVector{CA,T,BI,K}, x)
end
convert(::Type{MultiVector{CA,T,BI,K}}, x::MultiVector{CA,T,BI,K}) where {CA,T,BI,K} = x
convert(::Type{MultiVector{CA,T,BI,K}}, s::_Scalar) where {CA,T,BI,K} = convert(MultiVector{CA,T,BI,K}, MultiVector(CA, s))

# Whether all nonzero components of x lie in the layout BI.
@generated function _fits(x::MultiVector{CA,T,BIx}, ::Val{BI}) where {CA,T,BIx,BI}
    outside = [k for (k, i) in enumerate(BIx) if !(i in BI)]
    isempty(outside) && return true
    Expr(:&&, map(k -> :(iszero(coefficients(x)[$k])), outside)...)
end

# Multivectors broadcast as scalars, e.g. `R .≀ points` applies R to every point.
Base.broadcastable(x::AbstractMultiVector) = Ref(x)

# Default tolerance of isapprox for arrays of multivectors.
Base.rtoldefault(::Type{<:MultiVector{CA,T}}, ::Type{<:MultiVector{CA,S}}, atol::Real) where {CA,T,S} =
    Base.rtoldefault(real(T), real(S), atol)

"""
    abs2(x::MultiVector)

The squared magnitude `scalar(x * reverse(x))`, the same as [`norm_sqr`](@ref). It can be
negative (or complex) in algebras with an indefinite metric.
"""
abs2(x::MultiVector) = norm_sqr(x)

"""
    abs(x::MultiVector)

The magnitude `√|scalar(x * reverse(x))|` as a nonnegative real number; for vectors of a
Euclidean algebra, their length.
"""
abs(x::MultiVector) = sqrt(abs(norm_sqr(x)))

"""
    normalize(x::MultiVector)

`x / abs(x)`, e.g. a unit vector or a normalized rotor. Throws a `DomainError` if
`abs(x)` is zero (null vectors, nilpotent elements).
"""
function normalize(x::MultiVector)
    a = abs(x)
    iszero(a) && throw(DomainError(x, "cannot normalize a multivector of zero magnitude"))
    x / a
end

"""
    float(x::MultiVector)

The multivector with floating-point coefficients.
"""
float(x::MultiVector) = map_coefficients(float, x)

"""
    muladd(s, x::MultiVector, y::MultiVector)
    muladd(x::MultiVector, s, y::MultiVector)

`s * x + y` for a scalar `s`, computed in one pass (with `muladd` on the coefficients).
"""
@generated function muladd(s::S, x::MultiVector{CA,Tx,Bx}, y::MultiVector{CA,Ty,By}) where {S<:_Scalar,CA,Tx,Bx,Ty,By}
    BI = Tuple(sort!(union(collect(Bx), collect(By))))
    T = :(promote_type($S, $Tx, $Ty))
    args = map(BI) do i
        kx, ky = findfirst(==(i), Bx), findfirst(==(i), By)
        kx === nothing ? :(convert($T, coefficients(y)[$ky])) :
        ky === nothing ? :(convert($T, s * coefficients(x)[$kx])) :
        :(muladd(s, coefficients(x)[$kx], coefficients(y)[$ky]))
    end
    :(MultiVector{CA,$T,$BI,$(length(BI))}(($(args...),)))
end
muladd(x::MultiVector{CA}, s::_Scalar, y::MultiVector{CA}) where {CA} = muladd(s, x, y)
