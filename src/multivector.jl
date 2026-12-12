# MultiVector for CliffordAlgebras.jl

import Base.zero, Base.one, Base.iszero, Base.isone
import Base.==, Base.show, Base.eltype, Base.convert
import Base.getproperty, Base.propertynames, Base.conj
import Base.reverse, Base.~
import Base.hash, Base.isequal

"""
    AbstractMultiVector

Supertype of all multivector types: [`MultiVector`](@ref), which stores coefficients in the
canonical basis of its algebra, and [`BasedMultiVector`](@ref), which presents a
`MultiVector` in a user-defined basis.
"""
abstract type AbstractMultiVector end

"""
    MultiVector{CA,T,BI}

Type for a multivector belonging to the algebra CA<:CliffordAlgebra with vector coefficients of type T.
Coefficients are stored using a sparse coding, and only the coefficients of the basis indices stored in the tuple BI are considered.
"""
struct MultiVector{CA,T,BI,K} <: AbstractMultiVector
    c::NTuple{K,T}
end

"""
    MultiVector(::CliffordAlgebra, BI::NTuple{K,Integer}, c::NTuple{K,Union{Real,Complex}})
    MultiVector(::Type{<:CliffordAlgebra}, BI::NTuple{K,Integer}, c::NTuple{K,Union{Real,Complex}})

Creates a sparse MultiVector with coefficients `c` for the basis indices `BI`.
Indices must be unique and lie within `1:dimension(CA)`; they are sorted if necessary,
with the coefficients permuted accordingly.
"""
function MultiVector(
    ::Type{CA},
    BI::NTuple{K,<:Integer},
    c::NTuple{K,_Scalar},
) where {CA<:CliffordAlgebra,K}
    @assert K > 0
    c = promote(c...)
    d = dimension(CA)
    all(i -> 1 <= i <= d, BI) || throw(ArgumentError("Basis indices must lie in 1:$d, got $BI."))
    allunique(BI) || throw(ArgumentError("Basis indices must be unique, got $BI."))
    Tc = eltype(c)
    if issorted(BI)
        MultiVector{CA,Tc,convert(NTuple{K,Int}, BI),K}(c)
    else
        p = sortperm(collect(BI))
        MultiVector{CA,Tc,convert(NTuple{K,Int}, BI[p]),K}(convert(NTuple{K,Tc}, c[p]))
    end
end

MultiVector(ca::CliffordAlgebra, BI::NTuple{K,<:Integer}, c::NTuple{K,_Scalar}) where {K} =
    MultiVector(typeof(ca), BI, c)

"""
    MultiVector(::CliffordAlgebra, a::Union{Real,Complex})
    MultiVector(::Type{<:CliffordAlgebra}, a::Union{Real,Complex})

Creates a MultiVector from the number a with only a scalar component. The internal storage type of the MultiVector is the type of a.
"""
function MultiVector(::Type{CA}, a::T) where {CA<:CliffordAlgebra,T<:_Scalar}
    BI = (1,)
    K = 1
    MultiVector{CA,T,BI,K}((a,))
end
MultiVector(ca::CA, a::T) where {CA<:CliffordAlgebra,T<:_Scalar} = MultiVector(CA, a)

"""
    MultiVector(::CliffordAlgebra, v::NTuple{N,T}) where {N,T<:Union{Real,Complex}}
    MultiVector(::Type{<:CliffordAlgebra}, v::NTuple{N,T}) where {N,T<:Union{Real,Complex}}

Creates a MultiVector by converting the provided vector v to a 1-vector. The internal storage type of the MultiVector is T.
"""
function MultiVector(::Type{CA}, v::NTuple{N,_Scalar}) where {CA<:CliffordAlgebra,N}
    @assert N == order(CA) "Dimension count mismatch."
    MultiVector(CA, Tuple(2:N+1), promote(v...))
end

MultiVector(ca::CA, v::NTuple{N,_Scalar}) where {CA<:CliffordAlgebra,N} =
    MultiVector(CA, v)

zero(::Type{<:MultiVector{CA,T}}) where {CA,T} = MultiVector(CA, zero(T))
zero(mv::MultiVector) = zero(typeof(mv))

one(::Type{<:MultiVector{CA,T}}) where {CA,T} = MultiVector(CA, one(T))
one(mv::MultiVector) = one(typeof(mv))

iszero(mv::MultiVector) = all(iszero.(coefficients(mv)))
isone(mv::MultiVector) =
    baseindices(mv)[1] == 1 &&
    isone(coefficients(mv)[1]) &&
    all(iszero.(coefficients(mv)[2:end]))

    
(==)(a::MultiVector, b::MultiVector) = false

(==)(a::MultiVector{CA,Ta,BI}, b::MultiVector{CA,Tb,BI}) where {CA,Ta,Tb,BI} = coefficients(a) == coefficients(b)

(==)(a::MultiVector{CA}, b::_Scalar) where CA = a == MultiVector(CA, b)
(==)(a::_Scalar, b::MultiVector) = b == a

"""
    isequal(a::MultiVector, b::MultiVector)

Equality for hashing/Set/Dict usage. Requires the same algebra type and `isequal`
coefficients for every basis element; basis elements absent from the sparse
representation are treated as zero. Like `isequal` for numbers, `NaN` is equal to itself
and `-0.0` differs from `0.0`. A MultiVector with only a scalar part is `isequal` to that
real number. For approximate comparison, use `isapprox`.
"""
function isequal(a::MultiVector{CA}, b::MultiVector{CA}) where {CA}
    for i in union(baseindices(a), baseindices(b))
        isequal(coefficient(a, i), coefficient(b, i)) || return false
    end
    true
end
isequal(::MultiVector, ::MultiVector) = false
isequal(a::MultiVector{CA}, b::_Scalar) where {CA} = isequal(a, MultiVector(CA, b))
isequal(a::_Scalar, b::MultiVector) = isequal(b, a)

const _multivector_hash_seed = UInt === UInt64 ? 0x6d3c1f0e2a9b4c57 : 0x2a9b4c57

"""
    hash(mv::MultiVector, h::UInt)

Hash consistent with `isequal`: coefficients that are `isequal` to zero are ignored,
and a MultiVector with only a scalar part hashes like that scalar.
"""
function hash(mv::MultiVector{CA,T,BI}, h::UInt) where {CA,T,BI}
    c = coefficients(mv)
    isscalar = all(k -> BI[k] == 1 || isequal(c[k], zero(T)), eachindex(c))
    isscalar && return hash(scalar(mv), h)
    h = hash(CA, hash(_multivector_hash_seed, h))
    for k in eachindex(c)
        if !isequal(c[k], zero(T))
            h = hash(c[k], hash(BI[k], h))
        end
    end
    h
end


"""
    coefficients(::MultiVector)

Returns the sparse coefficients of the MultiVector.
"""
coefficients(mv::MultiVector) = getfield(mv,:c)


"""
    coefficient(::MultiVector, n::Integer)

Returns the multivector coefficients for the n-th basis vector. Returns 0 if n is out of bounds.
"""
function coefficient(mv::MultiVector{CA,T}, idx::Integer) where {CA,T}
    n = findfirst(isequal(idx), baseindices(mv))
    if isnothing(n) 
        return zero(T)
    else
        return getfield(mv,:c)[n]
    end
end


"""
    coefficient(::MultiVector, s::Symbol)

Returns the multivector coefficients for the basis vector belonging to the symbol s. Returns 0 if the symbol is not a valid basis symbol.
"""
function coefficient(mv::MultiVector{CA,T}, sym::Symbol) where {CA,T}
    idx = _baseindex(CA, sym)
    iszero(idx) ? zero(T) : coefficient(mv, idx)
end


"""
    algebra(::MultiVector)
    algebra(::Type{<:MultiVector})

Returns the CliffordAlgebra instance to which the MultiVector belongs.
"""
algebra(::Type{<:MultiVector{CA}}) where {CA} = CA.instance
algebra(mv::MultiVector) = algebra(typeof(mv))


"""
    Algebra(::MultiVector)
    Algebra(::Type{<:MultiVector})

Returns the CliffordAlgebra type to which the MultiVector belongs.
"""
Algebra(::Type{<:MultiVector{CA}}) where {CA} = CA
Algebra(mv::MultiVector) = Algebra(typeof(mv))


eltype(::Type{<:MultiVector{CA,T}}) where {CA,T} = T
eltype(mv::MultiVector) = eltype(typeof(mv))


"""
    baseindices(::MultiVector)
    baseindices(::Type{<:MultiVector})

Returns the indices for the sparse MultiVector basis.
"""
baseindices(::Type{<:MultiVector{CA,T,BI}}) where {CA,T,BI} = BI
baseindices(mv::MultiVector) = baseindices(typeof(mv))

# Defined after the accessors its generator uses.
@generated function (==)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA}
    bia = baseindices(a)
    bib = baseindices(b)
    bi = union(bia,bib)
    cond = foldr( (exl,exr) -> Expr(:&&, exl, exr), (
        begin
            ka = findfirst(isequal(i), bia)
            kb = findfirst(isequal(i), bib)
            if isnothing(ka)
                :(iszero(cb[$kb]))
            elseif isnothing(kb)
                :(iszero(ca[$ka]))
            else
                :(ca[$ka] == cb[$kb])
            end
        end
        for i in bi
    ))
    quote
        ca = coefficients(a)
        cb = coefficients(b)
        return $cond    
    end
end

convert(T::Type{<:_Scalar}, mv::MultiVector{CA,Tmv,(1,),1}) where {CA,Tmv} =
    convert(T, coefficients(mv)[1])

function convert(T::Type{<:_Scalar}, mv::MultiVector{CA,Tmv,BI}) where {CA,Tmv,BI}
    if BI[1] == 1
        if all(iszero.(coefficients(mv)[2:end]))
            convert(T, coefficients(mv)[1])
        else
            throw(InexactError(:convert, T, mv))
        end
    else
        if all(iszero.(coefficients(mv)))
            zero(T)
        else
            throw(InexactError(:convert, T, mv))
        end
    end
end

"""
    scalar(mv::MultiVector)

Returns the scalar component of the multivector. The result if of the internal storage type eltype(mv).
"""
function scalar(mv::MultiVector{CA,T,BI}) where {CA,T,BI}
    if BI[1] == 1
        coefficients(mv)[1]
    else
        zero(T)
    end
end


"""
    prune(::MultiVector ; rtol = 1e-8 )

Returns a new MultiVector with all basis vectors removed from the sparse basis whose coefficients fall below the relative magnitude threshold.
This function is not type stable, because the return type depends on the sparse basis.
"""
function prune(mv::MultiVector; rtol = 1e-8)
    threshold = rtol * maximum(abs, coefficients(mv))
    selector = findall(c -> abs(c) > threshold, coefficients(mv))
    if isempty(selector)
        zero(mv)
    else
        MultiVector(Algebra(mv), baseindices(mv)[selector], coefficients(mv)[selector])
    end
end

"""
    extend(::MultiVector)

Returns a new MultiVector with a non-sparse coefficient coding. This can be useful to manage type stability.
"""
@generated function extend(mv::MultiVector{CA,T}) where {CA,T}
    bi = baseindices(mv)
    d = dimension(CA)
    T = eltype(mv)
    bexpr = Expr(:tuple)
    cexpr = Expr(:tuple)
    for k = 1:d
        push!(bexpr.args, k)
        n = findfirst(isequal(k), bi)
        if isnothing(n)
            push!(cexpr.args, :(zero($T)))
        else
            push!(cexpr.args, :(coefficients(mv)[$n]))
        end
    end
    K = length(bexpr.args)
    :(@inbounds MultiVector{CA, $T, $bexpr, $K}($cexpr))
end


"""
    grade(::MultiVector, k::Integer)

Projects the MultiVector onto the k-vectors.
"""
function grade(mv::MultiVector, k::Integer)
    ca = algebra(mv)
    selector = findall(isequal(k), map(i -> basegrade(ca, i), baseindices(mv)))
    if isempty(selector)
        zero(mv)
    else
        MultiVector(Algebra(mv), baseindices(mv)[selector], coefficients(mv)[selector])
    end
end


"""
    maxgrade(::MultiVector ; rtol = 1e-8)

Projects the MultiVector onto the subspace of the largest grade with non-vanishing norm.
Coefficients whose magnitude is at most `rtol` times the largest coefficient magnitude are ignored.
Returns a tuple of the resulting multivector and its grade; a zero MultiVector yields `(zero(mv), 0)`.
"""
maxgrade(mv::MultiVector; rtol = 1e-8) = _extremalgrade(maximum, mv, rtol)


"""
    mingrade(::MultiVector ; rtol = 1e-8)

Projects the MultiVector onto the subspace of the smallest grade with non-vanishing norm.
Coefficients whose magnitude is at most `rtol` times the largest coefficient magnitude are ignored.
Returns a tuple of the resulting multivector and its grade; a zero MultiVector yields `(zero(mv), 0)`.
"""
mingrade(mv::MultiVector; rtol = 1e-8) = _extremalgrade(minimum, mv, rtol)

function _extremalgrade(reducer, mv::MultiVector, rtol)
    ca = algebra(mv)
    threshold = rtol * maximum(abs, coefficients(mv))
    grades = [basegrade(ca, i) for (i, c) in zip(baseindices(mv), coefficients(mv)) if abs(c) > threshold]
    isempty(grades) && return zero(mv), 0
    k = reducer(grades)
    grade(mv, k), k
end



"""
    isgrade(::MultiVector, k::Integer)

Returns true if the MultiVector is of grade k, false if not.
"""
function isgrade(mv::MultiVector, k::Integer)
    ca = algebra(mv)
    all(basegrade(ca,i) == k || iszero(coefficients(mv)[n]) for (n,i) in enumerate(baseindices(mv)))
end


"""
    even(::MultiVector)

Returns the even grade projection of the MultiVector.
"""
even(mv::MultiVector) = _parityselect(mv, Val(false))

"""
    odd(::MultiVector)

Returns the odd grade projection of the MultiVector.
"""
odd(mv::MultiVector) = _parityselect(mv, Val(true))

# The components of mv with odd (or even) grade, or the scalar zero if there are none.
@generated function _parityselect(mv::MultiVector{CA,T,BI,K}, ::Val{oddgrades}) where {CA,T,BI,K,oddgrades}
    B = _basis(CA)
    keep = [k for k in 1:K if isodd(_basegrade(B, BI[k])) == oddgrades]
    isempty(keep) && return :(MultiVector(CA, zero(T)))
    :(MultiVector{CA,T,$(BI[keep]),$(length(keep))}(($((:(coefficients(mv)[$k]) for k in keep)...),)))
end

"""
    grin(mv::MultiVector)

Returns the grade involution of the MultiVector, i.e. even(mv) - odd(mv).
"""
grin(mv::MultiVector) = _signflip(mv, Val(:grin))

# mv with the signs of its components flipped according to the grade involution (:grin),
# reversion (:reverse), or for the grades in the tuple op.
@generated function _signflip(mv::MultiVector{CA,T,BI,K}, ::Val{op}) where {CA,T,BI,K,op}
    B = _basis(CA)
    sign(i) = op === :grin ? (isodd(_basegrade(B, i)) ? -1 : 1) :
              op === :reverse ? _basereverse(B, i) : (_basegrade(B, i) in op ? -1 : 1)
    args = [sign(BI[k]) > 0 ? :(c[$k]) : :(-c[$k]) for k in 1:K]
    :(c = coefficients(mv); MultiVector{CA,T,BI,K}(($(args...),)))
end

"""
    dual(mv::MultiVector)

Returns the Poincaré dual of the MultiVector: the linear map that sends every basis blade to
its complementary basis blade with a positive sign. It is an involution,
`dual(dual(mv)) == mv`, and independent of the metric (so it also works in degenerate
algebras). For the basis blades in the first half of the basis, `b ∧ dual(b)` is the
pseudoscalar; for those in the second half, `dual(b) ∧ b` is. In odd dimensions both hold
for all blades.

For a complement with one convention for all blades, use [`right_complement`](@ref)
(`b ∧ right_complement(b) == pseudoscalar`) or [`left_complement`](@ref); for the
metric (Hodge) dual, use [`hodge`](@ref).
"""
@inline function dual(mv::MultiVector)
    MV = typeof_dual(mv)
    MV(Base.reverse(coefficients(mv)))
end

@generated function typeof_dual(::MultiVector{CA, T, BI,K}) where {CA, T, BI, K}
    DualBI = dimension(CA) + 1 .- Base.reverse(BI)
    :(MultiVector{$CA,$T,$DualBI,$K})
end

# Complement with per-blade signs: `right` gives b ∧ c(b) = I, otherwise c(b) ∧ b = I.
function _complement_expr(CA, T, BI, K, right::Bool)
    B = _basis(CA)
    d = dimension(CA)
    signs = map(BI) do i
        j = d + 1 - i
        idx, s = right ? _baseproduct(B, i, j) : _baseproduct(B, j, i)
        idx == d && abs(s) == 1 || error("internal error: blades $i and $j are not complementary")
        s
    end
    args = [signs[k] > 0 ? :(c[$k]) : :(-c[$k]) for k in K:-1:1]
    DualBI = d + 1 .- Base.reverse(BI)
    :(c = coefficients(mv); MultiVector{$CA,$T,$DualBI,$K}(($(args...),)))
end

"""
    right_complement(mv::MultiVector)

The right complement: the linear map with `b ∧ right_complement(b) == pseudoscalar` for every
basis blade `b`. It is independent of the metric, and [`left_complement`](@ref) is its
inverse.
"""
@generated right_complement(mv::MultiVector{CA,T,BI,K}) where {CA,T,BI,K} = _complement_expr(CA, T, BI, K, true)

"""
    left_complement(mv::MultiVector)

The left complement: the linear map with `left_complement(b) ∧ b == pseudoscalar` for every
basis blade `b`, and the inverse of [`right_complement`](@ref).
"""
@generated left_complement(mv::MultiVector{CA,T,BI,K}) where {CA,T,BI,K} = _complement_expr(CA, T, BI, K, false)

"""
    hodge(mv::MultiVector)

The Hodge dual `⋆A = reverse(A) * pseudoscalar`, which satisfies
`A ∧ hodge(B) == scalar(A * reverse(B)) * pseudoscalar` for multivectors `A`, `B` of the
same grade. Unlike the complements it depends on the metric: in degenerate algebras it
maps blades containing a null basis vector to zero.
"""
hodge(mv::MultiVector{CA}) where {CA} = reverse(mv) * pseudoscalar(CA)

"""
    reverse(::MultiVector)

Returns the MultiVector that has all the basis vector products reversed.
"""
@inline reverse(mv::MultiVector) = _signflip(mv, Val(:reverse))

"""
    ~a
    (~)(::MultiVector)

Returns the reversed MultiVector reverse(a).
"""
(~)(mv::MultiVector) = reverse(mv)


"""
    conj(mv::MultiVector)

Return the conjugate of the MultiVector, i.e. reverse(grin(mv)).
"""
conj(mv::MultiVector) = reverse(grin(mv))


"""
    real(mv::MultiVector)

The multivector of the real parts of the coefficients.
"""
Base.real(mv::MultiVector) = map_coefficients(real, mv)

"""
    imag(mv::MultiVector)

The multivector of the imaginary parts of the coefficients.
"""
Base.imag(mv::MultiVector) = map_coefficients(imag, mv)

"""
    complex(mv::MultiVector)

The multivector with the coefficients converted to complex numbers.
"""
Base.complex(mv::MultiVector) = map_coefficients(complex, mv)

"""
    basevector(::CliffordAlgebra, n::Integer)
    basevector(::Type{<:CliffordAlgebra}, n::Integer)

Returns the n-th basis MultiVector of the given CliffordAlgebra.
"""
basevector(CA::Type{<:CliffordAlgebra}, n::Integer) = MultiVector(CA, (n,), (1,))
basevector(ca::CliffordAlgebra, n::Integer) = basevector(typeof(ca), n)


"""
    basevector(::CliffordAlgebra, name::Symbol)
    basevector(::Type{<:CliffordAlgebra}, name::Symbol)

Returns the basis MultiVector with the specified name from the given Clifford Algebra.
"""
function basevector(CA::Type{<:CliffordAlgebra}, name::Symbol)
    baseindex = _baseindex(CA, name)
    if iszero(baseindex)
        error("Algebra does not have a basis element ", name)
    end
    basevector(CA, baseindex)
end

basevector(ca::CliffordAlgebra, name::Symbol) = basevector(typeof(ca), name)

propertynames(ca::CliffordAlgebra) = Tuple(_basis(typeof(ca)).symbols)
propertynames(mv::MultiVector) = propertynames(algebra(mv))


function getproperty(ca::CliffordAlgebra, name::Symbol)
    basevector(ca, name)
end


function getproperty(mv::MultiVector, name::Symbol)
    baseindex = _baseindex(Algebra(mv), name)
    if iszero(baseindex)
        error("Algebra does not have a basis element ", name)
    end
    storageindex = findfirst(isequal(baseindex), baseindices(mv))
    if isnothing(storageindex)
        return zero(eltype(mv))
    else
        return coefficients(mv)[storageindex]
    end
end


"""
    pseudoscalar(::CliffordAlgebra)
    pseudoscalar(::Type{<:CliffordAlgebra})

Returns the pseudoscalar of the given algebra.
"""
pseudoscalar(CA::Type{<:CliffordAlgebra}) = MultiVector(CA, (dimension(CA),), (1,))
pseudoscalar(ca::CliffordAlgebra) = pseudoscalar(typeof(ca))

"""
    vector(::MultiVector)

Returns the non-sparse vector representation of the MutliVector.
"""
function vector(mv::MultiVector)
    ca = algebra(mv)
    d = dimension(ca)
    T = eltype(mv)
    V = zeros(T, d)
    V[collect(baseindices(mv))] .= coefficients(mv)
    V
end


"""
    matrix(::MultiVector)

Returns the matrix algebra representation of the MultiVector.
"""
function matrix(mv::MultiVector)
    ca = algebra(mv)
    d = dimension(ca)
    T = eltype(mv)
    M = zeros(T, d, d)
    for (c, b) in zip(coefficients(mv), baseindices(mv))
        for bi = 1:d
            (bo, mc) = baseproduct(ca, b, bi)
            M[bo, bi] += c * mc
        end
    end
    M
end
