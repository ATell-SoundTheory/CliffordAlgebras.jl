# MultiVector arithmetic for CliffordAlgebras.jl

import Base.+, Base.-, Base.*, Base./, Base.\, Base.//
import Base.inv, Base.adjoint, Base.exp
using LinearAlgebra
# `⋅` is LinearAlgebra's dot (`⋅ === dot`); extending it avoids a name clash when both packages are loaded.
import LinearAlgebra: norm, ⋅
# Julia <= 1.6 does not define LinearAlgebra.norm_sqr; conditionally import or define a stub
if isdefined(LinearAlgebra, :norm_sqr)
    import LinearAlgebra: norm_sqr
else
    # Define a local function symbol so our methods below compile on 1.6
    function norm_sqr end
end
import LinearAlgebra.SingularException
@generated function (+)(a::MultiVector{CA,Ta}, b::MultiVector{CA,Tb}) where {CA,Ta,Tb}
    d = dimension(CA)
    acc_a = [Int(0) for n = 1:d]
    acc_b = [Int(0) for n = 1:d]
    bi_a = baseindices(a)
    bi_b = baseindices(b)
    acc_a[collect(bi_a)] = 1:length(bi_a)
    acc_b[collect(bi_b)] = 1:length(bi_b)
    BI = Tuple(findall(map( (a,b) -> !iszero(a) || !iszero(b), acc_a, acc_b)))
    K = length(BI)
    # Type computations on T are emitted rather than evaluated here: generators run in the
    # world of their definition and cannot see methods of later packages (e.g. ForwardDiff).
    T = :(promote_type($Ta, $Tb))
    if iszero(K)
        return :(MultiVector(Algebra(a), zero($T)))
    end
    coeffs = (
        iszero(acc_a[n]) ? :(coefficients(b)[$(acc_b[n])]) :
        iszero(acc_b[n]) ? :(coefficients(a)[$(acc_a[n])]) : :(coefficients(a)[$(acc_a[n])] + coefficients(b)[$(acc_b[n])]) for
        n in BI
    )
    coeffsexpr = Expr(:tuple, (:(convert($T, $c)) for c in coeffs)...)
    Expr(:block, Expr(:meta, :inline), :(@inbounds MultiVector{$CA,$T,$BI,$K}($coeffsexpr)))
end

(+)(a::_Scalar, b::MultiVector{CA}) where {CA} = MultiVector(CA, a) + b
(+)(a::MultiVector{CA}, b::_Scalar) where {CA} = a + MultiVector(CA, b)

@inline (-)(a::MultiVector) = map_coefficients(-, a)
@inline (-)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = a + (-b)
(-)(a::_Scalar, b::MultiVector) = a + (-b)
(-)(a::MultiVector, b::_Scalar) = a + (-b)


# Products with more terms than this are evaluated by a loop over a constant index
# table instead of an unrolled expression, which keeps compile time bounded.
const _UNROLL_LIMIT = 1024

# Unrolled products with at most this many terms are inlined into the caller. This lets
# the compiler drop coefficients the caller never uses, e.g. in `scalar(a * b * c)`.
const _INLINE_LIMIT = 128

"""
    _ProductTable

Index table for a bilinear product: the terms of output coefficient `n` are
`coeff[t] * a[ia[t]] * b[ib[t]]` for `t in offsets[n]:offsets[n+1]-1`.
"""
struct _ProductTable
    offsets::Vector{Int}
    ia::Vector{Int}
    ib::Vector{Int}
    coeff::Vector{Int}
end

function _apply_table(::Type{T}, ::Val{K}, tab::_ProductTable, ca::Tuple, cb::Tuple) where {T,K}
    out = Vector{T}(undef, K)
    @inbounds for n in 1:K
        first = tab.offsets[n]
        s = tab.coeff[first] * ca[tab.ia[first]] * cb[tab.ib[first]]
        for t in (first + 1):(tab.offsets[n+1] - 1)
            s += tab.coeff[t] * ca[tab.ia[t]] * cb[tab.ib[t]]
        end
        out[n] = s
    end
    NTuple{K,T}(out)
end

# Emits the code for a bilinear product whose output coefficient at basis index n is the
# sum over acc[n] of (ka, kb, coeff) terms coeff * a[ka] * b[kb].
function _emit_bilinear(@nospecialize(a::Type), @nospecialize(b::Type), acc::Vector{Vector{NTuple{3,Int}}})
    BI = Tuple(findall(!isempty, acc))
    K = length(BI)
    T = :(promote_type($(eltype(a)), $(eltype(b))))
    CA = Algebra(a)
    if iszero(K)
        return :(MultiVector(Algebra(a), zero($T)))
    end
    nterms = sum(n -> length(acc[n]), BI)
    if nterms > _UNROLL_LIMIT
        offsets = cumsum(vcat(1, [length(acc[n]) for n in BI]))
        terms = reduce(vcat, [acc[n] for n in BI])
        tab = _ProductTable(offsets, getindex.(terms, 1), getindex.(terms, 2), getindex.(terms, 3))
        return :(MultiVector{$CA,$T,$BI,$K}(_apply_table($T, Val($K), $tab, coefficients(a), coefficients(b))))
    end
    coeffs = (
        Expr(
            :call,
            :+,
            (:($(tup[3]) * coefficients(a)[$(tup[1])] * coefficients(b)[$(tup[2])]) for tup in acc[n])...,
        ) for n in BI
    )
    coeffsexpr = Expr(:tuple, (:(convert($T, $c)) for c in coeffs)...)
    body = :(@inbounds MultiVector{$CA,$T,$BI,$K}($coeffsexpr))
    nterms <= _INLINE_LIMIT ? Expr(:block, Expr(:meta, :inline), body) : body
end

function generatefilteredprod(@nospecialize(a::Type), @nospecialize(b::Type), filter::Symbol)
    B = _basis(Algebra(a))::_Basis
    d = length(B.masks)
    acc = [NTuple{3,Int}[] for n = 1:d]
    for (ka, base_a) in enumerate(baseindices(a)), (kb, base_b) in enumerate(baseindices(b))
        baseidx, coeff = _baseproduct(B, base_a, base_b)
        leftgrade = _basegrade(B, base_a)
        rightgrade = _basegrade(B, base_b)
        productgrade = _basegrade(B, baseidx)
        keep = if filter === :geometric
            true
        elseif filter === :exterior
            productgrade == leftgrade + rightgrade
        elseif filter === :rightcontraction
            productgrade == leftgrade - rightgrade
        elseif filter === :leftcontraction
            productgrade == rightgrade - leftgrade
        elseif filter === :fatdot
            productgrade == abs(leftgrade - rightgrade)
        elseif filter === :scalar
            iszero(productgrade)
        else
            error("unknown filter.")
        end
        if !iszero(coeff) && keep
            push!(acc[baseidx], (ka, kb, coeff))
        end
    end
    _emit_bilinear(a, b, acc)
end

@generated function geometricprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :geometric)
end

@generated function exteriorprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :exterior)
end

@generated function leftcontractionprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :leftcontraction)
end

@generated function rightcontractionprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :rightcontraction)
end

@generated function fatdotprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :fatdot)
end

@generated function scalarprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb},
) where {CA,Ta,Tb}
    generatefilteredprod(a, b, :scalar)
end


"""
    a * b

Compute the geometric product of multivectors `a` and `b`.

The geometric product is the fundamental operation in Clifford algebra, combining
the inner and outer products. It encodes both the magnitude and orientation
relationships between multivectors.

# Mathematical Definition
The geometric product decomposes as:
```
a * b = a·b + a∧b
```
where `·` is the inner product and `∧` is the exterior product.

# Properties
- Associative: `(a * b) * c = a * (b * c)`
- Distributive: `a * (b + c) = a * b + a * c`
- Generally non-commutative: `a * b ≠ b * a` in general
- For vectors: `u * v = u·v + u∧v`

# Special Cases
- Parallel vectors: `u * v = u·v` (pure scalar)
- Orthogonal vectors: `u * v = u∧v` (pure bivector)
- Same vector: `v * v = |v|²` (squared magnitude)

# Examples
```julia
cl3 = CliffordAlgebra(3)
e1, e2 = cl3.e1, cl3.e2

# Vector geometric product
u = 2*e1 + 3*e2
v = 4*e1 + 5*e2
result = u * v  # Returns scalar part (dot) + bivector part (wedge)

# Basis vector products
e1 * e1  # Returns 1 (squares to +1 in Euclidean signature)
e1 * e2  # Returns e1e2 (creates bivector)
e2 * e1  # Returns -e1e2 (anticommutative for orthogonal vectors)
```

See also: [`∧`](@ref), [`⋅`](@ref), [`⨼`](@ref), [`⨽`](@ref)
"""
@inline (*)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = geometricprod(a, b)
@inline (*)(a::_Scalar, b::MultiVector) = mul_with_scalar(a,b)
@inline (*)(a::MultiVector, b::_Scalar) = mul_with_scalar(b,a)

@inline function map_coefficients(f, mv::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    new_coeffs = map(f, coefficients(mv))
    T_new = eltype(new_coeffs)
    MultiVector{CA,T_new, BI, K}(new_coeffs)
end

@inline function mul_with_scalar(s::_Scalar,mv::MultiVector)
    map_coefficients(x->s*x,mv)
end

"""
    a // b

Divides the coefficients of the MultiVector `a` by `b` using exact rational division, e.g.
`(cl.e1 - cl.e2) // 2` has `Rational` coefficients. Requires integer or rational coefficients.
"""
(//)(a::MultiVector, b::Union{Integer,Rational}) = map_coefficients(x -> x // b, a)

"""
    a ∧ b

Compute the exterior (wedge) product of multivectors `a` and `b`.

The exterior product is anti-commutative and associative, creating higher-grade elements.
It represents the "oriented volume" spanned by the input multivectors.

# Properties
- Anti-commutative: `a ∧ b = -b ∧ a`
- Associative: `(a ∧ b) ∧ c = a ∧ (b ∧ c)`
- Nilpotent: `a ∧ a = 0` for any multivector
- Grade additive: `grade(a ∧ b) = grade(a) + grade(b)` (for homogeneous multivectors)

# Examples
```julia
cl3 = CliffordAlgebra(3)
e1, e2, e3 = cl3.e1, cl3.e2, cl3.e3

# Vector exterior products create bivectors (oriented areas)
e1 ∧ e2  # Creates the e1e2 bivector

# Bivector ∧ vector creates trivector (oriented volume) 
(e1 ∧ e2) ∧ e3  # Creates the e1e2e3 trivector (pseudoscalar)

# Self-exterior is always zero
e1 ∧ e1  # Returns 0
```

See also: [`⋅`](@ref), [`⨼`](@ref), [`⨽`](@ref), [`*`](@ref)
"""
@inline (∧)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = exteriorprod(a, b)
(∧)(a::MultiVector{CA}, b::_Scalar) where {CA} = mul_with_scalar(b,a)
(∧)(a::_Scalar, b::MultiVector{CA}) where {CA} = mul_with_scalar(a,b)
(∧)(a::_Scalar, b::_Scalar) = a * b


"""
    a ⋅ b

Compute the "fat dot" product between multivectors `a` and `b`.

This extends `LinearAlgebra.⋅` (an alias of `LinearAlgebra.dot`), so `⋅` can be used
together with LinearAlgebra. Note that for multivectors `dot(a, b)` therefore also returns
the fat dot product, which is a multivector rather than a scalar inner product.

The fat dot product is the symmetric part of the geometric product, extracting
components where the grade difference is minimized. It's related to the 
generalized inner product in geometric algebra.

# Mathematical Definition
For homogeneous multivectors of grades p and q:
```
a ⋅ b = ⟨ab⟩_{|p-q|}
```

# Properties
- Symmetric: `a ⋅ b = b ⋅ a`
- Linear in both arguments
- Grade selective: extracts the |grade(a) - grade(b)| part

# Examples
```julia
cl3 = CliffordAlgebra(3)
e1, e2 = cl3.e1, cl3.e2

# Vector dot product gives scalar
v1 = e1 + e2
v2 = 2*e1 + 3*e2
scalar_part = v1 ⋅ v2  # Returns 5.0 (the scalar part)

# Mixed grade operations
bivector = e1 ∧ e2
vector = e1
result = bivector ⋅ vector  # Returns -e2
```

See also: [`∧`](@ref), [`⨼`](@ref), [`⨽`](@ref), [`⋆`](@ref)
"""
@inline (⋅)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = fatdotprod(a, b)
(⋅)(a::MultiVector{CA}, b::_Scalar) where {CA} = mul_with_scalar(b,a)
(⋅)(a::_Scalar, b::MultiVector{CA}) where {CA} = mul_with_scalar(a,b)


"""
    a ⨼ b

Calculates the left contraction of the MultiVectors a and b.
"""
@inline (⨼)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = leftcontractionprod(a, b)
(⨼)(a::MultiVector{CA}, b::_Scalar) where {CA} = a ⨼ MultiVector(CA,b)
(⨼)(a::_Scalar, b::MultiVector{CA}) where {CA} = MultiVector(CA,a) ⨼ b
(⨼)(a::_Scalar, b::_Scalar) = a * b


"""
    a ⨽ b

Calculates the right contraction of the MultiVectors a and b.
"""
@inline (⨽)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = rightcontractionprod(a, b)
(⨽)(a::MultiVector{CA}, b::_Scalar) where {CA} = a ⨽ MultiVector(CA,b)
(⨽)(a::_Scalar, b::MultiVector{CA}) where {CA} = MultiVector(CA,a) ⨽ b
(⨽)(a::_Scalar, b::_Scalar) = a * b

"""
    a ⋆ b

Calculates the scalar product of the MultiVectors a and b.
"""
@inline (⋆)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = scalarprod(a, b)
(⋆)(a::MultiVector{CA}, b::_Scalar) where {CA} = a ⋆ MultiVector(CA,b)
(⋆)(a::_Scalar, b::MultiVector{CA}) where {CA} = MultiVector(CA,a) ⋆ b
(⋆)(a::_Scalar, b::_Scalar) = a * b


"""
    a ∨ b

Calculates the regressive product of the MultiVectors a and b.
"""
@inline (∨)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = dual(dual(a) ∧ dual(b))
(∨)(a::MultiVector{CA}, b::_Scalar) where {CA} = a ∨ MultiVector(CA,b)
(∨)(a::_Scalar, b::MultiVector{CA}) where {CA} = MultiVector(CA,a) ∨ b
(∨)(a::_Scalar, b::_Scalar) = zero(promote_type(typeof(a),typeof(b)))


function generatesymprod(@nospecialize(a::Type), @nospecialize(b::Type), P::Int)
    B = _basis(Algebra(a))::_Basis
    d = length(B.masks)
    acc = [NTuple{3,Int}[] for n = 1:d]
    for (ka, base_a) in enumerate(baseindices(a)), (kb, base_b) in enumerate(baseindices(b))
        baseidx1, coeff1 = _baseproduct(B, base_a, base_b)
        baseidx2, coeff2 = _baseproduct(B, base_b, base_a)
        if baseidx1 == baseidx2
            coeff = coeff1 + P * coeff2
            if !iszero(coeff)
                push!(acc[baseidx1], (ka, kb, coeff))
            end
        else
            if !iszero(coeff1)
                push!(acc[baseidx1], (ka, kb, coeff1))
            end
            if !iszero(coeff2)
                push!(acc[baseidx2], (ka, kb, P * coeff2))
            end
        end
    end
    _emit_bilinear(a, b, acc)
end


@generated function commutatorprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb}
) where {CA,Ta,Tb}
    generatesymprod(a, b, -1)
end

@generated function anticommutatorprod(
    a::MultiVector{CA,Ta},
    b::MultiVector{CA,Tb}
) where {CA,Ta,Tb}
    generatesymprod(a, b, 1)
end


"""
    a ×₋ b

Calculates the commutator ab-ba of two MultiVectors a and b.
"""
@inline (×₋)(a::MultiVector{CA,Ta}, b::MultiVector{CA,Tb}) where {CA,Ta,Tb} =
    inv(promote_type(Ta, Tb)(2)) * commutatorprod(a, b)

(×₋)(::Ta, ::MultiVector{CA,Tb}) where {CA,Ta<:_Scalar,Tb} = zero(promote_type(Ta, Tb))
(×₋)(a::MultiVector, b::_Scalar) = b ×₋ a
(×₋)(::Ta, ::Tb) where {Ta<:_Scalar,Tb<:_Scalar} = zero(promote_type(Ta, Tb))

"""
    a ×₊ b

Calculates the anti-commutator ab+ba of two MultiVectors a and b.
"""
@inline (×₊)(a::MultiVector{CA,Ta}, b::MultiVector{CA,Tb}) where {CA,Ta,Tb} =
    inv(promote_type(Ta, Tb)(2)) * anticommutatorprod(a, b)
(×₊)(a::_Scalar, b::MultiVector) = a * b
(×₊)(a::MultiVector, b::_Scalar) = a * b
(×₊)(a::_Scalar, b::_Scalar) = a * b


# Basis indices of r = a * b * reverse(a) that can be nonzero. Since
# reverse(a * b * reverse(a)) == a * reverse(b) * reverse(a), r has the same definite
# reversion sign as b whenever b has one, for any a. If a and b also have definite grade
# parity, r has the parity of b. All other components cancel exactly.
function _sandwich_indices(@nospecialize(R::Type), @nospecialize(A::Type), @nospecialize(Bt::Type))
    B = _basis(Algebra(R))::_Basis
    keep = collect(Int, baseindices(R))
    revsign = unique(_basereverse(B, i) for i in baseindices(Bt))
    if length(revsign) == 1
        filter!(i -> _basereverse(B, i) == revsign[1], keep)
    end
    parity_a = unique(isodd(_basegrade(B, i)) for i in baseindices(A))
    parity_b = unique(isodd(_basegrade(B, i)) for i in baseindices(Bt))
    if length(parity_a) == 1 && length(parity_b) == 1
        filter!(i -> isodd(_basegrade(B, i)) == parity_b[1], keep)
    end
    keep
end

@generated function _sandwich_project(r::MultiVector{CA,T}, a::MultiVector, b::MultiVector) where {CA,T}
    keep = _sandwich_indices(r, a, b)
    if isempty(keep)
        return Expr(:block, Expr(:meta, :inline), :(MultiVector($CA, zero($T))))
    end
    bi = baseindices(r)
    coeffs = [:(coefficients(r)[$(findfirst(isequal(i), bi))]) for i in keep]
    K = length(keep)
    BI = Tuple(keep)
    Expr(:block, Expr(:meta, :inline), :(MultiVector{$CA,$T,$BI,$K}(($(coeffs...),))))
end

# Two geometric products compile in O(K²) code instead of the O(K³) of a fused
# expansion; components that cancel by symmetry are then dropped structurally.
@inline sandwichproduct(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} =
    _sandwich_project(a * b * reverse(a), a, b)

"""
    a ≀ b

Calculates the sandwich product `a*b*reverse(a)` for two MultiVectors a and b.

Components that vanish by symmetry are omitted from the result: if all components of `b`
have the same sign under reversal, so does the result, and if `a` and `b` each contain only
even or only odd grades, the result has the parity of `b`. For example, a rotor applied to
a vector yields a pure vector rather than a vector plus a (numerically zero) trivector.
"""
@inline (≀)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = sandwichproduct(a, b)
(≀)(a::_Scalar, b::MultiVector{CA}) where {CA} = a^2 * b
(≀)(a::MultiVector{CA}, b::_Scalar) where {CA} = sandwichproduct(a, MultiVector(CA, b))
(≀)(a::_Scalar, b::_Scalar) = a^2 * b


"""
    polarize(mv::MultiVector)
    mv'

Calculates the polarization of the MultiVector, i.e. `mv * pseudoscalar`.
"""
polarize(mv::MultiVector{CA}) where {CA} = mv * pseudoscalar(CA)

adjoint(mv::MultiVector) = polarize(mv)


"""
    Λᵏ(::MultiVector, ::Val{k}) where k
    Λᵏ(::MultiVector, k::Integer) 

Projects the MultiVector onto k-vectors. Similar to grade(mv,k), but uses
@generated code and compile time optimizations.
"""
@generated function (Λᵏ)(mv::MultiVector{CA}, ::Val{k}) where {CA,k}
    indexbounds =
        1 .+ (0, cumsum(ntuple(i -> binomial(order(CA), i - 1), 1 + order(CA)))...)
    k >= 0 || throw(ArgumentError("grade must be nonnegative, got $k."))
    # there are no k-vectors above the order of the algebra
    k > order(CA) && return :(MultiVector($CA, zero($(eltype(mv)))))
    bi_low = indexbounds[k+1]
    bi_high = indexbounds[k+2] - 1
    s = findall(i -> i >= bi_low && i <= bi_high, baseindices(mv))
    BI = baseindices(mv)[s]
    K = length(BI)
    T = eltype(mv)
    coeffs = (:(coefficients(mv)[$i]) for i in s)
    if length(coeffs) == 0
        return :(MultiVector($CA, zero($T)))
    end
    coeffsexpr = Expr(:tuple, (:(convert($T, $c)) for c in coeffs)...)
    :(@inbounds MultiVector{$CA,$T,$BI,$K}($coeffsexpr))
end

(Λᵏ)(mv::MultiVector, k::Integer) = Λᵏ(mv, Val(k))

"""
    norm(::MultiVector)

Calculates the MultiVector norm defined as `sqrt(scalar(mv*reverse(mv)))`.
"""
function norm(mv::MultiVector{CA}) where CA
    Nn = signature(CA)[2]
    if Nn != 0
        sqrt(complex(norm_sqr(mv)))
    else
        sqrt(norm_sqr(mv))
    end
end

function default_rtol(mv1, mv2, atol)
    T = promote_type(eltype(mv1), eltype(mv2))
    atol > 0 ? zero(real(float(T))) : sqrt(eps(real(float(T))))
end

"""
    isapprox(mv1::MultiVector, mv2::MultiVector; atol = 0, rtol = atol > 0 ? 0 : √eps, nans = false)

Check if `mv1` and `mv2` belong to the same algebra and their coefficients are close,
following the semantics of `isapprox` for arrays: `norm(mv1 - mv2) <= max(atol, rtol*max(norm(mv1), norm(mv2)))`,
where the norm is the Euclidean norm of the coefficients. If the difference is not finite,
the coefficients are compared individually.
"""
function Base.isapprox(mv1::MultiVector, mv2::MultiVector;
        atol::Real = 0,
        rtol::Real = default_rtol(mv1, mv2, atol),
        nans::Bool = false,
)
    Algebra(mv1) === Algebra(mv2) || return false
    mv1 == mv2 && return true
    d = norm(coefficients(mv1 - mv2))
    if isfinite(d)
        return d <= max(atol, rtol * max(norm(coefficients(mv1)), norm(coefficients(mv2))))
    end
    all(union(baseindices(mv1), baseindices(mv2))) do i
        isapprox(coefficient(mv1, i), coefficient(mv2, i); atol = atol, rtol = rtol, nans = nans)
    end
end
function Base.isapprox(mv::MultiVector, x::_Scalar; kw...)
    CA = Algebra(mv)
    isapprox(mv, MultiVector(CA,x); kw...)
end
function Base.isapprox(x::_Scalar, mv::MultiVector; kw...)
    CA = Algebra(mv)
    isapprox(mv, MultiVector(CA,x); kw...)
end

"""
    norm_sqr(::MultiVector)

Calculates the MultiVector squared norm defined as grade(mv*reverse(mv),0)
"""
@generated function norm_sqr(mv::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    B = _basis(CA)
    terms = Expr[]
    for i in 1:K
        sign = prod(j -> B.metric[j], B.blades[BI[i]]; init = 1)
        if !iszero(sign)
            term = :($sign*c[$i]^2)
            push!(terms, term)
        end
    end
    if isempty(terms)
        return :(zero($T))
    end
    quote
        c = coefficients(mv)
        +($(terms...))
    end
end

"""
    inv(::MultiVector)

Finds the inverse of the MultiVector. If no inverse exists a SingularException is thrown.
"""
@generated function inv(mv::MultiVector)
#function inv_generator(mv::Type{<:MultiVector})
    # Strategy: We can reduce the size of the problem
    # by looking only at self-adjoint multivectors.
    # Note that inv(a) == a' * inv(a' a) == a' * inv(a a').
    # Both a a' and a' a are self-adjoint with respect to reversal and
    # are therefore in a lower dimensional subspace of the algebra.
    # If b is self-adjoint, then so is inv(b) because 
    # b * inv(b) = 1 = (1)' = (inv(b) * b)' = b' * inv(b)' = b * inv(b)'
    # => inv(b) == inv(b)'
    # A multivector that is self-adjoint also has a basis expansion that
    # consists only of self-adjoint basis vectors.

    CA = algebra(mv)
    B = _basis(Algebra(mv))::_Basis
    T = eltype(mv)
    BI = baseindices(mv)
    d = dimension(CA)
    basesquares = map(n -> _baseproduct(B, n, n)[2], BI)
    reversesigns = map(n -> _basereverse(B, n), BI)
    if all(iszero, basesquares)
        # singular in all cases
        return :(throw(SingularException(0)))
    end
    if length(BI) == 1
        # trivial inverse
        rc = inv(basesquares[1])
        return quote
            c = coefficients(mv)[1]
            if iszero(c)
                throw(SingularException(1))
            end
            v = $rc * inv(c)
            MultiVector{$(Algebra(mv)),typeof(v),$BI,1}((v,))
        end
    end
    if 1 <= order(CA) <= 5
        return :(_inv_closedform(mv))
    end
    if all(isone, reversesigns) || all(s -> isone(-s), reversesigns)
        # We're in the (anti-)self-adjoint subspace already
        BIinv = Tuple(findall(isequal(reversesigns[1]), ntuple(i -> _basereverse(B, i), d)))
        BIone = Tuple(sort(unique(
            _baseproduct(B, r, c)[1] for r in BI, c in BIinv if !iszero(_baseproduct(B, r, c)[2])
        )))
        ea = [Expr(:call, :+) for r = 1:length(BIone), c = 1:length(BIinv)]
        for (i1, bi1) in enumerate(BI), (i2, bi2) in enumerate(BIinv)
            (bi3, pc) = _baseproduct(B, bi1, bi2)
            iszero(pc) && continue
            i3 = findfirst(isequal(bi3), BIone)
            push!(ea[i3, i2].args, :($pc * c[$i1]))
        end
        iT = :(typeof(inv(one($T))))
        nrow = length(BIone)
        ncol = length(BIinv)
        onerow = findfirst(isequal(1), BIone)
        if isnothing(onerow)
            # No product can reach the scalar, so no inverse exists.
            return :(throw(SingularException(2)))
        end
        assignments = [:(ma[$(ci[1]), $(ci[2])] = $(ea[ci])) for ci in CartesianIndices(ea) if length(ea[ci].args) > 1]
        return quote
            c = coefficients(mv)
            ma = zeros($iT, $nrow, $ncol)
            $(assignments...)
            id = zeros($iT, $nrow)
            id[$onerow] = one($iT)
            cinv = ma \ id
            if _inverse_residual_ok(ma, cinv, id)
                MultiVector{$(Algebra(mv)), $iT, $BIinv, $ncol}(NTuple{$ncol, $iT}(cinv))
            else
                throw(SingularException(3))
            end
        end
    end
    # We reduce the general case to that of self-adjoint inverses
    products = Tuple(
        (i1, i2, _baseproduct(B, b1, b2)...) for
        (i1, b1) in enumerate(BI), (i2, b2) in enumerate(BI) if
        !iszero(_baseproduct(B, b1, b2)[2]) && isone(_basereverse(B, _baseproduct(B, b1, b2)[1]))
    )
    BIsa = Tuple(sort(unique(map(p -> p[3], products))))
    coeffexpr = [Expr(:call, :+) for b in BIsa]
    for (i1, i2, bres, c) in products
        rc = _basereverse(B, BI[i2])
        push!(
            coeffexpr[findfirst(isequal(bres), BIsa)].args,
            :($(c * rc) * coefficients(mv)[$i1] * coefficients(mv)[$i2]),
        )
    end
    K = length(BIsa)
    coeffexpr = Expr(:call, Expr(:curly, :NTuple, K, T), Expr(:call, :tuple, coeffexpr...))
    quote
        @inbounds reverse(mv) * inv(MultiVector{$(Algebra(mv)),$T,$BIsa,$K}($coeffexpr))
    end
end

# Hitzer & Sangwine, "Multivector and multivector matrix inverses in real Clifford
# algebras" (2017): for at most five generators, x * adj(x) is a scalar for an adj(x) built
# from products and involutions only. This needs no linear solve, so it also runs on GPUs.
@inline _adjugate(::Union{Val{1},Val{2}}, x) = conj(x)
@inline _adjugate(::Val{3}, x) = conj(x) * grin(x) * reverse(x)
@inline function _adjugate(::Val{4}, x)
    c = conj(x)
    c * _signflip(x * c, Val((3, 4)))
end
@inline function _adjugate(::Val{5}, x)
    a = conj(x) * grin(x) * reverse(x)
    a * _signflip(x * a, Val((1, 4)))
end

function _inv_closedform(x::MultiVector{CA}) where {CA}
    adj = _adjugate(Val(order(CA)), x)
    d = scalar(x ⋆ adj)
    iszero(d) && throw(SingularException(0))
    _inv_project(x, adj * inv(d))
end

# inv commutes with reversion and grade involution, so if all components of x share their
# sign under one of them, so do those of inv(x); the other components of y vanish exactly.
@generated function _inv_project(x::MultiVector{CA,Tx,BIx}, y::MultiVector{CA,T,BI,K}) where {CA,Tx,BIx,T,BI,K}
    B = _basis(CA)
    keep = collect(1:K)
    for sign in (i -> _basereverse(B, i), i -> isodd(_basegrade(B, i)))
        s = unique(sign.(BIx))
        length(s) == 1 && filter!(k -> sign(BI[k]) == s[1], keep)
    end
    length(keep) == K && return :y
    :(MultiVector{CA,T,$(BI[keep]),$(length(keep))}(($((:(coefficients(y)[$k]) for k in keep)...),)))
end

function _inverse_residual_ok(ma, cinv, id)
    all(isfinite, cinv) || return false
    Tf = float(real(eltype(cinv)))
    norm(ma * cinv - id) <= sqrt(eps(Tf)) * (norm(ma) * norm(cinv) + 1)
end

function inv_fallback(mv::MultiVector)
    M = matrix(mv)
    e = vector(basevector(algebra(mv), :𝟏))
    c = M \ e
    bi = findall(!iszero, c)
    MultiVector(Algebra(mv), Tuple(bi), Tuple(c[bi]))
end

"""
    a / b
    (/)(a::MultiVector{CA}, b::MuliVector{CA}) where CA

Calculates the MultiVector quotient a/b by evaluating a*inv(b).
"""
(/)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = a * inv(b)
(/)(a::_Scalar, b::MultiVector{CA}) where {CA} = a * inv(b)
(/)(a::MultiVector{CA}, b::_Scalar) where {CA} = map_coefficients(c -> c / b, a)

"""
    a \\ b
    (\\)(a::MultiVector{CA}, b::MultiVector{CA}) where CA

Left division defined as `inv(a) * b`.
"""
(\)(a::MultiVector{CA}, b::MultiVector{CA}) where {CA} = inv(a) * b
(\)(a::_Scalar, b::MultiVector{CA}) where {CA} = map_coefficients(c -> a \ c, b)
(\)(a::MultiVector{CA}, b::_Scalar) where {CA} = inv(a) * b

"""
    exp(::MultiVector)

Calculates the exponential function of the MultiVector defined by analytic continuation.
The generated code is automatically specialized for the sparse representation of the MultiVector.
It may take advantage of commuting base vectors and split off exponential factors. Hyperbolic, trigonometric and nilpotent solutions are recognized and handled separately.
Calling prune or grade before exp may help to find the best algorithm for the exponential evaluation.
"""

# Generator helpers must be defined before the generated function that calls them.
function expr_exp(@nospecialize(mv::Type))
    # 1. Identify (optimal) subsets of base vectors so that all vectors in such a set commute with all vectors outside the set. 
    B = _basis(Algebra(mv))::_Basis
    bi = baseindices(mv)
    ct = [iszero(_baseproduct(B, i, j)[2] - _baseproduct(B, j, i)[2]) for i in bi, j in bi]
    # The groups are the connected components of the non-commutation graph, so
    # every basis element belongs to exactly one group and the groups commute.
    ncsets = Vector{Int}[]
    assigned = falses(length(bi))
    for start in eachindex(bi)
        assigned[start] && continue
        assigned[start] = true
        stack = [start]
        component = Int[]
        while !isempty(stack)
            k = pop!(stack)
            push!(component, bi[k])
            for j in eachindex(bi)
                if !assigned[j] && !ct[k, j]
                    assigned[j] = true
                    push!(stack, j)
                end
            end
        end
        push!(ncsets, sort(component))
    end
    prodexpr = Expr(:call, :*, :(one(eltype(mv))))
    for ncset in ncsets
        if length(ncset) == 1 && ncset[1] == 1
            push!(prodexpr.args, :(exp(scalar(mv))))
        else
            baseselector = Tuple([findfirst(isequal(i), bi) for i in ncset])
            coeftuple = Expr(:tuple, map(i -> :(coefficients(mv)[$i]), baseselector)...)
            ncsetmvexpr = let
                CA = Algebra(mv) 
                BI = Tuple(ncset)
                K = length(BI)
                T = eltype(mv)
                :(MultiVector{$CA, $T, $BI, $K}($coeftuple))
            end
            basesquares = [_baseproduct(B, i, i)[2] for i in ncset]
            crosstermscancel =
                all(iszero(_baseproduct(B, i, j)[2] + _baseproduct(B, j, i)[2]) for i in ncset, j in ncset if i < j)
            if all(basesquares .== basesquares[1]) && crosstermscancel
                # We can simplify the series expansion
                if isone(basesquares[1])
                    # hyperbolic
                    push!(prodexpr.args, :(exp_hyp($ncsetmvexpr)))
                elseif isone(-basesquares[1])
                    # trigonometric
                    push!(prodexpr.args, :(exp_trig($ncsetmvexpr)))
                elseif iszero(basesquares[1])
                    # affine
                    push!(prodexpr.args, :(one(eltype(mv)) + $ncsetmvexpr))
                else
                    error("Internal error. Expected base vector to square to -1, 0 or 1")
                end
            else
                # General case: series evaluation on a basis closed under multiplication,
                # so that all intermediate products share one type.
                closure = _product_closure(B, ncset)
                CA = Algebra(mv)
                T = eltype(mv)
                padded = Expr(:tuple, map(closure) do i
                    k = i in ncset ? findfirst(isequal(i), bi) : nothing
                    isnothing(k) ? :(zero($T)) : :(coefficients(mv)[$k])
                end...)
                BIc = Tuple(closure)
                push!(prodexpr.args, :(exp_series(MultiVector{$CA, $T, $BIc, $(length(BIc))}($padded))))
            end
        end
    end
    :(@inbounds $prodexpr)
end

function _product_closure(B::_Basis, indices)
    closure = union(Int[1], indices)
    changed = true
    while changed
        changed = false
        for i in copy(closure), j in copy(closure)
            k, c = _baseproduct(B, i, j)
            if !iszero(c) && !(k in closure)
                push!(closure, k)
                changed = true
            end
        end
    end
    sort!(closure)
end

@generated function exp(mv::MultiVector)
    expr_exp(mv)
end
function inv0(x)
    y = inv(x)
    ifelse(iszero(x), zero(y), y)
end

# At mv = 0 the closed forms are smooth but sqrt is not, so the derivative there is
# taken from exp(mv) = 1 + mv + O(mv²) instead.
function exp_trig(mv::MultiVector)
    T = float(eltype(mv))
    s = zero(T)
    for c in coefficients(mv)
        s += c*c
    end
    iszero(s) && return one(s) + one(s) * mv
    x = sqrt(s)
    s,c = sincos(x)
    return c + s * mv * inv0(x)
end

function exp_hyp(mv::MultiVector)
    T = float(eltype(mv))
    s = zero(T)
    for c in coefficients(mv)
        s += c*c
    end
    iszero(s) && return one(s) + one(s) * mv
    x = sqrt(s)
    return cosh(x) + sinh(x) * mv * inv0(x)
end


function exp_fallback(mv::MultiVector; order::Integer = 32)
    result = one(mv)
    xpower = one(mv)
    c = inv(one(eltype(mv)))
    for n = 1:order
        c /= n
        xpower *= mv
        result += c * xpower
    end
    result
end


"""
    exp_series(x::MultiVector)

Exponential by scaling and squaring with an adaptive Taylor series evaluated in the
floating-point type of the coefficients. The basis of `x` must contain the scalar and be
closed under multiplication, which keeps every intermediate result the same type.
"""
function exp_series(x::MultiVector)
    T = float(eltype(x))
    # Each basis blade acts on the algebra with operator norm at most one, so the
    # coefficient 1-norm bounds the norm of x. Scale it below 1/2.
    l1 = real(T)(sum(abs, coefficients(x)))
    s = iszero(l1) || !isfinite(l1) ? 0 : max(0, exponent(l1) + 2)
    y = x * real(T)(2)^(-s)
    term = y * zero(T) + one(T)
    result = term
    for k in 1:1000
        term = term * y * inv(T(k))
        result += term
        sum(abs, coefficients(term)) > eps(real(T)) * sum(abs, coefficients(result)) || break
    end
    for _ in 1:s
        result *= result
    end
    result
end



"""
    outermorphism(A::AbstractMatrix, mv::MultiVector)

Calculates the outermorphism f of the MultiVector defined by f(v) = Av if v is in the grade-1 subspace of the algebra.
"""
@generated function outermorphism(A::AbstractMatrix, mv::MultiVector)
    ca = Algebra(mv)
    bi = baseindices(mv)
    bt = _basis(ca).blades
    bv = reduce(union, bt[collect(bi)])
    if isempty(bv)
        return :(mv)
    else 
        nb = Expr(:call,:tuple)
        append!(nb.args, [:(MultiVector(ca, Tuple(A[:,$(bv[i])]))) for i in eachindex(bv)])
        s = Expr(:call,:+)
        for (k,b) in enumerate(bt[collect(bi)])
            ft = map(n -> findfirst(isequal(n), bv) ,b)
            if isempty(ft)
                push!(s.args, :(coefficients(mv)[$k]))
            elseif length(ft) == 1
                push!(s.args, :(coefficients(mv)[$k] * f[$(ft[1])]))
            else
                bp = foldl((a,b) -> Expr(:call, :∧, a, b), map(n->:(f[$n]), ft))
                push!(s.args, :(coefficients(mv)[$k] * $bp))
            end
        end
        quote
            @assert size(A,1) == size(A,2) == $(order(ca)) "The matrix A must be N×N where N is the order of the algebra."
            ca = Algebra(mv)
            f = $nb
            @inbounds $s
        end
    end
end
