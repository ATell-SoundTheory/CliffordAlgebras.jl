# User-defined bases for CliffordAlgebras.jl
#
# All computations happen in the canonical (orthonormal) basis of a CliffordAlgebra. A
# Basis describes another basis of the generating vector space; BasedMultiVector wraps a
# canonical MultiVector and presents it in that basis. Basis blades are outer products of
# the basis vectors, so grades, reversion and all products are basis independent, while
# coefficients, display, the pseudoscalar and the dual refer to the chosen basis.

"""
    Basis{CA,A,Names}

A basis of the generating vector space of the canonical algebra `CA`. The basis vectors are
`f_i = Σ_j A[i][j] e_j`, where `e_j` are the canonical generators of `CA`; `A` is stored as a
tuple of rows of exact (`Rational{Int}`) or `Float64` entries. `Names` are the symbols of the
basis vectors. Basis blades are the outer products `f_i ∧ f_j ∧ …` with ascending indices and
are named by concatenating the vector names.

The instance of a `Basis` acts as an algebra: `b.e∞` returns basis elements as
[`BasedMultiVector`](@ref)s, and `b(x)` presents any multivector of the algebra in this basis.
Construct bases with [`Basis`](@ref Basis(::CliffordAlgebra, ::Vararg{Pair{Symbol}})).
"""
struct Basis{CA,A,Names} end

"""
    BasedMultiVector{B<:Basis,M<:MultiVector}

A multivector presented in the basis `B`. It stores its value as a canonical
[`MultiVector`](@ref), so arithmetic has the same performance as for `MultiVector`.
Coefficients, display, [`pseudoscalar`](@ref), [`dual`](@ref) and the regressive product
refer to the basis `B`. Use [`canonical`](@ref) to obtain the underlying `MultiVector` and
`b(x)` to present `x` in another basis `b`.

Operations between `BasedMultiVector`s of the same basis, or with a plain `MultiVector` or a
real number, return a `BasedMultiVector` of that basis. Combining different bases throws an
`ArgumentError`; convert one operand explicitly first.
"""
struct BasedMultiVector{B<:Basis,M<:MultiVector} <: AbstractMultiVector
    mv::M
    function BasedMultiVector{B,M}(mv::M) where {CA,B<:Basis{CA},M<:MultiVector}
        Algebra(M) === CA || throw(ArgumentError("The multivector belongs to $(Algebra(M).instance), not to the canonical algebra $(CA.instance) of the basis."))
        new{B,M}(mv)
    end
end
BasedMultiVector{B}(mv::M) where {B<:Basis,M<:MultiVector} = BasedMultiVector{B,M}(mv)

@inline _mv(x::BasedMultiVector) = getfield(x, :mv)
@inline _wrap(::Type{B}, x::MultiVector) where {B<:Basis} = BasedMultiVector{B}(x)
@inline _wrap(::Type{B}, x::Real) where {CA,B<:Basis{CA}} = BasedMultiVector{B}(MultiVector(CA, x))

_canonical_type(::Type{<:Basis{CA}}) where {CA} = CA
_matrixparam(::Type{<:Basis{CA,A}}) where {CA,A} = A
_namesparam(::Type{<:Basis{CA,A,N}}) where {CA,A,N} = N

"""
    _BasisData

Conversion data of a [`Basis`](@ref), computed once per basis type. `blades[s]` are the
generator indices of basis blade `s`, `to_canonical * b` converts basis coefficients `b`
into canonical coefficients and `from_canonical` is its inverse. `dual` is the canonical
matrix of the dual with respect to the basis, and `pseudoscalar` the canonical coefficients
of the basis pseudoscalar.
"""
struct _BasisData{R}
    blades::Vector{Vector{Int}}
    grades::Vector{Int}
    symbols::Vector{Symbol}
    symbolindex::Dict{Symbol,Int}
    to_canonical::Matrix{R}
    from_canonical::Matrix{R}
    dual::Matrix{R}
end

_minor(M::AbstractMatrix, rows, cols) = isempty(rows) ? one(eltype(M)) : det(M[rows, cols])

function _BasisData(@nospecialize(B::Type))
    CA = _canonical_type(B)
    rows = _matrixparam(B)
    names = _namesparam(B)
    n = order(CA)
    R = eltype(eltype(rows))
    W = R <: Rational ? Rational{BigInt} : Float64
    A = W[rows[i][j] for i in 1:n, j in 1:n]
    Ainv = inv(A)
    Bc = _basis(CA)::_Basis
    blades = _basis_blades(n; adapt = false)
    d = length(blades)
    canonical_index(S) = Bc.index[foldl((m, i) -> m | (UInt64(1) << (i - 1)), S; init = UInt64(0)) + 1]
    C = zeros(W, d, d)
    Cinv = zeros(W, d, d)
    for (s, S) in enumerate(blades), T in blades
        length(T) == length(S) || continue
        t = canonical_index(T)
        # canonical blade t equals signs[t] times the ascending outer product of its generators
        C[t, s] = Bc.signs[t] * _minor(A, S, T)
        Cinv[s, t] = Bc.signs[t] * _minor(Ainv, T, S)
    end
    # Right complement in the basis: f_S ∧ dual(f_S) = f_1 ∧ … ∧ f_n.
    P = zeros(W, d, d)
    bladeindex = Dict(S => s for (s, S) in enumerate(blades))
    for (s, S) in enumerate(blades)
        Sc = setdiff(1:n, S)
        P[bladeindex[Sc], s] = isempty(S) || isempty(Sc) ? 1 : levicivita(vcat(S, Sc))
    end
    D = C * P * Cinv
    symbols = [isempty(S) ? Symbol(:𝟏) : Symbol(map(i -> names[i], S)...) for S in blades]
    convert_entries(M) = R <: Rational ? Rational{Int}.(M) : Float64.(M)
    _BasisData{R}(blades, length.(blades), symbols, Dict(sym => s for (s, sym) in enumerate(symbols)),
        convert_entries(C), convert_entries(Cinv), convert_entries(D))
end

# Generated so the conversion data is a per-basis compile-time constant.
@generated function _bdata(::Type{B}) where {B<:Basis}
    data = _BasisData(B)
    :($data)
end
_bdata(::B) where {B<:Basis} = _bdata(B)

_literal(x::Rational) = isone(denominator(x)) ? numerator(x) : x
_literal(x) = x
function _scaled(x, ex)
    isone(x) && return ex
    x == -one(x) && return :(-$ex)
    :($(_literal(x)) * $ex)
end

# Rows of M reachable from the sparse input indices BI, the code computing them from the
# input coefficients `c`, and the resulting coefficient type.
function _apply_matrix_exprs(M::Matrix, BI::Tuple, @nospecialize(T::Type))
    outrows = Int[]
    exprs = Any[]
    L = Union{}
    for r in axes(M, 1)
        terms = Any[]
        for (k, i) in enumerate(BI)
            v = M[r, i]
            iszero(v) && continue
            L = promote_type(L, typeof(_literal(v)))
            push!(terms, _scaled(v, :(c[$k])))
        end
        isempty(terms) && continue
        push!(outrows, r)
        push!(exprs, foldl((x, y) -> :($x + $y), terms))
    end
    outrows, exprs, promote_type(T, L === Union{} ? T : L)
end

@generated function _basis_coordinates(::Type{B}, x::MultiVector{CA,T,BI}) where {B<:Basis,CA,T,BI}
    rows, exprs, Tout = _apply_matrix_exprs(_bdata(B).from_canonical, BI, T)
    if isempty(rows)
        return Expr(:block, Expr(:meta, :inline), :(((1,), (zero($T),))))
    end
    K = length(rows)
    Expr(:block, Expr(:meta, :inline), :(c = coefficients(x)), :(($(Tuple(rows)), NTuple{$K,$Tout}(($(exprs...),)))))
end

@generated function _basis_dual(::Type{B}, x::MultiVector{CA,T,BI}) where {B<:Basis,CA,T,BI}
    rows, exprs, Tout = _apply_matrix_exprs(_bdata(B).dual, BI, T)
    isempty(rows) && return :(MultiVector($CA, zero($T)))
    K = length(rows)
    Expr(:block, Expr(:meta, :inline), :(c = coefficients(x)),
        :(MultiVector{$CA,$Tout,$(Tuple(rows)),$K}(NTuple{$K,$Tout}(($(exprs...),)))))
end

# Canonical MultiVector of basis blade s.
function _basis_blade(::Type{B}, s::Integer) where {B<:Basis}
    data = _bdata(B)
    1 <= s <= length(data.blades) || throw(ArgumentError("Basis blade index $s out of range."))
    column = data.to_canonical[:, s]
    idx = findall(!iszero, column)
    vals = map(_literal, column[idx])
    MultiVector(_canonical_type(B), Tuple(idx), Tuple(promote(vals...)))
end

# ---------------------------------------------------------------------------------------
# Constructing bases

function _matrix_tuple(A::AbstractMatrix, n::Int)
    size(A) == (n, n) || throw(ArgumentError("The basis matrix must be $n×$n."))
    exact = all(x -> x isa Union{Integer,Rational}, A)
    R = exact ? Rational{Int} : Float64
    M = R.(A)
    if exact
        iszero(det(Rational{BigInt}.(M))) && throw(ArgumentError("The basis vectors are linearly dependent."))
    else
        all(isfinite, M) || throw(ArgumentError("The basis matrix must be finite."))
        c = cond(M)
        isfinite(c) || throw(ArgumentError("The basis vectors are linearly dependent."))
        c > 1e10 && @warn "The basis is ill-conditioned (condition number $c); conversions may lose precision."
    end
    ntuple(i -> ntuple(j -> M[i, j], n), n)
end

"""
    Basis(ca::CliffordAlgebra, names::NTuple{N,Symbol}, A::AbstractMatrix)

Creates the basis of `ca` whose vector `names[i]` is `Σ_j A[i,j] e_j` in terms of the
canonical generators `e_j` of `ca`. Integer and rational entries are kept exact; any other
entries are converted to `Float64`.
"""
function Basis(ca::CliffordAlgebra, names::NTuple{N,Symbol}, A::AbstractMatrix) where {N}
    CA = typeof(ca)
    N == order(CA) || throw(ArgumentError("Expected $(order(CA)) basis vector names, got $N."))
    allunique(names) || throw(ArgumentError("Basis vector names must be unique."))
    B = Basis{CA,_matrix_tuple(A, N),names}
    symbols = _bdata(B).symbols
    allunique(symbols) || throw(ArgumentError("The basis vector names produce ambiguous blade names; choose names that do not concatenate to each other."))
    B()
end

"""
    Basis(ca::CliffordAlgebra, name1 => v1, name2 => v2, ...)

Creates the basis of `ca` whose vectors are the given grade-1 multivectors, e.g. the
conformal null basis

```julia
cga = CliffordAlgebra(:CGA3D)
b = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3,
               :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊)
```

Use `//` instead of `/` to keep the conversion exact.
"""
function Basis(ca::CliffordAlgebra, pairs::Pair{Symbol}...)
    n = order(ca)
    length(pairs) == n || throw(ArgumentError("Expected $n basis vectors, got $(length(pairs))."))
    A = Matrix{Any}(undef, n, n)
    for (i, (name, v)) in enumerate(pairs)
        v isa MultiVector && typeof(algebra(v)) === typeof(ca) || throw(ArgumentError("Basis vector $name must be a MultiVector of $ca."))
        all(k -> 2 <= k <= n + 1, baseindices(v)) || throw(ArgumentError("Basis vector $name must be a vector (grade 1)."))
        for j in 1:n
            A[i, j] = coefficient(v, j + 1)
        end
    end
    Basis(ca, Tuple(first.(pairs)), A)
end

"""
    canonical(x)

Returns the canonical [`MultiVector`](@ref) of a [`BasedMultiVector`](@ref) (and `x` itself
for a `MultiVector`), or the canonical [`CliffordAlgebra`](@ref) of a [`Basis`](@ref).
"""
canonical(x::BasedMultiVector) = _mv(x)
canonical(x::MultiVector) = x
canonical(::Basis{CA}) where {CA} = CA.instance

(b::Basis)(x::MultiVector) = BasedMultiVector{typeof(b)}(x)
(b::Basis)(x::BasedMultiVector) = b(_mv(x))
(b::Basis{CA})(x::Real) where {CA} = b(MultiVector(CA, x))

order(::Type{<:Basis{CA}}) where {CA} = order(CA)
order(b::Basis) = order(typeof(b))
dimension(::Type{<:Basis{CA}}) where {CA} = dimension(CA)
dimension(b::Basis) = dimension(typeof(b))
signature(::Type{<:Basis{CA}}) where {CA} = signature(CA)
signature(b::Basis) = signature(typeof(b))

"""
    basesymbols(b::Basis)

Returns the names of the basis vectors of `b`.
"""
basesymbols(b::Basis) = _namesparam(typeof(b))

"""
    basesymbol(b::Basis, n::Integer)

Returns the name of the n-th basis blade of `b`.
"""
basesymbol(b::Basis, n::Integer) = _bdata(b).symbols[n]

"""
    metric(b::Basis)

Returns the Gram matrix `G[i,j] = f_i ⋅ f_j` of the basis vectors `f_i` of `b`.
"""
function metric(b::Basis)
    B = typeof(b)
    CA = _canonical_type(B)
    rows = _matrixparam(B)
    n = order(CA)
    [sum(rows[i][k] * rows[j][k] * basesignature(CA, k) for k in 1:n) for i in 1:n, j in 1:n]
end

"""
    basevector(b::Basis, n::Integer)
    basevector(b::Basis, name::Symbol)

Returns the n-th basis blade, or the basis blade with the given name, of the basis `b`.
"""
basevector(b::Basis, n::Integer) = b(_basis_blade(typeof(b), n))
function basevector(b::Basis, name::Symbol)
    s = get(_bdata(b).symbolindex, name, 0)
    iszero(s) && throw(ArgumentError("The basis has no blade named $name."))
    basevector(b, s)
end

getproperty(b::Basis, name::Symbol) = basevector(b, name)
propertynames(b::Basis) = Tuple(_bdata(b).symbols)

"""
    pseudoscalar(b::Basis)

Returns the pseudoscalar `f_1 ∧ … ∧ f_n` of the basis `b`.
"""
pseudoscalar(b::Basis) = basevector(b, dimension(b))

function show(io::IO, b::Basis)
    print(io, canonical(b), "[", join(basesymbols(b), ","), "]")
end

# ---------------------------------------------------------------------------------------
# Coefficients and display

algebra(::Type{<:BasedMultiVector{B}}) where {B<:Basis} = B()
algebra(x::BasedMultiVector) = algebra(typeof(x))

"""
    baseindices(x::BasedMultiVector)
    coefficients(x::BasedMultiVector)

The indices of the basis blades with structurally nonzero coefficients, and those
coefficients, in the basis of `x`.
"""
baseindices(x::BasedMultiVector{B}) where {B<:Basis} = _basis_coordinates(B, _mv(x))[1]
coefficients(x::BasedMultiVector{B}) where {B<:Basis} = _basis_coordinates(B, _mv(x))[2]
eltype(x::BasedMultiVector) = eltype(coefficients(x))

function coefficient(x::BasedMultiVector, n::Integer)
    k = findfirst(isequal(n), baseindices(x))
    isnothing(k) ? zero(eltype(x)) : coefficients(x)[k]
end
function coefficient(x::BasedMultiVector, name::Symbol)
    s = get(_bdata(algebra(x)).symbolindex, name, 0)
    iszero(s) ? zero(eltype(x)) : coefficient(x, s)
end

getproperty(x::BasedMultiVector, name::Symbol) = coefficient(x, name)
propertynames(x::BasedMultiVector) = propertynames(algebra(x))

"""
    vector(x::BasedMultiVector)

Returns the dense coefficient vector of `x` in its basis.
"""
function vector(x::BasedMultiVector)
    V = zeros(eltype(x), dimension(algebra(x)))
    V[collect(baseindices(x))] .= coefficients(x)
    V
end

function show(io::IO, x::BasedMultiVector)
    b = algebra(x)
    _show_terms(io, map(i -> basesymbol(b, i), baseindices(x)), coefficients(x))
    iszero(x) || print(io, " ∈ ", b)
end

# ---------------------------------------------------------------------------------------
# Arithmetic: all operations are basis independent and computed canonically.

@noinline _basis_mismatch(a, b) = throw(ArgumentError(
    "Cannot combine multivectors presented in different bases ($(algebra(a)) and $(algebra(b))); convert one operand with b(x) first."))

for op in (:+, :-, :*, :/, :\, :∧, :⋅, :⨼, :⨽, :⋆, :×₋, :×₊, :≀)
    @eval begin
        @inline ($op)(a::BasedMultiVector{B}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(_mv(a), _mv(b)))
        ($op)(a::BasedMultiVector, b::BasedMultiVector) = _basis_mismatch(a, b)
        @inline ($op)(a::BasedMultiVector{B}, b::Union{MultiVector,Real}) where {B<:Basis} = _wrap(B, ($op)(_mv(a), b))
        @inline ($op)(a::Union{MultiVector,Real}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(a, _mv(b)))
    end
end

for op in (:-, :reverse, :~, :conj, :grin, :even, :odd, :exp, :inv, :prune, :extend)
    @eval @inline ($op)(x::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(_mv(x)))
end
(//)(x::BasedMultiVector{B}, n::Union{Integer,Rational}) where {B<:Basis} = _wrap(B, _mv(x) // n)

zero(::Type{BasedMultiVector{B,M}}) where {B,M} = _wrap(B, zero(M))
zero(x::BasedMultiVector) = zero(typeof(x))
one(::Type{BasedMultiVector{B,M}}) where {B,M} = _wrap(B, one(M))
one(x::BasedMultiVector) = one(typeof(x))

for f in (:norm, :norm_sqr, :scalar, :iszero, :isone)
    @eval ($f)(x::BasedMultiVector) = ($f)(_mv(x))
end
isgrade(x::BasedMultiVector, k::Integer) = isgrade(_mv(x), k)
grade(x::BasedMultiVector{B}, k::Integer) where {B<:Basis} = _wrap(B, grade(_mv(x), k))
(Λᵏ)(x::BasedMultiVector{B}, k) where {B<:Basis} = _wrap(B, Λᵏ(_mv(x), k))
maxgrade(x::BasedMultiVector{B}; kw...) where {B<:Basis} = ((y, k) = maxgrade(_mv(x); kw...); (_wrap(B, y), k))
mingrade(x::BasedMultiVector{B}; kw...) where {B<:Basis} = ((y, k) = mingrade(_mv(x); kw...); (_wrap(B, y), k))
convert(::Type{T}, x::BasedMultiVector) where {T<:Real} = convert(T, _mv(x))

"""
    dual(x::BasedMultiVector)

Returns the dual of `x` with respect to its basis: the linear map sending each basis blade
`f_S` to the complementary blade `σ f_{S'}` with `f_S ∧ σ f_{S'} = f_1 ∧ … ∧ f_n`.
"""
@inline dual(x::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, _basis_dual(B, _mv(x)))

@inline (∨)(a::BasedMultiVector{B}, b::BasedMultiVector{B}) where {B<:Basis} = dual(dual(a) ∧ dual(b))
(∨)(a::BasedMultiVector, b::BasedMultiVector) = _basis_mismatch(a, b)
@inline (∨)(a::BasedMultiVector{B}, b::Union{MultiVector,Real}) where {B<:Basis} = a ∨ _wrap(B, b)
@inline (∨)(a::Union{MultiVector,Real}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, a) ∨ b

polarize(x::BasedMultiVector) = x * pseudoscalar(algebra(x))
adjoint(x::BasedMultiVector) = polarize(x)

# Equality and hashing refer to the represented element, independent of the basis.
for T in (:BasedMultiVector, :MultiVector, :Real)
    T === :BasedMultiVector || @eval begin
        (==)(a::BasedMultiVector, b::$T) = _mv(a) == b
        (==)(a::$T, b::BasedMultiVector) = a == _mv(b)
        isequal(a::BasedMultiVector, b::$T) = isequal(_mv(a), b)
        isequal(a::$T, b::BasedMultiVector) = isequal(a, _mv(b))
        Base.isapprox(a::BasedMultiVector, b::$T; kw...) = isapprox(_mv(a), b; kw...)
        Base.isapprox(a::$T, b::BasedMultiVector; kw...) = isapprox(a, _mv(b); kw...)
    end
end
(==)(a::BasedMultiVector, b::BasedMultiVector) = _mv(a) == _mv(b)
isequal(a::BasedMultiVector, b::BasedMultiVector) = isequal(_mv(a), _mv(b))
Base.isapprox(a::BasedMultiVector, b::BasedMultiVector; kw...) = isapprox(_mv(a), _mv(b); kw...)
hash(x::BasedMultiVector, h::UInt) = hash(_mv(x), h)
