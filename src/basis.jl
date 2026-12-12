# User-defined bases for CliffordAlgebras.jl
#
# All computations happen in the canonical (orthonormal) basis of a CliffordAlgebra. A
# Basis describes another basis of the generating vector space; BasedMultiVector wraps a
# canonical MultiVector and presents it in that basis. Basis blades are outer products of
# the basis vectors, so grades, reversion and all products are basis independent, while
# coefficients, display, the pseudoscalar and the dual refer to the chosen basis.

import Base: real, imag, complex

"""
    Basis{CA,A,Names}

A basis of the generating vector space of the canonical algebra `CA`. The basis vectors are
`f_i = Σ_j A[i][j] e_j`, where `e_j` are the canonical generators of `CA`; `A` is stored as a
tuple of rows of exact (`Rational{Int}`) or `Float64` entries. `Names` are the symbols of the
basis vectors. Basis blades are the outer products `f_i ∧ f_j ∧ …` with ascending indices and
are named by concatenating the vector names.

The instance of a `Basis` acts as an algebra: `b.e∞` returns basis elements as
[`BasedMultiVector`](@ref)s, and `b(x)` presents any multivector of the algebra in this basis.
See the `Basis` constructors below, and `CliffordAlgebra(G, names)` for algebras defined by a metric.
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
@inline _wrap(::Type{B}, x::_Scalar) where {CA,B<:Basis{CA}} = BasedMultiVector{B}(MultiVector(CA, x))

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
    outrows, exprs, L === Union{} ? T : :(promote_type($T, $L))
end

@generated function _basis_coordinates(::Type{B}, x::MultiVector{CA,T,BI}) where {B<:Basis,CA,T,BI}
    rows, exprs, Tout = _apply_matrix_exprs(_bdata(B).from_canonical, BI, T)
    if isempty(rows)
        return Expr(:block, Expr(:meta, :inline), :(((1,), (zero($T),))))
    end
    K = length(rows)
    Expr(:block, Expr(:meta, :inline), :(c = coefficients(x)), :(($(Tuple(rows)), ($((:(convert($Tout, $e)) for e in exprs)...),))))
end

@generated function _basis_dual(::Type{B}, x::MultiVector{CA,T,BI}) where {B<:Basis,CA,T,BI}
    rows, exprs, Tout = _apply_matrix_exprs(_bdata(B).dual, BI, T)
    isempty(rows) && return :(MultiVector($CA, zero($T)))
    K = length(rows)
    Expr(:block, Expr(:meta, :inline), :(c = coefficients(x)),
        :(MultiVector{$CA,$Tout,$(Tuple(rows)),$K}(($((:(convert($Tout, $e)) for e in exprs)...),))))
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
(b::Basis{CA})(x::_Scalar) where {CA} = b(MultiVector(CA, x))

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

Returns the Gram matrix `G[i,j] = f_i ⋅ f_j` of the basis vectors `f_i` of `b`. Exact
metrics with integer entries are returned as integer matrices.
"""
function metric(b::Basis)
    B = typeof(b)
    CA = _canonical_type(B)
    rows = _matrixparam(B)
    n = order(CA)
    G = [sum(rows[i][k] * rows[j][k] * basesignature(CA, k) for k in 1:n) for i in 1:n, j in 1:n]
    eltype(G) <: Rational && all(x -> isone(denominator(x)), G) ? numerator.(G) : G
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

basis(b::Basis) = NamedTuple{Tuple(_bdata(b).symbols[2:end])}(ntuple(k -> basevector(b, k + 1), dimension(b) - 1))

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
    names = map(i -> isone(i) ? "" : string(basesymbol(b, i)), baseindices(x))
    _show_terms(io, names, coefficients(x))
    iszero(x) || _algebra_known(io) || print(io, " ∈ ", b)
end

# ---------------------------------------------------------------------------------------
# Arithmetic: all operations are basis independent and computed canonically.

@noinline _basis_mismatch(a, b) = throw(ArgumentError(
    "Cannot combine multivectors presented in different bases ($(algebra(a)) and $(algebra(b))); convert one operand with b(x) first."))

for op in (:+, :-, :*, :/, :\, :∧, :⋅, :⨼, :⨽, :⋆, :×₋, :×₊, :≀)
    @eval begin
        @inline ($op)(a::BasedMultiVector{B}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(_mv(a), _mv(b)))
        ($op)(a::BasedMultiVector, b::BasedMultiVector) = _basis_mismatch(a, b)
        @inline ($op)(a::BasedMultiVector{B}, b::Union{MultiVector,_Scalar}) where {B<:Basis} = _wrap(B, ($op)(_mv(a), b))
        @inline ($op)(a::Union{MultiVector,_Scalar}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(a, _mv(b)))
    end
end

for op in (:-, :reverse, :~, :conj, :grin, :even, :odd, :exp, :inv, :prune, :extend,
           :log, :sqrt, :sin, :cos, :tan, :sinh, :cosh, :tanh,
           :real, :imag, :complex, :float, :normalize)
    @eval @inline ($op)(x::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, ($op)(_mv(x)))
end
^(x::BasedMultiVector{B}, n::Integer) where {B<:Basis} = _wrap(B, _mv(x)^n)
^(x::BasedMultiVector{B}, t::_Scalar) where {B<:Basis} = _wrap(B, _mv(x)^t)
Base.literal_pow(::typeof(^), x::BasedMultiVector, ::Val{p}) where {p} = x^p
(//)(x::BasedMultiVector{B}, n::Union{Integer,Rational}) where {B<:Basis} = _wrap(B, _mv(x) // n)

zero(::Type{BasedMultiVector{B,M}}) where {B,M} = _wrap(B, zero(M))
zero(x::BasedMultiVector) = zero(typeof(x))
one(::Type{BasedMultiVector{B,M}}) where {B,M} = _wrap(B, one(M))
one(x::BasedMultiVector) = one(typeof(x))

for f in (:norm, :norm_sqr, :scalar, :iszero, :isone, :abs, :abs2)
    @eval ($f)(x::BasedMultiVector) = ($f)(_mv(x))
end
isgrade(x::BasedMultiVector, k::Integer) = isgrade(_mv(x), k)
grade(x::BasedMultiVector{B}, k::Integer) where {B<:Basis} = _wrap(B, grade(_mv(x), k))
(Λᵏ)(x::BasedMultiVector{B}, k) where {B<:Basis} = _wrap(B, Λᵏ(_mv(x), k))
maxgrade(x::BasedMultiVector{B}; kw...) where {B<:Basis} = ((y, k) = maxgrade(_mv(x); kw...); (_wrap(B, y), k))
mingrade(x::BasedMultiVector{B}; kw...) where {B<:Basis} = ((y, k) = mingrade(_mv(x); kw...); (_wrap(B, y), k))
convert(::Type{T}, x::BasedMultiVector) where {T<:_Scalar} = convert(T, _mv(x))

"""
    dual(x::BasedMultiVector)

Returns the dual of `x` with respect to its basis: the linear map sending each basis blade
`f_S` to the complementary blade `σ f_{S'}` with `f_S ∧ σ f_{S'} = f_1 ∧ … ∧ f_n`.
"""
@inline dual(x::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, _basis_dual(B, _mv(x)))

@inline (∨)(a::BasedMultiVector{B}, b::BasedMultiVector{B}) where {B<:Basis} = dual(dual(a) ∧ dual(b))
(∨)(a::BasedMultiVector, b::BasedMultiVector) = _basis_mismatch(a, b)
@inline (∨)(a::BasedMultiVector{B}, b::Union{MultiVector,_Scalar}) where {B<:Basis} = a ∨ _wrap(B, b)
@inline (∨)(a::Union{MultiVector,_Scalar}, b::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, a) ∨ b

# Blade and versor algorithms are basis independent.
log_versor(x::BasedMultiVector{B}) where {B<:Basis} = _wrap(B, log_versor(_mv(x)))
bivector_split(x::BasedMultiVector{B}; kw...) where {B<:Basis} = map(p -> _wrap(B, p), bivector_split(_mv(x); kw...))
function factorize(x::BasedMultiVector{B}; kw...) where {B<:Basis}
    scale, fs = factorize(_mv(x); kw...)
    scale, map(f -> _wrap(B, f), fs)
end
isblade(x::BasedMultiVector; kw...) = isblade(_mv(x); kw...)
isversor(x::BasedMultiVector; kw...) = isversor(_mv(x); kw...)
for f in (:project, :reject, :join, :meet)
    @eval begin
        $f(a::BasedMultiVector{B}, b::BasedMultiVector{B}; kw...) where {B<:Basis} = _wrap(B, $f(_mv(a), _mv(b); kw...))
        $f(a::BasedMultiVector, b::BasedMultiVector; kw...) = _basis_mismatch(a, b)
        $f(a::BasedMultiVector{B}, b::MultiVector; kw...) where {B<:Basis} = _wrap(B, $f(_mv(a), b; kw...))
        $f(a::MultiVector, b::BasedMultiVector{B}; kw...) where {B<:Basis} = _wrap(B, $f(a, _mv(b); kw...))
    end
end

polarize(x::BasedMultiVector) = x * pseudoscalar(algebra(x))
adjoint(x::BasedMultiVector) = polarize(x)

# Equality and hashing refer to the represented element, independent of the basis.
for T in (:BasedMultiVector, :MultiVector, :_Scalar)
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

# ---------------------------------------------------------------------------------------
# Algebras from a user metric

_is_rational_square(q::Rational) = q >= 0 && isqrt(numerator(q))^2 == numerator(q) && isqrt(denominator(q))^2 == denominator(q)
_rational_sqrt(q::Rational) = isqrt(numerator(q)) // isqrt(denominator(q))

# Finds vectors u_k (rows of U, in coordinates of the original basis) with u_k ⋅ u_l = 0 for
# k ≠ l and u_k ⋅ u_k = squares[k] ∈ {1, -1, 0}, using exact arithmetic when possible.
# Returns nothing if no exact solution was found.
function _diagonalize_metric(G::AbstractMatrix{W}, exact::Bool) where {W}
    n = size(G, 1)
    g(u, v) = dot(u, G * v)
    tol = exact ? zero(W) : 1e-12 * max(one(W), maximum(abs, G))
    isnull(q) = abs(q) <= tol
    rem = [W[i == j for j in 1:n] for i in 1:n]
    out = Tuple{Vector{W},Int}[]
    function accept!(u, sq)
        push!(out, (u, sq))
        if sq != 0
            for k in eachindex(rem)
                rem[k] = rem[k] - (g(rem[k], u) / sq) * u
            end
        end
    end
    while !isempty(rem)
        # A vector whose norm can be normalized to ±1.
        i = findfirst(v -> (q = g(v, v); !isnull(q) && (!exact || _is_rational_square(abs(q)))), rem)
        if exact && i === nothing
            # A null vector paired with a non-orthogonal vector gives an exact (+1, -1) pair.
            pair = nothing
            for a in eachindex(rem), c in eachindex(rem)
                a != c && isnull(g(rem[a], rem[a])) && !isnull(g(rem[a], rem[c])) && (pair = (a, c); break)
            end
            if pair !== nothing
                x, y = rem[pair[1]], rem[pair[2]]
                c, qy = g(x, y), g(y, y)
                u = y + ((1 - qy) / (2c)) * x
                w = y + ((-1 - qy) / (2c)) * x
                deleteat!(rem, sort([pair...]))
                accept!(u, 1)
                accept!(w, -1)
                continue
            end
        end
        if i === nothing
            # Null vectors orthogonal to everything remaining span the radical.
            r = findfirst(v -> all(w -> isnull(g(v, w)), rem), rem)
            if r !== nothing
                push!(out, (popat!(rem, r), 0))
                continue
            end
            exact || return nothing
            # Try small rational combinations with a square norm.
            found = false
            for a in eachindex(rem), c in eachindex(rem), t in (1, -1, 2, -2, 1//2, -1//2, 3, -3, 1//3, -1//3)
                a == c && continue
                v = rem[a] + t * rem[c]
                q = g(v, v)
                if !iszero(q) && _is_rational_square(abs(q))
                    rem[a] = v
                    found = true
                    break
                end
            end
            found && continue
            return nothing
        end
        v = popat!(rem, i)
        q = g(v, v)
        if !exact && isnull(q)
            # Floating point: split a null vector using its largest partner.
            c = argmax(map(w -> abs(g(v, w)), rem))
            y = popat!(rem, c)
            cc, qy = g(v, y), g(y, y)
            accept!(y + ((1 - qy) / (2cc)) * v, 1)
            accept!(y + ((-1 - qy) / (2cc)) * v, -1)
            continue
        end
        s = exact ? _rational_sqrt(abs(q)) : sqrt(abs(q))
        accept!(v / s, q > 0 ? 1 : -1)
    end
    out
end

"""
    CliffordAlgebra(G::AbstractMatrix, names::NTuple{N,Symbol} = (:e1, …, :eN))

Creates the Clifford algebra of the symmetric bilinear form with Gram matrix `G` and returns
it as a [`Basis`](@ref) whose basis vectors `names[i]` satisfy `names[i] ⋅ names[j] == G[i,j]`.
Computations take place in the canonical orthonormal algebra `Cl(p,q,r)` given by the
inertia of `G`, whose generators are named `γ1, γ2, …`.

Integer and rational metrics are diagonalized exactly whenever the metric is rationally
congruent to a diagonal form with entries ±1 and 0 (for example all metrics built from
orthonormal and null vectors, such as the conformal metric). Otherwise, and for
floating-point metrics, a floating-point change of basis is used.

```julia
b = CliffordAlgebra([1 0 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 0 -1; 0 0 0 -1 0], (:e1, :e2, :e3, :e₀, :e∞))
b.e₀ ⋅ b.e∞   # -1
```
"""
function CliffordAlgebra(G::AbstractMatrix, names::NTuple{N,Symbol} = ntuple(i -> Symbol(:e, i), size(G, 1))) where {N}
    n = size(G, 1)
    size(G) == (n, n) && n == N || throw(ArgumentError("The metric must be $N×$N to match the $N basis names."))
    exact = all(x -> x isa Union{Integer,Rational}, G)
    if exact
        Gx = Rational{BigInt}.(G)
        Gx == transpose(Gx) || throw(ArgumentError("The metric must be symmetric."))
        out = _diagonalize_metric(Gx, true)
        if out === nothing
            @warn "The metric is not rationally congruent to a diagonal form with entries ±1 and 0; using a floating-point change of basis."
            exact = false
        end
    end
    if !exact
        Gf = Float64.(G)
        isapprox(Gf, transpose(Gf)) || throw(ArgumentError("The metric must be symmetric."))
        out = _diagonalize_metric((Gf + transpose(Gf)) / 2, false)
    end
    order_key(sq) = sq == 1 ? 1 : sq == -1 ? 2 : 3
    sort!(out; by = x -> order_key(x[2]))
    p = count(x -> x[2] == 1, out)
    q = count(x -> x[2] == -1, out)
    U = reduce(vcat, map(x -> permutedims(x[1]), out))
    A = inv(U)
    ca = CliffordAlgebra(p, q, n - p - q, ntuple(i -> Symbol(:γ, i), n))
    b = Basis(ca, names, exact ? A : Float64.(A))
    Gb = metric(b)
    (exact ? Gb == G : isapprox(Gb, G; atol = 1e-10 * max(1, maximum(abs, G)))) ||
        error("Internal error: the constructed basis does not reproduce the metric.")
    b
end
