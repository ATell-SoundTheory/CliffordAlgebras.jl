# Algebra generator for CliffordAlgebras.jl

import Base.show
import Combinatorics.levicivita

"""
Internal cache for multiplication tables keyed by the CliffordAlgebra type.
Access is guarded by `_multtable_lock`.
"""
const _multtable_cache = IdDict{DataType, Any}()
const _multtable_lock = ReentrantLock()

"""
    _Basis

Integer representation of the basis of a Clifford algebra, shared by all code generators.
For the k-th basis blade, `blades[k]` lists its generators in stored order, `masks[k]` is
its generator bitmask and `signs[k]` the sign of the stored order relative to ascending
order. `index[mask + 1]` maps a bitmask back to its basis index and `metric[i]` is the
square of the i-th generator. `symbols[k]` is the name of the k-th basis blade and
`symbolindex` the inverse map. Instances must not be mutated.
"""
struct _Basis
    blades::Vector{Vector{Int}}
    masks::Vector{UInt64}
    signs::Vector{Int}
    index::Vector{Int}
    metric::Vector{Int}
    symbols::Vector{Symbol}
    symbolindex::Dict{Symbol,Int}
end

function _Basis(Np::Int, Nn::Int, Nz::Int, S::Tuple{Vararg{Symbol}} = ntuple(i -> Symbol(:e, i), Np + Nn + Nz))
    N = Np + Nn + Nz
    N <= 60 || throw(ArgumentError("Algebras of order above 60 are not supported."))
    blades = _basis_blades(N)
    masks = [foldl((m, i) -> m | (UInt64(1) << (i - 1)), b; init = UInt64(0)) for b in blades]
    signs = [isempty(b) ? 1 : levicivita(sortperm(b)) for b in blades]
    index = zeros(Int, length(blades))
    for (k, m) in enumerate(masks)
        index[m + 1] = k
    end
    metric = [i <= Np ? 1 : i <= Np + Nn ? -1 : 0 for i in 1:N]
    symbols = [isempty(b) ? Symbol(:𝟏) : Symbol(map(i -> S[i], b)...) for b in blades]
    symbolindex = Dict(sym => k for (k, sym) in enumerate(symbols))
    _Basis(blades, masks, signs, index, metric, symbols, symbolindex)
end

# Number of transpositions needed to bring the ascending blades a and b into ascending order.
function _reordersign(a::UInt64, b::UInt64)
    a >>= 1
    n = 0
    while !iszero(a)
        n += count_ones(a & b)
        a >>= 1
    end
    iseven(n) ? 1 : -1
end

function _baseproduct(B::_Basis, i::Integer, j::Integer)
    ma = B.masks[i]
    mb = B.masks[j]
    s = _reordersign(ma, mb) * B.signs[i] * B.signs[j]
    common = ma & mb
    while !iszero(common)
        s *= B.metric[trailing_zeros(common) + 1]
        common &= common - one(common)
    end
    k = B.index[(ma ⊻ mb) + 1]
    (k, s * B.signs[k])
end

_basegrade(B::_Basis, n::Integer) = count_ones(B.masks[n])
_basereverse(B::_Basis, n::Integer) = iseven(_basegrade(B, n) ÷ 2) ? 1 : -1

"""
    multiplicationtable(B::_Basis)

Generates the multiplication table of the basis: entry `[l, r]` is the tuple of basis index and coefficient of the product of basis elements `l` and `r`.
"""
function multiplicationtable(B::_Basis)
    K = length(B.masks)
    [_baseproduct(B, kl, kr) for kl in 1:K, kr in 1:K]
end

"""
    CliffordAlgebra(Npos::Integer, Nneg::Integer, Nzero::Integer, S::NTuple(N,Symbol))

Singleton instance of the type CliffordAlgebra that describes a geometric algebra with the signature (Npos,Nneg,Nzero), base symbols S.
The base symbols are in order of the signature.
"""
struct CliffordAlgebra{Np,Nn,Nz,S}
    function CliffordAlgebra(
        Npos::Integer,
        Nneg::Integer,
        Nzero::Integer,
        BaseSymbols::NTuple{N,Symbol},
    ) where {N}
        Npos = Int(Npos)
        Nneg = Int(Nneg)
        Nzero = Int(Nzero)
        @assert Npos >= 0 && Nneg >= 0 && Nzero >=0 "Algebra signature must be non-negative."
        @assert Npos + Nneg + Nzero == N "Base symbol count must match signature."
        new{Npos,Nneg,Nzero,BaseSymbols}()
    end
end

# Generated so the basis is a per-type compile-time constant. Generators may call this,
# unlike a global cache, because it does not depend on mutable global state.
@generated function _basis(::Type{CA}) where {Np,Nn,Nz,S,CA<:CliffordAlgebra{Np,Nn,Nz,S}}
    B = _Basis(Np, Nn, Nz, S)
    :($B)
end
_basis(ca::CliffordAlgebra) = _basis(typeof(ca))

# Basis index of the blade named `name`, or 0 if there is none.
_baseindex(CA::Type{<:CliffordAlgebra}, name::Symbol) = get(_basis(CA).symbolindex, name, 0)

"""
    CliffordAlgebra(N::Integer)

Generates a geometric algebra with signature (N,0,0).
"""
function CliffordAlgebra(N::Integer)
    @assert N>=0 "Algebra signature must be non-negative."
    CliffordAlgebra(N, 0, 0, ntuple(i -> Symbol(:e, i), N))
end

"""
    CliffordAlgebra(Npos::Integer, Nneg::Integer)

Generates a geometric algebra with signature (Npos,Nneg,0).
"""
function CliffordAlgebra(Npos::Integer, Nneg::Integer)
    @assert Npos >= 0 && Nneg >= 0 "Algebra signature must be non-negative."
    CliffordAlgebra(Npos, Nneg, 0, ntuple(i -> Symbol(:e, i), Npos + Nneg))
end

"""
    CliffordAlgebra(Npos::Integer, Nneg::Integer, Nzero::Integer)

Generates a geometric algebra with signature (Npos,Nneg,Nzero).
"""
function CliffordAlgebra(Npos::Integer, Nneg::Integer, Nzero::Integer)
    @assert Npos >= 0 && Nneg >= 0 && Nzero >= 0 "Algebra signature must be non-negative."
    CliffordAlgebra(Npos, Nneg, Nzero, ntuple(i -> Symbol(:e, i), Npos + Nneg + Nzero))
end

"""
    CliffordAlgebra(a::Symbol)

Generates a predefined algebra from a identifier. Known algebras are
    - :Hyperbolic or :Hyper
    - :Complex or :ℂ
    - :Dual or :Grassmann
    - :Grassmann2D or :G2
    - :Grassmann3D or :G3
    - :Quaternions or :ℍ
    - :Cl2 and :Cl3
    - :Spacetime
    - :PGA2D or :Projective2D or :Plane2D
    - :PGA3D or :Projective3D or :Plane3D
    - :CGA2D or :Conformal2D
    - :CGA3D or :Conformal3D
    - :DCGA3D or :DoubleConformal3D
    - :TCGA3D or :TripleConformal3D
    - :DCGSTA or :DoubleConformalSpacetime
    - :QCGA or :QuadricConformal
"""
function CliffordAlgebra(a::Symbol)
    if a in (:Hyperbolic, :Hyper)
        return CliffordAlgebra(1, 0, 0, (:j,))
    elseif a in (:Complex, :ℂ)
        return CliffordAlgebra(0, 1, 0, (:i,))
    elseif a in (:Dual, :Grassmann)
        return CliffordAlgebra(0, 0, 1, (:ε,))
    elseif a in (:Grassmann2D, :G2)
        return CliffordAlgebra(0, 0, 2, (:ε₁, :ε₂))
    elseif a in (:Grassmann3D, :G3)
        return CliffordAlgebra(0, 0, 3, (:ε₁, :ε₂, :ε₃))
    elseif a in (:Quaternions, :ℍ)
        return CliffordAlgebra(0, 2, 0, (:i, :j))
    elseif a in (:Cl2,)
        return CliffordAlgebra(2)
    elseif a in (:Cl3,)
        return CliffordAlgebra(3)
    elseif a in (:Spacetime, :STA)
        return CliffordAlgebra(1, 3, 0, (:t, :x, :y, :z))
    elseif a in (:PGA2D, :Projective2D, :Plane2D)
        return CliffordAlgebra(2, 0, 1, (:e1, :e2, :e0))
    elseif a in (:PGA3D, :Projective3D, :Plane3D)
        return CliffordAlgebra(3, 0, 1, (:e1, :e2, :e3, :e0))
    elseif a in (:CGA2D, :Conformal2D)
        return CliffordAlgebra(3, 1, 0, (:e1, :e2, :e₊, :e₋))
    elseif a in (:CGA3D, :Conformal3D)
        return CliffordAlgebra(4, 1, 0, (:e1, :e2, :e3, :e₊, :e₋))
    elseif a in (:DCGA3D, :DoubleConformal3D)
        return CliffordAlgebra(6, 2)
    elseif a in (:TCGA3D, :TripleConformal3D)
        return CliffordAlgebra(9, 3)
    elseif a in (:DCGSTA, :DoubleConformalSpacetime)
        return CliffordAlgebra(4, 8, 0, (:t₁, :t₂, :e₊₁, :e₊₂, :x₁, :x₂, :y₁, :y₂, :z₁, :z₂, :e₋₁, :e₋₂))
    elseif a in (:QCGA, :QuadricConformal)
        return CliffordAlgebra(9, 6)
    else
        throw(ArgumentError("Unknown algebra."))
    end
end


"""
    basesymbols(::CliffordAlgebra)
    basesymbols(::Type{<:CliffordAlgebra})

Returns the 1-vector space basis symbols of the algebra.
"""
basesymbols(::Type{<:CliffordAlgebra{Np,Nn,Nz,S}}) where {Np,Nn,Nz,S} = S
basesymbols(ca::CliffordAlgebra) = basesymbols(typeof(ca))

"""
    basetable(::CliffordAlgebra)
    basetable(::Type{<:CliffordAlgebra})

Returns the internal basis table of the algebra.
"""
# The table depends only on the order. Generating it per type embeds it as a
# compile-time constant without storing it in the type itself.
@generated function basetable(::Type{CA}) where {CA<:CliffordAlgebra}
    bt = Tuple(Tuple(b) for b in _basis(CA).blades)
    :($bt)
end
basetable(ca::CliffordAlgebra) = basetable(typeof(ca))

"""
    multtable(::CliffordAlgebra)
    multtable(::Type{<:CliffordAlgebra})

Returns the internal multiplication table of the geometric product of the algebra as a matrix
whose entry `[l, r]` is the tuple of basis index and coefficient of the product of basis elements `l` and `r`.
Multiplication tables are cached per algebra type to avoid recomputation.
"""
function multtable(::Type{CA}) where {CA<:CliffordAlgebra}
    lock(_multtable_lock) do
        get!(() -> multiplicationtable(_basis(CA)), _multtable_cache, CA)
    end
end
multtable(ca::CliffordAlgebra) = multtable(typeof(ca))

"""
    baseproduct(::CliffordAlgebra, nleft::Integer, nright::Integer)
    baseproduct(::Type{<:CliffordAlgebra}, nleft::Integer, nright::Integer)

Returns a tuple holding the basis index and the scalar coefficient of the geometric product of the two basis vectors with indices nleft and nright.
"""
baseproduct(CA::Type{<:CliffordAlgebra}, nleft::Integer, nright::Integer) = _baseproduct(_basis(CA), nleft, nright)
baseproduct(ca::CliffordAlgebra, nleft::Integer, nright::Integer) = baseproduct(typeof(ca), nleft, nright)

"""
    order(::CliffordAlgebra)
    order(::Type{<:CliffordAlgebra})

Returns the order of the algebra. The order is the sum of the signature and the dimension of the underlying 1-vector space and the maximum grade for multivectors.
"""
order(::Type{<:CliffordAlgebra{Np,Nn,Nz}}) where {Np,Nn,Nz} = Np + Nn + Nz
order(ca::CliffordAlgebra) = order(typeof(ca))

"""
    signature(::CliffordAlgebra)
    signature(::Type{<:CliffordAlgebra})

Returns the signature of the algebra.
"""
signature(::Type{<:CliffordAlgebra{Np,Nn,Nz}}) where {Np,Nn,Nz} = (Np, Nn, Nz)
signature(ca::CliffordAlgebra) = signature(typeof(ca))

"""
    basesignature(::CliffordAlgebra, n::Integer)
    basesignature(::Type{<:CliffordAlgebra}, n::Integer)

Returns the signature value of the n-th basis 1-vector. The return value is +1, -1 or 0.
"""
function basesignature(CA::Type{<:CliffordAlgebra{Np,Nn,Nz}}, n::Integer) where {Np,Nn,Nz}
    @assert 1 <= n <= order(CA)
    if n <= Np
        return +1
    elseif n <= Np + Nn
        return -1
    else
        return 0
    end
end

basesignature(ca::CliffordAlgebra, n::Integer) = basesignature(typeof(ca), n)

"""
    dimension(::CliffordAlgebra)
    dimension(::Type{<:CliffordAlgebra})

Returns the dimension of the algebra, i.e. the number of coefficients in a general multivector.
"""
dimension(CA::Type{<:CliffordAlgebra}) = 2^order(CA)
dimension(ca::CliffordAlgebra) = dimension(typeof(ca))

"""
    character(::CliffordAlgebra)
    character(::Type{<:CliffordAlgebra})

Returns the square of the pseudoscalar of the algebra.
"""
character(CA::Type{<:CliffordAlgebra}) = baseproduct(CA, dimension(CA), dimension(CA))[2]
character(ca::CliffordAlgebra) = character(typeof(ca))

"""
    basegrade(::CliffordAlgebra, n::Integer)
    basegrade(::Type{<:CliffordAlgebra}, n::Integer)

Returns the grade of the n-th basis multivector of the algebra.
"""
basegrade(CA::Type{<:CliffordAlgebra}, n::Integer) = _basegrade(_basis(CA), n)
basegrade(ca::CliffordAlgebra, n::Integer) = basegrade(typeof(ca), n)

"""
    basereverse(::CliffordAlgebra, n::Integer)
    basereverse(::Type{<:CliffordAlgebra}, n::Integer)

Returns the sign change of the n-th basis multivector under reversal.
"""
basereverse(CA::Type{<:CliffordAlgebra}, n::Integer) = _basereverse(_basis(CA), n)
basereverse(ca::CliffordAlgebra, n::Integer) = basereverse(typeof(ca), n)

"""
    basesymbol(::CliffordAlgebra, n::Integer)
    basesymbol(::Type{<:CliffordAlgebra}, n::Integer)

Returns the symbol used for the n-th basis multivector of the algebra.
"""
function basesymbol(CA::Type{<:CliffordAlgebra}, n::Integer)
    @assert 1 <= n <= dimension(CA)
    _basis(CA).symbols[n]
end

basesymbol(ca::CliffordAlgebra, n::Integer) = basesymbol(typeof(ca), n)


"""
    cayleytable(io::IO, ca::CliffordAlgebra)
    cayleytable(io::IO, CA::Type{<:CliffordAlgebra})

Generates a Cayley table view of the algebra.
"""
cayleytable(io::IO, ca::CliffordAlgebra) = cayleytable(io, typeof(ca))

function cayleytable(io::IO, CA::Type{<:CliffordAlgebra})
    dim = dimension(CA)
    bs = map(s -> s == Symbol() ? Symbol("1") : s, ntuple(k -> basesymbol(CA, k), dim))
    mt = multtable(CA)
    table = Matrix{String}(undef, dim, dim)
    for col = 1:dim
        for row = 1:dim
            baseidx, coeff = mt[row, col]
            @assert coeff in (-1, 0, 1)
            if baseidx == 1
                table[row, col] = coeff == -1 ? "-1" : coeff == 1 ? "+1" : "0"
            else
                if iszero(coeff)
                    table[row, col] = "0"
                else
                    table[row, col] = string(coeff > 0 ? :+ : :-, bs[baseidx])
                end
            end
        end
    end
    lines = vcat(0, cumsum([binomial(order(CA), i) for i = 0:order(CA)]))
    _render_table(
        io,
        table;
        show_row_number = false,
        crop = :none,
        show_header = false,
        alignment = :c,
        vlines = lines,
        hlines = lines,
    )
end


"""
    signaturetable(io::IO, ca::CliffordAlgebra)
    signaturetable(io::IO, CA::Type{<:CliffordAlgebra})

Prints the 1-vector basis symbols and their squares.
"""
signaturetable(io::IO, ca::CliffordAlgebra) = signaturetable(io, typeof(ca))

function signaturetable(io::IO, CA::Type{<:CliffordAlgebra})
    bs = ntuple( k -> basesymbol(CA, k+1), order(CA))
    table = Matrix{String}(undef, order(CA), 2)
    for (n,s) = enumerate(bs)
        sig = basesignature(CA,n)
        table[n,1] = string(s)
        table[n,2] = sig == +1 ? "+1" : sig == -1 ? "-1" : "0"
    end
    _render_table(
        io,
        table;
        show_row_number = false,
        crop = :none,
        show_header = false,
        alignment = :c,
    )
end

function show(io::IO, ca::CliffordAlgebra)
    (Np, Nn, Nz) = signature(ca)
    print(io, "Cl(", Np, ",", Nn, ",", Nz, ")")
end

# --- Table rendering backends ---
# The core package ships a minimal Unicode renderer so it does not depend on
# PrettyTables. The PrettyTables package extension registers its own backend
# at load time instead of overwriting methods (which breaks precompilation).
abstract type _TableBackend end
struct _FallbackTableBackend <: _TableBackend end

const _TABLE_BACKEND = Ref{_TableBackend}(_FallbackTableBackend())

_render_table(io::IO, table; kwargs...) = _render_table(_TABLE_BACKEND[], io, table; kwargs...)

function _render_table(
    ::_FallbackTableBackend,
    io::IO,
    table;
    show_row_number::Bool = false,
    crop = :none,
    show_header::Bool = false,
    alignment = :c,
    vlines = nothing,
    hlines = nothing,
)
    nrows, ncols = size(table)
    # compute column widths (max textwidth per column)
    widths = fill(0, ncols)
    for j in 1:ncols
        maxw = 0
        for i in 1:nrows
            w = textwidth(String(table[i,j]))
            if w > maxw
                maxw = w
            end
        end
        widths[j] = maxw
    end
    # Normalize line positions
    vset = Set{Int}()
    if vlines === nothing
        # default: separators at all column boundaries (PrettyTables default)
        for k in 0:ncols
            push!(vset, k)
        end
    else
        foreach(x -> (0 <= x <= ncols) && push!(vset, x), vlines)
        push!(vset, 0, ncols)
    end
    hset = Set{Int}()
    if hlines === nothing
        push!(hset, 0, nrows)
    else
        foreach(x -> (0 <= x <= nrows) && push!(hset, x), hlines)
        push!(hset, 0, nrows)
    end
    # helpers to draw border lines
    function _border_line(left::Char, mid::Char, inter::Char, right::Char)
        print(io, left)
        for j in 1:ncols
            print(io, repeat('─', widths[j] + 2))
            if j in vset && j < ncols
                print(io, inter)
            end
        end
        println(io, right)
    end
    # top border
    _border_line('┌', '─', '┬', '┐')
    # rows
    for i in 1:nrows
        # content line
        print(io, '│')
        for j in 1:ncols
            cell = String(table[i,j])
            pad = widths[j] - textwidth(cell)
            if alignment == :c
                lpad = pad ÷ 2
                rpad = pad - lpad
                print(io, ' ', repeat(' ', lpad), cell, repeat(' ', rpad), ' ')
            elseif alignment == :r
                print(io, ' ', repeat(' ', pad), cell, ' ')
            else
                # :l or any other
                print(io, ' ', cell, repeat(' ', pad), ' ')
            end
            if j in vset && j < ncols
                print(io, '│')
            end
        end
        println(io, '│')
        # horizontal separator after this row if requested (but not after last row; bottom border will be drawn)
        if i in hset && i < nrows
            _border_line('├', '─', '┼', '┤')
        end
    end
    # bottom border
    _border_line('└', '─', '┴', '┘')
    nothing
end
