# The @clifford macro: expressions fused into flat, symbolically simplified scalar code.

# A polynomial maps monomials (sorted vectors of variable ids) to rational coefficients; a
# symbolic multivector maps basis indices to polynomials.
const _Poly = Dict{Vector{Int},Rational{Int}}
const _SymMV = Dict{Int,_Poly}

function _padd!(p::_Poly, m::Vector{Int}, c::Rational{Int})
    iszero(c) && return p
    v = get(p, m, 0 // 1) + c
    iszero(v) ? delete!(p, m) : (p[m] = v)
    p
end

function _smv_add!(x::_SymMV, k::Int, p::_Poly, s::Rational{Int})
    iszero(s) && return x
    q = get!(_Poly, x, k)
    for (m, c) in p
        _padd!(q, m, s * c)
    end
    isempty(q) && delete!(x, k)
    x
end

_smv_scale(x::_SymMV, s::Rational{Int}) = foldl((y, (k, p)) -> _smv_add!(y, k, p, s), x; init = _SymMV())
_smv_add(x::_SymMV, y::_SymMV, s::Rational{Int} = 1 // 1) =
    foldl((z, (k, p)) -> _smv_add!(z, k, p, s), y; init = _smv_scale(x, 1 // 1))
_smv_map(f, x::_SymMV) = foldl(x; init = _SymMV()) do y, (k, p)
    k2, s = f(k)
    _smv_add!(y, k2, p, Rational{Int}(s))
end
_smv_filter(f, x::_SymMV) = _SymMV(k => p for (k, p) in x if f(k))
_smv_const(c) = iszero(c) ? _SymMV() : _SymMV(1 => _Poly(Int[] => Rational{Int}(c)))

# Bilinear products of symbolic multivectors; keep(ga, gb, gk) selects the product grades.
function _smv_product(B::_Basis, x::_SymMV, y::_SymMV, keep)
    z = _SymMV()
    for (i, p) in x, (j, q) in y
        k, s = _baseproduct(B, i, j)
        iszero(s) && continue
        keep(_basegrade(B, i), _basegrade(B, j), _basegrade(B, k)) || continue
        r = get!(_Poly, z, k)
        for (m1, c1) in p, (m2, c2) in q
            _padd!(r, sort!(vcat(m1, m2)), s * c1 * c2)
        end
        isempty(r) && delete!(z, k)
    end
    z
end

const _CL_PRODUCTS = Dict{Symbol,Function}(
    :* => (ga, gb, gk) -> true,
    :∧ => (ga, gb, gk) -> gk == ga + gb,
    :⨼ => (ga, gb, gk) -> gk == gb - ga,
    :⨽ => (ga, gb, gk) -> gk == ga - gb,
    :⋅ => (ga, gb, gk) -> gk == abs(ga - gb),
    :⋆ => (ga, gb, gk) -> gk == 0,
)
const _CL_BINARY = (:+, :-, :*, :∧, :∨, :⋅, :⨼, :⨽, :⋆, :×₋, :×₊, :≀)
const _CL_UNARY = (:reverse, :grin, :conj, :dual, :even, :odd, :polarize, :hodge,
                   :right_complement, :left_complement, :scalar)

# The basis index and sign of a blade written as a basis blade name, as a product of
# generator names (e.g. e2e1 in Cl(3) is -e1e2), or with a shared prefix followed by
# single-character generator indices (e12, e0123, e12₊), or nothing.
function _cl_blade(::Type{CA}, name::Symbol) where {CA}
    k = _baseindex(CA, name)
    k != 0 && return (k, 1)
    names = map(string, basesymbols(CA))
    r = _cl_blade_parse(CA, string(name), names)
    r === nothing || return r
    prefix = names[1][1:prevind(names[1], lastindex(names[1]))]
    if !isempty(prefix) && all(n -> startswith(n, prefix) && length(n) == length(prefix) + 1, names)
        s = string(name)
        startswith(s, prefix) && return _cl_blade_parse(CA, s[nextind(s, lastindex(prefix)):end],
                                                        [n[nextind(n, lastindex(prefix)):end] for n in names])
    end
    nothing
end

function _cl_blade_parse(::Type{CA}, s::String, names) where {CA}
    B = _basis(CA)
    gens = sort!([(g, i + 1) for (i, g) in enumerate(names)], by = g -> -ncodeunits(g[1]))
    idx, sign, pos = 1, 1, 1
    while pos <= ncodeunits(s)
        g = findfirst(g -> startswith(SubString(s, pos), g[1]), gens)
        g === nothing && return nothing
        idx, sg = _baseproduct(B, idx, gens[g][2])
        sign *= sg
        pos += ncodeunits(gens[g][1])
    end
    (idx, sign)
end

# The id of the variable with the given code.
function _cl_var!(vars::Vector{Any}, code)
    i = findfirst(isequal(code), vars)
    i === nothing || return i
    push!(vars, code)
    length(vars)
end

# Staged evaluation stores the nonlinear components of a product result in temporaries, so
# that later products reuse them instead of expanding into ever larger polynomials.
function _cl_stage!(x::_SymMV, vars, temps)
    temps === nothing && return x
    for (k, p) in x
        length(p) == 1 && length(first(keys(p))) <= 1 && continue
        name = Symbol(:t_, length(temps) + 1)
        push!(temps, name => p)
        x[k] = _Poly([_cl_var!(vars, name)] => 1 // 1)
    end
    x
end

# The canonical multivector type of an operand type (a BasedMultiVector is evaluated through
# its canonical multivector), or the type itself.
_cl_canonical(A) = A <: BasedMultiVector ? A.parameters[2] : A

# The user-defined basis of the operands, or nothing; mixing bases is an error.
function _cl_basis(args)
    Bs = unique([A.parameters[1] for A in args if A <: BasedMultiVector])
    length(Bs) <= 1 || throw(ArgumentError("@clifford: operands are presented in different bases."))
    isempty(Bs) ? nothing : Bs[1]
end

# A blade literal named in the user-defined basis Bs, as its canonical expansion.
function _cl_basis_blade(Bs, name::Symbol)
    s = findfirst(==(name), _bdata(Bs).symbols)
    s === nothing && return nothing
    x = _basis_blade(Bs, s)
    all(c -> c isa Union{Integer,Rational}, coefficients(x)) || throw(ArgumentError(
        "@clifford: blade literals of a basis with floating-point coefficients are not supported; pass `$name` as a variable."))
    _SymMV(b => _Poly(Int[] => Rational{Int}(c)) for (b, c) in zip(baseindices(x), coefficients(x)))
end

# Symbolic evaluation of a lowered program node. vars collects the code of each variable;
# temps, if not nothing, the temporaries of staged evaluation.
function _cl_eval(node, CA, B::_Basis, args, vars::Vector{Any}, temps = nothing)
    ev(n) = _cl_eval(n, CA, B, args, vars, temps)
    st(x) = _cl_stage!(x, vars, temps)
    d = length(B.masks)
    head = node[1]
    if head === :num
        return _smv_const(node[2])
    elseif head === :sym
        i, name = node[2], node[3]
        A = _cl_canonical(args[i])
        if A <: MultiVector
            return _SymMV(b => _Poly([_cl_var!(vars, :($(Symbol(:c_, i))[$k]))] => 1 // 1)
                          for (k, b) in enumerate(baseindices(A)))
        elseif A <: _Scalar
            return _SymMV(1 => _Poly([_cl_var!(vars, :(args[$i]))] => 1 // 1))
        elseif A === Nothing
            Bs = _cl_basis(args)
            lit = Bs === nothing ? nothing : _cl_basis_blade(Bs, name)
            lit === nothing || return lit
            bs = _cl_blade(CA, name)
            bs === nothing && throw(ArgumentError(
                "@clifford: `$name` is neither a defined variable nor a basis blade of Cl$(signature(CA))."))
            return iszero(bs[2]) ? _SymMV() : _SymMV(bs[1] => _Poly(Int[] => bs[2] // 1))
        else
            throw(ArgumentError("@clifford: unsupported operand `$name` of type $A; operands must be MultiVectors or numbers."))
        end
    elseif head === :neg
        return _smv_scale(ev(node[2]), -1 // 1)
    elseif head === :+
        return _smv_add(ev(node[2]), ev(node[3]))
    elseif head === :-
        return _smv_add(ev(node[2]), ev(node[3]), -1 // 1)
    elseif haskey(_CL_PRODUCTS, head)
        return st(_smv_product(B, ev(node[2]), ev(node[3]), _CL_PRODUCTS[head]))
    elseif head === :×₋ || head === :×₊
        a, b = ev(node[2]), ev(node[3])
        ab = _smv_product(B, a, b, _CL_PRODUCTS[:*])
        ba = _smv_product(B, b, a, _CL_PRODUCTS[:*])
        return st(_smv_scale(_smv_add(ab, ba, head === :×₋ ? -1 // 1 : 1 // 1), 1 // 2))
    elseif head === :≀
        a = ev(node[2])
        ab = st(_smv_product(B, a, ev(node[3]), _CL_PRODUCTS[:*]))
        return st(_smv_product(B, ab, _smv_map(k -> (k, _basereverse(B, k)), a), _CL_PRODUCTS[:*]))
    elseif head === :∨
        du(x) = _smv_map(k -> (d + 1 - k, 1), x)
        return du(st(_smv_product(B, du(ev(node[2])), du(ev(node[3])), _CL_PRODUCTS[:∧])))
    end
    x = ev(node[2])
    if head === :reverse
        return _smv_map(k -> (k, _basereverse(B, k)), x)
    elseif head === :grin
        return _smv_map(k -> (k, isodd(_basegrade(B, k)) ? -1 : 1), x)
    elseif head === :conj
        return _smv_map(k -> (k, _basereverse(B, k) * (isodd(_basegrade(B, k)) ? -1 : 1)), x)
    elseif head === :dual
        return _smv_map(k -> (d + 1 - k, 1), x)
    elseif head === :right_complement
        return _smv_map(k -> (d + 1 - k, _baseproduct(B, k, d + 1 - k)[2]), x)
    elseif head === :left_complement
        return _smv_map(k -> (d + 1 - k, _baseproduct(B, d + 1 - k, k)[2]), x)
    elseif head === :even || head === :odd
        return _smv_filter(k -> isodd(_basegrade(B, k)) == (head === :odd), x)
    elseif head === :scalar
        return _smv_filter(==(1), x)
    elseif head === :grade
        return _smv_filter(k -> _basegrade(B, k) == node[3], x)
    elseif head === :polarize || head === :hodge
        I = _SymMV(d => _Poly(Int[] => 1 // 1))
        y = head === :hodge ? _smv_map(k -> (k, _basereverse(B, k)), x) : x
        return _smv_product(B, y, I, _CL_PRODUCTS[:*])
    end
    throw(ArgumentError("@clifford: internal error, unknown operation $head"))
end

function _cl_polyexpr(p::_Poly, vars)
    terms = map(sort!(collect(p); by = first)) do (m, c)
        factors = Any[vars[v] for v in m]
        mono = isempty(factors) ? 1 : length(factors) == 1 ? factors[1] : Expr(:call, :*, factors...)
        c == 1 ? mono : c == -1 ? :(-$mono) :
        isone(denominator(c)) ? :($(numerator(c)) * $mono) : :($c * $mono)
    end
    length(terms) == 1 ? terms[1] : Expr(:call, :+, terms...)
end

function _cl_algebra(ca, args)
    CAs = unique([A.parameters[1] for A in map(_cl_canonical, args) if A <: MultiVector])
    ca !== Nothing && push!(CAs, ca <: CliffordAlgebra ? ca : ca.parameters[1])
    CAs = unique(CAs)
    length(CAs) == 1 || throw(ArgumentError(isempty(CAs) ?
        "@clifford: no multivector operand determines the algebra; pass it with `@clifford ca=algebra expr`." :
        "@clifford: operands belong to different algebras."))
    CAs[1]
end

# Number of multiplications and additions to evaluate a polynomial.
_cl_cost(p::_Poly) = max(length(p) - 1, 0) +
    sum(((m, c),) -> max(length(m) - 1, 0) + !(abs(c) == 1 || isempty(m)), p; init = 0)

# The program is a type parameter encoded as a Symbol of its printed form (tuples of Symbols
# are not valid type parameters on Julia 1.6).
_cl_encode(prog) = Symbol(repr(prog))
_cl_decode(s::Symbol) = _cl_tree(Meta.parse(String(s)))
_cl_tree(x) = x
_cl_tree(x::QuoteNode) = x.value
function _cl_tree(x::Expr)
    x.head === :tuple && return Tuple(map(_cl_tree, x.args))
    x.head === :call && x.args[1] === :// && return Rational{Int}(_cl_tree(x.args[2]), _cl_tree(x.args[3]))
    x.head === :call && x.args[1] === :- && length(x.args) == 2 && return -_cl_tree(x.args[2])
    throw(ArgumentError("@clifford: internal error decoding $x"))
end

@generated function _clifford_eval(::Val{progsym}, ::Val{astuple}, ca, args...) where {progsym,astuple}
    prog = _cl_decode(progsym)
    CA = _cl_algebra(ca, args)
    B = _basis(CA)
    top = prog[1] === :scalar
    # Full expansion determines the nonzero components exactly; staged evaluation is used
    # instead if it is cheaper, computing only those components and the temporaries they need.
    vars = Any[]
    full = _cl_eval(prog, CA, B, args, vars)
    BI = sort!(collect(keys(full)))
    svars, temps = Any[], Pair{Symbol,_Poly}[]
    staged = _cl_eval(prog, CA, B, args, svars, temps)
    live = Set{Int}(v for k in BI for m in keys(get(staged, k, _Poly())) for v in m)
    livetemps = Pair{Symbol,_Poly}[]
    for (name, p) in Iterators.reverse(temps)
        _cl_var!(svars, name) in live || continue
        pushfirst!(livetemps, name => p)
        union!(live, (v for m in keys(p) for v in m))
    end
    fullcost = sum(k -> _cl_cost(full[k]), BI; init = 0)
    stagedcost = sum(k -> _cl_cost(get(staged, k, _Poly())), BI; init = 0) +
                 sum(t -> _cl_cost(t.second), livetemps; init = 0)
    usestaged = stagedcost < fullcost
    x, xvars, xtemps = usestaged ? (staged, svars, livetemps) : (full, vars, Pair{Symbol,_Poly}[])
    polys = [get(x, k, _Poly()) for k in BI]
    rational = any(c -> !isone(denominator(c)), (c for p in Iterators.flatten((polys, last.(xtemps))) for c in values(p)))
    types = Any[A <: MultiVector ? eltype(A) : A for A in map(_cl_canonical, args) if A <: Union{MultiVector,_Scalar}]
    rational && push!(types, Rational{Int})
    T = isempty(types) ? Int : :(promote_type($(types...)))
    pre = [A <: BasedMultiVector ? :($(Symbol(:c_, i)) = coefficients(_mv(args[$i]))) :
           :($(Symbol(:c_, i)) = coefficients(args[$i])) for (i, A) in enumerate(args) if A <: AbstractMultiVector]
    # results with operands in a user-defined basis are presented in that basis
    Bs = _cl_basis(args)
    wrap(e) = Bs === nothing ? e : :(_wrap($Bs, $e))
    tmp = [:($name = $(_cl_polyexpr(p, xvars))) for (name, p) in xtemps]
    coeffs = [:(convert(T, $(_cl_polyexpr(p, xvars)))) for p in polys]
    result = if top
        isempty(BI) ? :(zero(T)) : coeffs[1]
    else
        mv = isempty(BI) ? :(MultiVector($CA, zero(T))) :
             :(MultiVector{$CA,T,$(Tuple(BI)),$(length(BI))}(($(coeffs...),)))
        astuple ? (Bs === nothing && !isempty(BI) ? :(($(coeffs...),)) : :(coefficients($(wrap(mv))))) : wrap(mv)
    end
    Expr(:block, Expr(:meta, :inline), :(T = $T), pre..., tmp..., result)
end

# Lowers an expression to a program tree of tuples, collecting operands that are evaluated
# at runtime: variables, number literals, and all subexpressions @clifford does not fuse.
function _cl_lower(ex, operands)
    # repeated operands are passed once, so that their terms can cancel
    function operand(e, name = :_)
        i = findfirst(isequal(e), operands)
        i === nothing && (push!(operands, e); i = length(operands))
        (:sym, i, name)
    end
    lower(e) = _cl_lower(e, operands)
    if ex isa Symbol
        return operand(esc(:(@isdefined($ex) ? $ex : nothing)), ex)
    elseif ex isa Integer || ex isa Rational
        return (:num, ex)
    elseif ex isa Number
        return operand(ex)
    elseif ex isa Expr && ex.head === :call && ex.args[1] isa Symbol
        f, fargs = ex.args[1], ex.args[2:end]
        if f === :- && length(fargs) == 1
            return (:neg, lower(fargs[1]))
        elseif f === :~ && length(fargs) == 1
            return (:reverse, lower(fargs[1]))
        elseif f in _CL_BINARY && length(fargs) >= 2
            return foldl((a, b) -> (f, a, lower(b)), fargs[2:end]; init = lower(fargs[1]))
        elseif f === :/ && length(fargs) == 2
            den = fargs[2]
            den isa Integer && return (:*, lower(fargs[1]), (:num, 1 // den))
            return (:*, lower(fargs[1]), operand(esc(:(inv($den)))))
        elseif f === :^ && length(fargs) == 2 && fargs[2] isa Integer && fargs[2] >= 0
            fargs[2] == 0 && return (:num, 1)
            b = lower(fargs[1])
            return foldl((a, _) -> (:*, a, b), 2:fargs[2]; init = b)
        elseif f in _CL_UNARY && length(fargs) == 1
            return (f, lower(fargs[1]))
        elseif f in (:grade, :Λᵏ) && length(fargs) == 2 && fargs[2] isa Integer
            return (:grade, lower(fargs[1]), fargs[2])
        end
    elseif ex isa Expr && ex.head === Symbol("'") && length(ex.args) == 1
        return (:polarize, lower(ex.args[1]))
    end
    operand(esc(ex))
end

"""
    @clifford [ca=algebra] [tuple=true] expr

Evaluates the Clifford algebra expression `expr` as one fused computation: the expression
is expanded symbolically in the coefficients of its operands, terms that cancel are removed
exactly, and the remaining coefficients are computed directly, without intermediate
multivectors. For example, the product of a vector with itself yields only a scalar, and a
rotor applied to a vector only a vector, even when the operand is used several times.

```julia
pga = CliffordAlgebra(:PGA3D)
(; e1, e2, e3, e0) = basis(pga)
M = exp(0.3 * (e1 ∧ e2) + 0.1 * (e0 ∧ e3))
p = dual(1.0 * e1 + 2.0 * e2 + e0)

@clifford M ≀ p                  # == M ≀ p, as a single flat expression
@clifford scalar(p ⋆ ~p)         # a number
@clifford (M ≀ p) ∨ e12          # blade literals by name (also e2e1, e0e3, ...)
@clifford tuple=true M ≀ p       # the coefficient tuple of the result
```

Supported in fused form: `+`, `-`, `*`, `∧`, `∨`, `⋅`, `⨼`, `⨽`, `⋆`, `×₋`, `×₊`, `≀`, `~`,
`'`, `reverse`, `grin`, `conj`, `dual`, `right_complement`, `left_complement`, `hodge`,
`polarize`, `even`, `odd`, `scalar`, `grade(x, k)` and `Λᵏ(x, k)` with a literal `k`, integer
powers `x^n`, and division by integer literals. Integer and rational literals are exact.

Operands are variables holding multivectors (also in a user-defined [`Basis`](@ref), whose
blade names can then be used as literals and in which the result is presented) or numbers.
Identifiers that are not defined are basis blades of the algebra, written as blade names or
products of generator names. All
other subexpressions, e.g. `exp(B)`, `inv(x)`, `x / y` (as `x * inv(y)`) or `R^t`, are
evaluated normally first and enter the fused expression as operands. The algebra is that of
the multivector operands, or `ca=algebra` if there are none. If the whole expression is
`scalar(...)`, the result is a number; with `tuple=true` it is the coefficient tuple.

The generated code has no branches or allocations, so it also runs in GPU kernels.
"""
macro clifford(args...)
    isempty(args) && throw(ArgumentError("@clifford requires an expression."))
    ex = args[end]
    ca = :nothing
    astuple = false
    for o in args[1:end-1]
        o isa Expr && o.head === :(=) && o.args[1] isa Symbol ||
            throw(ArgumentError("@clifford options must be `ca=algebra` or `tuple=true`, got $o."))
        key, val = o.args
        if key === :ca
            ca = esc(val)
        elseif key === :tuple
            val isa Bool || throw(ArgumentError("@clifford: tuple must be true or false."))
            astuple = val
        else
            throw(ArgumentError("@clifford: unknown option $key."))
        end
    end
    operands = Any[]
    prog = _cl_lower(ex, operands)
    :(_clifford_eval(Val{$(QuoteNode(_cl_encode(prog)))}(), Val{$astuple}(), $ca, $(operands...)))
end
