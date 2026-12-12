const _DISPLAY_STYLES = (:default, :subscript)
const _display_style = Ref(:default)

"""
    set_display_style(style::Symbol)

Sets the default style used to print basis blades of multivectors and returns the previous
style. Available styles:

  - `:default`: blade names as stored in the algebra, e.g. `e1e2`.
  - `:subscript`: indices as Unicode subscripts, e.g. `e₁₂`. Indices of different lengths
    (`e1e10`) or different prefixes (`e1e₊` in CGA) are subscripted vector by vector.

The style can be overridden for a single output with `IOContext(io, :clifford_style => style)`.
"""
function set_display_style(style::Symbol)
    style in _DISPLAY_STYLES || throw(ArgumentError("Unknown display style $(repr(style)). Available styles: $(_DISPLAY_STYLES)."))
    old = _display_style[]
    _display_style[] = style
    old
end

"""
    display_style()

Returns the current default display style, see [`set_display_style`](@ref).
"""
display_style() = _display_style[]

_display_style_of(io::IO) = get(io, :clifford_style, _display_style[])::Symbol

const _SUBSCRIPTS = Dict(zip("0123456789+-", "₀₁₂₃₄₅₆₇₈₉₊₋"))
const _UNSUBSCRIPTS = Dict(v => k for (k, v) in _SUBSCRIPTS)

# Splits a basis vector name into a prefix and a trailing index of digits (ASCII or
# subscript) and subscript signs, the index normalized to ASCII.
function _split_index(name::AbstractString)
    chars = collect(name)
    n = length(chars)
    while n > 0 && (isdigit(chars[n]) || chars[n] in keys(_UNSUBSCRIPTS))
        n -= 1
    end
    prefix = String(chars[1:n])
    index = String([get(_UNSUBSCRIPTS, c, c) for c in chars[n+1:end]])
    isempty(prefix) ? (String(chars), "") : (prefix, index)
end

# Basis vector names of the k-th basis blade split into prefixes and indices, or nothing
# for the scalar.
function _blade_parts(CA::Type{<:CliffordAlgebra}, k::Integer)
    b = _basis(CA).blades[k]
    isempty(b) && return nothing
    S = basesymbols(CA)
    [_split_index(string(S[i])) for i in b]
end

# Whether the blade can be written with a single prefix and concatenated indices.
_mergeable(parts) = all(p -> p[1] == parts[1][1], parts) && all(p -> length(p[2]) == 1, parts)

_subscript(index::AbstractString) = String([_SUBSCRIPTS[c] for c in index])

function _bladename(CA::Type{<:CliffordAlgebra}, k::Integer, style::Symbol)
    isone(k) && return ""
    style === :default && return string(basesymbol(CA, k))
    parts = _blade_parts(CA, k)
    isnothing(parts) && return ""
    if _mergeable(parts)
        return first(parts[1]) * _subscript(join(last.(parts)))
    end
    join(p[1] * _subscript(p[2]) for p in parts)
end

_display_number(x) = x
_display_number(x::Rational) = isone(denominator(x)) ? numerator(x) : x

# Prints a coefficient with its sign; complex coefficients in parentheses.
_showcoefficient(io::IO, c::Real) = print(io, c < 0 ? "-" : "+", _display_number(c < 0 ? -c : c))
_showcoefficient(io::IO, c::Complex) = print(io, "+(", c, ")")

# Prints the nonzero terms "±c×name" of a multivector, or 0 if all coefficients vanish.
# names[k] is the blade name of coeffs[k]; an empty name denotes the scalar.
function _show_terms(io::IO, names, coeffs)
    if all(iszero, coeffs)
        print(io, 0)
        return
    end
    for (name, c) in zip(names, coeffs)
        iszero(c) && continue
        _showcoefficient(io, c)
        isempty(name) || print(io, "×", name)
    end
end

"""
    show_multivector(io::IO, mv::MultiVector)

Prints the multivector as a sum of its non-zero coefficients times the basis blades,
followed by the algebra unless `io` is `:compact` or the algebra is evident from the
`:typeinfo` of `io` (e.g. inside a homogeneous array). The blade names follow the
[display style](@ref set_display_style) of `io`.
"""
function show_multivector(io::IO, m::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    style = _display_style_of(io)
    style in _DISPLAY_STYLES || throw(ArgumentError("Unknown display style $(repr(style))."))
    _show_terms(io, map(k -> _bladename(CA, k, style), BI), coefficients(m))
    iszero(m) || _algebra_known(io) || print(io, " ∈ Cl", signature(CA))
end

# The algebra suffix is omitted in compact output and when the enclosing container already
# shows the concrete element type.
function _algebra_known(io::IO)
    get(io, :compact, false)::Bool && return true
    T = get(io, :typeinfo, Any)
    T isa DataType && T <: MultiVector
end

show(io::IO, m::MultiVector) = show_multivector(io, m)

# --- LaTeX ---

function _latexname(prefix::AbstractString)
    length(prefix) == 1 ? prefix : string("\\mathrm{", prefix, "}")
end

function _latexblade(CA::Type{<:CliffordAlgebra}, k::Integer)
    parts = _blade_parts(CA, k)
    isnothing(parts) && return ""
    vec((prefix, index)) = isempty(index) ? _latexname(prefix) : string(_latexname(prefix), "_{", index, "}")
    _mergeable(parts) && return vec((parts[1][1], join(last.(parts))))
    join(vec.(parts), " ")
end

function _latexnumber(x::Real)
    s = string(x)
    m = match(r"^(-?[0-9.]+)e(-?[0-9]+)$", s)
    isnothing(m) ? s : string(m[1], " \\times 10^{", m[2], "}")
end

_latexnumber(x::Rational) = isone(denominator(x)) ? string(numerator(x)) : string(x < 0 ? "-" : "", "\\frac{", abs(numerator(x)), "}{", denominator(x), "}")

function _latexnumber(z::Complex)
    re, im = reim(z)
    iszero(im) && return _latexnumber(re)
    imstr = isone(abs(im)) ? "i" : string(_latexnumber(abs(im)), "i")
    iszero(re) && return string(im < 0 ? "-" : "", imstr)
    string("(", _latexnumber(re), im < 0 ? " - " : " + ", imstr, ")")
end

_isnegative(c::Real) = c < 0
_isnegative(c::Complex) = real(c) < 0 || (iszero(real(c)) && imag(c) < 0)

"""
    latex(mv::MultiVector)

Returns a LaTeX math-mode string of the multivector, e.g. `1 + 2 e_{12}`. Basis vector
names with a trailing index are written with subscripts. Notebook frontends use it through
`show(io, MIME"text/latex"(), mv)`, which wraps it in `\$…\$`.
"""
function latex(m::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    io = IOBuffer()
    first = true
    for k = 1:K
        c = coefficients(m)[k]
        iszero(c) && continue
        blade = _latexblade(CA, BI[k])
        neg = _isnegative(c)
        first ? (neg && print(io, "-")) : print(io, neg ? " - " : " + ")
        a = neg ? -c : c
        if isempty(blade)
            print(io, _latexnumber(a))
        else
            isone(a) || print(io, _latexnumber(a), " ")
            print(io, blade)
        end
        first = false
    end
    first ? "0" : String(take!(io))
end

function show(io::IO, ::MIME"text/latex", m::MultiVector)
    print(io, "\$", latex(m), "\$")
end

# --- Basis bindings ---

"""
    basis(ca::CliffordAlgebra)
    basis(::Type{<:CliffordAlgebra})
    basis(b::Basis)

Returns a `NamedTuple` of the basis blades of the algebra or of a user-defined
[`Basis`](@ref) (excluding the scalar), keyed by their names. Destructure it to bind blades in any scope (Julia 1.7 or later):

```julia
(; e1, e2, e1e2) = basis(CliffordAlgebra(2))
```
"""
function basis(CA::Type{<:CliffordAlgebra})
    syms = Tuple(_basis(CA).symbols[2:end])
    NamedTuple{syms}(ntuple(k -> basevector(CA, k + 1), length(syms)))
end
basis(ca::CliffordAlgebra) = basis(typeof(ca))

_isliteralalgebra(x) = x isa Integer || x isa QuoteNode ||
    (x isa Expr && x.head === :tuple && all(a -> a isa Integer, x.args))

function _literalalgebra(x)
    x isa Integer && return CliffordAlgebra(x)
    x isa QuoteNode && return CliffordAlgebra(x.value::Symbol)
    CliffordAlgebra(x.args...)
end

"""
    @basis [name =] algebra [blade ...]

Binds the basis blades of `algebra` to variables named after them and returns the algebra.
With `name = algebra`, the algebra is also bound to `name`.

  - `@basis :PGA3D`, `@basis 3` or `@basis (3, 0, 1)`: the algebra is constructed at macro
    expansion and all blades are bound in the current scope (local or global).
  - `@basis cl3 e1 e2 e1e2`: binds only the listed blades of the algebra `cl3`, in any scope.
  - `@basis cl3`: binds all blades of the runtime value `cl3` as globals of the calling
    module.

The runtime forms also accept a user-defined [`Basis`](@ref). Use the forms above or `basis` destructuring inside functions.

```julia
julia> @basis P = :PGA2D;

julia> e1 + 2 * e0
+1×e1+2×e0 ∈ Cl(2, 0, 1)
```
"""
macro basis(args...)
    isempty(args) && throw(ArgumentError("@basis requires an algebra."))
    alg, names = args[1], args[2:end]
    target = nothing
    if alg isa Expr && alg.head === :(=)
        target, alg = alg.args
    end
    all(n -> n isa Symbol, names) || throw(ArgumentError("@basis blade names must be identifiers."))
    ca = gensym(:ca)
    assignments = Expr[]
    if !isempty(names)
        init = esc(alg)
        for n in names
            push!(assignments, :($(esc(n)) = basevector($ca, $(QuoteNode(n)))))
        end
    elseif _isliteralalgebra(alg)
        init = _literalalgebra(alg)
        CA = typeof(init)
        for (k, n) in enumerate(_basis(CA).symbols)
            k == 1 && continue
            push!(assignments, :($(esc(n)) = basevector($CA, $k)))
        end
    else
        init = esc(alg)
        push!(assignments, :(_define_basis!($__module__, $ca)))
    end
    bindtarget = isnothing(target) ? nothing : :($(esc(target)) = $ca)
    quote
        $ca = $init
        $(assignments...)
        $bindtarget
        $ca
    end
end

function _define_basis!(mod::Module, ca)
    for (name, blade) in pairs(basis(ca))
        Core.eval(mod, :($name = $blade))
    end
    nothing
end
