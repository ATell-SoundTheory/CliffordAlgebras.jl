module CliffordAlgebras

export CliffordAlgebra
export order, signature, dimension, character
export basesymbol, show, show_multivector
export cayleytable, signaturetable

export AbstractMultiVector, MultiVector
export zero, iszero, one, isone
export ==, algebra, eltype, isapprox
export baseindices, coefficients, coefficient
export scalar, prune, extend
export grade, isgrade, maxgrade, mingrade
export reverse, ~
export conj, grin, dual, even, odd
export right_complement, left_complement, hodge
export basevector, pseudoscalar, basis, @basis
export vector, matrix

export +, -, *, /, \
export ∧, ∨, ⋅, ⨼, ⨽, ⋆
export ×₊, ×₋, ≀
export inv, adjoint
export polarize, norm, norm_sqr
export Λᵏ, exp, outermorphism
export log, sqrt, ^, sin, cos, tan, sinh, cosh, tanh
export abs, abs2, normalize, float, muladd
export bivector_split, factorize, isblade, isversor, project, reject, meet
export @clifford

export Basis, BasedMultiVector, canonical, metric

include("utils.jl")
include("algebra.jl")
include("multivector.jl")
include("display.jl")
include("arithmetic.jl")
include("functions.jl")
include("numbers.jl")
include("blades.jl")
include("basis.jl")
include("macro.jl")
include("precompile.jl")

@static if VERSION >= v"1.11.0-DEV.469"
    eval(Expr(:public, :latex, :set_display_style, :display_style, :log_versor))
end

end
