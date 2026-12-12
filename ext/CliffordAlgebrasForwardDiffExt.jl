module CliffordAlgebrasForwardDiffExt

using CliffordAlgebras
using CliffordAlgebras: _applymatfun, _MatPow
using ForwardDiff: Dual, Partials, value, partials

const _DualOrComplex{Tg,V,N} = Union{Dual{Tg,V,N},Complex{Dual{Tg,V,N}}}

_value(d::Dual) = value(d)
_value(z::Complex{<:Dual}) = complex(value(real(z)), value(imag(z)))
_partial(d::Dual, p) = partials(d, p)
_partial(z::Complex{<:Dual}, p) = complex(partials(real(z), p), partials(imag(z), p))

# Matrix functions of dual-number matrices, used by the general paths of log, sqrt, powers
# and the trigonometric functions. For a primary matrix function f,
#     f([A E; 0 A]) = [f(A) Df(A)[E]; 0 f(A)],
# so each partial is the upper right block of f applied to a block matrix of values. Nested
# duals (higher derivatives) recurse through the same method.
function CliffordAlgebras._applymatfun(f, M::AbstractMatrix{<:_DualOrComplex{Tg,V,N}}) where {Tg,V,N}
    A = map(_value, M)
    K = size(A, 1)
    Z = zero(A)
    blocks = ntuple(p -> _applymatfun(f, [A map(d -> _partial(d, p), M); Z A]), N)
    FA = N > 0 ? blocks[1][1:K, 1:K] : _applymatfun(f, A)
    _dual(Tg, FA, map(B -> B[1:K, K+1:2K], blocks))
end

_dual(Tg, FA::AbstractMatrix{<:Real}, dF) =
    [Dual{Tg}(FA[i, j], Partials(map(D -> D[i, j], dF))) for i in axes(FA, 1), j in axes(FA, 2)]
_dual(Tg, FA::AbstractMatrix{<:Complex}, dF) =
    [complex(Dual{Tg}(real(FA[i, j]), Partials(map(D -> real(D[i, j]), dF))),
             Dual{Tg}(imag(FA[i, j]), Partials(map(D -> imag(D[i, j]), dF))))
     for i in axes(FA, 1), j in axes(FA, 2)]

# A^t with a dual exponent: exp(t log A), each factor through the rule above.
CliffordAlgebras._applymatfun(p::_MatPow{<:Union{Dual,Complex{<:Dual}}}, M::AbstractMatrix) =
    _applymatfun(exp, p.t * _applymatfun(log, M))
CliffordAlgebras._applymatfun(p::_MatPow{<:Union{Dual,Complex{<:Dual}}}, M::AbstractMatrix{<:_DualOrComplex}) =
    _applymatfun(exp, p.t * _applymatfun(log, M))

end
