module CliffordAlgebrasChainRulesCoreExt

using CliffordAlgebras
using CliffordAlgebras: MultiVector, coefficients, coefficient, baseindices, _applymatfun, _MatPow
using ChainRulesCore

# Primary matrix functions with real Taylor coefficients, as used by _matrixfunction.
const _MatFun = Union{typeof(log),typeof(sqrt),typeof(exp),typeof(sin),typeof(cos),typeof(tan),
                      typeof(sinh),typeof(cosh),typeof(tanh),_MatPow{<:Real}}

# The adjoint of the Fréchet derivative Df(A) of such a function is Df(Aᴴ), which is the
# upper right block of f([Aᴴ Ȳ; 0 Aᴴ]).
function _matfun_adjoint(f, A, Ȳ)
    K = size(A, 1)
    Ah = collect(A')
    _applymatfun(f, [Ah Ȳ; zero(Ah) Ah])[1:K, K+1:2K]
end

function ChainRulesCore.rrule(::typeof(_applymatfun), f::_MatFun, A::AbstractMatrix{<:Union{Real,Complex}})
    Y = _applymatfun(f, A)
    project = ProjectTo(A)
    function applymatfun_pullback(dY)
        Ȳ = unthunk(dY)
        Ȳ isa AbstractZero && return (NoTangent(), NoTangent(), ZeroTangent())
        (NoTangent(), _exponent_tangent(f, A, Y, Ȳ), project(_matfun_adjoint(f, A, Ȳ)))
    end
    Y, applymatfun_pullback
end

_exponent_tangent(f, A, Y, Ȳ) = NoTangent()
# ∂(A^t)/∂t = A^t log(A)
_exponent_tangent(p::_MatPow, A, Y, Ȳ) =
    Tangent{typeof(p)}(t = real(sum(conj.(Ȳ) .* (Y * _applymatfun(log, A)))))

_number(x) = x
_number(::AbstractZero) = false

# d(x⁻¹) = -x⁻¹ dx x⁻¹; the pullback evaluates it on the basis blades of x and keeps the
# components that inv(x) stores.
function ChainRulesCore.rrule(::typeof(inv), x::MultiVector{CA,T,BI,K}) where {CA,T,BI,K}
    y = inv(x)
    function inv_pullback(dy)
        ȳ = unthunk(dy)
        ȳ isa AbstractZero && return (NoTangent(), ZeroTangent())
        c̄ = unthunk(ȳ.c)
        c̄ isa AbstractZero && return (NoTangent(), ZeroTangent())
        BIy = baseindices(y)
        g = ntuple(K) do k
            ek = MultiVector{CA,T,BI,K}(ntuple(i -> i == k ? one(T) : zero(T), K))
            d = y * ek * y
            -sum(m -> _number(c̄[m]) * coefficient(d, BIy[m]), eachindex(BIy))
        end
        (NoTangent(), Tangent{typeof(x)}(c = g))
    end
    y, inv_pullback
end

end
