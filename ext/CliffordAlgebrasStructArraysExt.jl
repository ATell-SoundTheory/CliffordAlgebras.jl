module CliffordAlgebrasStructArraysExt

using CliffordAlgebras: MultiVector, coefficients
import StructArrays

# A StructArray of multivectors stores one array per coefficient (struct of arrays).
StructArrays.staticschema(::Type{MultiVector{CA,T,BI,K}}) where {CA,T,BI,K} = NTuple{K,T}
StructArrays.component(x::MultiVector, i::Integer) = coefficients(x)[i]
StructArrays.createinstance(::Type{MV}, args...) where {MV<:MultiVector} = MV(args)

end
