# Coefficient and scalar types of multivectors.
const _Scalar = Union{Real,Complex}

# Utility functions for CliffordAlgebras.jl

"""
    _basis_blades(N::Int)

Enumerates the basis blades of the Clifford algebra of an N dimensional vector space,
ordered by grade and then colexicographically, as generator index vectors. Blades in the
upper half are reordered so that the Poincaré dual of every basis blade is another basis
blade with a positive sign.
"""
function _basis_blades(N::Int)
    blades = [Int[]]
    for n in 1:N
        s = collect(1:n)
        while true
            push!(blades, copy(s))
            j = findfirst(i -> s[i] + 1 < (i < n ? s[i+1] : N + 1), 1:n)
            j === nothing && break
            s[j] += 1
            for i in 1:j-1
                s[i] = i
            end
        end
    end
    K = length(blades)
    for k in (K ÷ 2 + 1):K
        b = blades[k]
        if length(b) >= 2 && levicivita(vcat(blades[K-k+1], b)) < 0
            b[end-1], b[end] = b[end], b[end-1]
        end
    end
    blades
end
