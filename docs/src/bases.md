# Custom Bases and Metrics

```@meta
DocTestSetup = quote
    using CliffordAlgebras
end
```

Computations in CliffordAlgebras.jl always take place in the *canonical* basis of an
algebra: orthonormal generators that square to `+1`, `-1` or `0`. Many applications,
however, are more natural in another basis. The classic example is the null basis
`e₀, e∞` of conformal geometric algebra. A [`Basis`](@ref) describes such a basis, and a
[`BasedMultiVector`](@ref) presents multivectors in it:

- arithmetic is computed canonically, with the same performance as for `MultiVector`;
- coefficients, printing, the pseudoscalar, the dual and the regressive product refer to the
  chosen basis;
- integer and rational bases convert exactly.

## Defining a basis from vectors

```jldoctest bases
julia> cga = CliffordAlgebra(:CGA3D);

julia> b = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3,
                      :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊)
Cl(4,1,0)[e1,e2,e3,e₀,e∞]

julia> b.e₀ ⋅ b.e∞
-1 ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]
```

Use `//` rather than `/` to keep the coefficients rational and the conversion exact. A basis
can also be given by a matrix whose rows are the new vectors in terms of the canonical
generators: `Basis(cga, (:e1, :e2, :e3, :e₀, :e∞), A)`.

The basis instance acts as an algebra. Properties such as `b.e₀` or `b.e1e∞` return basis
blades, which are outer products of basis vectors.

```jldoctest bases
julia> x = 1 * b.e1 + 2 * b.e2 + 3 * b.e3;

julia> X = x + (x ⋅ x) // 2 * b.e∞ + b.e₀
+1×e1+2×e2+3×e3+1×e₀+7×e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]

julia> X * X
0

julia> X.e∞
7//1
```

As with algebras, `basis(b)` returns the blades for destructuring, and `@basis b e₀ e∞` binds
the listed blades:

```jldoctest bases
julia> (; e₀, e∞) = basis(b); e₀ ∧ e∞
+1×e₀e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]
```

## Defining an algebra by its metric

`CliffordAlgebra(G, names)` creates the algebra of the symmetric bilinear form with Gram
matrix `G` and returns a basis whose vectors satisfy `names[i] ⋅ names[j] == G[i,j]`. The
canonical algebra `Cl(p,q,r)` follows from the inertia of `G`. Its generators are named
`γ1, γ2, …`.

```jldoctest bases
julia> pga = CliffordAlgebra([1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 0], (:x, :y, :z, :w))
Cl(3,0,1)[x,y,z,w]

julia> metric(pga)
4×4 Matrix{Int64}:
 1  0  0  0
 0  1  0  0
 0  0  1  0
 0  0  0  0
```

Integer and rational metrics are diagonalized exactly whenever possible. This covers all
metrics built from orthonormal and null vectors, such as the conformal metric. A metric like
`diag(2, 3)` would need `√2` and `√3`; in that case, and for floating-point metrics, a
floating-point change of basis is used and a warning is shown.

## Converting between bases

All multivectors of an algebra represent the same elements regardless of basis:

- `canonical(x)` returns the underlying canonical [`MultiVector`](@ref);
- `b(x)` presents any multivector of the algebra (canonical or in another basis) in `b`;
- equality and hashing ignore the basis, so the same element compares equal in every basis.

```jldoctest bases
julia> canonical(b.e∞)
+1×e₊+1×e₋ ∈ Cl(4, 1, 0)

julia> b(cga.e₊)
-1×e₀+1//2×e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]

julia> b.e∞ == cga.e₊ + cga.e₋
true
```

Operations between multivectors in the same basis, or with canonical multivectors and
numbers, stay in that basis. Combining two *different* bases throws an `ArgumentError`, so
results are never shown in an unexpected basis. Convert one operand explicitly with `b(x)`.

## Pseudoscalar and dual

The pseudoscalar of a basis is the outer product of its vectors, `f_1 ∧ … ∧ f_n`. It differs
from the canonical pseudoscalar by the determinant of the change of basis:

```jldoctest bases
julia> pseudoscalar(b)
+1×e1e2e3e₀e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]

julia> canonical(pseudoscalar(b))
-1×e1e2e3e₊e₋ ∈ Cl(4, 1, 0)
```

[`dual`](@ref) maps each basis blade to its complement, scaled so that
`f ∧ dual(f) == pseudoscalar(b)`. The regressive product `∨` of based multivectors uses this
dual.

```jldoctest bases
julia> dual(b.e₀)
-1×e1e2e3e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]

julia> b.e₀ ∧ dual(b.e₀) == pseudoscalar(b)
true
```

## Notes

- Basis blades are **outer** products of basis vectors. In a non-orthogonal basis, the
  geometric product `b.e₀ * b.e∞` is not a basis blade: it also has a scalar part.
- `coefficients(x)` and `baseindices(x)` of a `BasedMultiVector` refer to the basis blades of
  its basis. Their order is by grade, then by the ascending indices of the basis vectors.
  Use `basesymbol(b, i)` to look up blade names.
- All basis-independent operations are available for a `BasedMultiVector`, including `exp`,
  `log`, `sqrt`, powers, trigonometric functions, `abs`, `normalize` and complex coefficients.
  The metric-independent complements and `hodge` are only defined for canonical multivectors;
  use `dual(x)` for the complement in the chosen basis.
- A `BasedMultiVector` stores its basis in its type, so there is no runtime overhead.
  Converting coefficients for display or `coefficients` costs a few nanoseconds.
