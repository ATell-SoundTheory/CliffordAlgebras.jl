[![Tests](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Runtests.yml/badge.svg)](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Runtests.yml)
[![Documentation](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Documenter.yml/badge.svg)](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Documenter.yml)
[![Aqua](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Aqua.yml/badge.svg)](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/Aqua.yml)
[![BenchSmoke](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/BenchSmoke.yml/badge.svg)](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/actions/workflows/BenchSmoke.yml)

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://atell-soundtheory.github.io/CliffordAlgebras.jl/stable)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev)


# CliffordAlgebras.jl

A fast, lightweight and easy-to-use Julia package for Clifford algebras and geometric algebras
of any signature `Cl(p, q, r)`, including degenerate ones such as projective geometric algebra
(PGA). Multivectors are stored sparsely with their layout in the type, and all products are
generated as flat, allocation-free code at compile time.

Contributions welcome—see `CONTRIBUTING.md` and the [Developer Guide](https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/developer/). See `CHANGELOG.md` for notable changes.

## Features

- **Any algebra**: `CliffordAlgebra(p, q, r)`, named algebras (`:PGA3D`, `:CGA3D`, `:STA`, ...), or an arbitrary symmetric metric; user-defined bases such as the conformal null basis with exact conversion ([custom bases](https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/bases/)).
- **All the products**: geometric, outer, regressive, inner products and contractions, commutators, sandwich; involutions, complements and the Hodge dual.
- **Functions**: `exp`, `log`, `sqrt`, real powers and trigonometric functions, with closed forms for rotors, motors and boosts, so `M^t` interpolates rigid motions.
- **Blades and versors**: invariant bivector decomposition, blade factorization, projection, rejection, join and meet, also in degenerate metrics.
- **Fused expressions**: `@clifford expr` expands an expression symbolically, cancels terms exactly and computes only what remains.
- **Number types**: real and complex coefficients of any type, promotion between layouts, `BigFloat`, rationals.
- **Differentiation, GPUs and batches**: ForwardDiff and Zygote work throughout; multivectors run in GPU kernels; StructArrays store one array per coefficient ([guide](https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/ad_gpu/)).
- **Convenience**: `@basis` blade bindings, subscript and LaTeX display, Cayley and signature tables.

## Installation

```julia
import Pkg
Pkg.add("CliffordAlgebras")
```

Minimum Julia version: 1.6. Package extensions (AD rules, StructArrays and PrettyTables support) need Julia 1.9 or later.

## Quick tour

A rigid motion in 3D projective geometric algebra: a rotation by 90° about the z axis combined
with a translation along it, applied to points, interpolated, and decomposed.

```
julia> @basis :PGA3D;

julia> B = π/4 * e1e2 + 0.5 * (e0 ∧ e3);

julia> M = exp(B)
+0.7071067811865476+0.7071067811865476×e1e2-0.3535533905932738×e3e0-0.3535533905932738×e1e2e3e0 ∈ Cl(3, 0, 1)

julia> p = dual(e0 + 2.0 * e1)
+1.0×e1e3e2+2.0×e2e3e0 ∈ Cl(3, 0, 1)

julia> M ≀ p
+1.0000000000000002×e1e3e2-1.0000000000000002×e1e2e0-2.0000000000000004×e1e0e3 ∈ Cl(3, 0, 1)

julia> log(M) ≈ B
true

julia> M^0.5 ≀ p
+1.0000000000000004×e1e3e2-0.5000000000000002×e1e2e0-1.4142135623730956×e1e0e3+1.4142135623730958×e2e3e0 ∈ Cl(3, 0, 1)

julia> rotation, translation = bivector_split(B);

julia> rotation ≈ π/4 * e1e2, translation ≈ 0.5 * (e0 ∧ e3)
(true, true)

julia> q = dual(e0 + 1.0 * e2);

julia> @clifford (M ≀ p) ∨ (M ≀ q)
+2.000000000000001×e1e3-1.0000000000000004×e2e3+2.000000000000001×e1e0+1.0000000000000004×e0e2+2.000000000000001×e3e0 ∈ Cl(3, 0, 1)
```

## Basic operations

Generate a Clifford algebra:

```
julia> cl2 = CliffordAlgebra(2)
Cl(2,0,0)

julia> cayleytable(stdout, cl2)
┌───────┬──────────────┬───────┐
│  +1   │  +e1    +e2  │ +e1e2 │
├───────┼──────────────┼───────┤
│  +e1  │  +1    +e1e2 │  +e2  │
│  +e2  │ -e1e2   +1   │  -e1  │
├───────┼──────────────┼───────┤
│ +e1e2 │  -e2    +e1  │  -1   │
└───────┴──────────────┴───────┘

julia> cl101 = CliffordAlgebra(1,0,1)
Cl(1,0,1)

julia> cayleytable(stdout, cl101)
┌───────┬──────────────┬───────┐
│  +1   │  +e1    +e2  │ +e1e2 │
├───────┼──────────────┼───────┤
│  +e1  │  +1    +e1e2 │  +e2  │
│  +e2  │ -e1e2    0   │   0   │
├───────┼──────────────┼───────┤
│ +e1e2 │  -e2     0   │   0   │
└───────┴──────────────┴───────┘

julia> sta = CliffordAlgebra(:Spacetime)
Cl(1,3,0)

julia> signaturetable(stdout, sta)
┌───┬────┐
│ t │ +1 │
│ x │ -1 │
│ y │ -1 │
│ z │ -1 │
└───┴────┘

julia> cayleytable(stdout, sta)
┌───────┬────────────────────────────┬──────────────────────────────────────────┬────────────────────────────┬───────┐
│  +1   │  +t     +x     +y     +z   │  +tx    +ty    +xy    +tz    +zx    +yz  │ +tyx   +txz   +tzy   +xyz  │ +txyz │
├───────┼────────────────────────────┼──────────────────────────────────────────┼────────────────────────────┼───────┤
│  +t   │  +1     +tx    +ty    +tz  │  +x     +y    -tyx    +z    -txz   -tzy  │  -xy    -zx    -yz   +txyz │ +xyz  │
│  +x   │  -tx    -1     +xy    -zx  │  +t    +tyx    -y    -txz    +z    +xyz  │  -ty    +tz   +txyz   -yz  │ -tzy  │
│  +y   │  -ty    -xy    -1     +yz  │ -tyx    +t     +x    +tzy   +xyz    -z   │  +tx   +txyz   -tz    -zx  │ -txz  │
│  +z   │  -tz    +zx    -yz    -1   │ +txz   -tzy   +xyz    +t     -x     +y   │ +txyz   -tx    +ty    -xy  │ -tyx  │
├───────┼────────────────────────────┼──────────────────────────────────────────┼────────────────────────────┼───────┤
│  +tx  │  -x     -t    -tyx   +txz  │  +1     -xy    -ty    +zx    +tz   +txyz │  -y     +z    +xyz   +tzy  │  +yz  │
│  +ty  │  -y    +tyx    -t    -tzy  │  +xy    +1     +tx    -yz   +txyz   -tz  │  +x    +xyz    -z    +txz  │  +zx  │
│  +xy  │ -tyx    +y     -x    +xyz  │  +ty    -tx    -1    +txyz   -yz    +zx  │  +t    -tzy   +txz    -z   │  -tz  │
│  +tz  │  -z    -txz   +tzy    -t   │  -zx    +yz   +txyz   +1     -tx    +ty  │ +xyz    -x     +y    +tyx  │  +xy  │
│  +zx  │ -txz    -z    +xyz    +x   │  -tz   +txyz   +yz    +tx    -1     -xy  │ +tzy    +t    -tyx    -y   │  -ty  │
│  +yz  │ -tzy   +xyz    +z     -y   │ +txyz   +tz    -zx    -ty    +xy    -1   │ -txz   +tyx    +t     -x   │  -tx  │
├───────┼────────────────────────────┼──────────────────────────────────────────┼────────────────────────────┼───────┤
│ +tyx  │  -xy    -ty    +tx   -txyz │  -y     +x     +t    -xyz   -tzy   +txz  │  -1     -yz    +zx    +tz  │  +z   │
│ +txz  │  -zx    +tz   -txyz   -tx  │  +z    -xyz   +tzy    -x     +t    -tyx  │  +yz    -1     -xy    +ty  │  +y   │
│ +tzy  │  -yz   -txyz   -tz    +ty  │ -xyz    -z    -txz    +y    +tyx    +t   │  -zx    +xy    -1     +tx  │  +x   │
│ +xyz  │ -txyz   -yz    -zx    -xy  │ -tzy   -txz    -z    -tyx    -y     -x   │  -tz    -ty    -tx    +1   │  -t   │
├───────┼────────────────────────────┼──────────────────────────────────────────┼────────────────────────────┼───────┤
│ +txyz │ -xyz   +tzy   +txz   +tyx  │  +yz    +zx    -tz    +xy    -ty    -tx  │  -z     -y     -x     +t   │  -1   │
└───────┴────────────────────────────┴──────────────────────────────────────────┴────────────────────────────┴───────┘
```

Get the basis vector names from the generated algebra and use the base vectors to construct multivectors:

```
julia> propertynames(cl2)
(:𝟏, :e1, :e2, :e1e2)

julia> mv1 = 2.0 * cl2.e1+ cl2.e1e2 + 1
+1.0+2.0×e1+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv2 = mv1 - cl2.e1e2
+1.0+2.0×e1 ∈ Cl(2, 0, 0)
```

Use the geometric product and derived products with the multivectors:
```
julia> mv1 * mv2
+5.0+4.0×e1-2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1 ∧ mv2
+1.0+4.0×e1+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1 ∨ mv2
+1.0+2.0×e1 ∈ Cl(2, 0, 0)

julia> mv1 ⋅ mv2
+5.0+4.0×e1-2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1 ⋆ mv2
+5.0 ∈ Cl(2, 0, 0)

julia> mv1 ⨼ mv2
+5.0+2.0×e1 ∈ Cl(2, 0, 0)

julia> mv1 ⨽ mv2
+5.0+2.0×e1-2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1 ×₋ mv2
-2.0×e2 ∈ Cl(2, 0, 0)

julia> mv1 ×₊ mv2
+5.0+4.0×e1+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1 ≀ mv2
+14.0+12.0×e1-8.0×e2 ∈ Cl(2, 0, 0)
```

Calculate the inverse of a multivector and divide multivectors:

``` 
julia> inv(mv2)
-0.3333333333333333+0.6666666666666666×e1 ∈ Cl(2, 0, 0)

julia> mv1 / mv2
+1.0-0.6666666666666666×e2-0.3333333333333333×e1e2 ∈ Cl(2, 0, 0)

julia> mv2 \ mv1
+1.0+0.6666666666666666×e2-0.3333333333333333×e1e2 ∈ Cl(2, 0, 0)
``` 

Calculate duals and involutions:

```
julia> dual(mv1)
+1.0+2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> grin(mv1)
+1.0-2.0×e1+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> conj(mv1)
+1.0-2.0×e1-1.0×e1e2 ∈ Cl(2, 0, 0)

julia> reverse(mv1)
+1.0+2.0×e1-1.0×e1e2 ∈ Cl(2, 0, 0)

julia> ~mv1
+1.0+2.0×e1-1.0×e1e2 ∈ Cl(2, 0, 0)

julia> polarize(mv1)
-1.0+2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> mv1'
-1.0+2.0×e2+1.0×e1e2 ∈ Cl(2, 0, 0)
```

Extract subspaces:

```
julia> scalar(mv1)
1.0

julia> even(mv1)
+1.0+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> odd(mv1)
+2.0×e1 ∈ Cl(2, 0, 0)

julia> grade(mv1,2)
+1.0×e1e2 ∈ Cl(2, 0, 0)

julia> Λᵏ(mv1,2)
+1.0×e1e2 ∈ Cl(2, 0, 0)
```

Calculate the norm of a multivector, evaluate the exponential function and use the sandwich product:

```
julia> R = cl2.e1e2 * π/8
+0.39269908169872414×e1e2 ∈ Cl(2, 0, 0)

julia> norm(R)
0.39269908169872414

julia> exp(R)
+0.9238795325112867+0.38268343236508984×e1e2 ∈ Cl(2, 0, 0)

julia> exp(R) ≀ cl2.e1
+0.7071067811865475×e1-0.7071067811865477×e2 ∈ Cl(2, 0, 0)
```

Map multivectors to their matrix algebra counterparts:

```
julia> vector(mv1)
4-element Vector{Float64}:
 1.0
 2.0
 0.0
 1.0

julia> matrix(mv1)
4×4 Matrix{Float64}:
 1.0   2.0  0.0  -1.0
 2.0   1.0  1.0   0.0
 0.0  -1.0  1.0   2.0
 1.0   0.0  2.0   1.0

julia> matrix(mv1)*matrix(mv2) == matrix(mv1*mv2)
true

julia> matrix(mv2)*vector(mv1) == vector(mv2*mv1)
true
```

Apply outermorphisms:
```
julia> M = [0 1 ; 1 0]
2×2 Matrix{Int64}:
 0  1
 1  0

julia> outermorphism(M, mv1)
+1.0+2.0×e2-1.0×e1e2 ∈ Cl(2, 0, 0)
```

## Typing Unicode operators in Julia

This package exports several Unicode operators like `∧ ∨ ⋅ ⨼ ⨽ ⋆ ×₋ ×₊ ≀`. In the Julia REPL and most editors, you can type them using LaTeX-style tab completions, for example:

- `\wedge<Tab>` → `∧`
- `\vee<Tab>` → `∨`
- `\cdot<Tab>` → `⋅`
- `\lrcorner<Tab>` → `⨼` (left contraction)
- `\llcorner<Tab>` → `⨽` (right contraction)
- `\star<Tab>` → `⋆`
- `\times<Tab>\_ -<Tab>` → `×₋` (commutator)
- `\times<Tab>\_ +<Tab>` → `×₊` (anti-commutator)
- `\Vert<Tab>` → `≀` (sandwich)

As a non-Unicode fallback, you can call the corresponding functions directly:

- `exteriorprod(a,b)` for `a ∧ b`
- `fatdotprod(a,b)` for `a ⋅ b`
- `leftcontractionprod(a,b)` for `a ⨼ b`
- `rightcontractionprod(a,b)` for `a ⨽ b`
- `scalarprod(a,b)` for `a ⋆ b`
- `commutatorprod(a,b)` for `a ×₋ b`
- `anticommutatorprod(a,b)` for `a ×₊ b`
- `sandwichproduct(a,b)` for `a ≀ b`

## Benchmarks

This repo includes a small benchmark suite in `benchmark/`.

- Quick run:
  - julia --project=benchmark benchmark/run.jl
- Full comparison with PkgBenchmark:
  - julia --project=benchmark -e 'using PkgBenchmark, CliffordAlgebras; benchmarkpkg(CliffordAlgebras)'

See `benchmark/README.md` for details.

Additional docs:

- Algebra Catalog: https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/algebras/
- Recipes (CGA/PGA): https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/recipes/
- Cheat Sheet: https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/cheatsheet/
- Custom Bases and Metrics: https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/bases/
- Differentiation, GPUs and Batches: https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/ad_gpu/
- API Reference: https://atell-soundtheory.github.io/CliffordAlgebras.jl/dev/api/
