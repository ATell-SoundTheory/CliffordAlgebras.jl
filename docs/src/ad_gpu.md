# Differentiation, GPUs and Batches

Multivectors are small immutable values: an `NTuple` of coefficients whose basis layout is
part of the type. This makes them work with generic Julia tooling such as automatic
differentiation, GPU kernels and struct-of-arrays storage.

## Automatic differentiation

Coefficients can be any `Real` or `Complex` number type, including the dual numbers of
[ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl):

```julia
using CliffordAlgebras, ForwardDiff

pga = CliffordAlgebra(:PGA3D)
(; e1, e2, e0) = basis(pga)
point = dual(1.0 * e1 + 2.0 * e2 + e0)

# derivative of a transformed point with respect to the rotation angle
f(θ) = coefficients(exp(θ / 2 * (e1 ∧ e2)) ≀ point)
ForwardDiff.derivative(θ -> collect(f(θ)), 0.3)

# gradients through log, sqrt and powers, e.g. motor interpolation
M = exp(0.5 * (e1 ∧ e2) + 0.3 * (e0 ∧ e1))
ForwardDiff.derivative(t -> scalar((M^t) * e1 * e2), 0.6)
```

Reverse-mode AD with [Zygote.jl](https://github.com/FluxML/Zygote.jl) (or other
ChainRules-based tools) differentiates the same code:

```julia
using Zygote
Zygote.gradient(θ -> sum(f(θ)), 0.3)
```

Most operations are differentiated directly. The package ships rules for the parts that
cannot be:

- `inv` (ChainRulesCore extension), using `d(x⁻¹) = -x⁻¹ dx x⁻¹`.
- The general paths of `log`, `sqrt`, real powers and the trigonometric functions, which
  evaluate matrix functions of the left-multiplication matrix. ForwardDiff (extension) and
  ChainRules (extension) use the exact Fréchet derivative,
  `f([A E; 0 A]) = [f(A) Df(A)[E]; 0 f(A)]`, including second derivatives and derivatives
  with respect to the exponent of `x^t`.

The closed forms for rotors, boosts and translators are smooth at the identity, and so are
their derivatives (e.g. of `log(exp(t * B))` at `t = 0`). The extensions require Julia 1.9
or later.

## GPUs

Multivectors with `isbits` coefficients (`Float32`, `Float64`, ...) are `isbits`
themselves, so arrays of them can live on a GPU and be used in broadcasts and kernels.
Multivectors broadcast as scalars, so a single motor can be applied to many points:

```julia
using Metal   # or CUDA, AMDGPU, oneAPI

M = exp(0.3f0 * (e1 ∧ e2) + 0.1f0 * (e0 ∧ e1))
pts = MtlArray([dual(Float32(i) * e1 + 2f0 * e2 + e0) for i in 1:10^6])
out = M .≀ pts                   # one GPU kernel
normalize.(out); inv.(out)       # broadcasts of other operations
```

With [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl):

```julia
using KernelAbstractions
@kernel function transform!(out, M, @Const(inp))
    i = @index(Global)
    @inbounds out[i] = M ≀ inp[i]
end
transform!(get_backend(pts))(similar(pts), M, pts; ndrange = length(pts))
```

Expressions fused with [`@clifford`](@ref) compile to branch-free scalar code and run in
kernels too. GPU-compatible operations include all products, sums, involutions, `exp`, `inv` (for
algebras with up to five generators: closed-form inverses of Hitzer and Sangwine), `norm`,
`normalize`, and the closed forms of `log`, `sqrt` and powers of simple rotors, boosts and
translators. For general versors such as PGA motors, `log`, `sqrt` and powers verify their
closed form and fall back to matrix functions, which use LAPACK and run on the CPU only; in
kernels use [`CliffordAlgebras.log_versor`](@ref) instead, e.g. `exp(t * log_versor(M))`
for `M^t`.

## Batches: struct of arrays

`reinterpret` views coefficient data as multivectors and back without copying:

```julia
pts = [dual(Float32(i) * e1 + 2f0 * e2 + e0) for i in 1:1000]
A = reinterpret(reshape, Float32, pts)        # 3×1000 coefficient matrix
reinterpret(reshape, eltype(pts), A) == pts
```

With [StructArrays.jl](https://github.com/JuliaArrays/StructArrays.jl) (extension),
a `StructArray` of multivectors stores one array per coefficient. This layout suits SIMD
loops, coalesced GPU memory access and passing coefficients to other libraries:

```julia
using StructArrays
sa = StructArray(pts)
cols = StructArrays.components(sa)            # one Vector per coefficient
out = M .≀ sa                                  # again a StructArray
gpu = StructArrays.replace_storage(MtlArray, sa)   # GPUs need Float32 on Apple silicon
```
