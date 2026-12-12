# Cheat Sheet

A quick reference for common tasks, operators, and patterns in CliffordAlgebras.jl.

```@setup cheatsheet
using CliffordAlgebras
using LinearAlgebra
```

```jldoctest cheatsheet
julia> using CliffordAlgebras; using LinearAlgebra; true
true
```

## Algebra creation

```jldoctest cheatsheet
julia> Cl = CliffordAlgebra;  # alias

julia> cl2 = Cl(2); cl3 = Cl(3); sta = Cl(:Spacetime); pga = Cl(:PGA3D); cga = Cl(:CGA3D); true
true
```

## Basis blades and display

`basis` returns the blades as a `NamedTuple` for destructuring in any scope; `@basis` binds
all blades at once (`@basis cl3 e1 e2` binds only the listed ones of a runtime algebra).

```jldoctest basis
julia> using CliffordAlgebras

julia> (; e1, e2, e3) = basis(CliffordAlgebra(3)); e1 * e2 + e3
+1×e3+1×e1e2 ∈ Cl(3, 0, 0)

julia> @basis P = :PGA2D;  # binds P, e1, e2, e0, e1e2, ...

julia> x = 1 + 2 * e1 - 3 * e1e2
+1+2×e1-3×e1e2 ∈ Cl(2, 0, 1)

julia> print(IOContext(stdout, :clifford_style => :subscript), x)
+1+2×e₁-3×e₁₂ ∈ Cl(2, 0, 1)

julia> CliffordAlgebras.latex(x)  # used by show(io, MIME"text/latex"(), x)
"1 + 2 e_{1} - 3 e_{12}"
```

`CliffordAlgebras.set_display_style(:subscript)` changes the default style. Inside arrays and
other compact output the `∈ Cl(...)` suffix is omitted.

## Unicode operators (with ASCII fallbacks)

- Geometric product: `a * b`
- Exterior (wedge): `a ∧ b` — ASCII: `CliffordAlgebras.exteriorprod(a,b)`
- Regressive: `a ∨ b` — ASCII: `CliffordAlgebras.regressiveprod(a,b)`
- Fat dot: `a ⋅ b` — ASCII: `CliffordAlgebras.fatdotprod(a,b)`
- Scalar: `a ⋆ b` — ASCII: `CliffordAlgebras.scalarprod(a,b)`
- Left contraction: `a ⨼ b` — ASCII: `CliffordAlgebras.leftcontractionprod(a,b)`
- Right contraction: `a ⨽ b` — ASCII: `CliffordAlgebras.rightcontractionprod(a,b)`
- Commutator: `a ×₋ b` — ASCII: `CliffordAlgebras.commutatorprod(a,b)`
- Anti-commutator: `a ×₊ b` — ASCII: `CliffordAlgebras.anticommutatorprod(a,b)`
- Sandwich (conjugation): `A ≀ X` — ASCII: `CliffordAlgebras.sandwichproduct(A,X)`

## Working with multivectors

```jldoctest cheatsheet
julia> cl3 = CliffordAlgebra(3);

julia> e1, e2, e3 = cl3.e1, cl3.e2, cl3.e3;

julia> mv = 1 + 2e1 + 3e2 + (e1 ∧ e2);  # 0-,1-,2- grades

julia> scalar(mv); grade(mv,2); even(mv); odd(mv); ~mv; dual(mv); true
true
```

## Rotors and motors (quick)

```jldoctest cheatsheet
julia> cl3 = CliffordAlgebra(3);

julia> B = (π/4) * (cl3.e1 ∧ cl3.e2); R = exp(B);

julia> v = cl3.e1; v_rot = R ≀ v; true
true
```

PGA motor (rotation+translation):

```jldoctest cheatsheet
julia> pga = CliffordAlgebra(:PGA3D);

julia> (; e1, e2, e3, e0) = basis(pga);

julia> B = (π/12)*(e1 ∧ e2); T = 0.05*(e0 ∧ e1); M = exp(B+T);

julia> v = e1 + 2e2; v2 = M ≀ v; true
true
```

## Logarithms, roots and powers

`log` inverts `exp`, so a rotor or motor can be scaled, halved or interpolated:

```jldoctest cheatsheet
julia> R = exp((π/4) * (cl3.e1 ∧ cl3.e2));

julia> log(R) ≈ (π/4) * (cl3.e1 ∧ cl3.e2)
true

julia> sqrt(R) ≈ R^0.5 ≈ exp((π/8) * (cl3.e1 ∧ cl3.e2))
true

julia> R^4 ≈ -1                      # four eighth turns = a full turn: -1 as a rotor
true

julia> M^(1/3) * M^(1/3) * M^(1/3) ≈ M
true
```

`sin`, `cos`, `tan`, `sinh`, `cosh` and `tanh` are also defined for multivectors.

## Fused expressions with `@clifford`

`@clifford` expands a whole expression symbolically in the coefficients of its operands,
cancels terms exactly and computes only the nonzero results, without intermediate
multivectors. Undefined identifiers are basis blades (`e12`, `e2e1`, `e0123`).

```jldoctest fused
julia> using CliffordAlgebras

julia> (; e1, e2, e3, e0) = basis(CliffordAlgebra(:PGA3D));

julia> v = 1.0 * e1 + 2.0 * e2;

julia> @clifford v * v                # only the scalar survives
+5.0 ∈ Cl(3, 0, 1)

julia> @clifford scalar(v ⋆ (v + e12))   # a number
5.0

julia> @clifford v ∧ e12 + e2e1       # blade literals
-1.0×e1e2 ∈ Cl(3, 0, 1)

julia> @clifford tuple=true 3v / 2
(1.5, 3.0)
```

## Bivectors, blades and subspaces

A bivector splits into commuting simple parts, e.g. a PGA screw into a rotation and a
translation along its axis. Logarithms of rotors, motors and boosts use this split in closed
form (`CliffordAlgebras.log_versor` also runs in GPU kernels).

```jldoctest blades
julia> using CliffordAlgebras

julia> (; e1, e2, e3, e0) = basis(CliffordAlgebra(:PGA3D));

julia> B = 0.5 * (e1 ∧ e2) + 0.2 * (e0 ∧ e3);   # screw along the z axis

julia> rotation, translation = bivector_split(B);

julia> rotation ≈ 0.5 * (e1 ∧ e2), translation ≈ 0.2 * (e0 ∧ e3)
(true, true)

julia> log(exp(B)) ≈ B
true

julia> s, (u, v) = factorize(2 * (e1 + e2) ∧ e3);   # blade = s * u ∧ v

julia> s * (u ∧ v) ≈ 2 * (e1 + e2) ∧ e3, isblade(e1 ∧ e2 + e3 ∧ e0), isversor(exp(B))
(true, false, true)
```

- `project(a, B)` / `reject(a, B)`: orthogonal projection onto / rejection from the blade `B`
- `join(A, B)` / `meet(A, B)`: span and intersection of subspaces (up to scale), also for
  blades that do not span the whole space together, where `A ∨ B == 0`

## Complex coefficients

Coefficients can be complex, e.g. for the Pauli algebra (Cl(3) over ℂ) or the Dirac algebra:

```jldoctest cheatsheet
julia> σ1, σ2, σ3 = cl3.e1, cl3.e2, cl3.e3;

julia> ψ = (1 + 2im) * σ1 + 3 * σ1 * σ2;

julia> real(ψ), imag(ψ)
(+1×e1+3×e1e2 ∈ Cl(3, 0, 0), +2×e1 ∈ Cl(3, 0, 0))

julia> exp(log(ψ)) ≈ ψ
true

julia> sqrt(MultiVector(cl3, -4.0 + 0im))
+(0.0 + 2.0im) ∈ Cl(3, 0, 0)
```

## Collections, magnitudes and conversion

Multivectors of one algebra promote to a common layout, so mixed collections are concretely
typed:

```jldoctest cheatsheet
julia> v = [cl3.e1, cl3.e1 * cl3.e2, 2.0];

julia> isconcretetype(eltype(v))
true

julia> abs(3 * cl3.e1 + 4 * cl3.e2), normalize(3 * cl3.e1 + 4 * cl3.e2) ≈ 0.6 * cl3.e1 + 0.8 * cl3.e2
(5.0, true)

julia> muladd(2, cl3.e1, cl3.e2) == 2 * cl3.e1 + cl3.e2
true
```

## Custom bases and metrics

Present multivectors in another basis, here the conformal null basis. Use `//` for exact
conversion. Arithmetic is unchanged; coefficients, printing, `pseudoscalar`, `dual` and `∨`
follow the basis.

```jldoctest cheatsheet
julia> cga = CliffordAlgebra(:CGA3D);

julia> b = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3, :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊);

julia> x = 1b.e1 + 2b.e2; X = x + (x ⋅ x) // 2 * b.e∞ + b.e₀;  # conformal point

julia> X.e∞, iszero(X * X), canonical(X) == X, b(cga.e₊) isa BasedMultiVector
(5//2, true, true, true)
```

An algebra can also be created directly from a symmetric metric:

```jldoctest cheatsheet
julia> pga = CliffordAlgebra([1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 0], (:x, :y, :z, :w));

julia> signature(pga), metric(pga)[4, 4], pga.x * pga.x == 1
((3, 0, 1), 0, true)
```

- `Basis(ca, :name => vector, …)` / `Basis(ca, names, A)`: new basis from vectors or a matrix
- `CliffordAlgebra(G, names)`: algebra of a metric, diagonalized exactly when possible
- `canonical(x)`: underlying canonical multivector; `b(x)`: present `x` in basis `b`
- `metric(b)`: Gram matrix; `pseudoscalar(b)`: `f₁ ∧ … ∧ fₙ`
- Mixing two different bases throws; mixing with canonical multivectors keeps the basis

## Outermorphism (linear transform)

```jldoctest cheatsheet
julia> cl2 = CliffordAlgebra(2); v = cl2.e1 + cl2.e2;

julia> θ = π/6; R = [cos(θ) -sin(θ); sin(θ) cos(θ)];

julia> v2 = outermorphism(R, v); true
true
```

## Tables and signatures

```jldoctest cheatsheet
julia> cl2 = CliffordAlgebra(2);

julia> io = IOBuffer(); signaturetable(io, cl2); cayleytable(io, cl2); true
true
```

## Quick facts

- Algebra dimension for signature (p,q,r) with n=p+q+r is 2^n.
- Number of grade-k elements is C(n,k).
- Pseudoscalar I has grade n; I^2 = character(algebra).
- Null basis vectors (r>0) square to 0 and represent infinity/conformal components depending on algebra.
- Non-orthogonal bases (e.g. the conformal `e₀, e∞`) are available through `Basis`; computations always use the canonical orthonormal basis.
