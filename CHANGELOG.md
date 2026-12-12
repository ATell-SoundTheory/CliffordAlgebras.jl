# Changelog

All notable changes to this project will be documented in this file.

The format is based on Keep a Changelog and this project adheres to Semantic Versioning.

## 0.3.0 - 2026-12-12

Breaking changes:
- `⋅` extends `LinearAlgebra.⋅`/`dot`, so `dot(a, b)` of multivectors is the fat dot product.
- `inv` returns more compact layouts (e.g. the inverse of a vector is a vector, of a motor an even element), and `grin`/`conj` no longer add a zero scalar component, so result types can differ. Values are unchanged.
- Display: the `∈ Cl(...)` suffix is omitted in compact output and inside arrays; whole-number rational coefficients print without denominator.
- New exports (`basis`, `@basis`, `hodge`, `project`, `reject`, `meet`, `isblade`, `isversor`, `bivector_split`, ...) can clash with names in user code.

- New: `@clifford` accepts multivectors in a user-defined basis (whose blade names can then be used as literals; the result is presented in that basis), and `MultiVector(ca, indices, coefficients)` accepts an algebra instance as well as its type.
- Latency: the precompile workload covers the new functions, versor logarithms, blade algorithms, display and `@clifford` (first `log`/`^` of a PGA motor 4–7 s → instant; load time 0.08 s → 0.22 s).
- Fix: `Λᵏ(x, k)` for `k` above the order of the algebra returns zero instead of throwing.
- New: `@clifford expr` fuses a whole expression into flat scalar code. It expands the expression symbolically in the operands' coefficients, cancels terms exactly (also for repeated operands, e.g. `v * v` yields only a scalar), and emits either the fully expanded or a staged form with temporaries, whichever needs fewer operations. Supports all products, involutions, duals, grade projections, integer powers, blade literals by name (`e12`, `e2e1`), `scalar(...)` results as numbers and `tuple=true`; other subexpressions are evaluated normally. Branch-free, so it also runs in GPU kernels.
- New: blade and versor algorithms. `bivector_split` (invariant decomposition into commuting simple bivectors), `factorize` (extends `LinearAlgebra.factorize`; Fontijne's blade factorization, also for null blades), `isblade`, `isversor`, `project`, `reject`, and `join` (extends `Base.join`) and `meet` of general blades, which work in degenerate metrics and for subspaces that do not span the whole space.
- New: closed-form logarithms of versors (e.g. PGA motors, STA and CGA versors) in algebras with up to five generators. `log`, `sqrt` and real powers use them when they apply (PGA motor `log` about 6× faster), and the public `CliffordAlgebras.log_versor` runs in GPU kernels.
- Fix: dividing a multivector by a scalar promoted `Float32` coefficients to `Float64` (`x / 2` multiplied by `inv(2)`); it now divides each coefficient.
- New: automatic differentiation. ForwardDiff dual numbers and Zygote (ChainRules) work throughout, including `inv`, `log`, `sqrt`, powers (also with respect to the exponent) and the trigonometric functions; the general matrix-function paths get exact Fréchet-derivative rules in new ForwardDiff and ChainRulesCore package extensions. Derivatives of the closed forms are finite at the identity.
- New: GPU support. Multivectors broadcast as scalars (`M .≀ points`) and the core operations compile in GPU kernels (tested with Metal.jl and KernelAbstractions). A StructArrays extension stores arrays of multivectors as one array per coefficient. New docs page "Differentiation, GPUs and Batches".
- Performance: `inv` uses the closed-form inverses of Hitzer and Sangwine for algebras with up to five generators (no linear solve or allocation; e.g. 80× faster for PGA motors, 60× for CGA vectors), and keeps only components that are structurally nonzero. `reverse`, `grin`, `conj`, `even` and `odd` are generated without runtime table lookups or allocations; `grin` no longer adds a zero scalar component.
- Fix: generated functions evaluated `promote_type`, `one` and `float` of the coefficient type at generation time, where methods of later packages are invisible. Products with ForwardDiff duals had abstract `Real` coefficients, and `inv` and powers of dual-valued multivectors failed.
- New: `basis(ca)` returns the basis blades as a `NamedTuple` (`(; e1, e2) = basis(ca)`), and `@basis` binds blade variables: `@basis P = :PGA3D` or `@basis 3` in any scope, `@basis ca e1 e2` for selected blades of a runtime algebra, `@basis ca` for globals. Display styles (`CliffordAlgebras.set_display_style(:subscript)` or `IOContext(io, :clifford_style => :subscript)`, printing `e₁₂`), LaTeX output via `CliffordAlgebras.latex` and `show(io, MIME"text/latex"(), mv)`, and the `∈ Cl(...)` suffix is omitted in compact output and inside arrays. Docs: recipe and cheatsheet snippets that took `basevector(pga, 1)` (the scalar) for `e1` now use `basis`.
- New: `right_complement` and `left_complement` (metric-independent complements with `b ∧ right_complement(b) == pseudoscalar` and `left_complement(b) ∧ b == pseudoscalar` for every basis blade, inverse to each other) and the metric Hodge dual `hodge`. Docs: `dual` is an involutive complement; its docstring wrongly claimed `b * dual(b) == pseudoscalar` for all basis blades, which only holds for the first half of the basis in even dimensions.
- New: promotion and conversion between multivector layouts of the same algebra and with scalars (`[e1, e1e2, 2.0]` is now a concretely typed vector; inexact conversions throw an `InexactError`), and `abs`, `abs2`, `normalize`, `float` and a fused `muladd` for multivectors.
- New: complex coefficients. Multivectors accept `Real` or `Complex` coefficients throughout (products, `inv`, `exp`, `log`, `sqrt`, powers, ...), e.g. for the Pauli and Dirac algebras; `real`, `imag` and `complex` act on the coefficients. Constructors from tuples promote mixed coefficient types.
- New: `log`, `sqrt`, integer and real powers (`x^n`, `x^t`), and `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh` for multivectors. Rotors, boosts, translators and other elements of the form scalar plus anticommuting blades of equal square use closed forms; everything else uses matrix functions of the left-multiplication representation on the smallest multiplication-closed basis. `log` inverts `exp`, so `R^t` and `R1 * (inv(R1) * R2)^t` interpolate rotations and motors. Integer powers are type-stable.
- Feature: user-defined bases. `Basis(ca, :name => vector, ...)` or `Basis(ca, names, A)` describes another basis of the generating vector space, with exact rational conversion when possible. `BasedMultiVector` presents multivectors in such a basis: arithmetic is computed canonically without overhead, while coefficients, display, `pseudoscalar`, `dual` and `∨` refer to the chosen basis. `canonical(x)` and `b(x)` convert between bases; equality and hashing are basis-independent.
- Feature: `CliffordAlgebra(G, names)` creates the algebra of an arbitrary symmetric metric `G`, diagonalized exactly over the rationals whenever possible (e.g. conformal or projective metrics).
- Feature: `AbstractMultiVector` supertype, and `mv // n` for exact rational scaling.
- `BasedMultiVector` supports the new elementary functions (`log`, `sqrt`, `^`, trigonometric), `abs`, `abs2`, `normalize`, `float`, complex coefficients and the display options; `basis(b)` and `@basis b ...` work for user-defined bases. Whole-number rational coefficients print without a denominator (`2` instead of `2//1`).
- Fix: `⋅` now extends `LinearAlgebra.⋅` (alias of `LinearAlgebra.dot`) instead of defining a separate function, so loading both packages no longer makes `⋅` ambiguous. For multivectors, `dot(a, b)` therefore also returns the fat dot product. The method `⋅(::Real, ::Real)` was removed; LinearAlgebra already provides it.

## 0.2.0 - 2026-12-11

### Breaking changes
- `CliffordAlgebra` has four type parameters (`CliffordAlgebra{Np,Nn,Nz,S}`) instead of five; code that spells out the old five-parameter type must be updated.
- `a ≀ b` omits components that vanish by symmetry, so its result can have fewer stored basis indices (e.g. a rotor applied to a vector is a pure vector). Values are unchanged; code relying on `baseindices`, `coefficients` or the exact result type of `≀` may need updating.
- `isequal` and `hash` for `MultiVector` are representation-independent and follow numeric `isequal` semantics (see below).
- `inv` no longer prunes its result, so it can return more stored (zero) basis indices, but it is now type-stable.
- `multtable` returns a matrix indexed as `mt[row, col]` instead of a tuple of tuples.
- `MultiVector(CA, indices, coefficients)` rejects out-of-range or duplicate indices.
- Dependencies: StaticArrays and SparseArrays were removed; PrecompileTools is now a regular dependency.

### Changes
- Compatibility: the PrettyTables extension supports PrettyTables 3 as well as 2 (previously, having PrettyTables 3 installed blocked installing CliffordAlgebras).
- Fix: `exp` grouped overlapping non-commuting basis elements more than once, producing incorrect results for some multivectors.
- Fix: `isequal` and `hash` for `MultiVector` now satisfy Julia's contract: they ignore explicit zero coefficients, treat `NaN` as equal to itself, distinguish `-0.0`, and hash scalar-only multivectors like their scalar.
- Fix: `inv` no longer prunes small but significant coefficients from the result, validates the solve with a scale- and precision-aware tolerance, and is now type-stable.
- Fix: `isapprox` for `MultiVector` follows Base semantics: inclusive tolerance (so `zero ≈ zero`), `rtol` defaults to zero when `atol > 0`, equal infinities compare approximately equal, and the `nans` keyword is supported.
- Fix: `prune`, `maxgrade` and `mingrade` compute their relative threshold from the largest coefficient magnitude (previously wrong for negative coefficients); `maxgrade`/`mingrade` return `(zero(mv), 0)` for a zero multivector instead of throwing.
- Fix: the PrettyTables extension no longer overwrites a core method (which failed precompilation); it registers a rendering backend instead. CI now tests both the fallback and PrettyTables renderers.
- Fix: `MultiVector(CA, indices, coefficients)` now throws `ArgumentError` for out-of-range or duplicate basis indices and sorts unsorted indices, so `scalar`, `coefficient` and `vector` agree.
- Fix: the general-case `exp` now uses scaling and squaring with an adaptive Taylor series in the coefficients' own floating-point type, giving full precision for `BigFloat` and preserving `Float32`.
- Fix: `inv` crashed with a `MethodError` for some multivectors in degenerate algebras (e.g. PGA motors).
- Performance: `≀` (sandwich product) is computed as two geometric products instead of a fused O(K³) generated expansion. First-call compile time for a dense Cl(6) sandwich drops from ~380 s to well under a second, and runtime is equal or faster (590× faster for dense CGA even ≀ vector).
- Performance/Breaking (internal type): `CliffordAlgebra` no longer carries the basis table as a fifth type parameter (`CliffordAlgebra{Np,Nn,Nz,S}`); the table is a per-type compile-time constant. Type names are much shorter and the test suite runs ~40% faster.
- Performance: basis products use an allocation-free bitmask representation, and code generators no longer specialize on every multivector type. First-call latency drops substantially (e.g. Cl(3) dense product 1.0 s → 0.17 s) and the test suite runs in about half the time. Basis-name lookups (`cl.e1e2`, `coefficient(mv, :e1)`) use a precomputed index. `multtable` now returns a matrix.
- Fix: the multiplication-table cache is guarded by a lock, making concurrent first use from multiple threads safe. Basis data used by code generation is provided by generated functions and needs no global cache.
- Performance: `inv` builds its linear system as a dense matrix directly instead of going through StaticArrays or SparseArrays. Both dependencies are removed, cutting package load time from ~0.26 s to ~0.006 s and first-call `inv` latency for larger algebras (PGA3D: 1.7 s → 0.3 s). Small general inverses are ~0.25 µs slower at runtime.
- Performance: products with more than 1024 coefficient pairs are evaluated by a loop over a precomputed index table instead of a fully unrolled expression. A dense Cl(6) product now compiles in ~0.1 s instead of ~1.8 s and runs ~20× faster (5 µs instead of 102 µs).
- Performance: PrecompileTools is now a regular dependency and the precompile workload covers common operations in Cl(3), PGA3D and CGA3D. Previously the workload lived in an extension that only ran when PrecompileTools happened to be loaded. Time to first result for a typical script drops from ~3.8 s to ~1.1 s, including algebras outside the workload.
- Fix: generator helpers for `exp` and `==` were defined after the generated functions that call them, which fails when those functions are first used during precompilation.
- CI: the benchmark smoke job now fails on gross performance regressions (first-call compile time of large products, runtime of common operations, and allocations in products) instead of only printing timings.
- Performance: products with up to 128 terms and the operator wrappers are inlined, so the compiler can skip coefficients the caller never uses. For example `scalar(a*b*c)` on dense Cl(3) multivectors takes 11 ns instead of 22 ns, and typical rotor, motor and conformal versor operations get 1.1–1.9× faster.
- Feature: `a ≀ b` omits components that vanish by symmetry (reversion sign and grade parity), for any `a`. A rotor applied to a vector now returns a pure vector, a PGA motor applied to a point a pure trivector, and a CGA even element applied to a vector 6 instead of 16 terms. Results are smaller and downstream operations faster; e.g. PGA `(M1*M2) ≀ P` 18 ns → 14 ns.

## 0.1.4 - 2025-09-21
- Feature: PrettyTables integration via optional package extension; core now has a Unicode fallback renderer for `signaturetable` and `cayleytable`.
- Packaging: Move PrettyTables to `[weakdeps]` with `[extensions]` mapping; keep compat and add to `[extras]` to satisfy Pkg 1.8 validation.
- Docs: Mention PrettyTables extension usage and fallback in README and Algebra Catalog.
- CI: Fix Aqua 1.8 job by adjusting compat/extras; ensure Runtests, Documenter, Aqua, BenchSmoke all pass.

## 0.1.3 - 2025-09-20
- Performance: cache multiplication tables per algebra type (reduces repeated-product overhead)
- API: add `hash` and `isequal` for `MultiVector` (dict/set-friendly, stable hashing)
- Quality: integrate Aqua.jl; fix unbound type parameter warnings in constructors
- Precompile: add optional PrecompileTools extension (keeps Julia 1.6 CI green)
- Compat: add `[compat] PrecompileTools = "1"` (weakdep); relax PrettyTables = 2, StaticArrays = 1
- Docs: enable doctests; improve tutorial/index; add Developer Guide
- CI: modernize actions (checkout v4); test on 1.6, 1.10, latest 1.x; Documenter build fixes

## 0.1.2
- Current published version
