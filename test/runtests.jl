using CliffordAlgebras
using PrettyTables
using Test
include("aqua.jl")

# Allow CI to run an Aqua-only job by setting AQUA_ONLY=true.
# When AQUA_ONLY is set, skip the main testsets to avoid duplication.
const AQUA_ONLY = get(ENV, "AQUA_ONLY", "false") == "true"
import LinearAlgebra
import LinearAlgebra.SingularException
import ForwardDiff, ChainRulesCore, StructArrays

# Package extensions (AD rules for matrix functions, StructArrays) need Julia 1.9.
const HAS_EXTENSIONS = isdefined(Base, :get_extension)

@testset "CliffordAlgebras.jl" begin
    if AQUA_ONLY
        @info "Skipping main test suite because AQUA_ONLY=true"
        return
    end
    @testset "inference pga3d" begin
        pga = CliffordAlgebra(3,0,1)
        @inferred MultiVector(pga, 1.0)
        pt  = @inferred dual(pga.e4 + 3.2pga.e1 + 1.3pga.e2-4.3pga.e3)
        pt1 = @inferred dual(pga.e4 + pga.e1)
        pt2 = @inferred dual(pga.e4 + pga.e2 - pga.e3)
        l = @inferred ∨(pt1, pt2)
        @inferred norm(l)
        l = @inferred l / norm(l)
        @inferred CliffordAlgebras.exp_trig(-pi/6*l)
        motor1 = @inferred exp(-pi/6*l)
        motor2 = @inferred exp(-1/2*pga.e3e4)
        motor = @inferred motor1 * motor2

        @inferred Λᵏ(motor, Val(0))
        @inferred Λᵏ(motor, Val(1))
        @inferred Λᵏ(motor, Val(2))
        @inferred Λᵏ(motor, Val(3))
        @inferred Λᵏ(motor, Val(4))
        @inferred extend(motor)

        @inferred ≀(motor, pt)
        @inferred ≀(motor1, pt)
        @inferred ≀(motor2, pt)
        @inferred ≀(motor, l)
        @inferred ≀(motor, motor1)
    end
    @testset "isapprox" begin
        Cl = CliffordAlgebra
        @test Cl(1,1,1).e1 ≈ Cl(1,1,1).e1
        @test !(Cl(2,0,1).e1 ≈ Cl(1,1,1).e1)
        @test !(Cl(1,0,0).e1 ≈ Cl(1,1,1).e1)
        alg = Cl(3,0,0)
        @test alg.e1 ≈ alg.e1
        @test !(alg.e1 ≈ alg.e1 + 1e-6)
        @test alg.e1 ≈ alg.e1 + 1e-15
        @test !isapprox(alg.e1, alg.e1 + 1e-6, atol=1e-8)
        @test alg.e1 ≈ (alg.e1 + 1e-6) atol = 2e-6
        @test !isapprox(alg.e1, alg.e1 + 1e-6, rtol=1e-8)
        @test alg.e1 ≈ (alg.e1 + 1e-6) rtol = 2e-6

        @test !isapprox(alg.e1, 1)
        @test !isapprox(1, alg.e2)
        @test isapprox(alg.e1, 1, atol=2)
        @test !isapprox(alg.e1, 1, atol=1)
        @test isapprox(1, alg.e1, atol=2)
        @test !isapprox(1, alg.e1, atol=1)

        z = zero(alg.e1)
        @test z ≈ z
        @test isapprox(alg.e1, alg.e1 + 1; atol = 1)
        @test !isapprox(alg.e1, alg.e1 + 1e-9; atol = 1e-12)
        inf = MultiVector(alg, Inf)
        @test inf ≈ inf
        @test !(inf ≈ -inf)
        nan = MultiVector(alg, NaN)
        @test !(nan ≈ nan)
        @test isapprox(nan, nan; nans = true)
    end
    @testset "Algebra" begin
        @test CliffordAlgebra(1,0,0) == CliffordAlgebra(1)
        @test CliffordAlgebra(0,1,0) == CliffordAlgebra(0,1)
        @test CliffordAlgebra(0,0,1) == CliffordAlgebra(0,0,1)

        @test_throws AssertionError CliffordAlgebra(-1)
        @test_throws AssertionError CliffordAlgebra(0,-1)
        @test_throws AssertionError CliffordAlgebra(0,0,-1)

        @test_throws AssertionError CliffordAlgebra(0,0,0, (:e1,))
        @test_throws AssertionError CliffordAlgebra(1,0,0, (:e1,:e2,))

        @test typeof(CliffordAlgebra(1,0,0, (:e1,))) <: CliffordAlgebra
        @test typeof(CliffordAlgebra(1,1,0, (:e₊,:e₋))) <: CliffordAlgebra
        @test typeof(CliffordAlgebra(1,1,1, (:e₊,:e₋,:e₀))) <: CliffordAlgebra
        
        @test CliffordAlgebra(:Hyper) == CliffordAlgebra(:Hyperbolic)
        @test CliffordAlgebra(:Complex) == CliffordAlgebra(:ℂ)
        @test CliffordAlgebra(:Dual) == CliffordAlgebra(:Grassmann)
        @test CliffordAlgebra(:Grassmann2D) == CliffordAlgebra(:G2)
        @test CliffordAlgebra(:Grassmann3D) == CliffordAlgebra(:G3)
        @test CliffordAlgebra(:Quaternions) == CliffordAlgebra(:ℍ)
        @test CliffordAlgebra(:Cl2) == CliffordAlgebra(2)
        @test CliffordAlgebra(:Cl3) == CliffordAlgebra(3)
        @test CliffordAlgebra(:Spacetime) == CliffordAlgebra(:STA)
        @test CliffordAlgebra(:PGA2D) == CliffordAlgebra(:Projective2D) == CliffordAlgebra(:Plane2D)
        @test CliffordAlgebra(:PGA3D) == CliffordAlgebra(:Projective3D) == CliffordAlgebra(:Plane3D)
        @test CliffordAlgebra(:CGA2D) == CliffordAlgebra(:Conformal2D)
        @test CliffordAlgebra(:CGA3D) == CliffordAlgebra(:Conformal3D)
        @test CliffordAlgebra(:DCGA3D) == CliffordAlgebra(:DoubleConformal3D)
        @test CliffordAlgebra(:TCGA3D) == CliffordAlgebra(:TripleConformal3D)
        @test CliffordAlgebra(:DCGSTA) == CliffordAlgebra(:DoubleConformalSpacetime)
        @test CliffordAlgebra(:QCGA) == CliffordAlgebra(:QuadricConformal)

        @test_throws ArgumentError CliffordAlgebra(:UnknownAlgebra)

        cl2 = CliffordAlgebra(2)

        @test basesymbol(cl2, 1) == :𝟏
        @test basesymbol(cl2, 2) == :e1
        @test basesymbol(cl2, 3) == :e2
        @test basesymbol(cl2, 4) == :e1e2

        @test character(cl2) == -1
        @test dimension(cl2) == 4
        @test order(cl2) == 2
        @test signature(cl2) == (2,0,0)

        io = IOBuffer()
        signaturetable(io, cl2)
        @test String(take!(io)) == "┌────┬────┐\n│ e1 │ +1 │\n│ e2 │ +1 │\n└────┴────┘\n"
        cayleytable(io, cl2)
        @test String(take!(io)) == "┌───────┬──────────────┬───────┐\n│  +1   │  +e1    +e2  │ +e1e2 │\n├───────┼──────────────┼───────┤\n│  +e1  │  +1    +e1e2 │  +e2  │\n│  +e2  │ -e1e2   +1   │  -e1  │\n├───────┼──────────────┼───────┤\n│ +e1e2 │  -e2    +e1  │  -1   │\n└───────┴──────────────┴───────┘\n"
    end

    @testset "concurrent multtable" begin
        algebras = [CliffordAlgebra(n) for n in 1:4]
        tasks = [Threads.@spawn(CliffordAlgebras.multtable(typeof(algebras[mod1(i, 4)]))) for i in 1:32]
        tables = fetch.(tasks)
        @test all(tables[i] === CliffordAlgebras.multtable(typeof(algebras[mod1(i, 4)])) for i in 1:32)
    end

    @testset "table backends" begin
        cl2 = CliffordAlgebra(2)
        function render(backend, f)
            io = IOBuffer()
            previous = CliffordAlgebras._TABLE_BACKEND[]
            CliffordAlgebras._TABLE_BACKEND[] = backend
            try
                f(io, cl2)
            finally
                CliffordAlgebras._TABLE_BACKEND[] = previous
            end
            String(take!(io))
        end
        backends = Any[CliffordAlgebras._FallbackTableBackend()]
        if isdefined(Base, :get_extension)
            ext = Base.get_extension(CliffordAlgebras, :CliffordAlgebrasPrettyTablesExt)
            @test ext !== nothing
            @test CliffordAlgebras._TABLE_BACKEND[] isa ext.PrettyTablesBackend
            push!(backends, ext.PrettyTablesBackend())
        end
        for backend in backends
            @test render(backend, signaturetable) == "┌────┬────┐\n│ e1 │ +1 │\n│ e2 │ +1 │\n└────┴────┘\n"
            @test render(backend, cayleytable) == "┌───────┬──────────────┬───────┐\n│  +1   │  +e1    +e2  │ +e1e2 │\n├───────┼──────────────┼───────┤\n│  +e1  │  +1    +e1e2 │  +e2  │\n│  +e2  │ -e1e2   +1   │  -e1  │\n├───────┼──────────────┼───────┤\n│ +e1e2 │  -e2    +e1  │  -1   │\n└───────┴──────────────┴───────┘\n"
        end
    end

    @testset "MultiVector" begin
        cl3 = CliffordAlgebra(:Cl3)

        @test scalar(MultiVector(cl3,1)) == 1
        @test MultiVector(cl3, (1,2,3)).e1 == 1
        @test MultiVector(cl3, (1,2,3)).e2 == 2
        @test MultiVector(cl3, (1,2,3)).e3 == 3
        @test MultiVector(cl3, (1,2,3)).𝟏 == 0
        @test MultiVector(cl3, (1,2,3)).e1e2 == 0
        @test MultiVector(cl3, (1,2,3)).e2e3 == 0
        @test MultiVector(cl3, (1,2,3)).e3e1 == 0
        @test MultiVector(cl3, (1,2,3)).e1e2e3 == 0

        @test coefficient(MultiVector(cl3, (1,2,3)), 1) == 0
        @test coefficient(MultiVector(cl3, (1,2,3)), 2) == 1
        @test coefficient(MultiVector(cl3, (1,2,3)), 3) == 2
        @test coefficient(MultiVector(cl3, (1,2,3)), 4) == 3
        @test coefficient(MultiVector(cl3, (1,2,3)), 5) == 0

        @test coefficient(MultiVector(cl3, (1,2,3)), :e1) == 1
        @test coefficient(MultiVector(cl3, (1,2,3)), :e2) == 2
        @test coefficient(MultiVector(cl3, (1,2,3)), :e3) == 3

        @test_throws AssertionError MultiVector(cl3, (1,2))

        mv = 1 + cl3.e1 - cl3.e2 + cl3.e3 - cl3.e1e2 + cl3.e2e3 - cl3.e3e1 + cl3.e1e2e3

        @test MultiVector(cl3, 0) == zero(mv)
        @test MultiVector(cl3, 1) == one(mv)

        @test iszero(zero(mv))
        @test isone(one(mv))

        @test algebra(mv) == cl3

        @test eltype(mv) == typeof(scalar(mv))

        @test convert(Float64, one(mv)) == one(Float64)
        @test_throws InexactError convert(Float64, mv)

        mv2 = cl3.e1 + 0 * cl3.e2

        @test prune(mv) == mv
        @test typeof(prune(mv2)) != typeof(mv2)

        @test isgrade(mv2, 1)
        @test !isgrade(mv2, 0)
        @test !isgrade(mv2, 2)
        @test !isgrade(mv2, 3)

        @test !isgrade(mv, 0)
        @test !isgrade(mv, 1)
        @test !isgrade(mv, 2)
        @test !isgrade(mv, 3)

        @test isgrade(grade(mv,2),2)

        @test even(mv2) == zero(mv2)
        @test odd(mv2) == mv2

        @test grin(mv2) == -mv2

        @test dual(mv2) == cl3.e2e3

        @test reverse(cl3.𝟏) == cl3.𝟏
        @test reverse(cl3.e2e3) == -cl3.e2e3
        @test reverse(cl3.e1e2e3) == -cl3.e1e2e3

        @test reverse(mv) == ~mv

        @test pseudoscalar(cl3) == cl3.e1e2e3

        mva = cl3.e1 - cl3.e1e2
        mvb = 1 + cl3.e2 + cl3.e1e2e3

        @assert matrix(mva) * matrix(mvb) == matrix(mva*mvb)
        @assert matrix(mva) * vector(mvb) == vector(mva*mvb)
    end

    @testset "isequal and hash" begin
        cl2 = CliffordAlgebra(2)
        x = 1.0 * cl2.e1
        y = x + 0.0 * cl2.e2
        @test isequal(x, y) && hash(x) == hash(y)
        @test get(Dict(x => :found), y, :missing) == :found
        @test length(Set([x, y, 1 * cl2.e1])) == 1

        nan = MultiVector(cl2, NaN)
        @test isequal(nan, nan) && hash(nan) == hash(MultiVector(cl2, NaN))
        @test !isequal(MultiVector(cl2, 0.0), MultiVector(cl2, -0.0))

        s = MultiVector(cl2, 1)
        @test isequal(s, 1) && isequal(1.0, s) && hash(s) == hash(1)
        @test get(Dict(s => :found), 1, :missing) == :found
        @test !isequal(CliffordAlgebra(3).e1, CliffordAlgebra(2).e1)
        @test !isequal(x, 2.0 * cl2.e1)
    end

    @testset "custom bases" begin
        cga = CliffordAlgebra(:CGA3D)
        b = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3,
                       :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊)
        e₀, e∞ = b.e₀, b.e∞
        @test metric(b) == [1 0 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 0 -1; 0 0 0 -1 0]
        @test e₀ ⋅ e∞ == -1 && iszero(e₀ * e₀) && iszero(e∞ * e∞)

        # Conformal embedding with exact coefficients in the null basis
        x = 1 * b.e1 + 2 * b.e2 + 3 * b.e3
        X = @inferred x + (1//2) * (x ⋅ x) * e∞ + e₀
        @test iszero(X * X)
        @test coefficient(X, :e∞) === 7//1 && X.e₀ == 1 && X.e2 == 2
        @test sprint(show, X) == "+1×e1+2×e2+3×e3+1×e₀+7×e∞ ∈ Cl(4,1,0)[e1,e2,e3,e₀,e∞]"

        # Basis-aware pseudoscalar and dual (right complement)
        I = pseudoscalar(b)
        @test canonical(I) == -pseudoscalar(cga)
        for s in 1:dimension(b)
            f = basevector(b, s)
            @test f ∧ dual(f) == I
        end

        # Coefficients round-trip exactly through the basis
        y = sum((i // 3) * basevector(cga, i) for i in 1:dimension(cga))
        by = b(y)
        @test sum(c * basevector(b, i) for (i, c) in zip(baseindices(by), coefficients(by))) == y
        @test vector(by)[baseindices(by)[1]] == coefficients(by)[1]

        # Interoperability
        @test e₀ + cga.e1 isa BasedMultiVector && e₀ + cga.e1 == cga.e1 + e₀
        @test e∞ == cga.e₋ + cga.e₊ && isequal(e∞, cga.e₋ + cga.e₊) && hash(e∞) == hash(cga.e₋ + cga.e₊)
        b2 = Basis(cga, (:a, :b, :c, :d, :f), [1 1 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1])
        @test_throws ArgumentError e₀ * b2.a
        @test b2(e₀) * b2.a == canonical(e₀) * canonical(b2.a)
        @test b2(e₀) == e₀

        # Type stability
        @inferred e₀ * e∞
        @inferred e₀ ≀ b.e1
        @inferred dual(e₀ + b.e1)
        @inferred e₀ ∨ b.e1
        @inferred coefficients(e₀ + e∞)

        # An identity basis reproduces the canonical dual, regressive product and pseudoscalar
        cl3 = CliffordAlgebra(3)
        id3 = Basis(cl3, (:a, :b, :c), [1 0 0; 0 1 0; 0 0 1])
        u = 1 + 2cl3.e1 - cl3.e2 + 3cl3.e1e2 - cl3.e2e3 + 2cl3.e1e2e3
        v = 2 - cl3.e3 + cl3.e3e1 + 4cl3.e2e3
        @test canonical(dual(id3(u))) == dual(u)
        @test canonical(id3(u) ∨ id3(v)) == u ∨ v
        @test canonical(pseudoscalar(id3)) == pseudoscalar(cl3)

        # Floating-point bases
        fb = Basis(cl3, (:p, :q, :r), [1.0 0.5 0; 0 1 0; 0 0 2])
        @test eltype(fb(u)) == Float64
        @test sum(c * basevector(fb, i) for (i, c) in zip(baseindices(fb(u)), coefficients(fb(u)))) ≈ u

        # Invalid bases
        @test_throws ArgumentError Basis(cl3, (:a, :b, :c), [1 0 0; 2 0 0; 0 0 1])
        @test_throws ArgumentError Basis(cl3, (:a, :b), [1 0; 0 1])
        @test_throws ArgumentError Basis(cl3, :a => cl3.e1, :b => cl3.e2, :c => cl3.e1e2)
        @test_throws ArgumentError Basis(cl3, (:a, :b, :ab), [1 0 0; 0 1 0; 0 0 1])
    end

    @testset "algebras from a metric" begin
        G = [1 0 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 0 -1; 0 0 0 -1 0]
        b = CliffordAlgebra(G, (:e1, :e2, :e3, :e₀, :e∞))
        @test b isa Basis && signature(b) == (4, 1, 0)
        @test metric(b) == G
        @test b.e₀ ⋅ b.e∞ == -1 && iszero(b.e∞ * b.e∞)
        x = 2 * b.e1 - b.e3
        X = x + (1//2) * (x ⋅ x) * b.e∞ + b.e₀
        @test iszero(X * X)

        for M in ([1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 0], [0 1; 1 0], [2 0; 0 2], [0 1; 1 3],
                  [1//4 0; 0 -9], [1 0 0 0; 0 -1 0 0; 0 0 -1 0; 0 0 0 -1], [2 1 0; 1 2 1; 0 1 2])
            bm = CliffordAlgebra(M)
            @test metric(bm) == M
            @test all(eltype(r) <: Rational for r in CliffordAlgebras._matrixparam(typeof(bm)))
        end
        @test signature(CliffordAlgebra([1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 0])) == (3, 0, 1)

        bf = @test_logs (:warn, r"not rationally congruent") CliffordAlgebra([2 0; 0 3])
        @test metric(bf) ≈ [2 0; 0 3]
        @test metric(CliffordAlgebra([1.0 0.3; 0.3 -2.0])) ≈ [1.0 0.3; 0.3 -2.0]

        @test_throws ArgumentError CliffordAlgebra([1 2; 0 1])
        @test_throws ArgumentError CliffordAlgebra([1 0; 0 1], (:a,))
    end

    @testset "exact rational division" begin
        cl2 = CliffordAlgebra(2)
        x = (cl2.e1 - 3 * cl2.e2) // 2
        @test x isa AbstractMultiVector
        @test eltype(x) == Rational{Int}
        @test coefficient(x, :e2) == -3//2
    end

    @testset "⋅ extends LinearAlgebra" begin
        @test CliffordAlgebras.:⋅ === LinearAlgebra.:⋅
        cl3 = CliffordAlgebra(3)
        @test (cl3.e1 + cl3.e2) ⋅ (2cl3.e1) == 2
        @test LinearAlgebra.dot([1, 2], [3, 4]) == 11 && 2 ⋅ 3 == 6
    end

    @testset "sparse constructor validation" begin
        cl2 = CliffordAlgebra(2)
        CA = typeof(cl2)
        mv = MultiVector(CA, (2, 1), (3, 4))
        @test baseindices(mv) == (1, 2)
        @test scalar(mv) == coefficient(mv, 1) == 4
        @test vector(mv) == [4, 3, 0, 0]
        @test_throws ArgumentError MultiVector(CA, (2, 2), (3, 4))
        @test_throws ArgumentError MultiVector(CA, (0,), (1,))
        @test_throws ArgumentError MultiVector(CA, (5,), (1,))
        @test_throws ArgumentError basevector(cl2, 99)
    end

    @testset "magnitude thresholds" begin
        cl2 = CliffordAlgebra(2)
        x = -100.0 * cl2.e1 + 1e-10 * cl2.e2
        @test baseindices(prune(x)) == (2,)
        y = -100.0 * cl2.e1 + 1e-10 * cl2.e1e2
        @test maxgrade(y)[2] == 1
        @test mingrade(1e-10 - 100.0 * cl2.e1)[2] == 1
        z = zero(cl2.e1)
        @test maxgrade(z) == (z, 0)
        @test mingrade(z) == (z, 0)
    end

    @testset "sandwich drops symmetric zeros" begin
        for ca in (CliffordAlgebra(3), CliffordAlgebra(:PGA3D), CliffordAlgebra(:CGA3D), CliffordAlgebra(:STA))
            d = dimension(ca)
            gr(i) = length(CliffordAlgebras.basetable(ca)[i])
            X = sum(sin(i) * basevector(ca, i) for i in 1:d if iseven(gr(i)))
            v = sum(cos(i) * basevector(ca, i) for i in 1:d if gr(i) == 1)
            for b in (v, dual(v))
                r = @inferred X ≀ b
                @test vector(r) ≈ vector(X * b * reverse(X))
                g = gr(baseindices(b)[1])
                @test all(iseven(gr(i) ÷ 2) == iseven(g ÷ 2) && iseven(gr(i)) == iseven(g) for i in baseindices(r))
                @test length(baseindices(r)) < length(baseindices(X * b * reverse(X)))
            end
            # Mixed parity: only the reversion symmetry applies.
            mixed = X + v
            r = mixed ≀ v
            @test vector(r) ≈ vector(mixed * v * reverse(mixed))
            @test all(iseven(gr(i) ÷ 2) for i in baseindices(r))
        end
        cl3 = CliffordAlgebra(3)
        R = exp(0.3 * cl3.e1e2)
        @test R ≀ 2.0 ≈ 2.0
    end

    @testset "table-driven large products" begin
        cl6 = CliffordAlgebra(6)
        f = sum(sin(i) * basevector(cl6, i) for i in 1:dimension(cl6))
        g = sum(i * basevector(cl6, i) for i in 1:dimension(cl6))
        @test length(coefficients(f))^2 > CliffordAlgebras._UNROLL_LIMIT
        @test vector(@inferred(f * g)) ≈ matrix(f) * vector(g)
        @test vector(f ∧ g) ≈ vector(sum(grade(grade(f, i) * grade(g, j), i + j) for i in 0:6, j in 0:6 if i + j <= 6))
        @test vector(f ×₋ g) ≈ vector((f * g - g * f) / 2)
        big = BigFloat(1) * f
        @test eltype(big * big) == BigFloat
        @test vector(big * big) ≈ vector(f * f)
    end

    @testset "inv preserves small coefficients" begin
        cl2 = CliffordAlgebra(2)
        x = 1.0 + 1e-10 * cl2.e1
        y = @inferred inv(x)
        @test coefficient(y, :e1) ≈ -1e-10
        @test maximum(abs, vector(x * y) - vector(one(x))) < 1e-15

        cl4 = CliffordAlgebra(4)
        z = 1.0 + 0.5*cl4.e1 + 0.25*cl4.e2e3 + 0.1*cl4.e1e2e3e4
        w = @inferred inv(z)
        @test maximum(abs, vector(z * w) - vector(one(z))) < 1e-14
        @test_throws SingularException inv(1.0 + cl4.e1)
    end

    @testset "closed-form inverse" begin
        g(ca, ks) = [i for i in 1:dimension(ca) if CliffordAlgebras.basegrade(ca, i) in ks]
        rnd(ca, idx) = sum(randn() * basevector(ca, i) for i in idx)
        for ca in (CliffordAlgebra(1), CliffordAlgebra(2), CliffordAlgebra(3), CliffordAlgebra(:PGA2D),
                   CliffordAlgebra(:PGA3D), CliffordAlgebra(:STA), CliffordAlgebra(:CGA3D), CliffordAlgebra(2, 2, 1)),
            ks in ((0, 1, 2, 3, 4, 5), (0, 2, 4), (1,), (2,), (1, 3, 5))
            idx = g(ca, ks)
            isempty(idx) && continue
            x = rnd(ca, idx)
            y = inv(x)
            @test maximum(abs, vector(x * y - 1)) < 1e-10 * max(1, maximum(abs, vector(y)))
            # inverse of a vector is a vector, of an even element even
            ks == (1,) && @test isgrade(y, 1)
            ks == (0, 2, 4) && @test iszero(odd(y))
        end
        cl3 = CliffordAlgebra(3)
        z = (1 + 2im) + 3 * cl3.e1 - 1im * cl3.e1e2e3
        @test z * inv(z) ≈ 1
        @test_throws SingularException inv(1 + cl3.e1)
        @test inv(2 * cl3.e1 * cl3.e2) == -0.5 * cl3.e1 * cl3.e2
    end

    @testset "automatic differentiation" begin
        cl3 = CliffordAlgebra(3)
        pga = CliffordAlgebra(:PGA3D)
        e12, e01 = pga.e1 * pga.e2, pga.e0 * pga.e1
        readout(x) = sum(coefficients(x) .* (1:length(coefficients(x))))
        fd(f, x; h = 1e-6) = (f(x + h) - f(x - h)) / 2h
        # generated code must not evaluate methods of the dual number type at generation time
        d = ForwardDiff.Dual(1.0, 1.0)
        @test eltype(d * cl3.e1 * cl3.e2) <: ForwardDiff.Dual
        @test eltype(d * cl3.e1 + cl3.e2) <: ForwardDiff.Dual
        @test eltype(inv(d + cl3.e1 + cl3.e1e2)) <: ForwardDiff.Dual
        for f in (t -> readout(exp(t * (cl3.e1 ∧ cl3.e2)) ≀ cl3.e1),
                  t -> readout(inv(2 + t * cl3.e1 + 0.3 * cl3.e2e3)),
                  t -> readout(log(exp(t * (cl3.e1 ∧ cl3.e2)))),
                  t -> readout(sqrt(exp(t * (cl3.e1 ∧ cl3.e2)))),
                  t -> readout((1 + t * cl3.e1 + 0.3 * cl3.e1e2)^-2),
                  t -> readout(exp(0.7 * (cl3.e1 ∧ cl3.e2))^t))
            @test ForwardDiff.derivative(f, 0.4) ≈ fd(f, 0.4) rtol = 1e-6
        end
        # derivative at the identity, where the closed forms are smooth but sqrt is not
        @test ForwardDiff.derivative(t -> readout(log(exp(t * (cl3.e1 ∧ cl3.e2)))), 0.0) ≈ 2
        if HAS_EXTENSIONS
            # general (matrix function) paths
            for f in (t -> readout(log(exp(t * e12 + 0.2t * e01))),
                      t -> readout(exp(0.5 * e12 + 0.3 * e01)^t),
                      t -> readout(sin(t * cl3.e1 + 0.3 * cl3.e2e3)),
                      t -> readout(sqrt(2 + t * cl3.e1 + 0.3 * cl3.e2e3)))
                @test ForwardDiff.derivative(f, 0.4) ≈ fd(f, 0.4) rtol = 1e-6
            end
            h = t -> readout(exp(0.5 * e12 + 0.3 * e01)^t)
            @test ForwardDiff.derivative(t -> ForwardDiff.derivative(h, t), 0.6) ≈
                  (h(0.6 + 1e-4) - 2h(0.6) + h(0.6 - 1e-4)) / 1e-8 rtol = 1e-4

            # reverse-mode rules, checked against ForwardDiff
            CR = ChainRulesCore
            x = 2 + 0.5 * cl3.e1 + 0.3 * cl3.e2e3 + 0.2 * cl3.e1e2e3
            y, back = CR.rrule(inv, x)
            @test y == inv(x)
            ȳ = CR.Tangent{typeof(y)}(c = Tuple(1.0:length(coefficients(y))))
            x̄ = back(ȳ)[2].c
            K = length(coefficients(x))
            xk(v) = MultiVector(typeof(algebra(x)), baseindices(x), Tuple(v))
            @test collect(x̄) ≈ ForwardDiff.gradient(v -> readout(inv(xk(v))), collect(coefficients(x)))
            A = CliffordAlgebras._lmatrix(CliffordAlgebras._closed(exp(0.5 * e12 + 0.3 * e01)))
            Ȳ = randn(size(A))
            for f in (log, sqrt, CliffordAlgebras._MatPow(0.3))
                Y, mback = CR.rrule(CliffordAlgebras._applymatfun, f, A)
                f̄, Ā = mback(Ȳ)[2:3]
                @test Ā ≈ ForwardDiff.gradient(M -> real(sum(Ȳ .* CliffordAlgebras._applymatfun(f, M))), A)
                if f isa CliffordAlgebras._MatPow
                    @test f̄.t ≈ ForwardDiff.derivative(t -> real(sum(Ȳ .* CliffordAlgebras._applymatfun(CliffordAlgebras._MatPow(t), A))), 0.3)
                end
            end
        end
    end

    @testset "broadcasting and batches" begin
        pga = CliffordAlgebra(:PGA3D)
        R = exp(0.3 * pga.e1 * pga.e2)
        pts = [dual(i * pga.e1 + 2.0 * pga.e2 + pga.e0) for i in 1.0:5.0]
        @test R .≀ pts == [R ≀ p for p in pts]
        @test pts .* 2 ≈ 2 .* pts
        @test isbitstype(eltype(pts))
        @test reinterpret(eltype(pts), reinterpret(Float64, pts)) == pts
        if HAS_EXTENSIONS
            sa = StructArrays.StructArray(pts)
            cols = StructArrays.components(sa)
            @test length(cols) == length(coefficients(pts[1])) && cols[1] isa Vector{Float64}
            @test sa[3] == pts[3] && collect(sa) == pts
            out = R .≀ sa
            @test out isa StructArrays.StructArray && collect(out) ≈ R .≀ pts
        end
    end

    @testset "inv in degenerate algebras" begin
        pga = CliffordAlgebra(:PGA3D)
        motor = exp(-0.3*pga.e1e2) * exp(-0.5*pga.e1*pga.e0)
        @test maximum(abs, vector(motor * inv(motor)) - vector(one(motor))) < 1e-14
        x = sum(Float64(i)*basevector(pga, i) for i in 1:dimension(pga) if iseven(length(CliffordAlgebras.basetable(pga)[i]))) + 10.0
        @test maximum(abs, vector(x * inv(x)) - vector(one(x))) < 1e-13
        @test_throws SingularException inv(pga.e0 + pga.e1*pga.e0)
    end

    @testset "exp with overlapping non-commuting groups" begin
        cl4 = CliffordAlgebra(4)
        x = 0.1*cl4.e4 + 0.2*cl4.e1e3 + 0.3*cl4.e2e3 + 0.4*cl4.e4e2
        @test vector(exp(x)) ≈ exp(matrix(x))[:, 1]
        @test exp(x) * exp(-x) ≈ 1
    end

    @testset "exp general case precision" begin
        cl2 = CliffordAlgebra(2)
        setprecision(BigFloat, 256) do
            a = BigFloat("0.2")*cl2.e1 + BigFloat("0.3")*cl2.e1e2
            t = sqrt(BigFloat("0.05"))
            @test maximum(abs, vector(exp(a) - (cos(t) + (sin(t)/t)*a))) < 1e-70
        end
        @test eltype(@inferred exp(0.2f0*cl2.e1 + 0.3f0*cl2.e1e2)) == Float32

        for ca in (CliffordAlgebra(4), CliffordAlgebra(2,1,1), CliffordAlgebra(3,1,0))
            x = sum(3*sin(i)*basevector(ca, i) for i in 1:dimension(ca))
            ref = exp(matrix(x))[:, 1]
            @test vector(exp(x)) ≈ ref rtol = 1e-12
        end
    end

    @testset "elementary functions" begin
        C = CliffordAlgebra(:Complex)
        tocomplex(x) = scalar(x) + coefficient(x, :i) * im
        for z in (1.0 + 2.0im, -0.5 + 0.3im, 2.0 - 1.0im)
            x = real(z) + imag(z) * C.i
            for f in (log, sqrt, exp, sin, cos, tan, sinh, cosh, tanh)
                @test tocomplex(f(x)) ≈ f(z)
            end
            @test tocomplex(x^3) ≈ z^3 && tocomplex(x^-2) ≈ z^-2 && tocomplex(x^0.7) ≈ z^0.7
        end

        # rotors (closed form) and general multivectors (matrix functions)
        Cl3 = CliffordAlgebra(3)
        for k in 1:10
            R = exp(sin(k) * Cl3.e1e2 + cos(3k) * Cl3.e1 * Cl3.e3 + 0.3 * Cl3.e2e3)
            @test exp(log(R)) ≈ R
            @test grade(log(R), 0) ≈ 0 atol = 1e-12
            @test sqrt(R)^2 ≈ R && (R^(1/3))^3 ≈ R
            @test R^0.5 ≈ sqrt(R)
            x = 1 + 0.2 * sum(sin(k + i) * basevector(Cl3, i) for i in 1:8)
            @test exp(log(x)) ≈ x && sqrt(x)^2 ≈ x
            @test sin(x)^2 + cos(x)^2 ≈ 1 && cosh(x)^2 - sinh(x)^2 ≈ 1
            @test tan(x) ≈ sin(x) * inv(cos(x)) && tanh(x) ≈ sinh(x) * inv(cosh(x))
        end

        # motors in PGA3D, boosts in STA, translators (nilpotent)
        P = CliffordAlgebra(:PGA3D)
        for k in 1:10
            B = sin(k) * P.e1 * P.e2 + 0.7 * P.e0 * P.e3 + cos(k) * P.e2 * P.e3 - 0.3k * P.e0 * P.e1
            M = exp(B)
            @test exp(log(M)) ≈ M && (M^(1/3))^3 ≈ M && sqrt(M) * sqrt(M) ≈ M
        end
        tB = 0.5 * (P.e0 * P.e1 + 2 * P.e0 * P.e3)
        @test log(1 + tB) ≈ tB
        S = CliffordAlgebra(:STA)
        L = exp(0.8 * S.x * S.t)
        @test log(L) ≈ 0.8 * S.x * S.t && L^2 ≈ exp(1.6 * S.x * S.t)

        # integer powers: closed-basis results, type stable, negative powers
        x = 1 + Cl3.e1 + 2 * Cl3.e1e2
        @test all(x^n ≈ foldl(*, fill(x, n); init = one(x)) for n in 0:6)
        @test x^-2 ≈ inv(x)^2
        xf = 1.0 * x
        @test @inferred(xf^3) isa MultiVector && typeof(xf^3) == typeof(xf^7) == typeof(xf^-2)
        @test x^0 ≈ 1 && eltype(x^2) == Int && eltype(x^-1) == Float64

        # no real values
        @test_throws DomainError log(-1.0 + 0.0 * C.i)
        @test_throws DomainError sqrt(MultiVector(C, -4.0))
        @test_throws DomainError log(0.5 + S.x * S.t)
        @test log(MultiVector(C, 2)) ≈ log(2)
    end

    @testset "complex coefficients" begin
        cl3 = CliffordAlgebra(3)
        a = (1 + 2im) * cl3.e1 + 3 * cl3.e1 * cl3.e2 - 0.5im
        b = 0.3 + (2 - 1im) * cl3.e2 + 1im * cl3.e1 * cl3.e2 * cl3.e3
        @test eltype(a) == ComplexF64
        # complex products agree with splitting into real and imaginary multivectors
        @test real(a * b) ≈ real(a) * real(b) - imag(a) * imag(b)
        @test imag(a * b) ≈ real(a) * imag(b) + imag(a) * real(b)
        @test real(a ∧ b) ≈ real(a) ∧ real(b) - imag(a) ∧ imag(b)
        @test complex(real(a)) + 1im * imag(a) ≈ a
        @test inv(a) * a ≈ 1 && a / a ≈ 1
        @test exp(a) * exp(-a) ≈ 1 && exp(log(a)) ≈ a && sqrt(a)^2 ≈ a
        @test vector(exp(a)) ≈ exp(matrix(a))[:, 1]
        @test a^3 ≈ a * a * a && complex(2.0 * cl3.e1)^(0.5 + 0.5im) ≈ exp((0.5 + 0.5im) * log(complex(2.0 * cl3.e1)))
        @test (1im * cl3.e1) * (1im * cl3.e1) ≈ -1
        @test MultiVector(cl3, (1 + 1im, 2, 3)) == (1 + 1im) * cl3.e1 + 2 * cl3.e2 + 3 * cl3.e3
        @test MultiVector(cl3, (1, 2.5, 3)) == cl3.e1 + 2.5 * cl3.e2 + 3 * cl3.e3
        @test sprint(show, (1 + 2im) * cl3.e1) == "+(1 + 2im)×e1 ∈ Cl(3, 0, 0)"
        # negative scalars have complex logarithms and roots
        @test log(MultiVector(cl3, -1.0 + 0im)) ≈ π * im
        @test sqrt(MultiVector(cl3, complex(-4.0))) ≈ 2im
        @test_throws DomainError log(MultiVector(cl3, -1.0))
    end

    @testset "number types" begin
        cl3 = CliffordAlgebra(3)
        e1, e2, e12 = cl3.e1, cl3.e2, cl3.e1 * cl3.e2
        # promotion to the union of layouts, also with scalars
        v = [e1, e12, 2.0]
        @test isconcretetype(eltype(v)) && baseindices(eltype(v)) == (1, 2, 5)
        @test v[2] == e12 && v[3] == 2 && eltype(eltype(v)) == Float64
        @test isconcretetype(eltype([e1, (1 + 2im) * e2]))
        @test promote_type(typeof(e1), typeof(1.5 * e12)) == typeof(convert(promote_type(typeof(e1), typeof(1.5 * e12)), e1))
        # conversion is exact or throws
        T = typeof(e1 + e12)
        @test convert(T, e12) == e12 && convert(T, e12) isa T
        @test convert(T, 0) == 0
        @test_throws InexactError convert(T, e2)
        @test_throws InexactError convert(typeof(e1), 1)
        # magnitudes
        @test abs(3 * e1 + 4 * e2) ≈ 5 && abs2(3 * e1 + 4 * e2) ≈ 25
        @test abs(cl3.e1 * cl3.e2 * cl3.e3) ≈ 1
        sta = CliffordAlgebra(:STA)
        @test abs2(sta.x) == -1 && abs(sta.x) == 1
        @test abs(normalize(3 * e1 + 4 * e2)) ≈ 1 && normalize(2.0 * exp(0.3 * e12)) ≈ exp(0.3 * e12)
        @test_throws DomainError normalize(sta.t + sta.x)
        # muladd and float
        @test muladd(2, e1, e2) == 2 * e1 + e2 && muladd(e1, 0.5, e12) == 0.5 * e1 + e12
        @test muladd(2.0, e1 + e12, e1) == 3 * e1 + 2 * e12
        @test eltype(float(e1)) == Float64 && float(e1) == e1
    end

    @testset "basis bindings and display" begin
        cl3 = CliffordAlgebra(3)
        b = basis(cl3)
        @test keys(b) == (:e1, :e2, :e3, :e1e2, :e3e1, :e2e3, :e1e2e3)
        @test b.e3e1 == cl3.e3 * cl3.e1

        Q = @basis P = :PGA2D
        @test Q === P === CliffordAlgebra(:PGA2D)
        @test e1 * e0 == P.e1 * P.e0
        @test e1e2 == P.e1 * P.e2
        @test_throws Exception @eval @basis cl3 1
        function literalbasis()
            @basis (2, 0, 0)
            e1e2 * e1
        end
        @test literalbasis() == -basevector(CliffordAlgebra(2), :e2)
        function selected(ca)
            @basis ca e1 e2
            e1 * e2
        end
        @test selected(cl3) == cl3.e1e2

        x = 1 + 2 * cl3.e1 - 3 * cl3.e1 * cl3.e2
        @test sprint(show, x) == "+1+2×e1-3×e1e2 ∈ Cl(3, 0, 0)"
        @test sprint(show, x; context = :compact => true) == "+1+2×e1-3×e1e2"
        @test sprint(show, x; context = :clifford_style => :subscript) == "+1+2×e₁-3×e₁₂ ∈ Cl(3, 0, 0)"
        @test !occursin("∈", sprint(show, MIME"text/plain"(), [x, x]) |> s -> split(s, '\n')[2])
        cga = CliffordAlgebra(:CGA3D)
        @test sprint(show, cga.e1 * cga.e₊; context = :clifford_style => :subscript) == "+1×e₁₊ ∈ Cl(4, 1, 0)"
        cl11 = CliffordAlgebra(11)
        @test sprint(show, cl11.e1 * cl11.e10; context = :clifford_style => :subscript) == "+1×e₁e₁₀ ∈ Cl(11, 0, 0)"
        old = CliffordAlgebras.set_display_style(:subscript)
        @test CliffordAlgebras.display_style() == :subscript
        @test sprint(show, cl3.e2) == "+1×e₂ ∈ Cl(3, 0, 0)"
        CliffordAlgebras.set_display_style(old)
        @test_throws ArgumentError CliffordAlgebras.set_display_style(:nope)

        @test CliffordAlgebras.latex(x) == "1 + 2 e_{1} - 3 e_{12}"
        @test CliffordAlgebras.latex(zero(x)) == "0"
        @test CliffordAlgebras.latex(1//2 - cl3.e1) == "\\frac{1}{2} - e_{1}"
        @test CliffordAlgebras.latex(1e-7 - (1 + 2im) * cl3.e2 + 1im * cl3.e3) ==
              "1.0 \\times 10^{-7} - (1.0 + 2.0i) e_{2} + i e_{3}"
        @test CliffordAlgebras.latex(cga.e1 * cga.e₊) == "e_{1+}"
        sta = CliffordAlgebra(:STA)
        @test CliffordAlgebras.latex(sta.t * sta.x) == "t x"
        @test sprint(show, MIME"text/latex"(), x) == "\$1 + 2 e_{1} - 3 e_{12}\$"
    end

    @testset "custom bases with functions, complex and display" begin
        cga = CliffordAlgebra(:CGA3D)
        b = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3, :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊)
        R = exp((π / 6) * (b.e1 ∧ b.e2))
        @test R isa BasedMultiVector
        @test log(R) isa BasedMultiVector && log(R) ≈ (π / 6) * (b.e1 ∧ b.e2)
        @test sqrt(R) * sqrt(R) ≈ R && R^2 ≈ R * R && R^-1 ≈ inv(R) && R^0.5 ≈ sqrt(R)
        @test abs(3 * b.e1 + 4 * b.e2) ≈ 5 && normalize(3 * b.e1 + 4 * b.e2) ≈ 0.6 * b.e1 + 0.8 * b.e2
        z = (1 + 2im) * b.e∞ + b.e₀
        @test real(z) == b.e∞ + b.e₀ && imag(z) == 2 * b.e∞
        @test sprint(show, b.e∞ + 4 // 2 * b.e₀) == "+2×e₀+1×e∞ ∈ $(b)"
        @test sprint(show, b.e1 ∧ b.e∞; context = :compact => true) == "+1×e1e∞"
        e₀, e∞ = basis(b).e₀, basis(b).e∞
        @test e₀ == b.e₀ && e∞ ⋅ e₀ == -1
        function bound(bb)
            @basis bb e1 e∞
            e1 ∧ e∞
        end
        @test bound(b) == b.e1 ∧ b.e∞
        @test CliffordAlgebras.latex(MultiVector(cga, 4 // 2) + cga.e1 // 2) == "2 + \\frac{1}{2} e_{1}"
        # blade algorithms are basis independent
        Bb = 0.5 * (b.e1 ∧ b.e2) + 0.3 * (b.e3 ∧ b.e∞)
        @test sum(bivector_split(Bb)) ≈ Bb && all(p -> p isa BasedMultiVector, bivector_split(Bb))
        @test CliffordAlgebras.log_versor(exp(Bb)) ≈ Bb && log(exp(Bb)) ≈ Bb
        sb, fb = factorize(b.e1 ∧ b.e∞)
        @test sb * (fb[1] ∧ fb[2]) ≈ b.e1 ∧ b.e∞ && fb[1] isa BasedMultiVector
        @test isblade(b.e1 ∧ b.e∞) && isversor(exp(Bb))
        @test project(b.e1 + b.e3, b.e1 ∧ b.e2) ≈ b.e1 && join(b.e1, b.e∞) isa BasedMultiVector
        @test isgrade(meet(b.e1 ∧ b.e2, b.e2 ∧ b.e3), 1)
    end

    @testset "blade algorithms" begin
        pga = CliffordAlgebra(:PGA3D)
        e1, e2, e3, e0 = pga.e1, pga.e2, pga.e3, pga.e0
        # invariant decomposition
        B = 0.7 * (e1 ∧ e2) + 0.3 * (e0 ∧ e3) + 0.2 * (e0 ∧ e1)
        b = bivector_split(B)
        @test length(b) == 2 && sum(b) ≈ B && b[1] * b[2] ≈ b[2] * b[1]
        @test all(p -> maximum(abs, vector(Λᵏ(p * p, 4))) < 1e-12, b)
        @test exp(b[1]) * exp(b[2]) ≈ exp(B)
        @test bivector_split(e1 ∧ e2) == (e1 ∧ e2,)
        cl6 = CliffordAlgebra(6)
        B6 = 0.3 * cl6.e1 * cl6.e2 + 0.7 * cl6.e3 * cl6.e4 + 1.2 * cl6.e5 * cl6.e6 + 0.1 * cl6.e1 * cl6.e5
        b6 = bivector_split(B6)
        @test length(b6) == 3 && sum(b6) ≈ B6 && all(p * q ≈ q * p for p in b6, q in b6)
        cl4 = CliffordAlgebra(4)
        @test_throws DomainError bivector_split(cl4.e1 * cl4.e2 + cl4.e3 * cl4.e4)   # isoclinic
        @test_throws ArgumentError bivector_split(e1 + e1 ∧ e2)

        # closed-form logarithms of versors
        M = exp(B)
        @test log(M) ≈ B && CliffordAlgebras.log_versor(M) ≈ B
        @test typeof(log(M)) == typeof(CliffordAlgebras._closed(M, Float64))
        @test sqrt(M) * sqrt(M) ≈ M && M^0.25 * M^0.75 ≈ M
        for (ca, G) in ((cl4, 0.4 * cl4.e1 * cl4.e2 + 1.1 * cl4.e3 * cl4.e4 + 0.2 * cl4.e1 * cl4.e3),
                        (CliffordAlgebra(:STA), 0.5 * basevector(CliffordAlgebra(:STA), :t) * basevector(CliffordAlgebra(:STA), :x) +
                                                0.3 * basevector(CliffordAlgebra(:STA), :y) * basevector(CliffordAlgebra(:STA), :z)),
                        (CliffordAlgebra(:CGA3D), 0.5 * (basevector(CliffordAlgebra(:CGA3D), :e1) ∧ basevector(CliffordAlgebra(:CGA3D), :e2)) +
                                                  0.3 * (basevector(CliffordAlgebra(:CGA3D), :e3) ∧ basevector(CliffordAlgebra(:CGA3D), :e₊))))
            @test log(exp(G)) ≈ G
            @test CliffordAlgebras.log_versor(exp(G)) ≈ G
        end
        pga2 = CliffordAlgebra(:PGA2D)
        B2 = 0.3 * (pga2.e1 ∧ pga2.e2) + 0.1 * (pga2.e0 ∧ pga2.e1)
        @test log(exp(B2)) ≈ B2 && CliffordAlgebras.log_versor(exp(B2)) ≈ B2 && exp(B2)^0.5 ≈ exp(B2 / 2)
        @test iszero(Λᵏ(pga2.e1, 4)) && iszero(grade(pga2.e1, 5))
        @test Float32 == eltype(CliffordAlgebras.log_versor(exp(0.3f0 * (e1 ∧ e2) + 0.1f0 * (e0 ∧ e3))))
        @test_throws DomainError CliffordAlgebras.log_versor(1 + 0.5 * (e1 ∧ e2 ∧ e3 ∧ e0) + (e1 ∧ e2))

        # factorization and blade tests
        cl3 = CliffordAlgebra(3)
        X = (cl3.e1 + 2 * cl3.e2) ∧ (cl3.e2 - cl3.e3)
        s, f = factorize(X)
        @test length(f) == 2 && s * (f[1] ∧ f[2]) ≈ X && all(v -> isgrade(v, 1), f)
        s0, f0 = factorize(e0 ∧ e1)       # null blade
        @test s0 * (f0[1] ∧ f0[2]) ≈ e0 ∧ e1
        @test factorize(MultiVector(cl3, 2.5)) == (2.5, ())
        @test_throws ArgumentError factorize(cl3.e1 + cl3.e1 * cl3.e2)
        @test isblade(X) && isblade(e0 ∧ e1) && isblade(zero(X)) && isblade(cl3.e1 * cl3.e2 + 0 * cl3.e1)
        @test !isblade(e1 ∧ e2 + e3 ∧ e0) && !isblade(cl3.e1 + cl3.e1 * cl3.e2)
        @test isversor(M) && isversor(e1 + e2) && isversor(cl3.e1 * (cl3.e1 + cl3.e2))
        @test !isversor(1 + e1) && !isversor(e0) && !isversor(1 + (e1 ∧ e2) + 0.5 * (e1 ∧ e2 ∧ e3 ∧ e0))

        # projection, join and meet
        @test project(cl3.e1 + cl3.e3, cl3.e1 ∧ cl3.e2) ≈ cl3.e1
        @test reject(cl3.e1 + cl3.e3, cl3.e1 ∧ cl3.e2) ≈ cl3.e3
        @test project(cl3.e1 ∧ cl3.e3 + cl3.e2 ∧ cl3.e3, (cl3.e1 + cl3.e2) ∧ cl3.e3) ≈ cl3.e1 ∧ cl3.e3 + cl3.e2 ∧ cl3.e3
        cl5 = CliffordAlgebra(5)
        A, C = cl5.e1 ∧ cl5.e2, (cl5.e1 + cl5.e2) ∧ cl5.e3
        J = join(A, C)
        @test isgrade(J, 3) && iszero(J ∧ cl5.e1) && iszero(J ∧ cl5.e3) && abs(norm_sqr(J)) ≈ 1
        m = meet(A, C)
        @test isgrade(m, 1) && maximum(abs, vector((m ∧ (cl5.e1 + cl5.e2)))) < 1e-12
        @test iszero(A ∨ C)               # the regressive product vanishes, the meet does not
        @test isgrade(join(cl3.e1, 2 * cl3.e1), 1)
        @test isgrade(join(e0 ∧ e1, e0 ∧ e2), 3)       # degenerate directions
    end

    @testset "@clifford" begin
        pga = CliffordAlgebra(:PGA3D)
        e1, e2, e3, e0 = pga.e1, pga.e2, pga.e3, pga.e0
        M = exp(0.3 * (e1 ∧ e2) + 0.1 * (e0 ∧ e3))
        p = dual(1.0 * e1 + 2.0 * e2 + 1.0 * e0)
        q = dual(-1.0 * e1 + 0.5 * e3 + 1.0 * e0)
        # agrees with ordinary evaluation for all fused operations
        @test (@clifford M ≀ p) ≈ M ≀ p
        @test (@clifford (M ≀ p) ∨ (M ≀ q)) ≈ (M ≀ p) ∨ (M ≀ q)
        @test (@clifford (p ×₋ q) + (p ×₊ q) - (p ⨼ q) + (p ⨽ q) + (p ⋅ q) + (p ⋆ q) + p ∧ e1) ≈
              (p ×₋ q) + (p ×₊ q) - (p ⨼ q) + (p ⨽ q) + (p ⋅ q) + (p ⋆ q) + p ∧ e1
        @test (@clifford hodge(p) + right_complement(q) + left_complement(p) + dual(p) + grin(p) + conj(q) + ~M + reverse(q)) ≈
              hodge(p) + right_complement(q) + left_complement(p) + dual(p) + grin(p) + conj(q) + ~M + reverse(q)
        @test (@clifford even(M) + odd(M * e1) + grade(M, 2) + Λᵏ(M, 0) + p' + polarize(q) + p^3 - p^0) ≈
              even(M) + odd(M * e1) + grade(M, 2) + Λᵏ(M, 0) + p' + polarize(q) + p^3 - 1
        @test (@clifford 2 * (M ≀ p) / 3 - 0.5 * q + exp(0.1 * e1 ∧ e2) * p / M) ≈ 2 * (M ≀ p) / 3 - 0.5 * q + exp(0.1 * e1 ∧ e2) * p / M
        for ca in (CliffordAlgebra(3), CliffordAlgebra(:STA), CliffordAlgebra(:CGA3D), CliffordAlgebra(2, 1, 1))
            n = dimension(ca)
            x = sum(randn() * basevector(ca, i) for i in 1:n)
            y = sum(randn() * basevector(ca, i) for i in 1:2:n)
            @test (@clifford x * y ∧ x + (x ⋅ y) ∨ y - x ≀ y) ≈ x * y ∧ x + (x ⋅ y) ∨ y - x ≀ y
        end
        # exact cancellation, also for repeated operands
        v = 1.0 * e1 + 2.0 * e2
        @test baseindices(@clifford v * v) == (1,) && (@clifford v * v) ≈ 5
        @test iszero(@clifford v ∧ v)
        @test isgrade(@clifford(M ≀ p), 3)
        # results and options
        @test @clifford(scalar(p ⋆ ~p)) isa Float64 && @clifford(scalar(p ⋆ ~p)) ≈ scalar(p ⋆ ~p)
        @test @clifford(tuple = true, M ≀ p) == coefficients(@clifford M ≀ p)
        @test (@clifford p ∨ e12) ≈ p ∨ (e1 * e2) && (@clifford p ∨ e2e1) ≈ -(p ∨ (e1 * e2))
        @test iszero(@clifford ca = pga e2e1 + e1e2) && (@clifford ca = pga e0123) == e0 * e1 * e2 * e3
        @test (@clifford ca = pga 2 * e1 + 1) == 1 + 2 * e1
        cga = CliffordAlgebra(:CGA3D)
        @test (@clifford ca = cga e12₊) == cga.e1 * cga.e2 * cga.e₊
        # coefficient types are preserved
        p32 = dual(1f0 * e1 + 2f0 * e2 + 1f0 * e0)
        @test eltype(@clifford p32 / 2 + p32 ×₋ p32) == Float32
        a = 1 * e1 + 2 * e2
        @test (@clifford a / 2) == a // 2 && (@clifford a * a) == a * a
        z = (1 + 2im) * e1
        @test (@clifford z * z + 1) ≈ z * z + 1
        fused(M, p) = @clifford M ≀ p
        @test @inferred(fused(M, p)) ≈ M ≀ p
        @test_throws ArgumentError @eval @clifford e1 + undefined_blade_xyz
        @test_throws ArgumentError @eval @clifford ca = $pga e1 + undefined_blade_xyz
        @test_throws ArgumentError @eval @clifford e12 + e3
        # operands in a user-defined basis: basis blade literals, result in that basis
        cga = CliffordAlgebra(:CGA3D)
        bb = Basis(cga, :e1 => cga.e1, :e2 => cga.e2, :e3 => cga.e3, :e₀ => (cga.e₋ - cga.e₊) // 2, :e∞ => cga.e₋ + cga.e₊)
        X = 1 * bb.e1 + 2 * bb.e2 + (5 // 2) * bb.e∞ + bb.e₀
        Y = @clifford X + e₀ ∧ bb.e1 - 3 * e∞
        @test Y isa BasedMultiVector && Y == X + bb.e₀ ∧ bb.e1 - 3 * bb.e∞
        @test @clifford(scalar(X ⋆ X)) == 0
        @test @clifford(tuple = true, X ∧ e∞) == coefficients(X ∧ bb.e∞)
        @test MultiVector(pga, (2, 1), (1.0, 2.0)) == 2 + e1
    end

    @testset "duals and complements" begin
        for ca in (CliffordAlgebra(3), CliffordAlgebra(4), CliffordAlgebra(:PGA3D), CliffordAlgebra(:STA), CliffordAlgebra(:CGA2D))
            I = pseudoscalar(ca)
            for i in 1:dimension(ca)
                b = basevector(ca, i)
                @test b ∧ right_complement(b) == I
                @test left_complement(b) ∧ b == I
                @test dual(dual(b)) == b
                @test b ∧ dual(b) == I || dual(b) ∧ b == I
            end
            x = sum(sin(3i) * basevector(ca, i) for i in 1:dimension(ca))
            @test left_complement(right_complement(x)) == x && right_complement(left_complement(x)) == x
            # Hodge dual: A ∧ ⋆B = ⟨A, B̃⟩ I for same-grade A, B
            for k in 0:order(ca)
                A, B = grade(x, k), grade(2x + 1 - x * x, k)
                @test A ∧ hodge(B) ≈ scalar(A * reverse(B)) * I atol = 1e-10
            end
        end
        cl3 = CliffordAlgebra(3)
        @test hodge(cl3.e1) == cl3.e2 * cl3.e3 && hodge(cl3.e1 * cl3.e2) == cl3.e3
        @test right_complement(cl3.e1) == dual(cl3.e1)
        pga = CliffordAlgebra(:PGA3D)
        @test iszero(hodge(pga.e0)) && !iszero(right_complement(pga.e0))
    end

    @testset "arithmetic for $cl" for cl in (
            CliffordAlgebra(3,0,0),
            CliffordAlgebra(2,1,0),
            CliffordAlgebra(1,2,0),
            CliffordAlgebra(2,0,1),
            CliffordAlgebra(1,0,2),
            CliffordAlgebra(0,2,1),
            CliffordAlgebra(0,1,2),
            CliffordAlgebra(1,1,1)
        ) 

        e1 = cl.e1
        e2 = cl.e2
        e3 = cl.e3
        e12 = cl.e1e2
        e23 = cl.e2e3
        e31 = cl.e3e1
        e123 = cl.e1e2e3

        s1 = scalar(e1*e1)
        s2 = scalar(e2*e2)
        s3 = scalar(e3*e3)

        @test character(cl) == scalar(e123*e123)

        @testset "inference" begin
            @inferred 3*e1
            @inferred 3.0*e1
            @inferred e1*3f0
            @inferred (3e1) * (e2)
            @inferred e1 ∧ 2.3
            @inferred -e1
        
            @inferred dual(e1)
            @inferred dual(e1 + e12)
            @inferred e1 ∨ (e23 + 1)
        
            @inferred scalar(e1)
            @inferred scalar(3*e1)
            @inferred reverse(e1 + 3*e12)
            @inferred norm(e1 + 3*e12)
        end

        @testset "addition/subtraction" begin
            @test e1 + e2 == e2 + e1
            @test e1 - e2 == -(e2 - e1)
            @test e3 + 1 == 1 + e3
        end

        @testset "geometric product" begin 
            @test e1 * e1 == s1
            @test e2 * e2 == s2
            @test e3 * e3 == s3

            @test e1 * e2 == e12
            @test e2 * e3 == e23
            @test e1 * e3 == -e31
            @test e1 * e2 * e3 == e123
        end

        @testset "exterior product" begin 
            @test e1 ∧ e1 == 0
            @test e2 ∧ e2 == 0
            @test e3 ∧ e3 == 0

            @test e1 ∧ e2 == e12
            @test e2 ∧ e3 == e23
            @test e3 ∧ e1 == e31

            @test e12 ∧ e31 == 0
            @test e23 ∧ e31 == 0
            @test e12 ∧ e23 == 0
            
            @test e1 ∧ e23 == e123
            @test e12 ∧ e3 == e123

            @test 2 ∧ e1 == MultiVector(cl,2) ∧ e1
            @test 2 ∧ 3 == MultiVector(cl,2) ∧ MultiVector(cl,3)
        end

        @testset "fatdot product" begin 
            @test e1 ⋅ e1 == s1
            @test e2 ⋅ e2 == s2
            @test e3 ⋅ e3 == s3

            @test e1 ⋅ e12 == s1*e2
            @test e1 ⋅ e23 == 0
            @test e1 ⋅ e31 == -s1*e3

            @test e123 ⋅ e1 == s1*e23
            @test e123 ⋅ e2 == s2*e31
            @test e123 ⋅ e3 == s3*e12
            @test e123 ⋅ e12 == -s1*s2*e3
            @test e123 ⋅ e23 == -s2*s3*e1
            @test e123 ⋅ e31 == -s3*s1*e2
            @test e123 ⋅ e123 == -s1*s2*s3

            @test 2 ⋅ e1 == MultiVector(cl,2) ⋅ e1
            @test 2 ⋅ 3 == MultiVector(cl,2) ⋅ MultiVector(cl,3) 
        end

        @testset "left contraction product" begin
            @test e1 ⨼ e1 == s1
            @test e2 ⨼ e2 == s2
            @test e3 ⨼ e3 == s3

            @test e1 ⨼ e12 == s1*e2
            @test e1 ⨼ e23 == 0
            @test e1 ⨼ e31 == -s1*e3

            @test e123 ⨼ e1 == 0
            @test e123 ⨼ e2 == 0
            @test e123 ⨼ e3 == 0

            @test e123 ⨼ e12 == 0
            @test e123 ⨼ e23 == 0
            @test e123 ⨼ e31 == 0

            @test e123 ⨼ e123 == -s1*s2*s3
            
            @test 2 ⨼ e1 == MultiVector(cl,2) ⨼ e1
            @test 2 ⨼ 3 == MultiVector(cl,2) ⨼ MultiVector(cl,3)
        end

        @testset "right contraction product" begin
            @test e1 ⨽ e1 == s1
            @test e2 ⨽ e2 == s2
            @test e3 ⨽ e3 == s3

            @test e1 ⨽ e12 == 0
            @test e1 ⨽ e23 == 0
            @test e1 ⨽ e31 == 0

            @test e123 ⨽ e1 == s1*e23
            @test e123 ⨽ e2 == s2*e31
            @test e123 ⨽ e3 == s3*e12

            @test e123 ⨽ e12 == -s1*s2*e3
            @test e123 ⨽ e23 == -s2*s3*e1
            @test e123 ⨽ e31 == -s3*s1*e2

            @test e123 ⨽ e123 == -s1*s2*s3
            
            @test 2 ⨽ e1 == MultiVector(cl,2) ⨽ e1
            @test 2 ⨽ 3 == MultiVector(cl,2) ⨽ MultiVector(cl,3)
        end

        @testset "scalar product" begin
            @test e1 ⋆ e1 == s1
            @test e2 ⋆ e2 == s2
            @test e3 ⋆ e3 == s3

            @test e1 ⋆ e12 == 0
            @test e1 ⋆ e23 == 0
            @test e1 ⋆ e31 == 0

            @test e123 ⋆ e1 == 0
            @test e123 ⋆ e2 == 0
            @test e123 ⋆ e3 == 0

            @test e123 ⋆ e123 == -s1 * s2 * s3

            @test 2 ⋆ e1 == MultiVector(cl,2) ⋆ e1
            @test 2 ⋆ 3 == MultiVector(cl,2) ⋆ MultiVector(cl,3)
        end

        @testset "regressive product" begin
            @test e1 ∨ e1 == 0
            @test e2 ∨ e2 == 0
            @test e3 ∨ e3 == 0

            @test e1 ∨ e23 == 1
            @test e2 ∨ e31 == 1
            @test e3 ∨ e12 == 1

            @test e123 ∨ e1 == e1
            @test e123 ∨ e2 == e2
            @test e123 ∨ e3 == e3

            @test e123 ∨ e12 == e12
            @test e123 ∨ e23 == e23
            @test e123 ∨ e31 == e31

            @test e123 ∨ e123 == e123

            @test 2 ∨ e1 == MultiVector(cl,2) ∨ e1
            @test 2 ∨ 3 == MultiVector(cl,2) ∨ MultiVector(cl,3)

            @test 1 ∨ 2 == 0
            @test e1 ∨ 2 == 0
            @test e12 ∨ 2 == 0
            @test e123 ∨ 2 == 2
        end

        @testset "commutator product" begin
            @test 1 ×₋ 2 == 0
            @test 2 ×₋ e1 == 0 
            @test 2 ×₋ e2 == 0 
            @test 2 ×₋ e3 == 0 
            @test 2 ×₋ e12 == 0 
            @test 2 ×₋ e23 == 0
            @test 2 ×₋ e31 == 0 
            @test 2 ×₋ e123 == 0 

            @test e1 ×₋ e1 == 0
            @test e2 ×₋ e2 == 0
            @test e3 ×₋ e3 == 0

            @test e1 ×₋ e2 == e12
            @test e1 ×₋ e3 == -e31
            @test e2 ×₋ e3 == e23

            @test e12 ×₋ e12 == 0
            @test e23 ×₋ e23 == 0
            @test e31 ×₋ e31 == 0

            @test e23 ×₋ e12 == s2 * e31
            @test e23 ×₋ e31 == -s3 * e12
            @test e12 ×₋ e31 == s1 * e23

            @test e123 ×₋ e123 == 0
        end

        @testset "anti-commutator product" begin
            @test 1 ×₊ 2 == 2
            @test 2 ×₊ e1 == 2*e1 
            @test 2 ×₊ e2 == 2*e2 
            @test 2 ×₊ e3 == 2*e3
            @test 2 ×₊ e12 == 2*e12 
            @test 2 ×₊ e23 == 2*e23
            @test 2 ×₊ e31 == 2*e31 
            @test 2 ×₊ e123 == 2*e123 

            @test e1 ×₊ e1 == s1
            @test e2 ×₊ e2 == s2
            @test e3 ×₊ e3 == s3

            @test e1 ×₊ e2 == 0
            @test e1 ×₊ e3 == 0
            @test e2 ×₊ e3 == 0

            @test e12 ×₊ e12 == -s1 * s2
            @test e23 ×₊ e23 == -s2 * s3
            @test e31 ×₊ e31 == -s3 * s1

            @test e23 ×₊ e12 == 0
            @test e23 ×₊ e31 == 0
            @test e12 ×₊ e31 == 0

            @test e123 ×₊ e123 == -s1 * s2 * s3
        end

        @testset "sandwich product" for n = 1:100
            r = -100:100
            mva = rand(r) + rand(r) * e1 + 
                  rand(r) * e2 + rand(r) * e3 + 
                  rand(r) * e12 + rand(r) * e23 +
                  rand(r) * e31 + rand(r) * e123

            mvb = rand(r) + rand(r) * e1 + 
                  rand(r) * e2 + rand(r) * e3 + 
                  rand(r) * e12 + rand(r) * e23 +
                  rand(r) * e31 + rand(r) * e123

            @test mva ≀ mvb == mva * mvb * reverse(mva)
        end

        @testset "norm" begin
            r = -100:100
            mv  = rand(r) + rand(r) * e1 + 
                  rand(r) * e2 + rand(r) * e3 + 
                  rand(r) * e12 + rand(r) * e23 +
                  rand(r) * e31 + rand(r) * e123
            
            @test norm(mv) ≈ sqrt(Complex(scalar(mv*reverse(mv))))
        end

        @testset "misc functions" begin
            mv = 1 + e1 - e2 + e3 + e12 - e23 + e31 - e123
            @test polarize(mv)*pseudoscalar(algebra(mv)) == character(algebra(mv)) * mv
            @test Λᵏ(mv,0) == grade(mv,0)
            @test Λᵏ(mv,1) == grade(mv,1)
            @test Λᵏ(mv,2) == grade(mv,2)
            @test Λᵏ(mv,3) == grade(mv,3)

            @test maxgrade(mv) == (grade(mv,3),3)
            @test mingrade(mv) == (grade(mv,0),0)

            @test norm_sqr(e1) == s1
            @test norm_sqr(2*e2) == 4*s2
            @test norm_sqr(3*e3) == 9*s3
            @test norm_sqr(e12) == s1*s2
            @test norm_sqr(e23) == s2*s3
            @test norm_sqr(e31) == s3*s1
            @test norm_sqr(e123) == s1*s2*s3

            @test norm(2*e1)  == 2*sqrt(Complex(s1))
            @test norm(-2*e1) == 2*sqrt(Complex(s1))

            @test norm(e1+2*e31) ≈ sqrt(norm(e1)^2 + 4*norm(e31)^2)

            if !iszero(s1)
                @test inv(e1) * e1 == e1 * inv(e1) == 1 
            else
                @test_throws SingularException inv(e1)
                @test_throws SingularException inv(e12)
                @test_throws SingularException inv(e31)
                @test_throws SingularException inv(e123)
            end

            if !iszero(s2)
                @test inv(e2) * e2 == e2 * inv(e2) == 1
            else
                @test_throws SingularException inv(e2)
                @test_throws SingularException inv(e12)
                @test_throws SingularException inv(e23)
                @test_throws SingularException inv(e123)
            end

            if !iszero(s3)
                @test inv(e3) * e3 == e3 * inv(e3) == 1
            else
                @test_throws SingularException inv(e3)
                @test_throws SingularException inv(e31)
                @test_throws SingularException inv(e23)
                @test_throws SingularException inv(e123)
            end

            if !iszero(s1) && !iszero(s2)
                @test inv(e12) * e12 == e12 * inv(e12) == 1
            end

            if !iszero(s1) && !iszero(s3)
                @test inv(e31) * e31 == e31 * inv(e31) == 1
            end

            if !iszero(s2) && !iszero(s3)
                @test inv(e23) * e23 == e23 * inv(e23) == 1
            end

            if !iszero(s1) && !iszero(s2) && !iszero(s3)
                @test (e1+e2+e3) \ (e1+e2+e3) ≈ 1
                @test (e12 + e23 + e31) / (e12 + e23 + e31) ≈ 1
                @test inv(e123) * e123 == 1
            end

            for mv in (e1, e2, e3, e12, e23, e31, e123)
                @inferred exp(mv)
                if scalar(mv*mv) < 0
                    @test exp(mv) == cos(1) + sin(1) * mv
                elseif scalar(mv*mv) > 0
                    @test exp(mv) == cosh(1) + sinh(1) * mv
                else
                    @test exp(mv) == 1 + mv
                end
                @test convert(Float32,exp(mv) * exp(-mv)) ≈ 1
                @test exp(0*mv) == 1
            end

            @test exp(1 + e1 + e12 + e123) ≈ exp(1 + e123) * exp(e1 + e12)

            mv = 1 + e1 - e2 - e3 + e12 - e23 + e31 - e123
            
            M = [1 0 0; 0 1 0 ; 0 0 1]
            @test outermorphism(M, mv) == mv

            M = [0 0 0; 0 0 0 ; 0 0 0]
            @test outermorphism(M, mv) == 1

            M = [0 1 0; 1 0 0 ; 0 0 1]
            @test outermorphism(M, mv) == 1 + e2 - e1 - e3 - e12 + e31 - e23 + e123

            M = [0 0 1; 0 1 0 ; 1 0 0]
            @test outermorphism(M, mv) == 1 + e3 - e2 - e1 - e23 + e12 - e31 + e123

            M = [0 0 1; 0 1 0 ; 0 0 0]
            @test outermorphism(M, mv) == 1 - e2 - e1 + e12

            @test !(e1 ≈ e2)
            @test e1 ≈ e1
            @test !(e1 ≈ 1.00001*e1)
            @test e1 ≈ 1.00001*e1 atol = 0.001
            @test !(e2 ≈ e2 + 1e-6*e12)
            @test (e2 ≈ e2 + 1e-8*e12)
        end

    end
end
