#!/usr/bin/env julia
# Smoke benchmark for CI. Catches gross regressions rather than small slowdowns:
# compile-time blowups, runtime performance cliffs and lost allocation-freedom.
# Limits are roughly 10x above typical local measurements to tolerate noisy CI runners.
# Exits with a non-zero status if any check fails.

using Pkg
pkgdir = normpath(joinpath(@__DIR__, ".."))
Pkg.activate(@__DIR__)
try
    Pkg.develop(PackageSpec(path = pkgdir))
catch
end
Pkg.instantiate()

using BenchmarkTools
using CliffordAlgebras

const failures = String[]

function check(name, value, limit, unit)
    ok = value <= limit
    println(rpad(ok ? "PASS" : "FAIL", 5), rpad(name, 36), round(value; sigdigits = 3), " ", unit, " (limit ", limit, " ", unit, ")")
    ok || push!(failures, name)
end

# Time of the first call, including code generation and compilation. Run these first,
# in a fresh process, so earlier calls do not hide compile cost.
firstcall(f, args...) = @elapsed Base.invokelatest(f, args...)
# Steady-state allocations of a call; explicit type parameters force specialization so
# that the measurement does not include boxing of the result.
allocations(f::F, a::A, b::B) where {F,A,B} = (f(a, b); @allocated f(a, b))

dense(ca) = sum(Float64(i) * basevector(ca, i) for i in 1:dimension(ca))

cl3 = CliffordAlgebra(3)
pga = CliffordAlgebra(:PGA3D)
cga = CliffordAlgebra(:CGA3D)
cl6 = CliffordAlgebra(6)

a3 = 1.2 + 2.3 * cl3.e1 - 0.7 * cl3.e2 + 3.1 * cl3.e1e2 + 0.9 * cl3.e3
b3 = -0.4 + 1.1 * cl3.e2 + 2.2 * cl3.e3 + 0.6 * cl3.e1e2
R3 = exp(0.3 * cl3.e1e2 + 0.2 * cl3.e2e3)
v3 = 1.0 * cl3.e1 + 2.0 * cl3.e2 + 3.0 * cl3.e3
M = exp(-0.3 * pga.e1e2) * exp(-0.5 * pga.e1 * pga.e0)
P = dual(pga.e0 + 0.3 * pga.e1 + 0.2 * pga.e2 - 0.4 * pga.e3)
dcga = dense(cga)
dcl6 = dense(cl6)
evenpga = sum(Float64(i) * basevector(pga, i) for i in 1:dimension(pga) if iseven(length(CliffordAlgebras.basetable(pga)[i]))) + 10.0

println("First calls (compile time)")
check("Cl(6) dense product", firstcall(*, dcl6, dcl6), 10, "s")
check("Cl(6) dense sandwich", firstcall(≀, dcl6, dcl6), 20, "s")
check("CGA3D dense product", firstcall(*, dcga, dcga), 10, "s")
check("PGA3D even inverse", firstcall(inv, evenpga), 10, "s")

println("Steady state (runtime)")
check("Cl(3) product", @belapsed($a3 * $b3) * 1e9, 200, "ns")
check("Cl(3) rotor sandwich", @belapsed($R3 ≀ $v3) * 1e9, 300, "ns")
check("PGA3D motor sandwich", @belapsed($M ≀ $P) * 1e9, 400, "ns")
check("CGA3D dense product", @belapsed($dcga * $dcga) * 1e9, 3000, "ns")
check("Cl(6) dense product", @belapsed($dcl6 * $dcl6) * 1e6, 50, "μs")

println("Steady state (allocations)")
check("Cl(3) product", allocations(*, a3, b3), 0, "bytes")
check("Cl(3) rotor sandwich", allocations(≀, R3, v3), 0, "bytes")
check("PGA3D motor sandwich", allocations(≀, M, P), 0, "bytes")
check("CGA3D dense product", allocations(*, dcga, dcga), 0, "bytes")

if isempty(failures)
    println("All smoke checks passed.")
else
    println("Failed smoke checks: ", join(failures, ", "))
    exit(1)
end
