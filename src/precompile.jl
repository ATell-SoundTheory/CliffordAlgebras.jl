# Precompilation workload for CliffordAlgebras.jl
#
# Code generation is shared across algebras, so exercising it here reduces first-call
# latency for every algebra, not only the ones used below. Keep the workload fast.

using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    @compile_workload begin
        for ca in (CliffordAlgebra(3), CliffordAlgebra(:PGA3D), CliffordAlgebra(:CGA3D))
            e1 = basevector(ca, 2)
            e2 = basevector(ca, 3)
            e3 = basevector(ca, 4)
            v = 1.0 * e1 + 2.0 * e2 + 3.0 * e3
            w = 2.0 * e1 - 1.0 * e3
            B = v ∧ w
            R = exp(-0.25 * B)
            s = 1.0 + B

            v + w, v - w, v * w, v ⋅ w, v ⨼ B, B ⨽ v, v ⋆ w, v ∨ B, v ×₊ w, B ×₋ v
            R ≀ v, reverse(R), ~R, dual(v), grin(v), conj(v), polarize(v)
            grade(s, 2), Λᵏ(s, 2), even(s), odd(v), scalar(s), extend(v), prune(s)
            norm(v), norm_sqr(v), inv(s), inv(v), v / w, s \ v, 2.0 * v, v * 2.0
            v == w, v ≈ w, isequal(v, w), hash(v)
            vector(v), matrix(v), coefficient(v, 2), maxgrade(s), mingrade(s)
            sprint(show, s)
        end
    end
end
