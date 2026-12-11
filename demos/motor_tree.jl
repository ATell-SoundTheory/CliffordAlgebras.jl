# A 3D fractal tree built by composing motors in projective geometric algebra (PGA3D).
#
# In PGA a rigid motion is a motor: translators T = exp(-(d/2) e0eᵢ) and rotors
# R = exp(-(θ/2) eᵢeⱼ) compose by the geometric product and act on points by the sandwich
# product M ≀ P. Each branch of the tree has a frame motor, and every child frame is
#
#     M_child = M_parent * T_z(length) * R_z(φ) * R_x(tilt)
#
# exactly like the links of a kinematic chain. The branch is the segment from M ≀ origin to
# M ≀ (0, 0, length). The azimuth φ advances by the golden angle at every level so that the
# crown fills out in 3D.
#
# Run from the repository root:
#   julia --project=demos demos/motor_tree.jl

using CliffordAlgebras
using CairoMakie

const OUT = joinpath(@__DIR__, "output")
mkpath(OUT)

const pga = CliffordAlgebra(:PGA3D)
const e1, e2, e3, e0 = pga.e1, pga.e2, pga.e3, pga.e0

point(x, y, z) = dual(e0 + x * e1 + y * e2 + z * e3)
function coords(P)
    v = dual(P)
    w = coefficient(v, :e0)
    Point3f(coefficient(v, :e1) / w, coefficient(v, :e2) / w, coefficient(v, :e3) / w)
end

translator_z(d) = exp(-(d / 2) * e0 * e3)
rotor_z(φ) = exp(-(φ / 2) * e1 * e2)
rotor_x(α) = exp(-(α / 2) * e2 * e3)

const origin = point(0.0, 0.0, 0.0)
const golden_angle = π * (3 - sqrt(5))

function grow!(segments, depths, tips, M, len, depth; maxdepth, branches = 3, ratio = 0.66, tilt = deg2rad(34))
    base = coords(M ≀ origin)
    tip = coords(M ≀ point(0.0, 0.0, len))
    push!(segments, base => tip)
    push!(depths, depth)
    if depth == maxdepth
        push!(tips, tip)
        return
    end
    up = M * translator_z(len)                    # frame at the end of this branch
    for k in 1:branches
        φ = 2π * k / branches + depth * golden_angle
        child = up * rotor_z(φ) * rotor_x(tilt)
        grow!(segments, depths, tips, child, ratio * len, depth + 1; maxdepth, branches, ratio, tilt)
    end
end

segments = Pair{Point3f,Point3f}[]
depths = Int[]
tips = Point3f[]
maxdepth = 8
t = @elapsed grow!(segments, depths, tips, one(translator_z(1.0) * rotor_z(0.1)), 1.0, 0; maxdepth)
println(length(segments), " branches from motor compositions in ", round(t; digits = 2), " s")

fig = Figure(size = (1600, 820), backgroundcolor = :black)
for (k, azimuth) in enumerate((0.35π, 0.85π))
    ax = Axis3(fig[1, k]; aspect = :data, azimuth, elevation = 0.12π, backgroundcolor = :black)
    hidedecorations!(ax); hidespines!(ax)
    linesegments!(ax, segments; color = depths, colormap = cgrad([:saddlebrown, :olivedrab, :yellowgreen]),
        linewidth = [7.0 * 0.7^d for d in depths for _ in 1:2])
    scatter!(ax, tips; color = (:hotpink, 0.45), markersize = 4, strokewidth = 0)
end
save(joinpath(OUT, "motor_tree.png"), fig)
println("saved ", joinpath(OUT, "motor_tree.png"))
