# The limit set of a Schottky group ("Indra's Pearls"), built from CGA versors.
#
# Four disjoint circles C_a, C_A, C_b, C_B are paired by Möbius transformations: a maps the
# outside of C_a onto the inside of C_A, and b does the same for C_b and C_B. In conformal
# geometric algebra each generator is a versor, the geometric product of two vectors:
#
#     a = reflection in the mirror line L_a ∘ inversion in C_a   ⟹   V_a = L_a * C_a
#
# so applying a to a circle S is the sandwich V_a ≀ S, and the inverse generator A uses the
# reverse ~V_a. Applying all reduced words in a, A, b, B to the four circles gives nested
# disks that shrink onto the limit set of the group, a fractal dust because the circles
# almost touch.
#
# Run from the repository root:
#   julia --project=demos demos/schottky_cga.jl

using CairoMakie
include(joinpath(@__DIR__, "cga2d.jl"))

const OUT = joinpath(@__DIR__, "output")
mkpath(OUT)

c, r = 1.0, 0.70                                  # r slightly below c/√2: almost kissing circles
circles0 = Dict(:a => circle(-c, 0, r), :A => circle(c, 0, r), :b => circle(0, -c, r), :B => circle(0, c, r))

V_a = unitize(line(1, 0, 0) * circles0[:a])       # invert in C_a, then reflect in x = 0
V_b = unitize(line(0, 1, 0) * circles0[:b])       # invert in C_b, then reflect in y = 0
# generator => (versor, circle whose outside it maps inside, circle it maps into)
const gens = Dict(:a => (V_a, :a, :A), :A => (reverse(V_a), :A, :a),
                  :b => (V_b, :b, :B), :B => (reverse(V_b), :B, :b))

for g in (:a, :b)
    V, from, to = gens[g]
    (cx, cy), ρ = center_radius(V ≀ circles0[from])
    println("generator $g maps C_$from to the circle at ($(round(cx; digits = 12)), $(round(cy; digits = 12))) with radius $(round(ρ; digits = 12))")
end

# Depth-first enumeration of reduced words: a generator may only be applied to a circle that
# lies outside the circle it expands, which excludes the inverse of the last letter.
function limit_set!(out, S, inside, depth; minradius, maxdepth)
    c, ρ = center_radius(S)
    push!(out, (c, ρ, depth))
    depth == maxdepth && return out
    for (V, from, to) in values(gens)
        from === inside && continue
        S2 = normalize_circle(V ≀ S)
        center_radius(S2)[2] < minradius && continue
        limit_set!(out, S2, to, depth + 1; minradius, maxdepth)
    end
    out
end

disks = Tuple{Tuple{Float64,Float64},Float64,Int}[]
t = @elapsed for (label, S) in circles0
    limit_set!(disks, S, label, 0; minradius = 1.5e-3, maxdepth = 40)
end
println(length(disks), " disks generated in ", round(t; digits = 2), " s")

sort!(disks; by = d -> -d[2])                     # draw smaller disks on top
fig = Figure(size = (1100, 1100), backgroundcolor = :black)
ax = Axis(fig[1, 1]; aspect = DataAspect(), backgroundcolor = :black)
hidedecorations!(ax); hidespines!(ax)
inner = filter(d -> d[3] > 0, disks)
poly!(ax, [Circle(Point2f(c...), Float32(ρ)) for (c, ρ, _) in inner];
    color = [log(1 / ρ) for (_, ρ, _) in inner], colormap = :magma, strokecolor = (:white, 0.25), strokewidth = 0.3)
for (c, ρ, d) in disks
    d == 0 && lines!(ax, [Point2f(c[1] + ρ * cos(t), c[2] + ρ * sin(t)) for t in range(0, 2π; length = 400)]; color = (:white, 0.7), linewidth = 1.2)
end
limits!(ax, -1.75, 1.75, -1.75, 1.75)
save(joinpath(OUT, "schottky_limit_set.png"), fig)
println("saved ", joinpath(OUT, "schottky_limit_set.png"))
