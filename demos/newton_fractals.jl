# Newton fractals for z³ = 1 across signatures.
#
# Newton's method z ← z - (z³ - 1)/(3z²) = (2z³ + 1)/(3z²) is run on the slice
# z = x + y u(θ) of Cl(2), with u(θ) = cos(θ) e1e2 + sin(θ) e1 and u² = -cos(2θ). As in
# signature_mandelbrot.jl, θ = 0 gives the complex numbers, θ = 45° the dual numbers and
# θ = 90° the hyperbolic numbers.
#
# The inverse uses the Clifford conjugate: in Cl(2), w * conj(w) is a scalar (the
# determinant of w as a 2×2 matrix), so inv(w) = conj(w) / (w * conj(w)). It fails exactly
# on the null cone w * conj(w) = 0, which is where the iteration breaks down:
#
#   complex     three roots, the classic three basins
#   dual        one root, z = 1; the iteration is singular on the line x = 0
#   hyperbolic  one root, z = 1; preimages of the null cone form a fractal "plaid"
#
# Colour: hue shows the root that was reached, brightness bands the number of iterations;
# points that hit the null cone or do not converge are black.
#
# Run from the repository root:
#   julia --project=demos -t auto demos/newton_fractals.jl

using CliffordAlgebras
using CairoMakie
using Colors

const OUT = joinpath(@__DIR__, "output")
mkpath(OUT)

const cl2 = CliffordAlgebra(2)

# Inverse through the Clifford conjugate; returns nothing on (or very near) the null cone.
function cinv(w)
    n = scalar(w * conj(w))
    abs(n) < 1e-14 * max(1.0, sum(abs2, coefficients(w))) ? nothing : conj(w) * inv(n)
end

newton_step(z) = (w = cinv(3 * z * z); w === nothing ? nothing : (2 * z * z * z + 1) * w)

# Returns (iterations, x, y) of the root reached, or nothing.
function newton(u, θ, x, y; maxiter = 80, tol = 1e-10)
    z = extend(x + y * u)                       # dense representation keeps the loop type-stable
    for n in 1:maxiter
        z2 = newton_step(z)
        z2 === nothing && return nothing
        if sum(abs2, coefficients(z2 - z)) < tol^2
            # coordinates of the root in the slice basis (1, u)
            return n, scalar(z2), coefficient(z2, :e1e2) * cos(θ) + coefficient(z2, :e1) * sin(θ)
        end
        z = z2
    end
    nothing
end

function render(θ; xs = range(-1.6, 1.6; length = 700), ys = range(-1.6, 1.6; length = 700), maxiter = 80)
    u = cos(θ) * cl2.e1e2 + sin(θ) * cl2.e1
    img = fill(RGB(0.0, 0.0, 0.0), length(xs), length(ys))   # Makie convention: img[x, y]
    Threads.@threads for i in eachindex(xs)
        for j in eachindex(ys)
            r = newton(u, θ, xs[i], ys[j]; maxiter)
            r === nothing && continue
            n, rx, ry = r
            hue = abs(ry) < 1e-6 ? 30.0 : ry > 0 ? 200.0 : 300.0
            # bands of equal iteration count reveal the structure around the singular set
            img[i, j] = HSV(hue, 0.7, 0.35 + 0.65 * (0.5 + 0.5 * cos(0.9 * n)) * exp(-n / 40))
        end
    end
    img
end

fig = Figure(size = (2000, 470), backgroundcolor = :black)
for (k, deg) in enumerate((0, 35, 45, 55, 90))
    t = @elapsed img = render(deg2rad(deg))
    println("θ = $(deg)°: ", round(t; digits = 2), " s")
    ax = Axis(fig[1, k]; aspect = DataAspect(), backgroundcolor = :black, titlecolor = :white, titlesize = 20,
        title = "θ = $(deg)°,  u² = $(round(-cos(2deg2rad(deg)); digits = 2) + 0.0)")
    hidedecorations!(ax); hidespines!(ax)
    image!(ax, img)
end
save(joinpath(OUT, "newton_signatures.png"), fig)
println("saved ", joinpath(OUT, "newton_signatures.png"))
