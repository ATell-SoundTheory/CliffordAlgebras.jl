# The "signature trio": the Mandelbrot iteration z ↦ z² + c in three two-dimensional
# algebras that differ only in the square of their generator:
#
#   complex numbers     i² = -1   (classic Mandelbrot set)
#   hyperbolic numbers  j² = +1   (a square: the "hyperbrot")
#   dual numbers        ε² =  0   (a degenerate strip)
#
# The same Julia function computes all three; only the algebra changes. A second part
# rotates a slice plane inside Cl(2): with u(θ) = cos(θ) e1e2 + sin(θ) e1 we get
# u² = -cos(2θ), so the plane spanned by 1 and u(θ) passes continuously from the complex
# numbers (θ = 0) through the dual numbers (θ = 45°) to the hyperbolic numbers (θ = 90°).
#
# Run from the repository root:
#   julia --project=demos -t auto demos/signature_mandelbrot.jl

using CliffordAlgebras
using CairoMakie

const OUT = joinpath(@__DIR__, "output")
mkpath(OUT)

# Smooth escape time of z ↦ z² + c with c = x + y u. Escape is measured by the Euclidean
# norm of the coefficients, because the algebra norm is not positive definite for u² ≥ 0.
function escape_time(u, x, y; maxiter = 200, R = 1e3)
    c = x + y * u
    # Start from the first iterate: its sparse structure is closed under z ↦ z² + c,
    # which keeps the loop type-stable (in Cl(2), z * z structurally reaches e2).
    z = c * c + c
    for n in 2:maxiter
        z = z * z + c
        r2 = sum(abs2, coefficients(z))
        if r2 > R^2
            return n + 1 - log2(log(sqrt(r2)))   # continuous iteration count
        end
    end
    return NaN                                   # bounded: part of the set
end

function render(u; xs = range(-2.2, 1.0; length = 900), ys = range(-1.6, 1.6; length = 900), maxiter = 200)
    img = Matrix{Float64}(undef, length(xs), length(ys))
    Threads.@threads for i in eachindex(xs)
        for j in eachindex(ys)
            img[i, j] = escape_time(u, xs[i], ys[j]; maxiter)
        end
    end
    xs, ys, img
end

# --- Part 1: the signature trio --------------------------------------------------------

algebras = [
    ("Complex numbers   i² = −1", CliffordAlgebra(:Complex).i),
    ("Hyperbolic numbers   j² = +1", CliffordAlgebra(:Hyperbolic).j),
    ("Dual numbers   ε² = 0", CliffordAlgebra(:Dual).ε),
]

fig = Figure(size = (1800, 680), backgroundcolor = :black)
for (k, (title, u)) in enumerate(algebras)
    t = @elapsed xs, ys, img = render(u)
    println(rpad(title, 32), round(t; digits = 2), " s")
    ax = Axis(fig[1, k]; title, titlecolor = :white, titlesize = 22, aspect = DataAspect(), backgroundcolor = :black)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, xs, ys, log1p.(max.(img, 0)); colormap = :inferno, nan_color = :black)
end
save(joinpath(OUT, "signature_mandelbrot.png"), fig)
println("saved ", joinpath(OUT, "signature_mandelbrot.png"))

# --- Part 2: morphing through the signatures inside Cl(2) -------------------------------

cl2 = CliffordAlgebra(2)
θs = vcat(range(0, π / 2; length = 60), range(π / 2, 0; length = 60))
xs = range(-2.2, 1.0; length = 600)
ys = range(-1.6, 1.6; length = 600)

strip = Figure(size = (2000, 470), backgroundcolor = :black)
for (k, deg) in enumerate((0, 22.5, 45, 67.5, 90))
    t = deg2rad(deg)
    u = cos(t) * cl2.e1e2 + sin(t) * cl2.e1
    _, _, im = render(u; xs, ys, maxiter = 150)
    ax = Axis(strip[1, k]; aspect = DataAspect(), backgroundcolor = :black, titlecolor = :white, titlesize = 20,
        title = "θ = $(deg)°,  u² = $(round(-cos(2t); digits = 2) + 0.0)")
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, xs, ys, log1p.(max.(im, 0)); colormap = :inferno, nan_color = :black, colorrange = (0, log1p(150)))
end
save(joinpath(OUT, "signature_morph_strip.png"), strip)
println("saved ", joinpath(OUT, "signature_morph_strip.png"))

θ = Observable(0.0)
img = Observable(zeros(length(xs), length(ys)))
fig2 = Figure(size = (720, 760), backgroundcolor = :black)
ax2 = Axis(fig2[1, 1]; aspect = DataAspect(), backgroundcolor = :black, titlecolor = :white, titlesize = 20,
    title = lift(t -> "u = cos θ e₁e₂ + sin θ e₁,   u² = $(round(-cos(2t); digits = 2) + 0.0)", θ))
hidedecorations!(ax2); hidespines!(ax2)
heatmap!(ax2, xs, ys, img; colormap = :inferno, nan_color = :black, colorrange = (0, log1p(150)))

t = @elapsed record(fig2, joinpath(OUT, "signature_morph.mp4"), θs; framerate = 20) do t
    u = cos(t) * cl2.e1e2 + sin(t) * cl2.e1
    θ[] = t
    img[] = log1p.(max.(render(u; xs, ys, maxiter = 150)[3], 0))
end
println("saved ", joinpath(OUT, "signature_morph.mp4"), " (", round(t; digits = 1), " s)")
