# A ray-marched quaternion Julia set, rendered on the CPU or the GPU from the same kernel.
#
# The quaternions are CliffordAlgebra(:Quaternions) = Cl(0,2), with i² = j² = -1 and
# k = ij. A MultiVector is a small immutable struct whose products compile to straight-line
# arithmetic, so the same algebra code runs unchanged inside a GPU kernel (in Float32,
# since Apple GPUs have no Float64).
#
# The Julia set J_c of q ↦ q² + c is a 4D fractal. We render its 3D slice w = const by
# sphere tracing with the distance estimate
#
#     d(q) ≈ ½ |q| log|q| / |q′|,     q′ ↦ 2 q q′,
#
# shading it with normals from the distance field, a soft shadow and an orbit-trap colour.
# Pixels are antialiased with R2 low-discrepancy subpixel samples, rotated per pixel by
# interleaved gradient noise so that residual error is fine noise rather than moiré.
#
# Run from the repository root:
#   julia --project=demos -t auto demos/raymarch_quaternion_julia.jl          # CPU threads
#   julia --project=demos demos/raymarch_quaternion_julia.jl --gpu            # Metal GPU
#   julia --project=demos demos/raymarch_quaternion_julia.jl --gpu --animate  # + 4D slice sweep video
#   julia --project=demos demos/raymarch_quaternion_julia.jl --gpu --spp 64   # samples per pixel (default 16)

using CliffordAlgebras
using KernelAbstractions
using CairoMakie

const USE_GPU = "--gpu" in ARGS
if USE_GPU
    using Metal
end

const OUT = joinpath(@__DIR__, "output")
mkpath(OUT)

const ℍ = CliffordAlgebra(:Quaternions)
# Full quaternions w + x i + y j + z k. The unchecked type constructor keeps kernel code free
# of validation branches; products of full quaternions stay in this type.
const Quat{T} = MultiVector{typeof(ℍ),T,(1, 2, 3, 4),4}
@inline quat(a::T, b::T, c::T, d::T) where {T} = Quat{T}((a, b, c, d))
@inline norm2(q) = sum(abs2, coefficients(q))

struct Scene{T}
    eye::NTuple{3,T}
    forward::NTuple{3,T}
    right::NTuple{3,T}
    up::NTuple{3,T}
    focal::T
    c::Quat{T}             # Julia set parameter
    slice::T               # fourth quaternion coordinate of the rendered 3D slice
    light::NTuple{3,T}
    maxiter::Int32
    maxsteps::Int32
end

@inline add(a, b) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
@inline scale(a, s) = (a[1] * s, a[2] * s, a[3] * s)
@inline dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline normalize3(a) = scale(a, inv(sqrt(dot3(a, a))))

# Distance estimate and orbit trap (minimum |q|²) for the point p of the slice.
@inline function julia_de(p::NTuple{3,T}, s::Scene{T}) where {T}
    q = quat(p[1], p[2], p[3], s.slice)
    m2 = norm2(q)
    dq2 = one(T)
    trap = m2
    n = Int32(0)
    while n < s.maxiter && m2 < T(256)
        dq2 *= T(4) * m2
        q = q * q + s.c
        m2 = norm2(q)
        trap = min(trap, m2)
        n += Int32(1)
    end
    # Orbits that never escape belong to the filled Julia set: distance zero. Without this,
    # rays would tunnel through the interior of connected Julia sets.
    m2 < T(256) && return zero(T), trap
    T(0.25) * log(m2) * sqrt(m2 / dq2), trap
end

@inline function normal(p::NTuple{3,T}, s::Scene{T}) where {T}
    h = T(5e-4)
    dx = julia_de(add(p, (h, zero(T), zero(T))), s)[1] - julia_de(add(p, (-h, zero(T), zero(T))), s)[1]
    dy = julia_de(add(p, (zero(T), h, zero(T))), s)[1] - julia_de(add(p, (zero(T), -h, zero(T))), s)[1]
    dz = julia_de(add(p, (zero(T), zero(T), h)), s)[1] - julia_de(add(p, (zero(T), zero(T), -h)), s)[1]
    normalize3((dx, dy, dz))
end

@inline function soft_shadow(p::NTuple{3,T}, s::Scene{T}) where {T}
    shade = one(T)
    t = T(0.01)
    for _ in 1:48
        d = julia_de(add(p, scale(s.light, t)), s)[1]
        shade = min(shade, T(10) * d / t)
        t += clamp(d, T(0.005), T(0.2))
        (shade < T(0.01) || t > T(4)) && break
    end
    clamp(shade, zero(T), one(T))
end

# Cosine palette (after Inigo Quilez).
@inline palette(t::T) where {T} = (T(0.5) + T(0.5) * cos(T(6.2832) * (t + T(0.00))),
                                   T(0.5) + T(0.5) * cos(T(6.2832) * (t + T(0.15))),
                                   T(0.5) + T(0.5) * cos(T(6.2832) * (t + T(0.30))))

@inline fract(x) = x - floor(x)

# Interleaved gradient noise (Jimenez 2014): a per-pixel value in [0, 1) with a blue-noise-like
# spectrum, cheap enough to compute in the kernel instead of reading a noise texture.
@inline ign(i, j, ::Type{T}) where {T} = fract(T(52.9829189) * fract(T(0.06711056) * T(i) + T(0.00583715) * T(j)))

# k-th point of the R2 low-discrepancy sequence (Roberts 2018) in the unit square.
@inline r2(k, ::Type{T}) where {T} = (fract(T(0.5) + T(0.7548776662466927) * T(k)),
                                      fract(T(0.5) + T(0.5698402909980532) * T(k)))

# Marches and shades one eye ray at screen position (u, v); returns linear RGB.
# `dither` ∈ [0, 1) offsets the march start so the step-count occlusion does not band.
@inline function shade(u::T, v::T, dither::T, s::Scene{T}) where {T}
    rd = normalize3(add(add(scale(s.forward, s.focal), scale(s.right, u)), scale(s.up, v)))

    # background gradient
    bg = T(0.06) + T(0.10) * (v + one(T)) / T(2)
    col = (bg * T(0.6), bg * T(0.7), bg)

    t = T(1.0) + T(0.02) * dither
    hit = false
    steps = Int32(0)
    while steps < s.maxsteps && t < T(6)
        d = julia_de(add(s.eye, scale(rd, t)), s)[1]
        if d < T(4e-4) * t
            hit = true
            break
        end
        t += d
        steps += Int32(1)
    end

    if hit
        p = add(s.eye, scale(rd, t))
        n = normal(p, s)
        trap = julia_de(p, s)[2]
        base = palette(T(0.6) * sqrt(trap) + T(0.55))
        diffuse = max(dot3(n, s.light), zero(T)) * soft_shadow(add(p, scale(n, T(2e-3))), s)
        halfway = normalize3(add(s.light, scale(rd, -one(T))))
        specular = max(dot3(n, halfway), zero(T))^T(40)
        occlusion = one(T) - T(steps) / T(s.maxsteps)
        ambient = T(0.18) + T(0.12) * n[3]  # sky light from +z, the world up axis
        lit = (ambient * occlusion + T(1.1) * diffuse)
        col = (base[1] * lit + T(0.6) * specular * diffuse,
               base[2] * lit + T(0.6) * specular * diffuse,
               base[3] * lit + T(0.6) * specular * diffuse)
        fog = exp(-T(0.08) * t * t)
        col = (col[1] * fog + bg * T(0.6) * (1 - fog), col[2] * fog + bg * T(0.7) * (1 - fog), col[3] * fog + bg * (1 - fog))
    end
    clamp.(col, zero(T), one(T))
end

# Each pixel averages `spp` rays at R2 subpixel offsets. Shifting the whole R2 pattern by the
# pixel's noise value (Cranley–Patterson rotation) decorrelates neighbouring pixels, so the
# remaining error is fine blue-ish noise instead of regular aliasing patterns.
@kernel function render_kernel!(img, s::Scene{T}, spp::Int32) where {T}
    i, j = @index(Global, NTuple)
    W, H = size(img, 2), size(img, 3)
    rot = ign(i, j, T)
    col = (zero(T), zero(T), zero(T))
    for k in Int32(0):spp-Int32(1)
        o = spp == Int32(1) ? (T(0.5), T(0.5)) : r2(k, T)
        ox, oy = fract(o[1] + rot), fract(o[2] + rot * T(0.618034))
        u = (T(2) * (T(i) - one(T) + ox) - T(W)) / T(H)
        v = (T(H) - T(2) * (T(j) - one(T) + oy)) / T(H)
        col = add(col, shade(u, v, fract(rot + T(0.618034) * T(k)), s))
    end
    col = scale(col, inv(T(spp)))
    gamma = T(1 / 2.2)
    img[1, i, j] = clamp(col[1], zero(T), one(T))^gamma
    img[2, i, j] = clamp(col[2], zero(T), one(T))^gamma
    img[3, i, j] = clamp(col[3], zero(T), one(T))^gamma
end

function camera(eye, target, T)
    cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
    f = normalize3(Float64.(target) .- Float64.(eye))
    r = normalize3(cross(f, (0.0, 0.0, 1.0)))
    u = cross(r, f)
    T.(eye), T.(f), T.(r), T.(u)
end

function render(; width = 1600, height = 1000, c = (-0.137, -0.63, -0.475, -0.046), slice = 0.0,
                  eye = (2.0, -1.9, 0.9), maxiter = 32, spp = 16, backend = CPU(), T = Float32, timed = true)
    e, f, r, u = camera(eye, (0.0, 0.0, 0.0), T)
    light = T.(normalize3((0.6, -0.4, 0.8)))
    scene = Scene{T}(e, f, r, u, T(1.8), quat(T.(c)...), T(slice), light, Int32(maxiter), Int32(260))
    img = KernelAbstractions.allocate(backend, T, 3, width, height)
    kernel! = render_kernel!(backend, (16, 16))
    kernel!(img, scene, Int32(spp); ndrange = (width, height))
    KernelAbstractions.synchronize(backend)
    timed || return Array(img), NaN
    t = @elapsed begin
        kernel!(img, scene, Int32(spp); ndrange = (width, height))
        KernelAbstractions.synchronize(backend)
    end
    Array(img), t
end

to_rgb(img) = [RGBf(img[1, i, j], img[2, i, j], img[3, i, j]) for i in axes(img, 2), j in axes(img, 3)]

function save_image(file, img)
    rgb = to_rgb(img)
    fig = Figure(size = size(rgb), figure_padding = 0)
    ax = Axis(fig[1, 1]; aspect = DataAspect())
    hidedecorations!(ax); hidespines!(ax)
    image!(ax, rgb[:, end:-1:1]; interpolate = false)  # kernel rows run top to bottom
    save(file, fig)
end

# Sweeps the rendered 3D slice through the fourth quaternion dimension.
function animate(backend; frames = 240, width = 960, height = 600, spp = 4)
    ws = 0.45 .* sin.(range(0, 2π; length = frames + 1)[1:end-1])
    frame(w) = to_rgb(first(render(; width, height, slice = w, spp, backend, timed = false)))[:, end:-1:1]
    current = Observable(frame(ws[1]))
    fig = Figure(size = (width, height), figure_padding = 0)
    ax = Axis(fig[1, 1]; aspect = DataAspect())
    hidedecorations!(ax); hidespines!(ax)
    image!(ax, current; interpolate = false)
    file = joinpath(OUT, "quaternion_julia_slices.mp4")
    t = @elapsed record(fig, file, ws; framerate = 30) do w
        current[] = frame(w)
    end
    println("saved ", file, " (", frames, " frames in ", round(t; digits = 1), " s including encoding)")
end

function main()
    backend = USE_GPU ? MetalBackend() : CPU()
    name = USE_GPU ? "GPU (Metal)" : "CPU ($(Threads.nthreads()) threads)"
    i = findfirst(==("--spp"), ARGS)
    spp = i === nothing ? 16 : parse(Int, ARGS[i+1])
    img, t = render(; backend, spp)
    println("rendered 1600×1000 at ", spp, " samples/pixel on ", name, " in ", round(t; digits = 3), " s (after compilation)")
    file = joinpath(OUT, "quaternion_julia.png")
    save_image(file, img)
    println("saved ", file)
    "--animate" in ARGS && animate(backend)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
