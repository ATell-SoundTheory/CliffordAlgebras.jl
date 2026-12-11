# CliffordAlgebras.jl demos

Graphical demonstrations of CliffordAlgebras.jl. They use their own environment (with
CairoMakie for plotting), so the package itself has no plotting dependencies.

## Setup

From the repository root:

```bash
julia --project=demos -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
```

Run a demo with multiple threads; images and videos are written to `demos/output/`:

```bash
julia --project=demos -t auto demos/signature_mandelbrot.jl
```

## Demos

| Script | What it shows |
|---|---|
| `signature_mandelbrot.jl` | The Mandelbrot iteration `z ↦ z² + c` in complex, hyperbolic and dual numbers, computed by the same function. A second part rotates a slice plane inside Cl(2), where `u(θ) = cos θ e1e2 + sin θ e1` has `u² = -cos 2θ`, and morphs the set continuously between the three signatures (still strip and MP4 animation). |
| `newton_fractals.jl` | Newton's method for `z³ = 1` on the same rotating slice of Cl(2). The inverse uses the Clifford conjugate, `inv(w) = conj(w) / (w * conj(w))`, which fails exactly on the null cone: three basins for complex numbers, singular lines for dual numbers and a fractal plaid of null-cone preimages for hyperbolic numbers. |
| `apollonian_cga.jl` | An Apollonian gasket generated purely with conformal geometric algebra in Cl(3,1): circles are vectors, the circle through three points is the dual of their outer product, and circle inversion is the sandwich product `D ≀ S`. |
| `schottky_cga.jl` | The limit set of a Schottky group ("Indra's Pearls"): each Möbius generator is a versor `V = L * C` (a reflection after an inversion), applied by sandwiching and inverted by reversion. |
| `motor_tree.jl` | A 3D fractal tree in PGA3D: every branch frame is the parent motor times a translator and two rotors, like a kinematic chain, and branches are sandwiches `M ≀ P` of a segment. |
| `raymarch_quaternion_julia.jl` | A ray-marched 3D slice of a 4D quaternion Julia set (`CliffordAlgebra(:Quaternions)`), shaded with distance-field normals, soft shadows and an orbit trap. The KernelAbstractions kernel uses multivector arithmetic directly and runs on CPU threads or, with `--gpu`, on an Apple GPU via Metal (7.3 s vs 0.11 s per 1600×1000 frame at 16 samples per pixel on an M1 Max). Antialiasing uses R2 low-discrepancy subpixel samples, rotated per pixel by interleaved gradient noise; set the sample count with `--spp N`. `--animate` renders the slice sweeping through the fourth dimension. |

`cga2d.jl` contains the small set of conformal helpers (points, circles, lines) shared by the
CGA demos.

Stills of all demos are shown on the Gallery page of the documentation. To refresh them,
re-run the demos and convert the images in `demos/output/` to the JPEGs in
`docs/src/assets/gallery/` (e.g. with `sips -s format jpeg --resampleWidth 1500` on macOS).

### GPU rendering

`raymarch_quaternion_julia.jl --gpu` uses Metal.jl (Apple silicon). The kernel is written
with KernelAbstractions.jl, so other GPUs only need a different backend: add CUDA.jl (or
AMDGPU.jl) to the demos environment and replace `MetalBackend()` with `CUDABackend()` (or
`ROCBackend()`). GPU code uses `Float32` multivectors, because many GPUs lack `Float64`.

