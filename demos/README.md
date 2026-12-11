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
