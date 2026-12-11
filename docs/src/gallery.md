# Gallery

Images produced with CliffordAlgebras.jl by the scripts in the
[`demos/`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/tree/master/demos) folder of the
repository. Each demo uses only the package's algebraic operations. Plotting is done with
CairoMakie in a separate environment; see the demos README for how to run them.

## One iteration, three signatures

![The Mandelbrot iteration in complex, hyperbolic and dual numbers](assets/gallery/signature_mandelbrot.jpg)

The same function iterates `z ↦ z² + c` in the complex numbers (`i² = -1`), the hyperbolic
numbers (`j² = +1`) and the dual numbers (`ε² = 0`). Only the algebra changes. The dual
panel is the real period-doubling cascade, stretched into vertical bands.
([`signature_mandelbrot.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/signature_mandelbrot.jl))

## Morphing between signatures inside Cl(2)

![The Mandelbrot set on rotating slices of Cl(2)](assets/gallery/signature_morph_strip.jpg)

In `Cl(2)` the element `u(θ) = cos θ e1e2 + sin θ e1` squares to `-cos 2θ`. On the plane
spanned by `1` and `u(θ)`, the Mandelbrot set therefore deforms continuously from the
complex case through the dual case to the hyperbolic case. The demo also renders this as an
animation.

## Newton fractals and the null cone

![Newton's method for z³ = 1 on rotating slices of Cl(2)](assets/gallery/newton_signatures.jpg)

Newton's method for `z³ = 1` on the same slices. The inverse is
`inv(w) = conj(w) / (w * conj(w))`, using the Clifford conjugate, and it fails exactly on the
null cone. The complex numbers show three basins of attraction. The hyperbolic numbers have
a single root, and the preimages of the null cone form a fractal plaid.
([`newton_fractals.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/newton_fractals.jl))

## An Apollonian gasket from conformal inversions

![An Apollonian gasket generated in conformal geometric algebra](assets/gallery/apollonian_gasket.jpg)

In the conformal algebra `Cl(3,1)`, circles are vectors. The circle through three points is
the dual of the outer product of their conformal points, and inversion in a circle is the
sandwich product `D ≀ S`. Inverting four mutually tangent circles in their four dual
circles generates the whole gasket.
([`apollonian_cga.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/apollonian_cga.jl))

## Indra's pearls: a Schottky group of versors

![The limit set of a Schottky group](assets/gallery/schottky_limit_set.jpg)

Each Möbius generator is a versor `V = L * C`: the geometric product of a mirror line and a
circle, i.e. an inversion followed by a reflection. Its inverse is the reverse `~V`.
Applying reduced words in the generators to four nearly kissing circles produces nested
disks that shrink onto the limit set of the group.
([`schottky_cga.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/schottky_cga.jl))

## A tree of motors

![A 3D fractal tree built from composed PGA motors](assets/gallery/motor_tree.jpg)

In projective geometric algebra, rigid motions are motors. Every branch frame is the
parent frame times a translator and two rotors,
`M_child = M_parent * T_z(len) * R_z(φ) * R_x(tilt)`, as in a kinematic chain. Branches are
the images `M ≀ P` of a segment.
([`motor_tree.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/motor_tree.jl))

## A ray-marched quaternion Julia set on the GPU

![A ray-marched 3D slice of a quaternion Julia set](assets/gallery/quaternion_julia.jpg)

A 3D slice of the 4D Julia set of `q ↦ q² + c` in the quaternions
`CliffordAlgebra(:Quaternions)`, rendered by sphere tracing with the distance estimate
`½ |q| log|q| / |q′|`. Multivectors are small immutable structs whose products compile to
straight-line arithmetic. The same KernelAbstractions kernel therefore runs on CPU threads or,
unchanged, on the GPU in `Float32`. Each pixel averages 16 rays at low-discrepancy subpixel
offsets, rotated per pixel by blue-noise-like noise to break up aliasing. A 1600×1000 frame takes
7.3 s on 8 CPU threads and 0.11 s on an Apple M1 Max GPU (Metal). The demo can also animate the slice moving through the fourth
dimension.
([`raymarch_quaternion_julia.jl`](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl/blob/master/demos/raymarch_quaternion_julia.jl))

