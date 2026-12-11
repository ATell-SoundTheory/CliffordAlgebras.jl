# Developer Guide

Welcome! This page is a quick pointer for contributors.

- See `CONTRIBUTING.md` at the repo root for setup, coding style, and PR tips.
- See `CHANGELOG.md` for a summary of notable changes.

## Running the tests

- Unit tests live in `test/runtests.jl`.
- Doctests are enabled and run as part of the docs build.
- Aqua.jl quality checks run from `test/aqua.jl` and are included in `runtests.jl`.

## Useful commands

- Run the package tests locally (uses your default Julia):

```julia
using Pkg
Pkg.activate(temp=true)
Pkg.develop(path="/absolute/path/to/CliffordAlgebras.jl")
Pkg.test("CliffordAlgebras")
```

- Build the docs locally:

```julia
using Pkg
Pkg.activate("docs")
Pkg.instantiate()
include("docs/make.jl")
```

## Notes on precompilation

`src/precompile.jl` contains a `PrecompileTools` workload covering common operations in a Euclidean, a projective and a conformal algebra. Because code generation is shared across algebras, it reduces first-call latency for all algebras. Keep it fast to run.

Generated functions run their generators in the world age in which they were defined, so any helper a generator calls must be defined *before* the `@generated` function. The precompile workload catches violations of this rule.

## Reporting issues

Please open an issue with a minimal reproducer and version info (Julia version, OS, package version). Thanks for contributing!
