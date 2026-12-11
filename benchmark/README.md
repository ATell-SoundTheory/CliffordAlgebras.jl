# Benchmarks

This folder contains a small benchmark suite for CliffordAlgebras.jl.

Two ways to run:

- Quick run (local):
  - julia --project=benchmark benchmark/run.jl

- With PkgBenchmark (compare against a baseline):
  - julia --project=benchmark -e 'using PkgBenchmark, CliffordAlgebras; benchmarkpkg(CliffordAlgebras)'

- CI smoke checks (run by the BenchSmoke workflow):
  - julia benchmark/smoke.jl

  These fail (non-zero exit status) on gross regressions only: first-call compile time of
  large products, steady-state runtime of common operations, and loss of allocation-free
  products. Limits are about 10x above typical local measurements to tolerate noisy CI
  runners; tighten or extend them in `smoke.jl` when adding performance-sensitive code.

Scenarios included:
- Cl(2): geometric product, wedge, rotor sandwich
- Cl(3): geometric product, dot product, reverse, matrix conversion
- Internals: multiplication table cache retrieval

Notes:
- First run may include precompilation; subsequent runs are more stable.
- For fair comparisons, close other apps and pin Julia threads if needed (`JULIA_NUM_THREADS`).
