# API Reference

This page lists the public API and selected internal functions for advanced users.

## Public API

```@autodocs
Modules = [CliffordAlgebras]
Private = false
Order = [:type, :macro, :function]
```

`join` of blades extends `Base.join`:

```@docs
Base.join(::MultiVector{CA,Ta}, ::MultiVector{CA,Tb}) where {CA,Ta,Tb}
```

## Public, not exported

These functions are public but not exported:

```@docs
CliffordAlgebras.latex
CliffordAlgebras.set_display_style
CliffordAlgebras.display_style
CliffordAlgebras.log_versor
```

## Internal API (advanced)

The following internal item is documented for completeness:

```@docs
CliffordAlgebras._multtable_cache
```
