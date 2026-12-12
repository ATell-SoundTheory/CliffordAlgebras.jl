# API Reference

This page lists the public API and selected internal functions for advanced users.

## Public API

```@autodocs
Modules = [CliffordAlgebras]
Private = false
Order = [:type, :macro, :function]
```

## Display

These functions are public but not exported:

```@docs
CliffordAlgebras.latex
CliffordAlgebras.set_display_style
CliffordAlgebras.display_style
```

## Internal API (advanced)

The following internal item is documented for completeness:

```@docs
CliffordAlgebras._multtable_cache
```
