# Result cleanup is deliberately separate from construction and raw arithmetic.
const _cleanup_key = gensym(:CliffordAlgebras_cleanup)
const _cleanup_defaults = (enabled=true, rtol=1e-8, atol=0, snap=true)

function _check_cleanup_tolerances(rtol, atol)
    for (name, value) in ((:rtol, rtol), (:atol, atol))
        value isa Real && isfinite(value) && value >= 0 ||
            throw(ArgumentError("$name must be finite and nonnegative"))
    end
    nothing
end

"""
    cleanup(mv::MultiVector; rtol=1e-8, atol=0, snap=true)

Remove floating-point coefficients whose magnitude is at most
`max(atol, rtol * maximum(abs, coefficients(mv)))`, and optionally snap
remaining coefficients to nearby nonzero integers at machine precision.
"""
function cleanup(mv::MultiVector; rtol=1e-8, atol=0, snap::Bool=true)
    _check_cleanup_tolerances(rtol, atol)
    _cleanup(mv, rtol, atol, snap)
end

_cleanup(mv::MultiVector, rtol, atol, snap) = mv

function _cleanup(mv::MultiVector{CA,T}, rtol, atol, snap) where {CA,T<:AbstractFloat}
    cs = coefficients(mv)
    all(isfinite, cs) || return mv
    threshold = max(atol, rtol * maximum(abs, cs))
    selected = findall(c -> abs(c) > threshold, cs)
    isempty(selected) && return zero(mv)
    kept = cs[selected]
    if snap
        kept = map(kept) do c
            n = round(c)
            tolerance = min(8 * eps(c), sqrt(eps(one(c))))
            !iszero(n) && abs(c - n) <= tolerance ? n : c
        end
    end
    MultiVector(CA, baseindices(mv)[selected], kept)
end

"""
    with_cleanup(f; enabled=true, rtol=1e-8, atol=0, snap=true)

Run `f()` with task-local automatic result cleanup settings. Nested calls and
exceptions restore the previous settings.
"""
function with_cleanup(f; enabled::Bool=true, rtol=1e-8, atol=0, snap::Bool=true)
    _check_cleanup_tolerances(rtol, atol)
    task_local_storage(f, _cleanup_key, (enabled=enabled, rtol=rtol, atol=atol, snap=snap))
end

_auto_cleanup(x) = x
function _auto_cleanup(mv::MultiVector{CA,T}) where {CA,T<:AbstractFloat}
    settings = get(task_local_storage(), _cleanup_key, _cleanup_defaults)
    settings.enabled || return mv
    _cleanup(mv, settings.rtol, settings.atol, settings.snap)
end

function _without_cleanup(f)
    settings = get(task_local_storage(), _cleanup_key, _cleanup_defaults)
    settings.enabled || return f()
    task_local_storage(f, _cleanup_key,
        (enabled=false, rtol=settings.rtol, atol=settings.atol, snap=settings.snap))
end

_finish_computation(f) = _auto_cleanup(_without_cleanup(f))
