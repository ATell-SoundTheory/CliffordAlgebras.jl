# Shared conformal geometric algebra helpers for the 2D CGA demos (Cl(3,1)).
#
#   up(x, y)          conformal point: x e1 + y e2 + ½(x² + y²) e∞ + e₀
#   circle(cx, cy, r) circle vector up(c) - ½ r² e∞, with S² = r²
#   line(nx, ny, d)   line vector n + d e∞ for the line n ⋅ x = d (|n| = 1)
#
# A point x lies on the circle or line V exactly when up(x) ⋅ V = 0. Reflections and
# inversions in V are the sandwich products V ≀ X; their compositions are versors.

using CliffordAlgebras

const cga = CliffordAlgebra(:CGA2D)              # generators e1, e2, e₊, e₋
const e1, e2 = cga.e1, cga.e2
const e∞ = cga.e₋ + cga.e₊
const e₀ = 0.5 * (cga.e₋ - cga.e₊)

up(x, y) = x * e1 + y * e2 + 0.5 * (x^2 + y^2) * e∞ + e₀
circle(cx, cy, r) = up(cx, cy) - 0.5 * r^2 * e∞
line(nx, ny, d) = nx * e1 + ny * e2 + d * e∞

# Scales a circle vector so that S ⋅ e∞ = -1.
normalize_circle(S) = S / -scalar(S ⋅ e∞)

# Center and radius of a circle vector.
function center_radius(S)
    N = normalize_circle(S)
    (coefficient(N, :e1), coefficient(N, :e2)), sqrt(abs(scalar(N * N)))
end

# Scales a vector or versor to unit magnitude (|V ~V| = 1).
unitize(V) = V / sqrt(abs(scalar(V * reverse(V))))

# The circle through three points: the dual of the outer product of their conformal points.
circle_through(p, q, s) = Λᵏ(polarize(up(p...) ∧ up(q...) ∧ up(s...)), 1)
