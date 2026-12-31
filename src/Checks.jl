export slacks

"""
    slacks(o; cells)

Necessary inequalities for six *extensive* observables in the conventions
of `observables!`. Use `cells = 1` on numbers already reported per cell.
All entries are nonnegative in exact arithmetic for an ice configuration,
or any common probability mixture of ice configurations.

A negative margin beyond rounding error rejects a table. Positive margins
cannot certify the potential, sampler or statistical accuracy. Different
sample sets for different observables can violate the inequalities.

Use row-specific tolerances because units differ by row.
For exact inputs use a named tuple of Rational{BigInt}.
"""
function slacks(o; cells::Integer)
    cells > 0 || throw(ArgumentError("positive cell count required"))
    raw = (o.H, o.W2, o.L2, o.M2, o.W3, o.W4)
    all(v -> v isa Real && isfinite(v), raw) ||
        throw(ArgumentError("expected finite real observables"))
    h, w, l2, m2, t, f = map(v -> v/cells, raw)
    l, m = 108*l2/109, 27*m2/20
    variance = w-h^2
    spread = f-w^2
    margins = (
        signed_pair = l+2w,
        tetra_variance = m+2w-8h^2,
        pair_residual = 4w-l-m,
        variance = variance,
        squared_variance = spread,
        cubic_minor = w*f-t^2,
        moment_determinant = variance*spread - (t-h*w)^2
    )
    all(isfinite, margins) || throw(OverflowError("nonfinite diagnostic"))
    return margins
end
