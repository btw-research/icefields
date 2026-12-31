using IceFields

# One per-cell row. Use exact arithmetic so no tolerance can decide this case.
v = big(1)//1
row = (H=0v, W2=v, L2=0v, M2=-25v/18, W3=4v, W4=18v)
margins = slacks(row; cells=1)
@assert all(>(0), values(margins))
println("Positive margins = ", count(>(0), values(margins)), " of 7")

# For this row only, bound E[(b-1)^2] in two ways. See docs/MOMENTS.md.
lower = row.W4/4 - 1
@assert margins.tetra_variance/8 == (v/8)^2
residual = row.W4 - 8*row.W3 + 14*row.W2 + 8*row.H + 1
@assert residual == 1
upper = (1 + 4v/8)^2
println("Lower bound = ", lower, ", upper bound = ", upper)
@assert lower > upper
println("No common ensemble produces this row")
