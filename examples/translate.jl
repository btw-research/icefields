using IceFields

# A displacement of one primitive cell, output minus input.
shape = (5, 2, 3)
spins = [isodd(i+s) ? -1 : 1
         for s in 1:4, i in 1:shape[1], j in 1:shape[2], k in 1:shape[3]]
K = zeros(4,4,shape...)
for s in 1:4
    K[s,s,2,1,1] = 1
end
p = from_real(K)
y = zeros(size(spins))
for x in (spins, -spins)
    expected = circshift(x, (0,1,0,0))
    field!(y,p,x)
    @assert maximum(abs, y .- expected) < 1e-12
end
println("Two fields matched a shift of +1 cell on a 5 by 2 by 3 grid")
println("First row after reversing signs = ", round.(Int, y[1,:,1,1]))
