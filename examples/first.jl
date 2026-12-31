using IceFields, Random

rng = Xoshiro(2439)
shape = (3,2,2)
N = prod(shape)
# Spins 1 and 2 cancel along each x line. Spins 3 and 4 cancel everywhere.
a = rand(rng, (-1,1), shape[2], shape[3])
x = [s == 1 ? a[j,k] : s == 2 ? -a[j,k] : s == 3 ? 1 : -1
     for s in 1:4, i in 1:shape[1], j in 1:shape[2], k in 1:shape[3]]
K = zeros(4,4,shape...)
for s in 1:4
    K[s,s,1,1,1] = 1
end
p = from_real(K)
o = observables!(p,x)
println("Per cell  ", map(v -> v/N, o))
good = slacks(o; cells=N)
bad = slacks(merge(o,(W4=o.W4/2,)); cells=N)
@assert all(t -> abs(t) < 1e-12, good)
@assert abs(bad.squared_variance + 1/32) < 1e-12
println("Variance of u² before and after halving W4  ",
        (good.squared_variance, bad.squared_variance))
