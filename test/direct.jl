# Deliberately avoid Fourier transforms and the two-tetrahedron shortcut.
# Periods may differ. K need only be real, not symmetric in a and b.
function direct_kernel(K)
    _,_,a,b,c = size(K)
    sites = CartesianIndices((4,a,b,c))
    n = length(sites)
    A = Matrix{eltype(K)}(undef,n,n)
    @inbounds for j in 1:n
        u,v,w,t = Tuple(sites[j])
        for i in 1:n
            h,x,y,z = Tuple(sites[i])
            off = (mod(x-v,a)+1,mod(y-w,b)+1,mod(z-t,c)+1)
            A[i,j] = K[h,u,off...]
        end
    end
    return A
end

function adjacent(x,y)
    _,a,b,c = size(x)
    shape = (a,b,c)
    L = M = zero(eltype(y))
    for I in CartesianIndices(x)
        s,i,j,k = Tuple(I)
        for d in 1:4
            d == s && continue
            pos = ntuple(t->mod1(I[t+1] - (s==t+1) + (d==t+1),shape[t]),3)
            for J in (CartesianIndex(d,i,j,k), CartesianIndex(d,pos...))
                p = y[I]*y[J]
                L += p
                M += p*x[I]*x[J]
            end
        end
    end
    return L,M
end

function direct(x, K)
    A = direct_kernel(K)
    s = vec(eltype(K).(x))
    f = A*s
    L,M = adjacent(x,reshape(f,size(x)))
    H = sum(s.*f)/8
    W2 = sum(f.^2)/16
    W3 = sum(s.*(f.^3))/32
    W4 = sum(f.^4)/64
    return (; H,W2,L2=109L/1728,M2=20M/432,W3,W4),reshape(f,size(x))
end
