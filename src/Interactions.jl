export van_der_waals

# The basis site for sublattice a is minus half the corresponding
# primitive vector in the coordinate system used for the second tetrahedron.
const basis = ((0,0,0),(0,1,1),(1,0,1),(1,1,0))

@inline function entry(a,b,i,j,k)
    u, v = basis[a], basis[b]
    x = 2*(j+k) + v[1] - u[1]
    y = 2*(k+i) + v[2] - u[2]
    z = 2*(i+j) + v[3] - u[3]
    q = x*x + y*y + z*z
    # The nearest-neighbor distance squared in this scale is two.
    r = 2.0 / max(1,q)
    return q <= 2 ? 0.0 : r*r*r
end

@inline function offset(i,n,centered)
    return centered && i>n÷2 ? i-n : i
end

"""
    van_der_waals((nx,ny,nz); images, centered=true, finite=false)

Dimensionless real periodic interaction for the diamond spin geometry.
For each cell displacement and pair of basis sites sum (a/r)^6 over
an explicit cube of periodic copies, with a the nearest-neighbor distance.
Exclude zero and nearest neighbors *before* folding copies together.
The returned tensor is a full interaction. There is no half prefactor.

`images=m` adds copies with indices -m:m on each primitive axis. For
`images=0`, the default choice of representatives wraps each coordinate
into (-n/2,n/2]. It can break exchange symmetry on even-sized grids.
`centered=false` instead starts with displacements 0:n-1. Neither choice
implements a shortest Cartesian image or an infinite sum. Test convergence
by increasing `images` and check sensitivity to the representative.

With `finite=true`, symmetrize under exchange and remove all folded
matrix entries connecting a site to itself or a nearest neighbor. This
is a distinct finite-spin model, useful for a virtual flip of one
independent site. The default keeps interactions with remote images.
"""
function van_der_waals(shape::NTuple{3,Int}; images::Int, centered::Bool=true, finite::Bool=false)
    minimum(shape)>0 || throw(ArgumentError("positive periods required"))
    finite && minimum(shape)<2 && throw(ArgumentError("finite convention requires periods ≥ 2"))
    images>=0 || throw(ArgumentError("nonnegative image radius required"))
    # Guard integer coordinate differences and the squared length.
    limit = (isqrt(typemax(Int) ÷ 3)-1) ÷ 4
    images < limit ÷ maximum(shape) || throw(OverflowError("image cube too wide"))
    nx, ny, nz = shape
    K = Array{Float64}(undef,4,4,shape...)
    for k in 0:nz-1, j in 0:ny-1, i in 0:nx-1
        u = offset(i,nx,centered)
        v = offset(j,ny,centered)
        w = offset(k,nz,centered)
        for b in 1:4, a in 1:4
            t = 0.0
            for z in -images:images, y in -images:images, x in -images:images
                t += entry(a,b,u+x*nx,v+y*ny,w+z*nz)
            end
            K[a,b,i+1,j+1,k+1] = t
        end
    end
    if finite
        # In one tetrahedron the sites share an origin. In the other they
        # are shifted along their own primitive coordinate. Remove both.
        for a in 1:4, b in 1:4
            K[a,b,1,1,1] = 0
            dx = ntuple(i -> mod((a==i+1)-(b==i+1),shape[i])+1,3)
            K[a,b,dx...] = 0
        end
        rev = ntuple(i->mod1.(2 .- (1:shape[i]),shape[i]),3)
        partner = permutedims(K,(2,1,3,4,5))[:,:,rev...]
        K .= (K .+ partner) ./ 2
    end
    return K
end
