"""
Prepared observables on four-sublattice periodic spin lattices.
"""
module IceFields

using FFTW
using LinearAlgebra: mul!
export FieldPlan, observables!, field!, from_real
include("Interactions.jl")
include("Checks.jl")

const Space = (2, 3, 4)
const C4 = Array{ComplexF64,4}

struct FieldPlan{F,B}
    shape::NTuple{4, Int}
    kernel::Array{ComplexF64,5}
    y::Array{Float64,4}
    amplitudes::C4
    forward::F
    backward::B
    tetra::Vector{NTuple{4, Int}}
end

# Each entry of the second tetrahedron at r uses a distinct primitive
# translation. The first tetrahedron consists of the four spins at r.
function tetrahedra(shape)
    _, a, b, c = shape
    l = LinearIndices(shape)
    [(l[1,i,j,k], l[2,mod1(i+1,a),j,k], l[3,i,mod1(j+1,b),k], l[4,i,j,mod1(k+1,c)])
     for k in 1:c for j in 1:b for i in 1:a]
end

function check_kernel(K)
    Base.require_one_based_indexing(K)
    a,b,c = size(K)[3:5]
    size(K,1) == 4 && size(K,2) == 4 && min(a,b,c) >= 1 ||
        throw(DimensionMismatch("expected a 4 × 4 × nx × ny × nz interaction"))
    all(isfinite, K) || throw(ArgumentError("nonfinite interaction"))
    # A strong channel must not hide a violation in a weaker one.
    for j in 1:4, i in 1:4
        scale = maximum(abs, view(K,i,j,:,:,:))
        isfinite(scale) || throw(ArgumentError("interaction magnitude overflow"))
        for z in 1:c, y in 1:b, x in 1:a
            v = K[i,j,x,y,z]
            w = conj(K[i,j,mod1(2-x,a),mod1(2-y,b),mod1(2-z,c)])
            abs(v-w) <= 1e-12 * scale ||
                throw(ArgumentError("expected Fourier transform of a real interaction"))
        end
    end
end

"""
    FieldPlan(Khat; flags=FFTW.ESTIMATE)

Prepare a real periodic interaction supplied as its *unnormalized*
Fourier transform on the last three axes. Khat[a,b,:,:,:] takes
input sublattice b to output sublattice a. The interaction is copied.
One plan owns mutable scratch space. Use a separate plan per task.

For the paper convention use the full interaction v of Eq. 29.
"""
function FieldPlan(Khat::AbstractArray{<:Number,5}; flags=FFTW.ESTIMATE)
    Base.require_one_based_indexing(Khat)
    K = Array{ComplexF64,5}(undef, size(Khat))
    copyto!(K, Khat)
    check_kernel(K)
    shape = size(K)[2:end]
    build_plan(K[:,:,1:(shape[2]÷2+1),:,:],shape,flags)
end

# A real input needs only half of the frequency slab on axis two.
# brfft is unnormalized, so scale the spectrum once by the cell count.
function build_plan(K,shape,flags)
    y = zeros(Float64,shape)
    amplitudes = C4(undef,size(K)[2:end])
    K ./= length(y) ÷ 4
    return FieldPlan(shape,K,y,amplitudes,
        plan_rfft(y,Space;flags),plan_brfft(amplitudes,shape[2],Space;flags),
        tetrahedra(shape))
end

"""
    from_real(K; flags=FFTW.ESTIMATE)

Construct a plan from the real tensor K[a,b,1+dx,1+dy,1+dz].
Displacements are output minus input, reduced modulo each period.
No convention for truncation or periodic images is imposed.
"""
function from_real(K::AbstractArray{<:Real,5}; flags=FFTW.ESTIMATE)
    Base.require_one_based_indexing(K)
    size(K,1)==4 && size(K,2)==4 && minimum(size(K))>=1 ||
        throw(DimensionMismatch("expected a 4 × 4 × nx × ny × nz interaction"))
    values = rfft(Array{Float64,5}(K), (3,4,5))
    all(isfinite,values) || throw(ArgumentError("nonfinite interaction"))
    build_plan(values,size(K)[2:end],flags)
end

# Cache all four Fourier amplitudes before overwriting their slots.
function prepare!(p::FieldPlan, spin)
    Base.require_one_based_indexing(spin)
    size(spin) == p.shape || throw(DimensionMismatch("expected spins of size $(p.shape)"))
    K, y = p.kernel, p.amplitudes
    valid = true
    @inbounds for i in eachindex(p.y)
        t = spin[i]
        valid &= (t == 1) | (t == -1)
        p.y[i] = t
    end
    valid || throw(ArgumentError("spins must be -1 or +1"))
    mul!(y,p.forward,p.y)
    @inbounds for u in 0:4:(length(y)-4)
        a,b,c,d = y[u+1], y[u+2], y[u+3], y[u+4]
        for j in 1:4
            t = 4u + j
            y[u+j] = K[t]*a + K[t+4]*b + K[t+8]*c + K[t+12]*d
        end
    end
    mul!(p.y,p.backward,y)
    all(isfinite,p.y) || throw(OverflowError("nonfinite field"))
    return nothing
end

"""
    field!(out, plan, spin)

Apply a real interaction to a ±1 spin array. The caller owns the output.
No factors of 1/2 or 1/4 are applied. The result can be used in other
local polynomials of the molecular field.
"""
function field!(out::AbstractArray{Float64,4}, p::FieldPlan, spin::AbstractArray{<:Real,4})
    Base.require_one_based_indexing(out)
    size(out) == p.shape || throw(DimensionMismatch("wrong output dimensions"))
    prepare!(p,spin)
    @inbounds for i in eachindex(p.y)
        isfinite(p.y[i]) || throw(OverflowError("nonfinite field"))
        out[i] = real(p.y[i])
    end
    return out
end

# Sum the six unordered pairs. Each nearest-neighbor bond belongs
# to one tetrahedron. The equations sum ordered neighbors instead.
@inline pairsum(a,b,c,d) = a*b + c*d + (a+b)*(c+d)
@inline function pair_fields(y,x,i,j,k,l)
    @inbounds begin
        a,b,c,d = real(y[i]),real(y[j]),real(y[k]),real(y[l])
        return pairsum(a,b,c,d), pairsum(a*x[i],b*x[j],c*x[k],d*x[l])
    end
end

function contract!(p, x)
    prepare!(p,x)
    y = p.y
    H = W2 = W3 = W4 = L2 = M2 = 0.0
    @inbounds for i in eachindex(y)
        t = real(y[i])
        sq = t*t
        cub = sq*t
        H += t*x[i]
        W2 += sq
        W3 += cub*x[i]
        W4 += sq*sq
    end
    @inbounds for v in eachindex(p.tetra)
        i,j,k,l = p.tetra[v]
        av,bv = pair_fields(y,x,i,j,k,l)
        a,b = pair_fields(y,x,i,i+1,i+2,i+3)
        L2 += a + av
        M2 += b + bv
    end
    return (; H,W2,W3,W4,L2=2L2,M2=2M2)
end

"""
    observables!(plan, spin)

Return extensive (H, W2, L2, M2, W3, W4), with V=1 and Sᶻ=spin/2.
Exclude self and nearest neighbors before periodic folding. These are
the expressions in Shah et al., PRX 15, 011025, Eqs. 6 and 24–28.
Divide by prod(size(spin)[2:end]) for the per-cell convention.
"""
function observables!(p::FieldPlan, spin::AbstractArray{<:Real,4})
    s = contract!(p,spin)
    o = (; H=s.H/8, W2=s.W2/16, L2=109s.L2/1728, M2=20s.M2/432,
       W3=s.W3/32, W4=s.W4/64)
    all(isfinite,o) || throw(OverflowError("nonfinite contraction"))
    return o
end

end
