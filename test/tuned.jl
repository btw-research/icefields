using IceFields, FFTW, LinearAlgebra, Random, Test
include("direct.jl")
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
# Compare a second implementation with tuned, complex, full-size FFT plans.
# A row of matrices is applied to the four Fourier amplitudes at each frequency.
function compare(dims, K, rng)
    N = prod(dims)
    a = zeros(ComplexF64,4,dims...)
    b = similar(a)
    z = zeros(Float64,size(a))
    forward = plan_fft!(a,(2,3,4); flags=FFTW.MEASURE)
    back = plan_ifft!(b,(2,3,4); flags=FFTW.MEASURE)
    kernel = fft(K,(3,4,5))
    af, bf, kf = reshape(a,4,N), reshape(b,4,N), reshape(kernel,4,4,N)
    r1 = from_real(K;flags=FFTW.MEASURE)
    r2 = FieldPlan(kernel;flags=FFTW.MEASURE)
    worst = zeros(7)
    for iter in 1:8
        x = rand(rng,(-1,1),4,dims...)
        if iter < 7
            # Generate an ice configuration by alternating compatible pairs along lines.
            line = rand(rng,(-1,1),dims[2],dims[3])
            for k in axes(x,4), j in axes(x,3), i in axes(x,2)
                x[:,i,j,k] .= (line[j,k],-line[j,k],1,-1)
            end
        end
        a .= x
        forward*a
        for q in 1:N
            mul!(view(bf,:,q), view(kf,:,:,q), view(af,:,q))
        end
        back*b
        @test maximum(abs,imag.(b)) < 5e-12
        f = real.(b)
        u = f .* x ./ 2
        L, M = adjacent(x,f)
        obs = [sum(u)/4,sum(u.^2)/4,109*L/1728,20*M/432,sum(u.^3)/4,sum(u.^4)/4]
        if N <= 50
            q,h = setprecision(BigFloat,192) do
                direct(x,BigFloat.(K))
            end
            @test maximum(abs,h .- f) < 5e-12
            @test all(isapprox.(collect(values(q)),obs;atol=5e-12,rtol=5e-12))
        end
        for p in (r1,r2)
            field!(z,p,x)
            o = observables!(p,x)
            errors = [maximum(abs, f .- z); abs.(obs .- collect(values(o))) ./ max.(1.0,abs.(obs))]
            worst .= max.(worst, errors)
            @test all(errors .< 5e-11)
            if iter < 7
                @test minimum(values(slacks(o;cells=N))) >= -5e-11
            end
        end
    end
    println("shape=",dims," trials=8 MEASURE 1 thread, direct=",N<=50," max errors=",worst)
end
@testset "full complex vs packed real, transformed vs direct, signs and ensembles" begin
    rng = Xoshiro(162239)
    for d in ((1,1,1),(3,2,5),(4,5,2))
        compare(d,randn(rng,4,4,d...)/prod(d),rng)
    end
    for finite in (false,true)
        println("finite=",finite)
        compare((8,8,8),van_der_waals((8,8,8);images=2,finite),rng)
    end
end
