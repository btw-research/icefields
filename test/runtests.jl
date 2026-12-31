using IceFields, FFTW, Test, Random
include("direct.jl")

@testset "Direct convolution at 192 bits" begin
    rng = Xoshiro(42101)
    setprecision(BigFloat,192) do
        for d in ((1,1,1),(2,2,2),(3,2,5),(4,3,2))
            K = randn(rng,4,4,d...)/prod(d)
            plans = (from_real(K), FieldPlan(fft(K,(3,4,5))))
            for _ in 1:3
                x = rand(rng,(-1,1),4,d...)
                expected, f = direct(x,BigFloat.(K))
                for p in plans
                    y = field!(zeros(size(x)),p,x)
                    @test maximum(abs,y .- f) < 2e-12
                    o = observables!(p,x)
                    @test keys(o) == keys(expected)
                    for k in keys(o)
                        @test isapprox(o[k],expected[k]; atol=2e-12,rtol=2e-12)
                    end
                    @test observables!(p,-x) == o
                end
            end
        end
    end
end

@testset "Input contracts" begin
    p = from_real(zeros(4,4,3,2,2))
    @test_throws DimensionMismatch FieldPlan(zeros(5,4,3,2,2))
    @test_throws ArgumentError FieldPlan(fill(1.0im,4,4,3,2,2))
    @test_throws ArgumentError FieldPlan(fill(NaN,4,4,3,2,2))
    huge = floatmax(Float64)
    @test_throws ArgumentError FieldPlan(fill(complex(huge,huge),4,4,1,1,1))
    mixed = zeros(ComplexF64,4,4,1,1,1)
    mixed[1] = 1e12
    mixed[2] = 0.5im
    @test_throws ArgumentError FieldPlan(mixed)
    pmax = from_real(fill(huge,4,4,1,1,1))
    @test_throws OverflowError field!(zeros(4,1,1,1),pmax,ones(4,1,1,1))
    @test_throws OverflowError observables!(pmax,ones(4,1,1,1))
    @test_throws ArgumentError observables!(p,zeros(4,3,2,2))
    @test_throws DimensionMismatch field!(zeros(4,2,3,2),p,ones(4,3,2,2))
end

@testset "Images" begin
    @test_throws ArgumentError van_der_waals((3,1,2); images=1, finite=true)
    K = van_der_waals((5,5,5); images=0)
    @test K[1,1,2,1,1] == 1/64
    @test K[1,2,1,1,1] == 0
    @test van_der_waals((5,5,5); images=1)[1,2,1,1,1] > 0
    A = direct_kernel(van_der_waals((3,4,2); images=1,finite=true))
    @test A == transpose(A)
    @test all(sum(iszero,A; dims=2) .== 7)
end

@testset "Synthetic tables" begin
    include("../examples/first.jl")
    t = big(1)//2
    row = (H=t,W2=t^2,L2=-109t^2/54,M2=40t^2/9,W3=t^3,W4=t^4)
    @test all(iszero,slacks(row; cells=1))
    @test slacks(merge(row,(L2=row.L2/4,)); cells=1).pair_residual < 0
    @test_throws ArgumentError slacks(row; cells=0)
    # All seven inequalities hold strictly. See docs/MOMENTS.md for a
    # contradiction using the same tetrahedra and site moments.
    impossible = (H=0t,W2=2t,L2=0t,M2=-big(25)//18,W3=8t,W4=36t)
    q = slacks(impossible; cells=1)
    @test values(q) == (2,1//8,47//8,1,17,2,1)
    @test q.tetra_variance/8 == (1//8)^2
    @test (1 + 4*(1//8))^2 < impossible.W4/4 - 1
end
