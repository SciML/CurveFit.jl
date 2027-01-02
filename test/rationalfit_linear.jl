using CurveFit
using CommonSolve: init, solve, solve!
using Test
using LinearSolve, LinearAlgebra, SciMLBase
using SparseArrays: spzeros, findnz

struct TestInterval <: Real
    lo::Float64
    hi::Float64
end

Base.convert(::Type{TestInterval}, x::Real) = TestInterval(x, x)
Base.convert(::Type{TestInterval}, x::TestInterval) = x
Base.promote_rule(::Type{TestInterval}, ::Type{Float64}) = TestInterval
Base.:+(a::TestInterval, b::TestInterval) = TestInterval(a.lo + b.lo, a.hi + b.hi)
Base.:-(a::TestInterval, b::TestInterval) = TestInterval(a.lo - b.hi, a.hi - b.lo)
function Base.:*(a::TestInterval, b::TestInterval)
    return TestInterval(extrema((a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi))...)
end
Base.:/(a::TestInterval, b::TestInterval) = a * TestInterval(inv(b.hi), inv(b.lo))
function Base.:^(x::TestInterval, k::Integer)
    lo, hi = extrema((x.lo^k, x.hi^k))
    return TestInterval(iseven(k) && k > 0 && x.lo <= 0 <= x.hi ? 0.0 : lo, hi)
end

@testset "Linear Rational fit" begin
    x = range(1, stop = 10, length = 10)
    r = CurveFit.RationalPolynomial([1.0, 0.0, -2.0], [1.0, 2.0, 3.0])
    y = r.(x)

    prob = CurveFitProblem(x, y)
    sol = solve(prob, RationalPolynomialFitAlgorithm(2, 3, QRFactorization(ColumnNorm())))

    @test sol.u ≈ [1.0, 0.0, -2.0, 2.0, 3.0, 0.0] atol = 1.0e-8

    @testset for val in (0.0, 1.5, 4.5, 10.0)
        @test sol(val) ≈ r(val) atol = 1.0e-8
    end

    @test sol(x) ≈ y atol = 1.0e-8
end

@testset "Rational design matrix" begin
    @testset for T in (Float32, Float64, Rational{Int}), (p, q) in ((0, 0), (0, 3), (3, 0), (2, 3), (3, 2), (5, 5))
        x = T[-2, -0.0, 0, 3]
        y = T[3, -4, 5, 0]
        A = Matrix{T}(undef, length(x), p + q + 1)
        expected = hcat(fill(one(T), length(x)), (x .^ k for k in 1:p)..., (-y .* x .^ k for k in 1:q)...)
        CurveFit.__linear_rational_matrix!(A, x, y, p, q)
        @test isequal(A, expected)
    end

    A = Matrix{Int}(undef, 1, 3)
    CurveFit.__linear_rational_matrix!(A, [0.5], [4.0], 0, 2)
    @test A == [1 -2 -1]
    @test_throws InexactError CurveFit.__linear_rational_matrix!(A, [0.5], [1.0], 0, 2)

    empty_matrix = Matrix{Float64}(undef, 0, 3)
    CurveFit.__linear_rational_matrix!(empty_matrix, Float64[], Float64[], 1, 1)
    @test isempty(empty_matrix)

    wide = Matrix{Float64}(undef, 1, 5)
    CurveFit.__linear_rational_matrix!(wide, [1.0e100], [1.0e-100], 0, 4)
    @test wide[1, end] == -Inf
end

@testset "Rational design matrix fallbacks and reuse" begin
    @testset "Interval powers" begin
        x = [TestInterval(-2, 3), TestInterval(1, 2), TestInterval(-3, -1), TestInterval(0, 0)]
        y = [1.0, 2.0, 3.0, 4.0]
        squares = [TestInterval(0, 9), TestInterval(1, 4), TestInterval(1, 9), TestInterval(0, 0)]
        expected = hcat(fill(TestInterval(1, 1), length(x)), x, squares, -y .* x)
        A = similar(expected)
        CurveFit.__linear_rational_matrix!(A, x, y, 2, 1)
        @test all(map(===, A, expected))

        alg = LinearSolveFunction(
            (A, b, u, args...; kwargs...) -> begin
                @test all(map(===, A, expected))
                return u
            end
        )
        sol = solve(CurveFitProblem(x, y), RationalPolynomialFitAlgorithm(2, 1, alg))
        @test sol.u == zeros(4)
    end

    @testset "Sparse denominator columns" begin
        x = [-2.0, 3.0, 1.0]
        y = [0.0, 0.0, 2.0]
        p, q = 1, 3
        A = spzeros(length(x), p + q + 1)
        expected = copy(A)
        for i in eachindex(x)
            expected[i, 1] = 1
            for k in 1:p
                expected[i, k + 1] = x[i]^k
            end
            for k in 1:q
                expected[i, p + k + 1] = -y[i] * x[i]^k
            end
        end
        CurveFit.__linear_rational_matrix!(A, x, y, p, q)
        @test findnz(A) == findnz(expected)
    end

    @testset "Dense buffer refill" begin
        x = [-2.0, 3.0, 1.0]
        y = [1.0, 0.0, -2.0]
        p, q = 1, 3
        A = Matrix{Float64}(undef, length(x), p + q + 1)
        CurveFit.__linear_rational_matrix!(A, x, y, p, q)
        x .= (4.0, -1.0, 0.0)
        y .= (0.0, 2.0, 3.0)
        expected = hcat(ones(length(x)), (x .^ k for k in 1:p)..., (-y .* x .^ k for k in 1:q)...)
        CurveFit.__linear_rational_matrix!(A, x, y, p, q)
        @test isequal(A, expected)
        @test x == [4.0, -1.0, 0.0]
        @test y == [0.0, 2.0, 3.0]
    end
end

@testset "Rational design matrix overflow fallback" begin
    @testset "ComplexF16 degree 6" begin
        x = ComplexF16[0, 1, im, -1, -im, 2, ComplexF16(6.203, 1.446)]
        y = fill(ComplexF16(0.125), 7)
        expected_last = -0.125 * ComplexF64(x[end])^6
        seen = Ref{Bool}(false)
        alg = LinearSolveFunction(
            (A, b, u, args...; kwargs...) -> begin
                @test all(isfinite, A)
                @test isapprox(ComplexF64(A[end, end]), expected_last; rtol = 2 * eps(Float16))
                seen[] = true
                return A \ b
            end
        )
        sol_cb = solve(CurveFitProblem(x, y), RationalPolynomialFitAlgorithm(0, 6, alg))
        @test seen[]
        @test isapprox(sol_cb(x[1]), ComplexF16(0.125); atol = 1.0e-3)
        @test isapprox(sol_cb(x[end]), ComplexF16(0.125); atol = 1.0e-3)

        sol_qr = solve(
            CurveFitProblem(x, y), RationalPolynomialFitAlgorithm(0, 6, QRFactorization(ColumnNorm()))
        )
        @test SciMLBase.successful_retcode(sol_qr)
        @test all(isfinite, sol_qr(x))
        @test isapprox(sol_qr(x), y; atol = 1.0e-2)
    end

    @testset "Float32 degree 12" begin
        x = Float32[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 1625.4987f0]
        y = fill(1.0f-22, length(x))
        expected_last = -y[end] * x[end]^12
        seen = Ref{Bool}(false)
        alg = LinearSolveFunction(
            (A, b, u, args...; kwargs...) -> begin
                @test all(isfinite, A)
                @test A[end, end] == expected_last
                seen[] = true
                return fill!(similar(u), 0)
            end
        )
        solve(CurveFitProblem(x, y), RationalPolynomialFitAlgorithm(0, 12, alg))
        @test seen[]
    end

    @testset "Float64 degree 15" begin
        x = vcat(collect(0.0:14.0), 3.550703192779521e20)
        y = fill(1.0e-200, length(x))
        expected_last = -y[end] * x[end]^15
        seen = Ref{Bool}(false)
        alg = LinearSolveFunction(
            (A, b, u, args...; kwargs...) -> begin
                @test all(isfinite, A)
                @test A[end, end] == expected_last
                seen[] = true
                return fill!(similar(u), 0)
            end
        )
        solve(CurveFitProblem(x, y), RationalPolynomialFitAlgorithm(0, 15, alg))
        @test seen[]
    end
end
