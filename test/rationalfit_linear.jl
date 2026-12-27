using CurveFit
using CommonSolve: init, solve, solve!
using Test
using LinearSolve, LinearAlgebra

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
    @testset for T in (Float32, Float64, Rational{Int}), (p, q) in ((0, 0), (0, 3), (3, 0), (2, 3), (3, 2))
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
