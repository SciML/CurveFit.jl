@concrete struct RationalPolynomial
    numerator <: AbstractVector
    denominator <: AbstractVector
end

function (rpoly::RationalPolynomial)(x::Number)
    return evalpoly(x, rpoly.numerator) / evalpoly(x, rpoly.denominator)
end

function __linear_rational_matrix!(
        A::DenseMatrix{T}, x::AbstractVector{T}, y, p, q
    ) where {T <: Union{Float16, Float32, Float64, BigFloat, Complex{<:Union{Float16, Float32, Float64, BigFloat}}, Rational, Integer}}
    rows = axes(x, 1)
    @inbounds @simd for i in rows
        A[i, 1] = true
    end

    previous = 1
    @inbounds for k in 1:max(p, q)
        column = (k <= p ? 1 : p + 1) + k
        if k == 1
            @simd for i in rows
                A[i, column] = x[i]
            end
        else
            @simd for i in rows
                A[i, column] = A[i, previous] * x[i]
            end
            if T <: Union{Float16, Float32, Float64, BigFloat, ComplexF16, ComplexF32, ComplexF64, Complex{BigFloat}}
                for i in rows
                    if !isfinite(A[i, column])
                        A[i, column] = x[i]^k
                    end
                end
            end
        end
        previous = column
    end
    @inbounds for k in 1:q
        column = p + k + 1
        power_column = k <= p ? k + 1 : column
        @simd for i in rows
            A[i, column] = -y[i] * A[i, power_column]
        end
    end
    if T === Float64 && (p > 0 || q > 0)
        # Integer powers of negative zero can differ from repeated multiplication.
        @inbounds for i in rows
            xi = x[i]
            if isequal(xi, -0.0)
                for k in 1:p
                    A[i, k + 1] = xi^k
                end
                for k in 1:q
                    A[i, p + k + 1] = -y[i] * xi^k
                end
            end
        end
    end
    return
end

function __linear_rational_matrix!(A, x, y, p, q)
    rows = axes(x, 1)
    @inbounds @simd for i in rows
        A[i, 1] = true
    end
    @inbounds for k in 1:p
        @simd for i in rows
            A[i, k + 1] = x[i]^k
        end
    end
    @inbounds for k in 1:q
        @simd for i in rows
            A[i, p + 1 + k] = -y[i] * x[i]^k
        end
    end
    return
end

function __rational_fit_residual!(p::Integer, q::Integer)
    return let p = p, q = q
        (resid, coeffs, x) -> __rational_fit_residual!(resid, coeffs, x, p, q)
    end
end

function __rational_fit_residual!(resid, coeffs, x, p::Integer, q::Integer)
    num = view(coeffs, 1:(p + 1))
    den = vcat(one(eltype(x)), view(coeffs, (p + 2):(p + q + 1)))

    @inbounds @simd ivdep for i in eachindex(resid)
        resid[i] = evalpoly(x[i], num) / evalpoly(x[i], den)
    end

    return resid
end

# Common Solve Interface
@concrete struct LinearRationalFitCache <: AbstractCurveFitCache
    mat <: AbstractMatrix
    linsolve_cache
    prob <: CurveFitProblem
    alg <: RationalPolynomialFitAlgorithm
    kwargs
end

@concrete struct NonlinearRationalFitCache <: AbstractCurveFitCache
    initial_guess_cache <: Union{Nothing, LinearRationalFitCache}
    prob <: CurveFitProblem
    alg <: RationalPolynomialFitAlgorithm
    kwargs
end

function CommonSolve.init(
        prob::CurveFitProblem, alg::RationalPolynomialFitAlgorithm;
        alias::CurveFitAliasSpecifier = CurveFitAliasSpecifier(), kwargs...
    )
    @assert !is_nonlinear_problem(prob) "Rational polynomial fitting doesn't work with \
                                         nlfunc specification."
    sigma_not_supported(prob)

    prob = _alias_inputs(prob, alias)
    coeffs_length = alg.num_degree + alg.den_degree + 1

    if alg.alg isa AbstractLinearAlgorithm
        @assert prob.u0 === nothing "Rational polynomial fit doesn't support initial \
                                   guess (u0) specification"
        bounds_not_supported(prob)

        A = similar(prob.x, length(prob.x), coeffs_length)
        return LinearRationalFitCache(
            A, init(LinearProblem(A, prob.y), alg.alg; kwargs...), prob, alg, kwargs
        )
    end

    initial_guess_cache = if prob.u0 !== nothing
        nothing
    else
        A = similar(prob.x, length(prob.x), coeffs_length)
        LinearRationalFitCache(
            A, init(LinearProblem(A, prob.y), alg.alg; kwargs...), prob, alg, kwargs
        )
    end
    return NonlinearRationalFitCache(initial_guess_cache, prob, alg, kwargs)
end

function CommonSolve.solve!(cache::LinearRationalFitCache)
    __linear_rational_matrix!(
        cache.mat, cache.prob.x, cache.prob.y, cache.alg.num_degree, cache.alg.den_degree
    )
    cache.linsolve_cache.A = cache.mat
    sol = solve!(cache.linsolve_cache)
    # Linear problem: y ≈ p/q => y*q - p ≈ 0 (linearized residual)
    # But StatsAPI expects y - p/q (nonlinear residual) or linearized?
    # Standard definition is y - y_pred.
    # So we should compute y - p(x)/q(x) using the fitted params.

    # We need to construct the RationalPolynomial to eval it.
    # Helper function from rationalfit.jl isn't easily accessible inside solve! without alloc.
    # But we can reuse the logic from call:
    rpoly = RationalPolynomial(
        view(sol.u, 1:(cache.alg.num_degree + 1)),
        vcat(one(eltype(sol.u)), view(sol.u, (cache.alg.num_degree + 2):length(sol.u)))
    )
    resid = cache.prob.y .- rpoly.(cache.prob.x)
    return CurveFitSolution(cache.alg, sol.u, resid, cache.prob, sol.retcode)
end

function CommonSolve.solve!(cache::NonlinearRationalFitCache)
    if cache.initial_guess_cache !== nothing
        sol = solve!(cache.initial_guess_cache)
        u0 = sol.u # Linear fit returns all coefficients [p0...pn, q1...qn]
    else
        u0 = cache.prob.u0
    end

    # Re-create problem to avoid reinit! crash
    nonlinear_prob = NonlinearCurveFitProblem(
        NonlinearFunction{true}(
            __rational_fit_residual!(cache.alg.num_degree, cache.alg.den_degree);
            resid_prototype = similar(cache.prob.x)
        ),
        u0,
        cache.prob.x,
        cache.prob.y;
        lb = cache.prob.lb, ub = cache.prob.ub
    )

    sol = solve(nonlinear_prob, __FallbackNonlinearFitAlgorithm(cache.alg.alg); cache.kwargs...)

    return CurveFitSolution(
        cache.alg, sol.u, sol.resid, cache.prob, sol.retcode, sol.original
    )
end

function (sol::CurveFitSolution{<:RationalPolynomialFitAlgorithm})(x)
    rpoly = RationalPolynomial(
        view(sol.u, 1:(sol.alg.num_degree + 1)),
        vcat(
            one(eltype(sol.u)),
            view(sol.u, (sol.alg.num_degree + 2):(length(sol.u)))
        )
    )
    return rpoly.(x)
end
