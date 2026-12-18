using Test, Random 
using ErrorsInVariables
using ErrorsInVariables.SimulationExtrapolation

@testset "Simex" verbose = true begin

    @testset "Simex Single Iteration for λ = 0" begin

        eps = 0.0001

        x = Float64[1 1; 1 2; 1 3; 1 4; 1 5]
        y = Float64[1, 2, 3, 4, 5]

        λ = 0.0

        errorvarindex = 2

        errvariance = 1.0

        betameans = simex_single_iteration(x, y, λ, errorvarindex, errvariance, numsims=1000, rng=Random.MersenneTwister(99))

        olsresult = x \ y

        @test isapprox(betameans[1], olsresult[1], atol=eps)
        @test isapprox(betameans[2], olsresult[2], atol=eps)

    end



    @testset "Simex Single Iteration for λ = 0.5" begin

        x = Float64[1 1; 1 2; 1 3; 1 4; 1 5]
        y = Float64[1, 2, 3, 4, 5]

        λ = 0.1

        errorvarindex = 2

        errvariance = 1.0

        betameans = simex_single_iteration(x, y, λ, errorvarindex, errvariance, numsims=1000, rng=Random.MersenneTwister(99))

        olsresult = x \ y

        @test betameans[1] != olsresult[1]
        @test betameans[2] != olsresult[2]

    end


    @testset "Simex Multiple iterations for several λ values" begin

        eps = 0.0001


        x = Float64[1 1; 1 2; 1 3; 1 4; 1 5]
        y = Float64[2, 4, 6, 8, 10]


        errorvarindex = 2

        errvariance = 1.0

        lambdas = [i / 8 for i in 0:16]

        result = simex_multiple_iterations(x, y, lambdas, errorvarindex, errvariance, numsims=1000, rng=Random.MersenneTwister(99))

        olsresult = x \ y

        @test isapprox(result[1, 1], olsresult[1], atol=eps)
        @test isapprox(result[1, 2], olsresult[2], atol=eps)

        @test result isa Matrix

        @test size(result) == (length(lambdas), 2)
    end


    @testset "Extrapolants are exact on their own model" begin

        lambdas = [i / 8 for i in 0:16]

        # Linear: β(λ) = 3 - 0.5λ  => β(-1) = 3.5
        betas = hcat(zeros(length(lambdas)), 3.0 .- 0.5 .* lambdas)
        @test isapprox(extrapolate(lambdas, betas, 2, method = :linear), 3.5, atol = 1e-10)

        # Quadratic: β(λ) = 2 - λ + 0.25λ²  => β(-1) = 3.25
        betas = hcat(zeros(length(lambdas)), 2.0 .- lambdas .+ 0.25 .* lambdas .^ 2)
        @test isapprox(extrapolate(lambdas, betas, 2, method = :quadratic), 3.25, atol = 1e-10)
        @test isapprox(extrapolate(lambdas, betas, 2), 3.25, atol = 1e-10)

        # Rational: β(λ) = 1 + 8 / (3 + λ)  => β(-1) = 5
        betas = hcat(zeros(length(lambdas)), 1.0 .+ 8.0 ./ (3.0 .+ lambdas))
        @test isapprox(extrapolate(lambdas, betas, 2, method = :nonlinear), 5.0, atol = 1e-4)

        @test_throws ArgumentError extrapolate(lambdas, betas, 2, method = :cubic)
    end


    @testset "Nonlinear extrapolation is deterministic and bounded" begin

        # The attenuation curve of the naive slope is β σx² / (σx² + (1 + λ) σδ²),
        # which is exactly rational in λ.
        lambdas = [i / 8 for i in 0:16]
        σx2, σδ2, β = 7.0, 3.0, 5.0
        betas = hcat(zeros(length(lambdas)), β * σx2 ./ (σx2 .+ (1 .+ lambdas) .* σδ2))

        r1 = extrapolate(lambdas, betas, 2, method = :nonlinear)
        r2 = extrapolate(lambdas, betas, 2, method = :nonlinear)

        @test r1 == r2
        @test isapprox(r1, β, atol = 1e-3)
    end


    @testset "Simex is reproducible with an rng" begin

        rng = Random.MersenneTwister(1)
        n = 20
        X = hcat(ones(n), randn(rng, n))
        y = randn(rng, n)
        lambdas = [i / 4 for i in 0:8]

        r1 = simex(X, y, lambdas, 2, 1.0, numsims = 50, rng = Random.MersenneTwister(5))
        r2 = simex(X, y, lambdas, 2, 1.0, numsims = 50, rng = Random.MersenneTwister(5))

        @test r1.betas == r2.betas
        @test simex_single_iteration(X, y, 0.5, 2, 1.0, numsims = 10) isa Vector{Float64}
    end


    @testset "Nonlinear SIMEX has no extreme estimates" begin

        # The previous implementation fitted the rational extrapolant from a 
        # random starting point and occasionally produced slopes far from the truth.
        rng = Random.MersenneTwister(7)
        n = 30
        lambdas = [i / 8 for i in 0:16]
        estimates = Float64[]
        for r in 1:100
            cleanx = randn(rng, n) * sqrt(7.0)
            dirtyx = cleanx .+ randn(rng, n) * sqrt(3.0)
            y = 5.0 .+ 5.0 .* cleanx .+ randn(rng, n) * sqrt(5.0)
            res = simex(hcat(ones(n), dirtyx), y, lambdas, 2, 3.0, 
                        numsims = 200, method = :nonlinear, rng = Random.MersenneTwister(r))
            push!(estimates, res.betas[2])
        end
        @test all(isfinite, estimates)
        @test abs(sum(estimates) / length(estimates) - 5.0) < 0.5
    end


    @testset "Simple Model Extrapolation" verbose = true begin

        eps = 0.0001

        rng = Random.MersenneTwister(1234)
    
        n = 30
    
        deltax = randn(rng, n) * sqrt(3.0)
    
        cleanx = randn(rng, n) * sqrt(7.0)
    
        e = randn(rng, n) * sqrt(5.0)
    
        y = 20.0 .+ 10.0 .* cleanx .+ e
    
        dirtyx = cleanx .+ deltax
    
        Xd = hcat(ones(n), dirtyx)
        Xc = hcat(ones(n), cleanx)
        dirtybetas = Xd \ y
        cleanbetas = Xc \ y
    
        errorvarindex = 2

        # We assume that the error in the x variable is 3.0
        # Because of the data generating process is known here.
        errvariance = 3.0

        lambdas = [i / 8 for i in 0:16]

        betamatrix = simex_multiple_iterations(Xd, y, lambdas, errorvarindex, 
                                                errvariance, numsims=10000, rng=Random.MersenneTwister(99))

        # Extrapolate for λ = -1
        result = extrapolate(lambdas, betamatrix, errorvarindex)

        @test isapprox(result, 8, atol=1)
     
    end


    @testset "Simex Simple Model (20 + 10x)" verbose = true begin

        rng = Random.MersenneTwister(1234)
    
        n = 30
    
        deltax = randn(rng, n) * sqrt(3.0)
    
        cleanx = randn(rng, n) * sqrt(7.0)
    
        e = randn(rng, n) * sqrt(5.0)
    
        y = 20.0 .+ 10.0 .* cleanx .+ e
    
        dirtyx = cleanx .+ deltax
    
        Xd = hcat(ones(n), dirtyx)
        Xc = hcat(ones(n), cleanx)
        dirtybetas = Xd \ y
        cleanbetas = Xc \ y
    
        lambdas = [i / 8 for i in 0:16]
        errvarindex = 2
        errvariance = 3.0
        result = simex(Xd, y, lambdas, errvarindex, errvariance, numsims=10000, rng=Random.MersenneTwister(99))

    
        dist_clean_and_real = euclidean(cleanbetas, [20.0, 10.0])
        dist_dirty_and_real = euclidean(dirtybetas, [20.0, 10.0])
        dist_eive_and_real = euclidean(result.betas, [20.0, 10.0])
    
    
        @test result isa EiveResult
        @test dist_clean_and_real < dist_dirty_and_real
        @test dist_eive_and_real < dist_dirty_and_real
    
    end
    
    
end