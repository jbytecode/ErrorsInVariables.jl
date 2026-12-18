using Test
using ErrorsInVariables
import Random

@testset "IV Estimator" verbose=true begin 

    @testset "OLS Test" verbose = true begin

        # Test case 1: Simple OLS regression
        # When the instrument matrix is the same as the predictor matrix
        # and the response variable is a linear function of the predictors
        # then the IV estimator should return the same coefficients as OLS.

        X = [1.0 1.0; 1.0 2.0; 1.0 3.0; 1.0 4.0; 1.0 5.0]
        Z = X 
        y = [2.0, 4.0, 6.0, 8.0, 10.0]

        expected_betas = [0.0, 2.0]

        ivbetas = iv(X, y, Z)

        @test ivbetas isa Vector

        @test length(ivbetas) == 2

        @test isapprox(ivbetas[1], expected_betas[1], atol=1e-5)

        @test isapprox(ivbetas[2], expected_betas[2], atol=1e-5)
    end

    @testset "Rank of Z is less than Rank of X" verbose = true begin

        # Test case 2: Z is rank deficient
        # When there are fewer instruments than predictors, the IV estimator should throw.

        X = [1.0 1.0 5; 1.0 2.0 5; 1.0 3.0 6; 1.0 4.0 10; 1.0 5.0 8]
        Z = [
            1.0 1.0;
            1.0 2.0;
            1.0 3.0;
            1.0 4.0;
            1.0 4.0
        ]
        y = [2.0, 4.0, 6.0, 8.0, 10.0]

        @test_throws ArgumentError iv(X, y, Z)
    end

    @testset "Dimension mismatch" verbose = true begin
        X = [1.0 1.0; 1.0 2.0; 1.0 3.0]
        Z = X
        @test_throws ArgumentError iv(X, [1.0, 2.0], Z)
        @test_throws ArgumentError iv(X, [1.0, 2.0, 3.0], Z[1:2, :])
    end

    @testset "2SLS matches the textbook formula" verbose = true begin
        rng = Random.MersenneTwister(42)
        n = 50
        Z = hcat(ones(n), randn(rng, n, 3))
        X = hcat(ones(n), Z[:, 2] .+ Z[:, 3] .+ randn(rng, n))
        y = X * [1.0, 2.0] .+ randn(rng, n)

        PZ = Z * inv(Z' * Z) * Z'
        expected = inv(X' * PZ * X) * X' * PZ * y

        @test isapprox(iv(X, y, Z), expected, atol=1e-8)
    end
end

    