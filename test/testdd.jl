using Test 
using ErrorsInVariables
using Random


@testset "DD estimator" verbose=true begin 

    @testset "Simple Example" verbose=true begin 

        eps = 0.0001

        rng = Random.MersenneTwister(1234)

        n = 30

        deltax = randn(rng, n) * sqrt(3.0)

        cleanx = randn(rng, n) * sqrt(7.0)
        cleanx2 = randn(rng, n) * sqrt(7.0)
        cleanx3 = randn(rng, n) * sqrt(7.0)

        e = randn(rng, n) * sqrt(5.0)

        y = 20.0 .+ 10.0 .* cleanx .+ 15.0 .* cleanx2 .+ 13.0 .* cleanx3 .+ e

        dirtyx = cleanx .+ deltax

        Xd = hcat(ones(n), dirtyx, cleanx2, cleanx3)
        Xc = hcat(ones(n), cleanx, cleanx2, cleanx3)

        dirtybetas = Xd \ y

        cleanbetas = Xc \ y

        Z = dd(hcat(dirtyx, cleanx2, cleanx3), y)

        result = iv(Xd, y, Z)

        @test result isa Vector
        
        # Regression snapshot. These values changed in v0.1.8 when the moment
        # corrections were made column-specific (previously a scalar average
        # over all columns was used, which made the estimator inconsistent).
        # Note that x* is normal here, so DD is only weakly identified.
        expected_dd_betas = [17.277038596386994, 5.603496046950274, 15.48080726136399, 11.821664992962138]

        for i in eachindex(expected_dd_betas)
            @test isapprox(result[i], expected_dd_betas[i], atol=eps)
        end

    end 
@testset "Moment corrections are column-specific" verbose=true begin
        # The instruments of each regressor must depend only on that regressor 
        # (and y): stacking columns must give the same blocks as one-column calls.
        rng = Random.MersenneTwister(99)
        n = 40
        x1 = randn(rng, n) * 1.0
        x2 = randn(rng, n) * 3.0
        y = randn(rng, n)

        Zboth = dd(hcat(x1, x2), y)
        Z1 = dd(reshape(x1, n, 1), y)
        Z2 = dd(reshape(x2, n, 1), y)

        @test size(Zboth) == (n, 5 * 2 + 2)

        # Column layout: z1 (2), z2 (2), z3 (1), z4 (2), z5 (2), z6 (2), z7 (1)
        # Single-column layout: z1, z2, z3, z4, z5, z6, z7
        for (both, single) in ((1, 1), (3, 2), (6, 4), (8, 5), (10, 6))
            @test isapprox(Zboth[:, both], Z1[:, single], atol=1e-12)
            @test isapprox(Zboth[:, both + 1], Z2[:, single], atol=1e-12)
        end
        @test isapprox(Zboth[:, 5], Z1[:, 3], atol=1e-12)
        @test isapprox(Zboth[:, 12], Z1[:, 7], atol=1e-12)

        # Hand-computed z4 and z5 for one column
        xc = x2 .- sum(x2) / n
        yc = y .- sum(y) / n
        sxx = sum(xc .^ 2) / n
        sxy = sum(xc .* yc) / n
        @test isapprox(Z2[:, 4], xc .^ 3 .- 3 .* xc .* sxx, atol=1e-12)
        @test isapprox(Z2[:, 5], xc .^ 2 .* yc .- 2 .* xc .* sxy .- yc .* sxx, atol=1e-12)
    end
    @testset "Consistent with skewed regressors of different scales" verbose=true begin
        # Higher-moment estimators are identified when x* is not normal.
        # With the previous (scalar-averaged) corrections the slope converged
        # to about 1.76 instead of 2 in this design.
        rng = Random.MersenneTwister(3)
        n = 20_000
        xs1 = (randn(rng, n) .^ 2 .- 1) .* 2.0
        xs2 = (randn(rng, n) .^ 2 .- 1) .* 0.3
        x1 = xs1 .+ randn(rng, n) * 1.5
        y = 1.0 .+ 2.0 .* xs1 .+ 3.0 .* xs2 .+ randn(rng, n)
        X = hcat(ones(n), x1, xs2)

        Z = hcat(ones(n), xs2, dd(hcat(x1, xs2), y))
        betas = iv(X, y, Z)

        @test abs(betas[2] - 2.0) < 0.05
        @test abs((X \ y)[2] - 2.0) > 0.3
    end
end
