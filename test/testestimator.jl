using Test
using ErrorsInVariables
import Random

@testset "CGA Estimator" verbose = true begin

    @testset "Simple Model" begin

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

        result = eive(dirtyx=dirtyx, y=y, otherx=nothing, popsize=100, numdummies=10)

        dist_clean_and_real = euclidean(cleanbetas, [20.0, 10.0])
        dist_dirty_and_real = euclidean(dirtybetas, [20.0, 10.0])
        dist_eive_and_real = euclidean(result.betas, [20.0, 10.0])

        @test result isa EiveResult
        @test dist_clean_and_real < dist_dirty_and_real
        @test dist_eive_and_real < dist_dirty_and_real

    end




    @testset "Multiple regression (2 variables)" begin

        rng = Random.MersenneTwister(1234)

        n = 30

        deltax = randn(rng, n) * sqrt(3.0)

        cleanx = randn(rng, n) * sqrt(7.0)
        cleanx2 = randn(rng, n) * sqrt(7.0)

        e = randn(rng, n) * sqrt(5.0)

        y = 20.0 .+ 10.0 .* cleanx .+ 15.0 .* cleanx2 .+ e

        dirtyx = cleanx .+ deltax

        Xd = hcat(ones(n), dirtyx, cleanx2)
        Xc = hcat(ones(n), cleanx, cleanx2)
        dirtybetas = Xd \ y
        cleanbetas = Xc \ y

        result = eive(dirtyx=dirtyx, y=y, otherx=cleanx2, popsize=100, numdummies=10)

        dist_clean_and_real = euclidean(cleanbetas, [20.0, 10.0, 15.0])
        dist_dirty_and_real = euclidean(dirtybetas, [20.0, 10.0, 15.0])
        dist_eive_and_real = euclidean(result.betas, [20.0, 10.0, 15.0])

        @test result isa EiveResult
        @test dist_clean_and_real < dist_dirty_and_real
        @test dist_eive_and_real < dist_dirty_and_real

    end




    @testset "Multiple regression (3 variables)" begin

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

        result = eive(
            dirtyx=dirtyx,
            y=y,
            otherx=hcat(cleanx2, cleanx3),
            popsize=100,
            numdummies=10,
        )

        dist_clean_and_real = euclidean(cleanbetas, [20.0, 10.0, 15.0, 13.0])
        dist_dirty_and_real = euclidean(dirtybetas, [20.0, 10.0, 15.0, 13.0])
        dist_eive_and_real = euclidean(result.betas, [20.0, 10.0, 15.0, 13.0])

        @test result isa EiveResult
        @test dist_clean_and_real < dist_dirty_and_real
        @test dist_eive_and_real < dist_dirty_and_real

        #@info cleanbetas
        #@info dirtybetas
        #@info result
    end


    @testset "Location equivariance" begin
        # Shifting dirtyx (and y) must shift the intercept only. The auxiliary
        # regression contains an intercept, so the CGA sees identical costs and,
        # with the same seed, returns the same slope.
        rng = Random.MersenneTwister(42)
        n = 40
        cleanx = randn(rng, n) * sqrt(7.0)
        otherx = randn(rng, n)
        dirtyx = cleanx .+ randn(rng, n) * sqrt(3.0)
        y = 5.0 .+ 5.0 .* cleanx .+ 2.0 .* otherx .+ randn(rng, n) * sqrt(5.0)

        a = eive(dirtyx = dirtyx, y = y, otherx = nothing, rng = Random.MersenneTwister(1))
        b = eive(dirtyx = dirtyx .+ 100.0, y = y .+ 50.0, otherx = nothing, rng = Random.MersenneTwister(1))
        @test isapprox(a.betas[2], b.betas[2]; atol = 1e-6)
        @test isapprox(b.betas[1], a.betas[1] + 50.0 - 100.0 * a.betas[2]; atol = 1e-6)

        a = eive(dirtyx = dirtyx, y = y, otherx = otherx, rng = Random.MersenneTwister(1))
        b = eive(dirtyx = dirtyx .+ 100.0, y = y, otherx = otherx, rng = Random.MersenneTwister(1))
        @test isapprox(a.betas[2:3], b.betas[2:3]; atol = 1e-6)

        # A large mean must not distort the slope (true slope 5).
        slopes = [eive(dirtyx = (cleanx .+ randn(rng, n) * sqrt(3.0)) .+ 100.0,
                       y = 5.0 .+ 5.0 .* cleanx .+ randn(rng, n) * sqrt(5.0),
                       otherx = nothing, rng = Random.MersenneTwister(r)).betas[2] for r in 1:5]
        @test all(s -> 3.5 < s < 6.5, slopes)
    end

end
