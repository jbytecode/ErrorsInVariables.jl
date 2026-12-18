using Test
using ErrorsInVariables

import Random: MersenneTwister


@testset "The Compact Genetic Algorithm" verbose = true begin

    @testset "sample" begin

        rng = MersenneTwister(0)

        @testset "sample full of ones" begin
            @test cgasample([1, 1, 1, 1, 1], rng) == [1, 1, 1, 1, 1]
        end

        @testset "sample full of zeros" begin
            @test cgasample([0, 0, 0, 0, 0], rng) == [0, 0, 0, 0, 0]
        end

        @testset "sample with half ones" begin
            smp = cgasample([0.5, 0.5, 0.5, 0.5, 0.5], rng)
            for element in smp
                @test (element >= 0.0) || (element <= 1.0)
            end
        end
    end

    @testset "converged" begin
        @test converged([1.0, 1.0, 0.0]) == true
        @test converged([1.0, 1.0, 1.0]) == true
        @test converged([0.0, 1.0, 0.0]) == true
        @test converged([0.0, 0.0, 0.0]) == true
        @test converged([1.0, 1.0, 0.1]) == false
    end

    @testset "cga" begin
        function f(bits)
            return sum(bits)
        end

        result = cga(chsize=10, costfunction=f, popsize=100)

        for element in result
            @test element == 0
        end
    end


@testset "probabilities reach the boundaries exactly" begin
        # 0.5 - 15 * (1/30) is 1.4e-17 in floating point, not 0.0.
        # Without snapping, such a probability is almost never updated
        # again and cga() does not terminate for popsize = 30.
        for popsize in (20, 30, 70)
            mutation = 1.0 / popsize
            probs = [0.5]
            for _ in 1:(popsize ÷ 2 + 1)
                ErrorsInVariables.CGA.cgaupdate!(probs, [0], [1], mutation)
            end
            @test probs[1] == 0.0

            probs = [0.5]
            for _ in 1:(popsize ÷ 2 + 1)
                ErrorsInVariables.CGA.cgaupdate!(probs, [1], [0], mutation)
            end
            @test probs[1] == 1.0
        end
    end

    @testset "cga terminates for several population sizes" begin
        f(bits) = sum(bits)
        for popsize in (20, 30, 50, 70, 100)
            result = cga(chsize = 30, costfunction = f, popsize = popsize, rng = MersenneTwister(1))
            @test length(result) == 30
        end
    end

end
