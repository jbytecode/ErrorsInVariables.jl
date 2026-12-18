module SimulationExtrapolation

using Optim
import Random: AbstractRNG, default_rng, randn!


import ..SimpleEiveResult

export simex
export simex_single_iteration
export simex_multiple_iterations
export extrapolate


const EXTRAPOLATION_METHODS = (:quadratic, :linear, :nonlinear)


"""
    simex_single_iteration(
        X::Matrix,
        y::Vector,
        λ::Float64,
        errorvarindex::Int,
        errvariance::Float64;
        numsims::Int = 1000,
        rng::AbstractRNG = Random.default_rng())::Vector{Float64}

# Description

This function performs a single iteration of the Simulation Extrapolation (SIMEX) method.

# Arguments

- `X::Matrix`: A matrix of the independent variables.
- `y::Vector`: A vector of the dependent variable.
- `λ::Float64`: The value of the parameter λ.
- `errorvarindex::Int`: The index of the error variable in the X matrix.
- `errvariance::Float64`: The variance of the error variable.
- `numsims::Int = 1000`: The number of simulations to run.
- `rng::AbstractRNG`: Random number generator used for the pseudo-errors (optional).

# Returns

- `Vector{Float64}`: The average of the estimated parameters over `numsims` simulations.
"""
function simex_single_iteration(X::Matrix,
                                y::Vector,
                                λ::Float64,
                                errorvarindex::Int,
                                errvariance::Float64;
                                numsims::Int = 1000,
                                rng::AbstractRNG = default_rng())::Vector{Float64}

    n, p = size(X)

    if errorvarindex > p
        throw(ArgumentError("errorvarindex must be less than or equal to the number of columns in X"))
    end

    if errvariance < 0
        throw(ArgumentError("errvariance must be non-negative"))
    end

    if λ < 0
        throw(ArgumentError("λ must be non-negative"))
    end

    betasums = zeros(Float64, p)

    XTemp = Matrix{Float64}(X)

    error = Vector{Float64}(undef, n)

    part = sqrt(λ) * sqrt(errvariance)

    for _ in 1:numsims
        randn!(rng, error)

        XTemp[:, errorvarindex] .= X[:, errorvarindex] .+ part .* error

        betasums .+= XTemp \ y
    end

    return betasums ./ numsims
end


"""
    simex_multiple_iterations(
        X::Matrix,
        y::Vector,
        λ::Vector,
        errorvarindex::Int,
        errvariance::Float64;
        numsims::Int = 1000,
        rng::AbstractRNG = Random.default_rng()
    )::Matrix

# Description

This function performs multiple iterations of the Simulation Extrapolation (SIMEX) method.

# Arguments

- `X::Matrix`: A matrix of the independent variables.
- `y::Vector`: A vector of the dependent variable.
- `λ::Vector`: A vector of the values of the parameter λ.
- `errorvarindex::Int`: The index of the error variable in the X matrix.
- `errvariance::Float64`: The variance of the error variable.
- `numsims::Int = 1000`: The number of simulations to run.
- `rng::AbstractRNG`: Random number generator used for the pseudo-errors (optional).

# Returns

- `Matrix`: A matrix of the estimated parameters of the model. Row `i` holds the
  estimates for `λ[i]`.

"""
function simex_multiple_iterations(X::Matrix,
    y::Vector,
    λ::Vector,
    errorvarindex::Int,
    errvariance::Float64;
    numsims::Int = 1000,
    rng::AbstractRNG = default_rng())::Matrix{Float64}

    n, p = size(X)

    if errorvarindex > p
        throw(ArgumentError("errorvarindex must be less than or equal to the number of columns in X"))
    end

    if errvariance < 0
        throw(ArgumentError("errvariance must be non-negative"))
    end

    nlambdas = length(λ)

    lambdaresults = zeros(nlambdas, p)

    for i in 1:nlambdas
        lambdaresults[i, :] = simex_single_iteration(X, y, Float64(λ[i]), errorvarindex,
                                                     errvariance, numsims = numsims, rng = rng)
    end

    return lambdaresults
end


# Least squares fit of y = a + b / (c + λ) for a fixed c.
# Returns (a, b, rss).
function _rational_fit_fixed_c(λ::Vector{Float64}, y::Vector{Float64}, c::Float64)
    A = hcat(ones(length(λ)), 1.0 ./ (c .+ λ))
    ab = A \ y
    rss = sum((y .- A * ab) .^ 2)
    return ab[1], ab[2], rss
end


# Fits the rational extrapolant y = a + b / (c + λ) by variable projection:
# for a fixed c the model is linear in (a, b), so the residual sum of squares
# is profiled over c only. c is restricted to c > 1 so that the extrapolant
# has no pole in [-1, max(λ)]. The search is deterministic.
# Returns (extrapolated value at λ = -1, converged::Bool).
function _rational_extrapolate(λ::Vector{Float64}, y::Vector{Float64})::Tuple{Float64, Bool}
    # Search over log(c - 1) to cover several orders of magnitude.
    lower, upper = log(1e-4), log(1e6)
    profile(t) = _rational_fit_fixed_c(λ, y, 1.0 + exp(t))[3]
    result = Optim.optimize(profile, lower, upper, Optim.Brent())
    t = Optim.minimizer(result)
    c = 1.0 + exp(t)
    a, b, _ = _rational_fit_fixed_c(λ, y, c)
    # A minimizer on the boundary means the rational model is not identified
    # by the data: report non-convergence so the caller can fall back.
    tol = 1e-3 * (upper - lower)
    interior = (t - lower > tol) && (upper - t > tol)
    return a + b / (c - 1.0), Optim.converged(result) && interior
end


"""
    extrapolate(λ::Vector, betas::Matrix, errorvarindex::Int; method::Symbol = :quadratic)::Float64

# Description

This function extrapolates the results of the Simulation Extrapolation (SIMEX) method to
the value of the parameter λ = -1.

# Arguments

- `λ::Vector`: A vector of the values of the parameter λ.
- `betas::Matrix`: A matrix of the estimated parameters for each value of λ.
- `errorvarindex::Int`: The index of the error variable in the X matrix.
- `method::Symbol`: Extrapolation function. One of
    - `:quadratic` (default): β(λ) = a + bλ + cλ², fitted by least squares.
    - `:linear`: β(λ) = a + bλ, fitted by least squares.
    - `:nonlinear`: the rational extrapolant β(λ) = a + b / (c + λ) of Cook and Stefanski (1994),
      fitted deterministically by profiling the residual sum of squares over `c` (with `c > 1`, so
      that there is no pole in [-1, max(λ)]). If this fit is not identified by the data, the
      quadratic extrapolant is used instead.

# Returns

- `Float64`: The extrapolated value of the parameter.

# References

- Cook, John R., and Leonard A. Stefanski. "Simulation-extrapolation estimation in parametric
measurement error models." Journal of the American Statistical association 89.428 (1994): 1314-1328.
"""
function extrapolate(λ::Vector, betas::Matrix, errorvarindex::Int; method::Symbol = :quadratic)::Float64
    return _extrapolate(λ, betas, errorvarindex, method)[1]
end


function _extrapolate(λ::Vector, betas::Matrix, errorvarindex::Int, method::Symbol)::Tuple{Float64, Bool}

    method in EXTRAPOLATION_METHODS ||
        throw(ArgumentError("method must be one of $(EXTRAPOLATION_METHODS)"))

    x = Vector{Float64}(λ)
    y = Vector{Float64}(betas[:, errorvarindex])

    if method == :linear
        length(unique(x)) >= 2 || throw(ArgumentError("linear extrapolation needs at least 2 distinct λ values"))
        coefs = hcat(ones(length(x)), x) \ y
        return coefs[1] - coefs[2], true
    end

    length(unique(x)) >= 3 || throw(ArgumentError("$(method) extrapolation needs at least 3 distinct λ values"))

    quadcoefs = hcat(ones(length(x)), x, x .^ 2) \ y
    quadratic = quadcoefs[1] - quadcoefs[2] + quadcoefs[3]

    if method == :quadratic
        return quadratic, true
    end

    value, ok = _rational_extrapolate(x, y)
    if ok && isfinite(value)
        return value, true
    else
        return quadratic, false
    end
end


"""
    simex(
    X::Matrix,
    y::Vector,
    λ::Vector,
    errorvarindex::Int,
    errvariance::Float64;
    numsims::Int = 1000,
    method::Symbol = :quadratic,
    rng::AbstractRNG = Random.default_rng())::SimpleEiveResult

# Description

This function implements the Simulation Extrapolation (SIMEX) method.
Additional measurement error with variance `λ * errvariance` is added to the
erroneous column for each value of `λ`, the naive estimates are averaged over
`numsims` simulations, and the coefficient of the erroneous variable is extrapolated
back to `λ = -1`. The remaining coefficients are then estimated by regressing
`y - X[:, errorvarindex] * β̂` on the other columns of `X`.

# Arguments

- `X::Matrix`: A matrix of the independent variables.
- `y::Vector`: A vector of the dependent variable.
- `λ::Vector`: A vector of the values of the parameter λ. Should include 0.
- `errorvarindex::Int`: The index of the error variable in the X matrix.
- `errvariance::Float64`: The variance of the error variable.
- `numsims::Int = 1000`: The number of simulations to run.
- `method::Symbol = :quadratic`: Extrapolation function, see `extrapolate`.
- `rng::AbstractRNG`: Random number generator used for the pseudo-errors (optional).

# Returns

- `SimpleEiveResult`: An object that contains the estimated parameters of the model.
  `converged` is `false` only if the `:nonlinear` extrapolant could not be fitted and
  the quadratic extrapolant was used instead.

# References

- Cook, John R., and Leonard A. Stefanski. "Simulation-extrapolation estimation in parametric
measurement error models." Journal of the American Statistical association 89.428 (1994): 1314-1328.
"""
function simex(X::Matrix,
    y::Vector,
    λ::Vector,
    errorvarindex::Int,
    errvariance::Float64;
    numsims::Int = 1000,
    method::Symbol = :quadratic,
    rng::AbstractRNG = default_rng())::SimpleEiveResult

    n, p = size(X)

    betamatrix = simex_multiple_iterations(X, y, λ, errorvarindex,
                                           errvariance, numsims = numsims, rng = rng)

    # Extrapolate for λ = -1
    correctedbeta, ok = _extrapolate(λ, betamatrix, errorvarindex, method)

    # Remove the effect of the error variable from y vector
    newy = y - X[:, errorvarindex] * correctedbeta

    # Regress newy to X matrix but without the error variable
    otherindices = setdiff(1:p, errorvarindex)

    result = zeros(p)
    result[errorvarindex] = correctedbeta
    if !isempty(otherindices)
        result[otherindices] = X[:, otherindices] \ newy
    end

    return SimpleEiveResult(result, ok)
end


end # end of module
