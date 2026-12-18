module IV

export iv


"""
    iv(X::Matrix, y::Vector, Z::Matrix)::Vector{Float64}

Computes the Instrumental Variable (IV) estimator for a linear regression model.

# Description

If the number of instruments is equal to the number of predictors, the IV estimator is 
```math
\\hat{\\beta} = (Z^\\top X)^{-1} Z^\\top y.
```
If the number of instruments is greater than the number of predictors, the two-stage 
least squares (2SLS) estimator is used:
```math
\\hat{\\beta} = (X^\\top P_Z X)^{-1} X^\\top P_Z y, \\quad P_Z = Z (Z^\\top Z)^{-1} Z^\\top.
```
Linear systems are solved with factorizations rather than explicit matrix inverses.

# Throws

- `ArgumentError` if `X`, `y` and `Z` do not have the same number of rows, or if the
  number of instruments is less than the number of predictors.
"""
function iv(X::Matrix, y::Vector, Z::Matrix)::Vector{Float64}

    n = size(X, 1)

    (length(y) == n && size(Z, 1) == n) ||
        throw(ArgumentError("X, y and Z must have the same number of observations"))

    numberofinstruments = size(Z, 2)
    
    numberofpredictors = size(X, 2)

    if numberofinstruments < numberofpredictors 
        throw(ArgumentError("Number of instruments ($numberofinstruments) must be greater than or equal to the number of predictors ($numberofpredictors)."))
    end

    if numberofinstruments == numberofpredictors
        return (Z' * X) \ (Z' * y)
    else
        # First stage: fitted values of X from the instruments, Xhat = P_Z X
        Xhat = Z * (Z \ X)
        # Second stage
        return (Xhat' * X) \ (Xhat' * y)
    end

end

end # end of module IV
