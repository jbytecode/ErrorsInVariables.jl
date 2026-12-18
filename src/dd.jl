module DD


export dd 

import Statistics: mean

"""
    dd(xmat::Matrix, yvec::Vector)::Matrix

Computes the higher-moment instruments of Dagenais and Dagenais (1997) for a linear
regression model with errors in the variables.

# Description

Let `x` be the `n × K` matrix of the regressors (without the intercept column) and `y`
the response, both in deviations from their means. Let ``s_{jj}`` be the sample variance
of column ``j``, ``s_{jy}`` its sample covariance with `y` and ``s_{yy}`` the sample
variance of `y` (all with denominator `n`). The returned matrix is
`[z1 z2 z3 z4 z5 z6 z7]` where, column-wise for ``j = 1, …, K``,

- ``z_1 = x_j^2``
- ``z_2 = x_j y``
- ``z_3 = y^2``
- ``z_4 = x_j^3 - 3 x_j s_{jj}``
- ``z_5 = x_j^2 y - 2 x_j s_{jy} - y s_{jj}``
- ``z_6 = x_j y^2 - x_j s_{yy} - 2 y s_{jy}``
- ``z_7 = y^3 - 3 y s_{yy}``

(products are element-wise). The result has `5K + 2` columns and is meant to be used as
the instrument matrix of `iv`.

# Example

```julia
Z = dd(hcat(dirtyx, otherx), y)
betas = iv(hcat(ones(n), dirtyx, otherx), y, Z)
```

# Reference

- Dagenais, Marcel G., and Denyse L. Dagenais. "Higher moment estimators for linear regression models with errors in the variables." 
Journal of Econometrics 76.1-2 (1997): 193-221.
"""
function dd(xmat::Matrix, yvec::Vector)::Matrix 

    n, p = size(xmat)

    length(yvec) == n || throw(ArgumentError("xmat and yvec must have the same number of observations"))

    x = xmat .- mean(xmat, dims = 1)

    y = yvec .- mean(yvec)

    # 1 × p row vectors of the sample variances of the columns of x and of
    # their covariances with y. The corrections are column-specific: each 
    # column must be adjusted by its own moments, not by an average over 
    # all columns.
    sxx = sum(x .^ 2, dims = 1) ./ n

    sxy = (y' * x) ./ n

    syy = sum(y .^ 2) / n

    z1 = x .* x 

    z2 = x .* y 

    z3 = y .* y

    z4 = x .* x .* x .- 3 .* x .* sxx

    z5 = x .* x .* y .- 2 .* x .* sxy .- y .* sxx

    z6 = x .* y .* y .- x .* syy .- 2 .* y .* sxy

    z7 = y .* y .* y .- 3 .* y .* syy

    return hcat(z1, z2, z3, z4, z5, z6, z7)

end 

end # End of module DD
