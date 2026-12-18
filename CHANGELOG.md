# v0.1.10 (Upcoming Release)


# v0.1.9 

- Fix `eive` and `meive`: the auxiliary regression of `dirtyx` on the binary proxies had no
  intercept, unlike the original R implementation (`lm.fit(cbind(1, m), dirtyx)`). The
  estimators were therefore not location equivariant: shifting `dirtyx` changed the slope,
  and for data with a large mean (e.g. blood pressure around 140) the slope was strongly
  biased towards zero. The auxiliary regression now includes an intercept. Results change
  slightly even for centred data.

# v0.1.8 

- Implement corrected least squares for linear models with a supplied
  measurement-error covariance matrix.
- Fix SIMEX extrapolation: the rational extrapolant was fitted by Newton's method
  from a random starting point and occasionally produced extreme estimates.
  `extrapolate` and `simex` now take `method = :quadratic` (default), `:linear` or
  `:nonlinear`; the nonlinear (rational) fit is deterministic and has no pole in
  [-1, max(λ)], falling back to the quadratic extrapolant (with `converged = false`)
  when it is not identified. **The default changed from the rational to the quadratic
  extrapolant.**
- SIMEX functions accept an `rng` keyword argument for reproducible results;
  `simex_single_iteration` now returns a `Vector` instead of a `1 × p` matrix.
- Fix `cga` not terminating for some population sizes (e.g. 20, 30, 70) because
  floating-point drift left probabilities at ~1e-17 instead of exactly 0 or 1.
- Fix `meive` throwing `UndefVarError` when `otherx` is given.
- Fix `dd` moment corrections: each column is now corrected by its own variance and
  covariance with `y`; previously a scalar average over all columns was used, which
  made the estimator inconsistent with more than one regressor.
- `iv` throws `ArgumentError` instead of returning an error `String`, and solves
  linear systems instead of forming explicit inverses.
- `orthogonal_regression` starts from the OLS estimates instead of random values.
- Remove unused `bitoptimizer.jl`.

# v0.1.7

- Implement IV (Instrumental Variables) regression estimator
- Implement DD (Dagenais and Dagenais, 1997) moments estimator
- Update documentation
- Introduce Union types for better error handling
- Implement in-place vector mutations rather than creating and copying new vectors

# v0.1.6

- Implement SIMEX (Simulation Extrapolation)

# v0.1.5 

- Implement Deming Regression

# v0.1.4

- Implement orthogonal regression


# v0.1.3

- Update documentation
- Add new reference to docstrings 


# v0.1.2

- Update documentation
- Refactor the optimizer
- Redefine types



# v0.1.1

- Add multivariate case (more than one response variables for additional info)
- Add basic documentation 
- Add continous integration to repository
- Add custom RNG for stochastic methods



# v0.1.0 

- Initial release, main functionality
