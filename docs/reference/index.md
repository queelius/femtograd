# Package index

## All functions

- [`abs(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/abs.value.md)
  : Absolute value for value objects

- [`anova(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/anova.femtofit.md)
  : Analysis of variance for femtofit models

- [`backward()`](https://queelius.github.io/femtograd/reference/backward.md)
  :

  Generic function for the Backward pass for automatic differentiation
  (finds the gradient of every sub-node in the computational graph with
  respect to `e`). In other words, it is responsible for computing the
  gradient with respect to `e`.

- [`backward(`*`<default>`*`)`](https://queelius.github.io/femtograd/reference/backward.default.md)
  : Default implementation does not propagate gradients. For instance,
  if we have a constant, then the partial of the constant is not
  meaningful.

- [`backward(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/backward.value.md)
  : Backward pass for value objects

- [`bfgs()`](https://queelius.github.io/femtograd/reference/bfgs.md) :
  BFGS quasi-Newton optimizer

- [`bootstrap`](https://queelius.github.io/femtograd/reference/bootstrap.md)
  : Bootstrap Inference

- [`bootstrap_fit()`](https://queelius.github.io/femtograd/reference/bootstrap_fit.md)
  : Bootstrap standard errors and confidence intervals

- [`bounded()`](https://queelius.github.io/femtograd/reference/bounded.md)
  : Transform to bounded interval

- [`check_convergence()`](https://queelius.github.io/femtograd/reference/check_convergence.md)
  : Check convergence diagnostics

- [`check_hessian()`](https://queelius.github.io/femtograd/reference/check_hessian.md)
  : Check Hessian properties

- [`compare()`](https://queelius.github.io/femtograd/reference/compare.md)
  : Compare multiple fitted models

- [`confint(`*`<bootstrap_result>`*`)`](https://queelius.github.io/femtograd/reference/confint.bootstrap_result.md)
  : Confidence intervals from bootstrap

- [`confint_mle()`](https://queelius.github.io/femtograd/reference/confint_mle.md)
  : Compute confidence intervals from MLE results

- [`confint_profile()`](https://queelius.github.io/femtograd/reference/confint_profile.md)
  : Profile confidence intervals

- [`cos(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/cos.value.md)
  : Cosine function for value objects

- [`diagnostics()`](https://queelius.github.io/femtograd/reference/diagnostics.md)
  : Model Diagnostics

- [`digamma(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/digamma.value.md)
  : Digamma (psi) function for value objects

- [`distributions`](https://queelius.github.io/femtograd/reference/distributions.md)
  : Log-likelihood functions for exponential family distributions

- [`div_safe()`](https://queelius.github.io/femtograd/reference/div_safe.md)
  : Safe division (handles division by zero)

- [`dof()`](https://queelius.github.io/femtograd/reference/dof.md) :
  Extract degrees of freedom from hypothesis test

- [`` `-`( ``*`<value>`*`)`](https://queelius.github.io/femtograd/reference/dot-value.md)
  : Subtraction for value objects

- [`dual`](https://queelius.github.io/femtograd/reference/dual.md) :
  dual R6 class for forward-mode automatic differentiation

- [`dual_num()`](https://queelius.github.io/femtograd/reference/dual_num.md)
  : Create a dual number

- [`exp(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/exp.value.md)
  : Exponential function for value objects

- [`exp_safe()`](https://queelius.github.io/femtograd/reference/exp_safe.md)
  : Stable exp function (with overflow protection)

- [`femtofit()`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`coef(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`vcov(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`confint(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`logLik(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`nobs(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`print(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`summary(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  [`print(`*`<summary.femtofit>`*`)`](https://queelius.github.io/femtograd/reference/femtofit.md)
  : Constructor for femtofit objects

- [`find_mle()`](https://queelius.github.io/femtograd/reference/find_mle.md)
  : Find MLE with standard errors

- [`fisher_information()`](https://queelius.github.io/femtograd/reference/fisher_information.md)
  : Compute observed Fisher information matrix

- [`fisher_scoring()`](https://queelius.github.io/femtograd/reference/fisher_scoring.md)
  : Fisher scoring optimizer

- [`fit()`](https://queelius.github.io/femtograd/reference/fit.md) : Fit
  a model via maximum likelihood

- [`fitting`](https://queelius.github.io/femtograd/reference/fitting.md)
  : Statistical model fitting with automatic differentiation

- [`get_data()`](https://queelius.github.io/femtograd/reference/get_data.md)
  [`` `get_data<-`() ``](https://queelius.github.io/femtograd/reference/get_data.md)
  : Retrieve the data stored by an object

- [`grad()`](https://queelius.github.io/femtograd/reference/grad.md) :

  Gradient of `x` with respect to `e` in `backward(e)`, e.g., dx/de.
  (applies the chain rule)

- [`grad(`*`<default>`*`)`](https://queelius.github.io/femtograd/reference/grad.default.md)
  : Default gradient is zero matrix

- [`grad(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/grad.value.md)
  :

  Gradient of a `value` object `x` with respect to `e` in `backward(e)`,
  e.g., dx/de. (applies the chain rule)

- [`gradient()`](https://queelius.github.io/femtograd/reference/gradient.md)
  : Compute gradient as a numeric vector

- [`gradient_ascent()`](https://queelius.github.io/femtograd/reference/gradient_ascent.md)
  : Gradient ascent/descent optimizer

- [`gradient_descent()`](https://queelius.github.io/femtograd/reference/gradient_descent.md)
  : Gradient descent (minimize)

- [`hessian()`](https://queelius.github.io/femtograd/reference/hessian.md)
  : Compute Hessian matrix via forward-over-reverse automatic
  differentiation

- [`hypothesis_tests`](https://queelius.github.io/femtograd/reference/hypothesis_tests.md)
  : Hypothesis Testing for Fitted Models

- [`inv_bounded()`](https://queelius.github.io/femtograd/reference/inv_bounded.md)
  : Inverse of bounded transform

- [`inv_positive()`](https://queelius.github.io/femtograd/reference/inv_positive.md)
  : Inverse of positive transform

- [`inv_probability()`](https://queelius.github.io/femtograd/reference/inv_probability.md)
  : Inverse of probability transform

- [`inverse_transforms`](https://queelius.github.io/femtograd/reference/inverse_transforms.md)
  : Inverse transforms for recovering original scale

- [`is_dual()`](https://queelius.github.io/femtograd/reference/is_dual.md)
  : Check if object is a dual number

- [`is_significant_at()`](https://queelius.github.io/femtograd/reference/is_significant_at.md)
  : Check if test is significant at given level

- [`is_value()`](https://queelius.github.io/femtograd/reference/is_value.md)
  : Check if an object is of class value

- [`lbfgs()`](https://queelius.github.io/femtograd/reference/lbfgs.md) :
  L-BFGS optimizer (limited memory BFGS)

- [`lgamma(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/lgamma.value.md)
  : Log-gamma function for value objects

- [`line_search()`](https://queelius.github.io/femtograd/reference/line_search.md)
  : Backtracking line search (Armijo condition)

- [`log(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/log.value.md)
  : Logarithm for value objects

- [`log1p(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/log1p.value.md)
  : Log(1+x) for value objects

- [`log1p_safe()`](https://queelius.github.io/femtograd/reference/log1p_safe.md)
  : Log1p with underflow protection (deprecated alias for log1p)

- [`log_safe()`](https://queelius.github.io/femtograd/reference/log_safe.md)
  : Safe logarithm (handles zeros)

- [`log_sigmoid()`](https://queelius.github.io/femtograd/reference/log_sigmoid.md)
  : Log-sigmoid (numerically stable)

- [`logit()`](https://queelius.github.io/femtograd/reference/logit.md) :
  Logit function for value objects

- [`loglik_bernoulli()`](https://queelius.github.io/femtograd/reference/loglik_bernoulli.md)
  : Bernoulli distribution log-likelihood

- [`loglik_beta()`](https://queelius.github.io/femtograd/reference/loglik_beta.md)
  : Beta distribution log-likelihood

- [`loglik_binomial()`](https://queelius.github.io/femtograd/reference/loglik_binomial.md)
  : Binomial distribution log-likelihood

- [`loglik_exponential()`](https://queelius.github.io/femtograd/reference/loglik_exponential.md)
  : Exponential distribution log-likelihood

- [`loglik_gamma()`](https://queelius.github.io/femtograd/reference/loglik_gamma.md)
  : Gamma distribution log-likelihood

- [`loglik_logistic()`](https://queelius.github.io/femtograd/reference/loglik_logistic.md)
  : Logistic regression log-likelihood (binary)

- [`loglik_negbinom()`](https://queelius.github.io/femtograd/reference/loglik_negbinom.md)
  : Negative binomial log-likelihood

- [`loglik_normal()`](https://queelius.github.io/femtograd/reference/loglik_normal.md)
  : Normal (Gaussian) log-likelihood

- [`loglik_pareto()`](https://queelius.github.io/femtograd/reference/loglik_pareto.md)
  : Pareto distribution log-likelihood

- [`loglik_poisson()`](https://queelius.github.io/femtograd/reference/loglik_poisson.md)
  : Poisson distribution log-likelihood

- [`loglik_weibull()`](https://queelius.github.io/femtograd/reference/loglik_weibull.md)
  : Weibull distribution log-likelihood

- [`logsumexp()`](https://queelius.github.io/femtograd/reference/logsumexp.md)
  : Log-Sum-Exp (numerically stable)

- [`lower_bounded()`](https://queelius.github.io/femtograd/reference/lower_bounded.md)
  : Transform to lower-bounded interval

- [`lrt()`](https://queelius.github.io/femtograd/reference/lrt.md) :
  Likelihood Ratio Test

- [`mean(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/mean.value.md)
  : Mean for value objects

- [`newton_raphson()`](https://queelius.github.io/femtograd/reference/newton_raphson.md)
  : Newton-Raphson optimizer

- [`observed_info()`](https://queelius.github.io/femtograd/reference/observed_info.md)
  : Observed Fisher information matrix

- [`optimization`](https://queelius.github.io/femtograd/reference/optimization.md)
  : Optimization routines for maximum likelihood estimation

- [`plot(`*`<profile_likelihood>`*`)`](https://queelius.github.io/femtograd/reference/plot.profile_likelihood.md)
  : Plot profile likelihood

- [`` `+`( ``*`<value>`*`)`](https://queelius.github.io/femtograd/reference/plus-.value.md)
  : Addition for value objects

- [`positive()`](https://queelius.github.io/femtograd/reference/positive.md)
  : Transform to positive values

- [`` `^`( ``*`<value>`*`)`](https://queelius.github.io/femtograd/reference/pow-.value.md)
  : Power operation for value objects.

- [`predict(`*`<femtofit>`*`)`](https://queelius.github.io/femtograd/reference/predict.femtofit.md)
  : Predictions from a fitted model

- [`primal()`](https://queelius.github.io/femtograd/reference/primal.md)
  : Extract primal from dual or return value unchanged

- [`print(`*`<anova.femtofit>`*`)`](https://queelius.github.io/femtograd/reference/print.anova.femtofit.md)
  : Print anova table for femtofit

- [`print(`*`<bootstrap_result>`*`)`](https://queelius.github.io/femtograd/reference/print.bootstrap_result.md)
  : Print method for bootstrap results

- [`print(`*`<hessian_check>`*`)`](https://queelius.github.io/femtograd/reference/print.hessian_check.md)
  [`print(`*`<convergence_check>`*`)`](https://queelius.github.io/femtograd/reference/print.hessian_check.md)
  [`print(`*`<model_diagnostics>`*`)`](https://queelius.github.io/femtograd/reference/print.hessian_check.md)
  : Print methods for diagnostic objects

- [`print(`*`<likelihood_ratio_test>`*`)`](https://queelius.github.io/femtograd/reference/print.likelihood_ratio_test.md)
  : Print method for likelihood ratio test

- [`print(`*`<model_comparison>`*`)`](https://queelius.github.io/femtograd/reference/print.model_comparison.md)
  : Print model comparison

- [`print(`*`<profile_likelihood>`*`)`](https://queelius.github.io/femtograd/reference/print.profile_likelihood.md)
  : Print method for profile likelihood

- [`print(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/print.value.md)
  : Print value object and its computational graph

- [`print(`*`<wald_test>`*`)`](https://queelius.github.io/femtograd/reference/print.wald_test.md)
  : Print method for Wald test

- [`probability()`](https://queelius.github.io/femtograd/reference/probability.md)
  : Transform to probability values

- [`profile_likelihood`](https://queelius.github.io/femtograd/reference/profile_likelihood.md)
  : Profile Likelihood

- [`profile_loglik()`](https://queelius.github.io/femtograd/reference/profile_loglik.md)
  : Compute profile likelihood for a parameter

- [`pval()`](https://queelius.github.io/femtograd/reference/pval.md) :
  Extract p-value from hypothesis test

- [`relu()`](https://queelius.github.io/femtograd/reference/relu.md) :
  ReLU activation function for value objects

- [`se()`](https://queelius.github.io/femtograd/reference/se.md) :
  Standard errors from a fitted model

- [`se_reliable()`](https://queelius.github.io/femtograd/reference/se_reliable.md)
  : Check if standard errors are reliable

- [`sigmoid()`](https://queelius.github.io/femtograd/reference/sigmoid.md)
  : Sigmoid activation function for value objects

- [`sigmoid_stable()`](https://queelius.github.io/femtograd/reference/sigmoid_stable.md)
  : Stable sigmoid function

- [`sin(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/sin.value.md)
  : Sine function for value objects

- [`` `/`( ``*`<value>`*`)`](https://queelius.github.io/femtograd/reference/slash-.value.md)
  : Division for value objects

- [`softmax()`](https://queelius.github.io/femtograd/reference/softmax.md)
  : Softmax function (numerically stable)

- [`softplus()`](https://queelius.github.io/femtograd/reference/softplus.md)
  : Softplus function for value objects

- [`sqrt(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/sqrt.value.md)
  : Square root for value objects

- [`stability`](https://queelius.github.io/femtograd/reference/stability.md)
  : Numerical stability utilities for automatic differentiation

- [`std_errors()`](https://queelius.github.io/femtograd/reference/std_errors.md)
  : Compute standard errors from Hessian

- [`sum(`*`<dual>`*`)`](https://queelius.github.io/femtograd/reference/sum.dual.md)
  : Sum for dual numbers

- [`sum(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/sum.value.md)
  : Summation for value objects

- [`summary(`*`<bootstrap_result>`*`)`](https://queelius.github.io/femtograd/reference/summary.bootstrap_result.md)
  : Summary for bootstrap results

- [`tangent()`](https://queelius.github.io/femtograd/reference/tangent.md)
  : Extract tangent from dual or return 0

- [`tanh(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/tanh.value.md)
  : Hyperbolic tangent for value objects

- [`test_stat()`](https://queelius.github.io/femtograd/reference/test_stat.md)
  : Extract test statistic from hypothesis test

- [`` `*`( ``*`<value>`*`)`](https://queelius.github.io/femtograd/reference/times-.value.md)
  : Multiplication for value objects

- [`transforms`](https://queelius.github.io/femtograd/reference/transforms.md)
  : Parameter Transformation Helpers

- [`trigamma(`*`<value>`*`)`](https://queelius.github.io/femtograd/reference/trigamma.value.md)
  : Trigamma function for value objects

- [`upper_bounded()`](https://queelius.github.io/femtograd/reference/upper_bounded.md)
  : Transform to upper-bounded interval

- [`val()`](https://queelius.github.io/femtograd/reference/val.md) :

  `value` object constructor

- [`value`](https://queelius.github.io/femtograd/reference/value.md) :
  value R6 class

- [`vcov_matrix()`](https://queelius.github.io/femtograd/reference/vcov_matrix.md)
  : Compute variance-covariance matrix from Hessian

- [`wald_test()`](https://queelius.github.io/femtograd/reference/wald_test.md)
  : Wald Test for Model Parameters

- [`zero_grad()`](https://queelius.github.io/femtograd/reference/zero_grad.md)
  : Reset gradients to zero
