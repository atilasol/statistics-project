# Binary regression with probit link

## Model and likelihood

For patient \(i\), let \(Y_i\) indicate relapse and let \(x_i\) contain an
intercept and the selected clinical predictors. The probit regression model is

\[
Y_i \mid x_i \sim \operatorname{Bernoulli}(p_i), \qquad
p_i = \Phi(\eta_i), \qquad \eta_i = x_i^\top\beta,
\]

where \(\Phi\) is the standard normal distribution function. Its log-likelihood
is

\[
\ell(\beta)=\sum_{i=1}^n\left\{y_i\log p_i+(1-y_i)\log(1-p_i)\right\}.
\]

Write \(\phi_i=\phi(\eta_i)\), \(p_i=\Phi(\eta_i)\), and
\(a_i=\phi_i/[p_i(1-p_i)]\). Since
\(\partial p_i/\partial\beta=\phi_i x_i\), the score is

\[
U(\beta)=\sum_{i=1}^n x_i a_i(y_i-p_i)
=X^\top A(y-p),
\]

where \(A=\operatorname{diag}(a_1,\ldots,a_n)\). Differentiating
\(a_i\) with respect to \(\eta_i\) gives

\[
a_i'=a_i\left[-\eta_i-
\frac{\phi_i(1-2p_i)}{p_i(1-p_i)}\right].
\]

Consequently, the observed Hessian is

\[
H(\beta)=\sum_{i=1}^n x_ix_i^\top
\left[(y_i-p_i)a_i'-\frac{\phi_i^2}{p_i(1-p_i)}\right].
\]

Because \(E(Y_i-p_i\mid x_i)=0\), the Fisher information is

\[
I(\beta)=-E\{H(\beta)\}
=\sum_{i=1}^n x_ix_i^\top\frac{\phi_i^2}{p_i(1-p_i)}.
\]

Unlike a binomial GLM with its canonical logit link, the observed negative
Hessian and Fisher information do not generally coincide for the probit link.

## Optimization

Starting from the same coefficient vector, the multivariate Newton update is

\[
\beta^{(t+1)}=\beta^{(t)}-
H\{\beta^{(t)}\}^{-1}U\{\beta^{(t)}\},
\]

whereas Fisher scoring uses

\[
\beta^{(t+1)}=\beta^{(t)}+
I\{\beta^{(t)}\}^{-1}U\{\beta^{(t)}\}.
\]

The implementation solves these linear systems directly, bounds probabilities
away from zero and one, and records the complete coefficient trajectory. Step
halving is used only when a proposed update would reduce the log-likelihood.

## Empirical results

The model was fitted to the fixed relapse dataset of 1,814 complete patients.
It includes age in decades, tumour size in centimetres, grade as a factor,
\(\log_2(1+\text{positive nodes})\), and ER, PR, and HER2 status. Chemotherapy
was not used as a predictor because this is a prognostic model using information
available at diagnosis.

Newton's method converged in 5 iterations and Fisher scoring in 7 iterations.
Both algorithms attained the same log-likelihood, \(-1142.2299\), and their
largest absolute differences from the coefficients returned by `glm` were
less than \(9\times10^{-7}\). The trajectories therefore provide both a visual
and numerical check that the methods converge to the same maximum-likelihood
estimate. Newton's method was slightly faster here, although this is a feature
of this dataset and starting value rather than a general guarantee.

Tumour size, grade, nodal involvement and HER2-positive status were positively
associated with the probit index. For example, the coefficient for a one-unit
increase in \(\log_2(1+\text{positive nodes})\) was 0.240 (95% Wald CI:
0.187 to 0.293), and the coefficient for HER2-positive versus HER2-negative
status was 0.242 (95% CI: 0.052 to 0.432). Age had a negative coefficient of
-0.062 per decade (95% CI: -0.110 to -0.014). The estimates for ER and PR
status were comparatively small and their 95% confidence intervals contained
zero. Because probit coefficients describe changes on a latent normal index,
they should not be interpreted directly as changes in probability.

## Comparison with the logit link

The probit and logit coefficients should be compared through their signs,
statistical evidence, and fitted probabilities rather than by raw magnitude.
The links use different latent scales, and logit coefficients are commonly
about 1.6 times the corresponding probit coefficients when the fitted models
are otherwise similar. In this analysis all coefficient signs agreed, and the
ratios of the logit to probit coefficients were approximately 1.6. The two
models therefore led to the same substantive conclusions; their fitted
probabilities were also almost identical, as documented in the generated link
comparison table.
