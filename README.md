# RobBIE

RobBIE tests whether a psychological intervention has an effect at the last observation of a regularly spaced single-person series. A response can rise or fall during treatment and still have a zero endpoint. The residual model combines a stationary AR(1) process and independent observation noise.

## Fit an endpoint test

```r
library(RobBIE)
fit <- robbie(y, intervention = 50, direction = "positive", seed = 1)
bf10(fit)                       # evidence for a positive endpoint over a zero endpoint
model_probabilities(fit)        # probabilities for each trajectory and its log marginal likelihood
posterior_draws(fit, "H1")      # posterior conditional on the endpoint alternative
posterior_draws(fit, "pulse")   # posterior conditional on a pure transient
plot(fit, "effect", model = "H0")
diagnostics(fit)
```

`intervention` is the index of the last pre-intervention observation. The default is a two-sided test. Use `direction = "positive"` or `"negative"` for a directional alternative. Direction refers to the signed change on the supplied outcome scale. A lower symptom score corresponds to a negative endpoint.

| Component | Endpoint hypothesis | Intervention trajectory |
| --- | --- | --- |
| Flat | H0 | Zero throughout |
| Pulse | H0 | A signed transient returning to zero at the last observation |
| Power | H1 | A monotone change ending at A |
| Power plus pulse | H1 | A power curve plus a signed transient, ending at A |

With relative post-intervention time `x` running from 0 to 1, let `z = x^(log(0.5) / log(u))`. The effect is `A*z + B*4*z*(1-z)`, and is zero before intervention. At `x = u` the power component reaches half the endpoint and the pulse component reaches its signed amplitude `B`. The combined trajectory has value `A/2 + B` there. It can overshoot, cross baseline, or return to a small lasting effect. This family permits at most one interior turning point. The endpoint always refers to the specified observation horizon.

## Default priors and evidence

The latent AR(1) persistence `phi` has a Beta(2, 2) prior on (0, 1). The observed lag-one residual correlation is `R * phi`, where `R` is the share of residual variance in the latent process. To reproduce the earlier endpoint analyses through version 0.0.0.9002, pass `priors = robbie_priors(phi_max = 0.99)`. The legacy model set keeps this historical cap by default.

When an endpoint is present, `A/S` follows a centered Student t with 5 degrees of freedom and scale 2. Here `S` is the marginal within-person residual standard deviation, including both the autoregressive and observation-noise contributions. Under the positive alternative, **36.3%** of endpoints exceed two residual SDs. This probability is constant across timing, autocorrelation and sampling designs. The pulse coefficient `B/S` has an independent Normal(0, 1) prior when present, under either endpoint hypothesis. Directional tests restrict only the endpoint. The shared timing parameter `u` is uniform by default.

Both endpoint hypotheses get prior probability 0.5. Within each, `pulse_probability` defaults to 1/3. The flat and power models each receive prior probability 1/3, and the pulse and power-plus-pulse models each receive 1/6. BF10 divides the weighted sum of the two H1 marginal likelihoods by the corresponding sum under H0. An estimate or curve requested for H1 or H0 averages over the shapes in that group using their posterior probabilities. If component sampling or bridge checks fail, inspect `diagnostics(fit)` before interpreting estimates. BF10 is withheld when a required marginal likelihood fails validation.

```r
# Inspect 100 noise-free trajectories under a positive endpoint and an unrestricted pulse.
pp <- prior_predictive(y, intervention = 50, direction = "positive",
                       model = "power_pulse", n_draws = 100, seed = 1)
plot(pp, type = "effect", n_lines = 100)
effects <- pp$power_pulse$effect  # rows are draws, columns are observations

# Change the coefficient priors or the within-hypothesis pulse probability.
p <- robbie_priors(endpoint_df = 5, endpoint_scale = 1.5, pulse_sd = 0.75)
fit2 <- robbie(y, intervention = 50, priors = p, pulse_probability = 0.3, seed = 1)
```

By default the package centers and scales observations using the pre-intervention period. Predictions, endpoint shifts, and pulse amplitudes are returned in the outcome's original units. Use `standardize = "none"` to set baseline and residual-scale priors on a known measurement scale, including for fully generative simulations.

The earlier information-scaled power test is available with `model_set = "legacy"`. For compatibility, supplying the legacy argument `r` also selects that comparison when `model_set` is omitted.

## Install from source

With the package dependencies and a C++17 toolchain installed, run `R CMD INSTALL .` in this directory. The four-trajectory endpoint test is implemented for simulation and evaluation. Its operating characteristics in short series still need to be established.
