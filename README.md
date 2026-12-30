# NA-HDTopGLM

**Network-Adaptive High-Dimensional Topology-Guided Generalized Linear Models**

Development R package: `NAHDTopGLM` (version 0.1.0).

NA-HDTopGLM integrates an externally supplied, biologically informed gene network with high-dimensional logistic and Poisson regression. It creates overlapping closed neighborhoods and adaptively reduces shrinkage according to the magnitudes of each latent neighborhood and its graph neighbors. It is designed to investigate marginally weak but conditionally informative, network-supported predictors.

## Installation

R >= 4.2.0 is required. The package uses base R and the standard `stats` package; no external solver is required.

From the source archive (download to your working directory):

```r
install.packages("NAHDTopGLM_0.1.0.tar.gz", repos = NULL, type = "source")
library(NAHDTopGLM)
```

From an extracted GitHub repository/source folder:

```r
# install.packages("remotes") # only needed for this installation option
remotes::install_local("NAHDTopGLM")
```

After the repository is published, use `remotes::install_github("OWNER/REPOSITORY")` with the actual repository owner/name.

## Quick start: logistic regression

```r
library(NAHDTopGLM)
d <- simulate_hdtopglm(n = 300, p = 30, family = "binomial",
                       topology = "star", seed = 42)
fit <- na_hdtopglm(d$x, d$y, graph = d$graph,
                   family = "binomial", lambda_fraction = 0.15,
                   alpha = 0.7, tau = 0.5, delta = 0.005,
                   tol = 1e-4, inner_tol = 1e-5)
print(fit)
fit$converged
fit$selected
coef(fit)
head(predict(fit, type = "response"))
tail(fit$history)
d$hidden
```

The simulator sets the population covariance between selected predictors and the linear predictor to zero while retaining nonzero joint coefficients. It supplies the ground truth strong and hidden predictors. A single toy fit is illustrative, not proof of superior recovery.

## Poisson regression

```r
d <- simulate_hdtopglm(n = 300, p = 30, family = "poisson", seed = 42)
fit <- na_hdtopglm(d$x, d$y, d$graph, family = "poisson",
                   alpha = 0.7, tau = 0.5, delta = 0.005,
                   tol = 1e-4, inner_tol = 1e-5)
predict(fit, type = "response")  # expected counts; no stochastic resampling
```

For unequal exposure times, supply `offset = log(exposure)` during fitting and the corresponding held-out offset during prediction. All exposures must be positive.

## Supply your own biological network

The matrix `X` must have samples in rows and unique gene names in columns. `y` is a numeric binary or count response. The graph is either a symmetric adjacency matrix (rows and columns named with the genes) or a data frame of unique undirected edges:

```r
X <- d$x
edges <- data.frame(from = c("g1", "g1", "g6"),
                    to = c("g2", "g3", "g7"))
model <- na_hdtopglm(X, d$y, edges, family = d$family)
```

Include optional nonnegative `weight` for confidence/strength. Zero edges and loops are ignored. Genes without edges form singleton neighborhoods. Resolve gene identifiers and symmetrize directed relations before fitting; the model does not infer causal regulatory direction. Pathway membership alone is not an edge-level graph.

## Tuning and ablations

```r
cv <- cv_na_hdtopglm(d$x, d$y, d$graph, family = d$family,
                     lambda_fractions = c(.5, .25, .1),
                     alpha = c(0, .5, .8), tau = c(.5, 1, Inf),
                     nfolds = 3, seed = 10,
                     delta = .005, tol = 1e-4, inner_tol = 1e-5)
cv$best
cv$grid
cv$fit$selected
```

Cross-validation uses the training-fold scaling and training-fold maximum group score. Candidates with failed convergence in any fold are excluded. Hold out independent data or use nested CV for performance evaluation. Graph construction from data must also occur within each training fold; the helper assumes an external outcome-independent graph.

| Model | Typical fit |
|---|---|
| HDTopGLM | `hdtopglm(X, y, edges)` or `tau = Inf, alpha = 0` |
| Separable adaptive HDTopGLM | `na_hdtopglm(..., alpha = 0, tau = 0.5)` |
| NA-HDTopGLM | `na_hdtopglm(..., alpha = 0.7, tau = 0.5)` |
| Ordinary Lasso limit | `hdtopglm(..., graph = NULL, delta = 0)` |

To compare fairly, use the same ridge stabilization, scaling, folds, and independent tuning for all methods. HDTopGLM here solves the corresponding unit-weight latent group-lasso objective; it is not a bit-for-bit reproduction of the legacy script's hard screening and thresholding.

## Algorithm

For each graph vertex k, let N(k) be its closed neighborhood, b_k its latent block, and r_k = ||b_k||_2. The original coefficients are reconstructed as beta = M b. The weighted graph uses a_kj = s_kj / max(1, max_l sum_j s_lj), with h_k = sum_j a_kj. Define phi_tau(r) = tau log(1+r/tau).

The fitted objective is mean negative log likelihood + lambda times
`sum_k (1-alpha*h_k)*phi_tau(r_k) + alpha*sum_edges a_kj*phi_tau(r_k+r_j)`
+ delta/2 times the squared latent Euclidean norm. At iteration t:

```
q_k = (1-alpha*h_k)/(1+r_k/tau) +
      alpha * sum_j a_kj/(1+(r_k+r_j)/tau)
```

Each outer update minimizes the convex local-linear majorizer by penalized IRLS, using an inner accelerated proximal quadratic solver and backtracking on the true GLM objective. A small proximal safeguard maintains the outer descent condition. All groups remain eligible for entry.

## Diagnostics and limitations

- Check `fit$converged`, `fit$status`, `fit$stationarity`, and `fit$history` before reporting results.
- Finite tau induces a nonconvex problem; convergence is to a stationary solution, not a guaranteed global minimizer.
- Group sizes and overlaps affect shrinkage. The primary estimator uses unscaled latent group norms, as in the manuscript.
- Dense original design matrix; duplicated columns are not stored. Extremely large and dense graphs still require substantial memory and computation.
- This release supports binary logistic and ordinary Poisson only, with an unpenalized intercept and known offsets. No automatic KEGG download, unpenalized covariate block, negative binomial, Cox model, or inference/p-values yet.
- Development release. R execution tests are included but have not been run in the preparation environment. Run the verification commands below before scientific use.

## Documentation and testing

See `USER_MANUAL.md`, native R help (`?na_hdtopglm`, `?cv_na_hdtopglm`), and `inst/examples/toy_example.R`.

```sh
R CMD build NAHDTopGLM
R CMD check --no-manual NAHDTopGLM_0.1.0.tar.gz
R CMD INSTALL NAHDTopGLM_0.1.0.tar.gz
Rscript NAHDTopGLM/tests/basic.R
Rscript NAHDTopGLM/inst/examples/toy_example.R
```

## Citation and license

Please cite the accompanying NA-HDTopGLM methodology manuscript (currently in preparation). Citation metadata can be updated when publication details are available.

Provisional license: GPL-3; confirm the final license and replace the placeholder maintainer email in DESCRIPTION before public release. No clinical utility claims are made.
