# NA-HDTopGLM User Manual
**Network-adaptive high-dimensional topology-guided generalized linear models**
Development version 0.1.0 | R >= 4.2.0

## 1. Scope and setup

NAHDTopGLM implements the latent neighborhood representation and network-coupled local-linear penalty in the revised NA-HDTopGLM manuscript, using a penalized IRLS inner loop. The input is an externally supplied graph (e.g. KEGG-derived gene-gene edges) rather than a fitted precision matrix. This release contains logistic and Poisson regression. It is a new implementation of the proposed objective, not a wrapper that silently reuses the legacy hard-screening algorithm.

Install and load:
```r
install.packages("NAHDTopGLM_0.1.0.tar.gz", repos=NULL, type="source")
library(NAHDTopGLM)
help(package="NAHDTopGLM")
```
Built-in Rd help documents each public interface. The source archive is an R source package, not a binary installer. Unzip the repository bundle to obtain the source directory if you prefer `R CMD INSTALL NAHDTopGLM`.

## 2. Input specification

- `x`: n by p numeric matrix (samples x predictors). Unique gene names are recommended; if absent, names x1, x2, ... are assigned. Data frames with only numeric columns are accepted. Missing and infinite values are rejected. Constant predictors retain scale 1.
- `y`: length n numeric vector; binomial requires 0 and 1 and both classes; Poisson requires nonnegative integer counts with at least one positive count.
- `graph`: symmetric nonnegative p by p adjacency (with both row and column names to allow reordering), or a data frame with character `from`, `to` and optional numeric `weight`. Every edge must have endpoints among the predictors. Duplicate undirected edges are rejected; create one row per edge. Self-loops are ignored because each closed neighborhood inherently includes its center. Isolated genes become singleton groups. NULL yields an edge-free graph.
- `offset`: optional known link-scale offset, e.g., log(exposure) in Poisson regression. Use a finite length n vector. The offset is not estimated. Positive exposures are required.
- Directed edges must be explicitly converted to undirected pairs. Signed edge information is not used by the positive penalty weights. The input graph is prior structural information, not automatically a statistical conditional-dependence graph.

Example of mapping a curated input network:
```r
# X has column names matching gene symbols; E contains one gene-pair per row.
# Filter unavailable genes explicitly before fit; deduplicate undirected pairs.
# E <- E[E$from %in% colnames(X) & E$to %in% colnames(X), ]
# E <- E[E$from != E$to, ]
# a <- pmin(as.character(E$from), as.character(E$to))
# b <- pmax(as.character(E$from), as.character(E$to))
# E <- unique(data.frame(from=a,to=b))
```
If you have weighted duplicate edges, choose a prespecified aggregation rule, e.g. maximum database confidence, rather than arbitrarily retaining a row. Keep all predictors in X even if isolated.

## 3. Model definition

For graph vertex k, its closed neighborhood contains the vertex and all directly connected vertices. Denote its latent coefficient vector by b_k, magnitude r_k = ||b_k||_2, and reconstructed original coefficient vector beta = M b. Define a symmetric normalized adjacency a_kj = s_kj / max(1, maximum weighted degree), and h_k = sum_j a_kj <= 1. Let phi_tau(r) = tau log(1 + r/tau).

The network penalty is

P(b) = sum_k (1 - alpha h_k) phi_tau(r_k)
       + alpha sum_(k,j in E) a_kj phi_tau(r_k + r_j),

counting every undirected edge once. The target is average negative log likelihood + lambda P(b) + (delta/2)||b||^2. The intercept is unpenalized. For finite tau, the penalty is generally nonconvex in b.

The outer local-linear approximation updates q_k = (1-alpha h_k)/(1+r_k/tau) + alpha sum_j a_kj/(1+(r_k+r_j)/tau). When an adjacent group is strong, the group may receive a smaller penalty even when its own latent magnitude is zero. At the all-zero model every q_k is one. No fixed support restriction is imposed, so zero groups can re-enter.

The algorithm uses unit-weight HDTopGLM as a deterministic pilot (or a zero start). At each outer iteration, fix q, and minimize the convex weighted group-lasso GLM plus delta latent ridge and a proximal term nu/2 ||u-u_previous||^2, where u includes intercept and latent coefficients. IRLS uses stable scores and curvature; the quadratic step is represented without dividing by tiny observation weights. Accelerated proximal updates and likelihood backtracking safeguard descent. The proximal term vanishes at convergence. The implementation uses an implicit duplicated design: forward prediction reconstructs beta and the adjoint maps the original score to all eligible latent blocks. It never stores the expanded sample-by-latent design.

## 4. Main interface

```r
fit <- na_hdtopglm(x, y, graph=NULL, family="binomial",
    lambda=NULL, lambda_fraction=.15, alpha=.5, tau=1,
    delta=1e-4, nu=1e-4, offset=NULL, standardize=TRUE,
    max_outer=100L, max_inner=80L, max_wls=1500L,
    tol=1e-5, inner_tol=1e-6, zero_tol=1e-6,
    init="hdtopglm", trace=FALSE, warn=TRUE)
```

| Parameter | Meaning |
|---|---|
| lambda | Positive overall penalty on the mean negative log likelihood scale. Overrides lambda_fraction. |
| lambda_fraction | Relative penalty to the maximum unit-weight neighborhood score at the intercept-only fit. Default .15. |
| alpha | Coupling strength [0,1]; 0 isolates self-adaptation. |
| tau | Positive scale of concavity in standardized latent coefficient units. Smaller values increase adaptation; Inf gives group Lasso. |
| delta | Nonnegative latent ridge. Positive values help with overlapping and rank-deficient designs. |
| nu | Positive proximal safeguard, not part of target objective. |
| standardize | Center and scale X using training root mean square deviations. |
| max_outer | Maximum adaptive weight updates. |
| max_inner | Maximum IRLS iterations per convex majorizer. |
| max_wls | Maximum accelerated proximal steps per quadratic solve. |
| tol | Absolute stationarity target plus relative objective and iterate-change checks. |
| inner_tol | Convex subproblem initial KKT target, tightened as outer iterations advance. |
| zero_tol | Threshold for selected standardized original coefficients. Does not hard-threshold the fitted model. |
| init | hdtopglm or zero; adaptive finite-tau solutions may depend on initialization. |
| trace, warn | Enable objective progress messages and failure warning. |

Unit-weight and uncoupled adaptive comparators:
```r
fixed <- hdtopglm(x,y,graph, family="binomial", delta=.005)
adapt <- na_hdtopglm(x,y,graph, family="binomial", alpha=0,tau=.5,delta=.005)
coupled <- na_hdtopglm(x,y,graph, family="binomial", alpha=.7,tau=.5,delta=.005)
```

The HDTopGLM helper defaults to delta=0, matching the zero-ridge unit-weight model. Use a shared positive delta across comparisons when numerical stabilization is required.

## 5. Results and interpretation

```r
coef(fit)                     # intercept + original-scale coefficients
fit$beta_standardized         # reconstructed beta on training-standardized scale
fit$selected                  # predictor names; abs standardized coefficient > zero_tol
fit$latent                    # named neighborhood latent blocks
fit$neighborhoods             # graph-derived closed neighborhoods
fit$group_norms               # final block magnitudes
fit$group_weights             # final q_k
fit$edges                     # normalized edge weights
fit$lambda; fit$lambda_max
fit$converged; fit$status; fit$stationarity
fit$pilot_converged
fit$history
plot(fit$history$iteration,fit$history$objective,type="b",
     xlab="Outer iteration",ylab="Penalized objective")
```
Stationarity is the maximum absolute intercept gradient and maximum block KKT residual norm. An inactive group residual is max(0, ||gradient_k|| - lambda q_k). An active group residual is the norm of gradient_k + lambda q_k b_k/||b_k||. The gradient includes the delta ridge term but not the vanished outer safeguard. A small residual alone is not proof of global optimality.

Each history row reports the target objective, stationarity, latent iterate change, inner KKT and IRLS/quadratic iteration counts. Pilot history starts at iteration zero. A returned fit may be nonconverged; do not use it as a validated result. Increase iteration limits, consider a larger delta, a larger tau or lambda, and inspect objective history. Status values include converged, outer_iteration_limit, inner_solver_limit, convex_solver_limit, and descent_check_failed. A failed inner majorizer is not declared converged.

Predictions:
```r
predict(fit)                             # training means
predict(fit, newdata=Xtest)               # held-out means
predict(fit, Xtest, type="link")          # linear predictor
predict(fit, Xtest, type="class")         # binomial only; threshold .5
# for exposure-based fitting:
# predict(fit, Xtest, offset=log(exposure_test))
```
Xtest must have named columns matching the training predictors. Additional columns are ignored, order is matched by name. Returned probabilities or expected counts are deterministic estimates, not new random responses. Predictions use the full estimated coefficients rather than the selection threshold.

## 6. Tuning

```r
cv <- cv_na_hdtopglm(x,y,graph, family="binomial",
    lambda_fractions=c(.5,.25,.1),alpha=c(0,.5,.8),
    tau=c(.5,1,Inf),nfolds=5,seed=10,delta=.005,
    tol=1e-4,inner_tol=1e-5)
cv$best
cv$grid
cv$fold_deviance
cv$fold_converged
cv$fold_status
coef(cv)
predict(cv,Xtest)
```
CV tunes deviance (mean binary deviance or mean Poisson deviance). Every fold fits its own intercept, scaling, maximum score and pilot. Lambda is a ratio, so absolute lambda differs by fold; the final chosen ratio is applied to the entire supplied training dataset. Nonconverged and errored candidates are ineligible, and the full-data refit also exposes a convergence flag. Passing a shared foldid vector makes comparisons paired. Standard errors across folds are descriptive, not independent-replicate inference. There is no one-SE rule or path warm-start in this release. Test-set data must remain independent of tuning. For multiple model classes, tune each separately and evaluate on identical outer folds. Fixed external graph assumed; learned networks require a custom fold-level loop.

## 7. Toy simulation: strong and marginally hidden effects

```r
d <- simulate_hdtopglm(n=300,p=30,family="binomial",topology="star",seed=42)
d$strong; d$hidden; d$null
max(abs(d$Sigma %*% d$beta - d$marginal))  # numerical zero
fit <- na_hdtopglm(d$x,d$y,d$graph,lambda_fraction=.15,
                  alpha=.7,tau=.5,delta=.005,tol=1e-4,inner_tol=1e-5)
fit$selected
mean(d$hidden %in% fit$selected)
```
The simulator creates disjoint star or chain graph blocks and Gaussian predictors, derives beta = Omega m, and ensures Sigma beta = m. Some coordinates of beta are nonzero despite m_j = 0; since X and its linear predictor are jointly Gaussian, these predictors are marginally independent of the GLM response in the population. The strength parameter is the nonzero covariance m_j, not necessarily the coefficient magnitude. The model may or may not recover all hidden predictors in finite samples.

Run the longer example `Rscript toy_example.R` for logistic and Poisson training/test comparisons of HDTopGLM, separable adaptation and coupled adaptation. The script reports estimated coefficients, hidden-signal sensitivity, false discovery proportion, held-out deviance and convergence. Same lambda fraction is illustrative, not fair scientific tuning; tune each comparator and replicate over seeds and topology perturbations before conclusions. No simulated performance advantage is asserted by this release.

## 8. Recommended scientific evaluation

1. Reproduce supplied legacy logistic and Poisson designs with their original seeds, graphs, coefficients and metrics; separately compare the new objective-based HDTopGLM limit.
2. Compare weak and null marginal signals, isolated weak true predictors, and graph-connected nulls. Report hidden-true sensitivity and false discovery at matched model size/FDP.
3. Use common outer splits, inner tuning of lambda/alpha/tau, true versus degree-preserving rewired topology, edge deletion/addition and edge-free controls.
4. Validate predictions on held-out cohorts; in real data identify weak marginal genes via training-only scores and assess their incremental held-out performance.
5. Inspect convergence, runtime, and sensitivity to pilot/scale/ridge. Confirm model appropriateness; Poisson overdispersion is not handled in this release.

## 9. Testing and release status

This is version 0.1.0, a development source package. R was not available in the preparation workspace. Source structure and mathematical checks are not a substitute for actual R execution. Before relying on the package run:
```sh
R CMD build NAHDTopGLM
R CMD check --no-manual NAHDTopGLM_0.1.0.tar.gz
R CMD INSTALL NAHDTopGLM_0.1.0.tar.gz
Rscript NAHDTopGLM/tests/basic.R
Rscript NAHDTopGLM/inst/examples/toy_example.R
```
The tests cover analytic weights, graph representations, monotonicity, stationarity, reconstruction, prediction, offsets, limiting models, and CV. The package includes no external solver, but dense X and repeated R-level group loops may not be optimal for tens of thousands of genes. No unpenalized clinical covariate block, automatic pathway parsing, sparse input solver, inference, overdispersion model or parallel tuning is implemented. Consider adding these after the core solver is validated. Confirm GPL-3 license and replace the provisional maintainer-email field before posting to GitHub.

## 10. Migration from the supplied scripts

The logistic simulation files use a latent precision-matrix construction: beta_true = Sigma_inv %*% beta_true1; the corresponding Poisson versions generate counts from exp(etaTrue). The legacy gglasso solver depends on a global Sigma_inv and reduces the active predictor set after the first iteration. Its API and its two-stage penalty/thresholding do not exactly implement the new manuscript objective. This package instead requires the graph explicitly and solves over all latent blocks throughout. To reproduce the neighborhood membership from a signed precision matrix for a controlled simulation, use, for example:
```r
# adjacency <- 1L * (abs(Sigma_inv) > 1e-10)
# diag(adjacency) <- 0L
# dimnames(adjacency) <- list(colnames(X),colnames(X))
# fit <- na_hdtopglm(X, y, adjacency, family="binomial")
```
For actual applications, prefer external biological adjacency rather than interpreting a precision matrix as biological truth. The legacy simulation summaries sometimes generate new binary/count responses from predictions; evaluation here uses probabilities/expected counts and their held-out deviance instead. Do not compare these distinct prediction metrics as though they were identical.
