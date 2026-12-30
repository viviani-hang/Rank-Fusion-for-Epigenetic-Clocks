# BioRank | 2. Semi-synthetic experiment
# Keep simulation.R and synthetic.csv in the working directory.
# R console: source("semi_synthetic.R"); run_semi_synthetic(1000, 4)
# Command line: Rscript semi_synthetic.R 1000 4
#
# This loads the shared methods, including the same RMEM, without executing
# the model-based simulations. The public reference profiles are artificial.
# Each sex-specific pooled cohort has 500 records. Only the newly generated
# subjects are evaluated. Results are written to results/semi_synthetic/.
# The reported rank means and MCSEs use a 100-point scale. F-scores and
# integrated alpha-precision are on the 0 to 1 scale.
source("simulation.R", local = TRUE)


# Age-dependent generator and marginal quantile mapping -------------------

# Supplement S3.2. The factor direction is estimated on the correlation scale.
empirical_residual_direction <- function(covariance, n) {
  correlation <- stats::cov2cor(covariance)
  fit <- stats::factanal(factors = 1L, covmat = correlation, n.obs = n,
    control = list(lower = .005))
  direction <- as.numeric(fit$loadings[, 1L])
  if (sum(direction) < 0) direction <- -direction
  if (any(direction <= 0)) {
    # If the unconstrained fit leaves the positive region, fit the same
    # Gaussian correlation model with positive loadings and the same floor.
    d <- length(direction)
    loading_index <- seq_len(d)
    uniqueness_index <- d + loading_index
    floor <- sqrt(.Machine$double.eps)
    lower <- c(rep(floor, d), rep(.005, d))
    initial <- c(pmax(direction, floor), pmax(fit$uniquenesses, .005))
    objective <- function(parameter, derivative = FALSE) {
      loading <- parameter[loading_index]
      modeled <- tcrossprod(loading) + diag(parameter[uniqueness_index], d)
      cholesky <- chol(modeled)
      precision <- chol2inv(cholesky)
      if (!derivative) return(2 * sum(log(diag(cholesky))) + sum(precision * correlation))
      score <- precision - precision %*% correlation %*% precision
      c(2 * drop(score %*% loading), diag(score))
    }
    constrained <- stats::optim(initial, objective,
      function(parameter) objective(parameter, derivative = TRUE), method = "L-BFGS-B",
      lower = lower, control = list(factr = 1e4, pgtol = 1e-8))
    stopifnot(constrained$convergence == 0L, is.finite(constrained$value))
    direction <- constrained$par[loading_index]
  }
  # The one-factor fit is on the correlation scale. The rank-one signal
  # covariance is subtracted on the original clock scale.
  direction <- direction * sqrt(diag(covariance))
  stopifnot(all(is.finite(direction)), all(direction > 0), diff(range(direction)) > 0)
  direction
}

prepare_generator <- function(reference) {
  x <- reference$C_age
  y <- as.matrix(reference[, -1L])
  n <- length(x)
  p <- ncol(y)
  # Step 1 uses cubic spline quantile regression. Only the median is
  # needed for fitting the generator. The pooled analysis uses all levels.
  fit <- suppressWarnings(fit_clock_conditional_ranks(y, x))
  design <- cbind(1, predict(fit$basis, newx = x))
  med <- design %*% vapply(fit$coefficients, function(z)
    z[, match(0.5, fit$tau)], numeric(ncol(design)))
  residuals <- scale(y - med, center = TRUE, scale = FALSE)
  R <- crossprod(residuals) / n
  a <- empirical_residual_direction(R, n)
  signal <- drop(crossprod(a, solve(R, a)))
  w <- a * sqrt(0.80 / signal)
  C <- R - tcrossprod(w)
  # Row-vector equivalent of L_C L_R^{-1} e, with upper factors from chol().
  adjusted <- residuals %*% backsolve(chol(R), diag(p)) %*% chol(C)
  stopifnot(abs(drop(crossprod(w, solve(R, w))) - 0.80) < 1e-10,
            max(abs(crossprod(adjusted) / n - C)) < 1e-8)
  u <- (x - min(x)) / diff(range(x))
  sigma <- sqrt((1 + u) / (1 + mean(u)))
  ages <- sort(unique(x))
  near <- function(distance, size) {
    which(distance <= sort.int(distance, partial = size)[size])
  }
  local_chol <- lapply(ages, function(age) {
    window <- near(abs(x - age), ceiling(.2 * n))
    r <- scale(adjusted[window, , drop = FALSE], center = TRUE, scale = FALSE)
    chol(crossprod(r) / length(window))
  })
  index <- match(x, ages)
  scatter <- t(vapply(local_chol, function(z) colSums(z^2), numeric(p)))

  # Leave a participant out of the local interval only. The median spline
  # remains fitted to the whole reference stratum as in Supplement S3.2.
  covered <- vapply(seq_len(n), function(i) {
    distance <- abs(x - x[i])
    distance[i] <- Inf
    window <- near(distance, ceiling(.2 * (n - 1L)))
    group <- residuals[window, , drop = FALSE]
    centered <- scale(group, center = TRUE, scale = FALSE)
    abs(residuals[i, ] - colMeans(group)) <= qnorm(.975) * sqrt(colMeans(centered^2))
  }, numeric(p))
  list(age = x, median = med, sigma = sigma, index = index, loading = w,
       local_chol = local_chol, scatter = scatter[index, , drop = FALSE],
       empirical = apply(y, 2L, sort), coverage = rowMeans(covered),
       signal = signal)
}

# Integrate over r = sqrt(chi-square_nu) by Gauss-Legendre quadrature.
# The Cauchy model uses finer subintervals near zero for the longest tails.
mixing_rule <- function(nu) {
  if (is.infinite(nu)) return(list(variance = 1, weight = 1))
  breaks <- if (nu == 1) c(0, .025, .125, .6, 2.5, 6, 12) else c(0, 12)
  order <- if (nu == 1) 22L else 80L
  k <- seq_len(order - 1L)
  mat <- matrix(0, order, order)
  mat[cbind(k, k + 1L)] <- k / sqrt(4 * k^2 - 1)
  eig <- eigen(mat + t(mat), symmetric = TRUE)
  r <- unlist(lapply(seq_along(diff(breaks)), function(i)
    breaks[i] + .5 * diff(breaks)[i] * (1 + eig$values)))
  weights <- as.vector(outer(eig$vectors[1L, ]^2, diff(breaks))) *
    2 * r * dchisq(r^2, df = nu)
  stopifnot(abs(sum(weights) - 1) < 1e-10)
  list(variance = nu / r^2, weight = weights / sum(weights))
}

# Given age and the noise multiplier, the preliminary reading is Gaussian.
# Integrate out the latent status and average over every reference age,
# including repetitions. Apply the type-1 empirical quantile of that clock.
make_mapping <- function(g, nu, reps) {
  rule <- mixing_rule(nu)
  n <- length(g$age)
  make_column <- function(j) {
    location <- g$median[, j]
    var_signal <- (g$loading[j] * g$sigma)^2
    mu <- rep(location, length(rule$weight))
    sig <- sqrt(as.vector(outer(g$scatter[, j], rule$variance) + var_signal))
    weight <- rep(rule$weight / n, each = n)
    cdf <- function(t) sum(pnorm(t, mu, sig) * weight)
    # For a short run, evaluate H directly. For a long run, precompute
    # equivalent thresholds H^{-1}(k/n) and reuse them in every replication.
    if (reps <= 4L) return(function(t)
      pmax(1L, pmin(n, ceiling(n * vapply(t, cdf, numeric(1))))))
    span <- sqrt(max(g$scatter[, j] + var_signal))
    bounds <- range(location) + c(-1, 1) * span * if (nu == 1) 160 else 16
    levels <- seq_len(n - 1L) / n
    grid <- seq(bounds[1], bounds[2], length.out = 141L)
    if (nu == 1) {
      tail_grid <- span * exp(seq(log(.1), log(160), length.out = 41L))
      grid <- c(min(location) - rev(tail_grid),
                seq(min(location), max(location), length.out = 41L),
                max(location) + tail_grid)
    }
    p <- vapply(grid, cdf, numeric(1))
    interval <- findInterval(levels, p)
    stopifnot(all(interval > 0L & interval < length(grid)))
    cuts <- vapply(seq_along(levels), function(i) {
      k <- interval[i]
      uniroot(function(z) cdf(z) - levels[i], grid[k + 0:1],
              f.lower = p[k] - levels[i], f.upper = p[k + 1] - levels[i],
              tol = 1e-12 * span, check.conv = TRUE)$root
    }, numeric(1))
    stopifnot(all(diff(cuts) > 0))
    function(t) 1L + findInterval(t, cuts, left.open = TRUE)
  }
  lapply(seq_along(g$loading), make_column)
}

draw_profiles <- function(g, nu, mapping, seed) {
  # A given replicate shares age, signal and Gaussian draws across models.
  set.seed(seed)
  m <- 500L - length(g$age)
  p <- length(g$loading)
  rows <- sample.int(length(g$age), m, replace = TRUE)
  age <- g$age[rows]
  status <- g$sigma[rows] * rnorm(m)
  truth <- pnorm(status / g$sigma[rows])
  z <- matrix(rnorm(m * p), m, p)
  mult <- if (is.finite(nu)) sqrt(nu / rchisq(m, df = nu)) else rep(1, m)
  noise <- matrix(NA_real_, m, p)
  index <- g$index[rows]
  for (k in unique(index)) {
    ii <- which(index == k)
    noise[ii, ] <- (z[ii, , drop = FALSE] %*% g$local_chol[[k]]) * mult[ii]
  }
  preliminary <- g$median[rows, , drop = FALSE] + outer(status, g$loading) + noise
  y <- vapply(seq_len(p), function(j)
    g$empirical[mapping[[j]](preliminary[, j]), j], numeric(m))
  colnames(y) <- colnames(g$empirical)
  list(data = data.frame(C_age = age, y, check.names = FALSE), truth = truth)
}

# Integrated alpha-precision ----------------------------------------------

# Alaa et al. (2022), equation (8) and Appendix D.4.
# https://proceedings.mlr.press/v162/alaa22a/alaa22a.pdf
# X has 12 numeric columns already scaled with the reference cohort's column minima
# and ranges. Apply the same transformation to new rows, without clipping.
# Each sex gets a separate fit. Only reference rows enter fitting and validation.

.ip_matrix <- function(X) {
  X <- as.matrix(X)
  if (!is.numeric(X) || ncol(X) != 12L || nrow(X) < 1L || any(!is.finite(X))) {
    stop("X must contain at least one row and exactly 12 finite numeric columns.")
  }
  X
}

# Each item is the input to the next layer. The last item is the linear output.
.ip_forward <- function(X, weights) {
  activation <- vector("list", length(weights) + 1L)
  activation[[1L]] <- X
  for (i in seq_along(weights)) {
    z <- activation[[i]] %*% weights[[i]]
    if (i < length(weights)) z <- pmax(z, 0)
    activation[[i + 1L]] <- z
  }
  activation
}

# For fixed distances d_i^2, minimizing t + mean(max(d_i^2-t, 0))/nu over
# t >= 0 gives a (1-nu)-quantile. The profiled loss is the weighted upper
# n*nu tail mean. Splitting the mass at the threshold equally across ties
# gives a valid subgradient even when the tail contains less than one row.
.ip_tail <- function(squared_distances, nu) {
  mass <- length(squared_distances) * nu
  k <- length(squared_distances) - ceiling(mass) + 1L
  threshold <- sort.int(squared_distances, partial = k)[k]
  above <- squared_distances > threshold
  boundary <- squared_distances == threshold
  weights <- as.numeric(above)
  weights[boundary] <- (mass - sum(above)) / sum(boundary)
  list(threshold = threshold, probability = weights / mass)
}

.ip_gradient <- function(activation, weights, residuals, probability) {
  gradient <- vector("list", length(weights))
  delta <- 2 * probability * residuals
  for (i in rev(seq_along(weights))) {
    gradient[[i]] <- crossprod(activation[[i]], delta)
    if (i > 1L) {
      delta <- tcrossprod(delta, weights[[i]]) * (activation[[i]] > 0)
    }
  }
  gradient
}

# Implementation choices fixed in advance: He-normal hidden initialization,
# output sd = 1/sqrt(32), full-batch AdamW, 400 updates, lr .001,
# beta1 .9, beta2 .999, epsilon 1e-8, decoupled weight decay .01.
# Keep the earliest epoch attaining the smallest reference holdout loss (including
# initialization). Evaluate the holdout at the training-optimized radius for
# that epoch. The alpha-support radii are separately estimated from all reference
# rows by the caller after the weights have been frozen.
fit_ip_embedding <- function(X, seed) {
  X <- .ip_matrix(X)
  if (nrow(X) < 2L) stop("At least two reference rows are required for the split.")
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("seed must be a single nonnegative integer.")
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  train_rows <- sort(sample.int(nrow(X), floor(.8 * nrow(X))))
  train <- X[train_rows, , drop = FALSE]
  validation <- X[-train_rows, , drop = FALSE]
  widths <- c(12L, 32L, 32L, 32L, 25L)
  weights <- lapply(seq_len(length(widths) - 1L), function(i) {
    sd <- sqrt(if (i < 4L) 2 / widths[i] else 1 / widths[i])
    matrix(rnorm(widths[i] * widths[i + 1L], sd = sd), nrow = widths[i])
  })
  nu <- .01
  lr <- .001
  decay <- .01
  epochs <- 400L
  m <- v <- lapply(weights, function(w) 0 * w)
  best_loss <- Inf
  for (epoch in 0:epochs) {
    activation <- .ip_forward(train, weights)
    residuals <- activation[[5L]] - 1
    squared <- rowSums(residuals^2)
    tail <- .ip_tail(squared, nu)
    heldout <- .ip_forward(validation, weights)[[5L]]
    validation_loss <- tail$threshold +
      mean(pmax(rowSums((heldout - 1)^2) - tail$threshold, 0)) / nu
    if (validation_loss < best_loss) {
      best_loss <- validation_loss
      best <- list(weights = weights, epoch = epoch, radius_squared = tail$threshold,
                   training_loss = sum(tail$probability * squared),
                   validation_loss = best_loss, train_rows = train_rows, seed = seed)
    }
    if (epoch == epochs) break
    gradients <- .ip_gradient(activation, weights, residuals, tail$probability)
    step <- epoch + 1L
    for (i in seq_along(weights)) {
      m[[i]] <- .9 * m[[i]] + .1 * gradients[[i]]
      v[[i]] <- .999 * v[[i]] + .001 * gradients[[i]]^2
      m_hat <- m[[i]] / (1 - .9^step)
      v_hat <- v[[i]] / (1 - .999^step)
      weights[[i]] <- (1 - lr * decay) * weights[[i]] -
        lr * m_hat / (sqrt(v_hat) + 1e-8)
    }
  }
  best
}

ip_radius <- function(fit, X) {
  residuals <- .ip_forward(.ip_matrix(X), fit$weights)[[5L]] - 1
  sqrt(rowSums(residuals^2))
}

# The linear interpolating empirical quantile (R type 7) crosses each
# synthetic radius at a known alpha. Between consecutive crossings the
# precision curve is constant, so the absolute deviation integrates exactly.
precision_score <- function(real_sorted, synthetic) {
  n <- length(real_sorted)
  m <- length(synthetic)
  stopifnot(n > 1L, m > 0L, !is.unsorted(real_sorted),
            all(is.finite(real_sorted)), all(is.finite(synthetic)))
  below <- findInterval(synthetic, real_sorted, left.open = TRUE)
  hits <- rep(Inf, m)
  hits[below == 0L] <- 0
  inside <- which(below > 0L & below < n)
  j <- below[inside]
  fraction <- (synthetic[inside] - real_sorted[j]) /
    (real_sorted[j + 1L] - real_sorted[j])
  hits[inside] <- ((j - 1L) + fraction) / (n - 1L)
  hits <- sort(hits)
  breaks <- sort(unique(c(0, hits[is.finite(hits)], 1)))
  left <- head(breaks, -1L)
  right <- tail(breaks, -1L)
  p <- findInterval((left + right) / 2, hits) / m
  twice_area <- sum((right - p) * abs(right - p) - (left - p) * abs(left - p))
  1 - twice_area
}

# Each one-class model is fitted once on the sex-specific reference profiles.
# The resulting function uses the same scaling on every generated cohort.
fit_precision <- function(reference, seed) {
  x <- as.matrix(reference)
  low <- apply(x, 2L, min)
  span <- apply(x, 2L, max) - low
  stopifnot(all(span > 0))
  normalize <- function(y) sweep(sweep(as.matrix(y), 2L, low, "-"), 2L, span, "/")
  fit <- fit_ip_embedding(normalize(x), seed)
  base <- sort(ip_radius(fit, normalize(x)))
  function(synthetic) precision_score(base, ip_radius(fit, normalize(synthetic)))
}

# Rank recovery and tail F-scores -----------------------------------------

# Each cohort is fitted jointly within sex, then scored on new subjects only.
score_semi_cohort <- function(reference, synthetic, seed) {
  pooled <- rbind(reference, synthetic$data)
  age <- pooled$C_age
  y <- as.matrix(pooled[, -1L])
  test <- nrow(reference) + seq_len(nrow(synthetic$data))
  truth <- synthetic$truth
  conditional <- suppressWarnings(fit_clock_conditional_ranks(y, age))
  ranks <- conditional$training
  weights <- clock_weights(ranks, "vote")
  fusion <- vapply(c("weighted", "brown", "msar", "mk_depth"), function(method)
    fuse_conditional_ranks(ranks, method, weights, msar_iterations = 10L,
                           seed = seed)$rank_score, numeric(length(age)))
  colnames(fusion) <- c("Weighted Average", "Brown", "MSAR", "MK-Depth")
  rmem <- fit_direct_rmem(y, direct_rmem_design(age))$score
  eaa <- eaa_scores(y, age, conditional)
  pct <- step3(cbind(fusion, RMEM = rmem, ranks), age,
               h = 5 * length(age)^(-1/5))[test, , drop = FALSE]

  # EAA percentiles use the pooled sex-specific scores without age windows.
  average <- eaa[, "Mean-EAA"]
  pc1 <- eaa[, "PC1-EAA"]
  pct <- cbind(pct[, 1:5],
               "Mean-EAA" = pnorm((average[test] - mean(average)) / sd(average)),
               "PC1-EAA" = rank(pc1, ties.method = "max")[test] / length(age),
               pct[, colnames(ranks)])
  stopifnot(ncol(pct) == 18L, all(is.finite(pct)))
  # Preserve the underlying order if the Gaussian CDF rounds to 0 or 1.
  order_scores <- pct
  order_scores[, colnames(eaa)] <- eaa[test, ]
  local <- local_metrics(truth, order_scores, age[test])$local_c_index
  spearman <- vapply(seq_len(ncol(pct)), function(j) {
    z <- order_scores[, j]
    if (length(unique(z)) < 2L) return(NA_real_)
    cor(truth, z, method = "spearman")
  }, numeric(1))
  groups <- aging_quantile_groups(truth)
  accuracy <- apply(pct, 2L, function(z) mean(aging_quantile_groups(z) == groups))
  metrics <- cbind(accuracy = accuracy, spearman = spearman, local_c_index = local,
                   rank_mae = colMeans(abs(sweep(pct, 1L, truth, "-"))))

  # Main and supplementary F-score figures feature the same eight methods.
  show <- c(colnames(fusion), "RMEM", colnames(eaa), "DNAmAgeHannum")
  threshold <- list(fast = (100 - 1:25) / 100, slow = (1:25) / 100)
  curves <- array(NA_real_, c(25, length(show), 2),
                  list(q = (1:25) / 100, method = show, side = names(threshold)))
  for (side in names(threshold)) {
    compare <- if (side == "fast") ">=" else "<="
    actual <- outer(truth, threshold[[side]], compare)
    for (method in show) {
      selected <- outer(pct[, method], threshold[[side]], compare)
      den <- colSums(actual) + colSums(selected)
      curves[, method, side] <- ifelse(den > 0, 2 * colSums(actual & selected) / den,
                                       NA_real_)
    }
  }
  list(metrics = metrics, curves = curves)
}

# Summarize replicates and run one noise setting --------------------------

# Calculate a mean and Monte Carlo SE only from defined replications.
summarize_draws <- function(runs, key) {
  B <- length(runs)
  x <- runs[[1L]][[key]]
  z <- matrix(unlist(lapply(runs, "[[", key), use.names = FALSE), ncol = B)
  n <- rowSums(is.finite(z))
  avg <- rowMeans(z, na.rm = TRUE)
  avg[n == 0L] <- NA_real_
  err <- apply(z, 1L, sd, na.rm = TRUE) / sqrt(n)
  index <- expand.grid(dimnames(x), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  data.frame(index, mean = avg, mcse = err, n_defined = n, n_replicates = B)
}

run_setting <- function(job) {
  s <- job$sex
  model <- job$model
  B <- length(job$seeds)
  message("Semi-synthetic: ", s, ", ", model, ", ", B, " replicate(s)")
  mapping <- make_mapping(job$g, job$df, B)
  runs <- lapply(seq_len(B), function(i) {
    if (i %% 50L == 0L) message("  Replicate ", i, " / ", B)
    seed <- job$seeds[i]
    syn <- draw_profiles(job$g, job$df, mapping, seed)
    scores <- score_semi_cohort(job$reference, syn, seed)
    scores$ip <- job$precision(syn$data)
    scores
  })
  stats <- summarize_draws(runs, "metrics")
  names(stats)[1:2] <- c("method", "metric")
  top <- subset(stats, metric == "accuracy" & method %in% names(job$reference)[-1L])
  ranks <- data.frame(setting = model, sex = s, method = stats$method,
    metric = stats$metric, n_defined = stats$n_defined, n_replicates = B,
    mean_100 = 100 * stats$mean, mcse_100 = 100 * stats$mcse,
    top_clock = stats$method == top$method[which.max(top$mean)])
  f <- summarize_draws(runs, "curves")
  curves <- data.frame(model, sex = s, side = f$side, method = f$method,
    q = as.numeric(f$q), f_score = f$mean, mcse = f$mcse,
    n_defined = f$n_defined, n_replicates = B)
  ip <- vapply(runs, "[[", numeric(1), "ip")
  fidelity <- data.frame(setting = model, sex = s, n_replicates = B,
    mean_ip = mean(ip), mcse_ip = sd(ip) / sqrt(B),
    mean_abs_coverage_gap_points = 100 * (1 - mean(ip)) / 2)
  list(ranks = ranks, curves = curves, fidelity = fidelity)
}

# Run both sexes under Gaussian, t1, t3, t5 and t10 noise -----------------

run_semi_synthetic <- function(reps = 1000L, workers = 1L) {
  check_run_size(reps, workers)
  B <- as.integer(reps)
  workers <- as.integer(workers)
  input <- "synthetic.csv"
  for (pkg in c("quantreg", "transport")) .require_package(pkg)
  output <- "results/semi_synthetic"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  columns <- c("AC_SexH", "C_age", "DNAmAge", "DNAmAgeHannum", "DNAmPhenoAge",
               "DNAmAgeSkinBloodClock", "DNAmGrimAge", "DNAmTL", "ZhangY2017",
               "McEwenL2019", "ZhangQ2019", "LuA2023p2", "FuentealbaM2025")
  cohort <- read.csv(input, check.names = FALSE)[, columns]
  if (!is.numeric(as.matrix(cohort)) || any(!is.finite(as.matrix(cohort))) ||
      nrow(cohort) != 525L || sum(cohort$AC_SexH == 2) != 278L ||
      sum(cohort$AC_SexH == 1) != 247L)
    stop("Use complete oriented readings for 278 female and 247 male reference profiles.")
  sex_codes <- c(female = 2L, male = 1L)
  noise <- c(gaussian = Inf, t1 = 1, t3 = 3, t5 = 5, t10 = 10)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(120452019L)
  schedule <- matrix(sample.int(.Machine$integer.max, 4000L), ncol = 4L)
  embedding_seed <- c(female = 202601L, male = 202602L)

  # The generator and one-class reference fit are shared across the five models.
  tasks <- diagnostics <- coverages <- list()
  for (s in names(sex_codes)) {
    reference <- cohort[cohort$AC_SexH == sex_codes[[s]], -1L]
    g <- prepare_generator(reference)
    precision <- fit_precision(reference, embedding_seed[[s]])
    coverages[[s]] <- data.frame(sex = s, clock = names(reference)[-1L],
                                coverage_95 = g$coverage)
    diagnostics[[s]] <- data.frame(sex = s, n_reference = nrow(reference),
      n_generated = 500L - nrow(reference), fitted_strength = g$signal,
      rescaled_strength = 0.80, median_coverage_95 = median(g$coverage))
    for (model in names(noise)) {
      tasks[[paste(s, model)]] <- list(sex = s, reference = reference, g = g,
        precision = precision, model = model, df = noise[[model]],
        seeds = schedule[seq_len(B), match(s, names(sex_codes))])
    }
  }

  run_all <- function() {
    if (workers == 1L) return(lapply(tasks, run_setting))
    cluster <- parallel::makeCluster(min(workers, length(tasks)))
    on.exit(parallel::stopCluster(cluster))
    parallel::clusterEvalQ(cluster, {
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      source("semi_synthetic.R")
      NULL
    })
    parallel::parLapplyLB(cluster, tasks, run_setting)
  }
  results <- run_all()
  write_result <- function(rows, name) {
    write.csv(do.call(rbind, rows), file.path(output, name), row.names = FALSE)
  }
  write_result(lapply(results, "[[", "ranks"), "rank-results-100.csv")
  curves <- do.call(rbind, lapply(results, "[[", "curves"))
  # The text reports equally weighted means over the two sexes and two tails.
  # At each q, first average over defined replicates within each sex and tail.
  id <- interaction(curves$model, curves$method, curves$q, drop = TRUE)
  stopifnot(all(table(id) == 4L))
  curves$mean_across_sexes_and_tails <- ave(curves$f_score, id, FUN = mean)
  cell <- interaction(curves$model, curves$sex, curves$side, curves$q, drop = TRUE)
  curves$highest_in_panel <- curves$f_score == ave(curves$f_score, cell,
    FUN = function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  write.csv(curves, file.path(output, "f-score.csv"), row.names = FALSE)
  write_result(lapply(results, "[[", "fidelity"), "fidelity-summary.csv")
  write_result(diagnostics, "generator-diagnostics.csv")
  write_result(coverages, "gaussian-coverage.csv")
  message("Semi-synthetic results saved in ", output)
  invisible(output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript semi_synthetic.R [replications] [workers]")
  do.call(run_semi_synthetic, as.list(as.numeric(args)))
}
