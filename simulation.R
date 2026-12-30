# BioRank | 1. Model-based simulation and shared methods
#
# Extract the files to the same folder and set it as the working directory.
# Install once if needed:
# install.packages(c("mgcv", "quantreg", "transport", "ggplot2", "patchwork", "scales"))
#
# R console:
#   source("simulation.R")
#   run_biorank(2, 2)        # short run of both experiments and all six plots
#   run_biorank(1000, 4)     # study replication count with four workers
#   run_simulation(1000, 4)  # model-based simulation only
# Command line: Rscript simulation.R 1000 4
#
# The public synthetic.csv contains 525 artificial profiles. The restricted
# ELEMENT cohort is not included. Re-estimating age curves and generators
# from the public input illustrates the methods and gives different numbers.
# AC_SexH is 2 for female and 1 for male. Clock outputs are already oriented.
# Each run replaces the corresponding CSV summaries under results/.


# Run all three parts -----------------------------------------------------

run_biorank <- function(reps = 2L, workers = 2L) {
  if (!all(file.exists(c("simulation.R", "semi_synthetic.R", "plots.R", "synthetic.csv"))))
    stop("Set the working directory to the folder containing the three scripts and synthetic.csv.")
  check_run_size(reps, workers)
  required <- c("mgcv", "quantreg", "transport", "ggplot2", "patchwork", "scales")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the following R packages first: ",
                            paste(missing, collapse = ", "))
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows")
    "Rscript.exe" else "Rscript")
  # Separate R processes prevent objects from one experiment affecting another.
  for (stage in c("simulation", "semi_synthetic", "plots")) {
    script <- paste0(stage, ".R")
    arguments <- if (stage != "plots") c(reps, workers)
    message("Running ", script)
    status <- system2(exe, c("--vanilla", script, arguments))
    if (status != 0L) stop("Execution failed in ", script)
  }
  message("Finished. See results/simulation, results/semi_synthetic and results/plots.")
  invisible(NULL)
}

check_run_size <- function(reps, workers) {
  check_count <- function(x, limit) {
    length(x) == 1L && is.numeric(x) && is.finite(x) &&
      x >= 1 && x <= limit && x == floor(x)
  }
  if (!check_count(reps, 1000) || !check_count(workers, .Machine$integer.max))
    stop("Supply 1 to 1000 replications and a positive integer number of workers.")
  invisible(NULL)
}


# Optional regeneration of the public example -----------------------------

# With no arguments this returns the example as an R data frame.
# To recreate the input file, call make_synthetic("synthetic.csv").
make_synthetic <- function(path = NULL) {
  # Run from the project root. No participant data or fitted models are read.
  # All trajectories, scales and loadings below are illustrative design choices.
  set.seed(413582L)
  clock_names <- c("DNAmAge", "DNAmAgeHannum", "DNAmPhenoAge",
                   "DNAmAgeSkinBloodClock", "DNAmGrimAge", "DNAmTL",
                   "ZhangY2017", "McEwenL2019", "ZhangQ2019",
                   "LuA2023p2", "FuentealbaM2025")

  make_stratum <- function(n, sex) {
    age <- runif(n, 9.8, 18)
    x <- age - 14
    p <- length(clock_names)
    # Oriented scores: larger values indicate more advanced status.
    # DNAmTL and FuentealbaM2025 already use the reversed direction.
    intercept <- c(14, 13, 10, 14, 27, -7.9, -3, 14, 15, 10, -0.88)
    slope <- c(1.0, 1.1, 1.4, 0.9, 1.0, 0.035, 0.045, 0.8, 1.1, 0.6, 0.004)
    spread <- c(3.0, 2.3, 3.6, 1.2, 2.2, 0.16, 0.32, 0.9, 1.8, 2.0, 0.012)
    loading <- c(.50, .76, .69, .59, .58, .45, .47, .42, .73, .46, .43)
    trend <- x + 0.3 * sin(x) + if (sex == 2L) 0.15 else -0.15
    mu <- sweep(outer(trend, slope), 2, intercept, "+")
    common <- rnorm(n)
    errors <- matrix(rnorm(n * p), n, p)
    z <- outer(common, loading) + sweep(errors, 2, sqrt(1 - loading^2), "*")
    y <- mu + sweep(z * (1 + 0.035 * x), 2, spread, "*")
    colnames(y) <- clock_names
    data.frame(AC_SexH = sex, C_age = age, y, check.names = FALSE)
  }
  example <- rbind(make_stratum(278L, 2L), make_stratum(247L, 1L))
  if (!is.null(path)) write.csv(example, path, row.names = FALSE)
  invisible(example)
}


# Shared methods for the two experiments ----------------------------------

.require_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required for this function. Install it before running this analysis.",
                 package), call. = FALSE)
  }
  invisible(TRUE)
}

.with_local_seed <- function(seed, expression) {
  if (is.null(seed)) return(force(expression))
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) previous <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (existed) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expression)
}

.numeric_matrix <- function(x, name = "x", min_rows = 1L, min_cols = 1L) {
  x <- as.matrix(x)
  if (!is.numeric(x) || nrow(x) < min_rows || ncol(x) < min_cols ||
      anyNA(x) || any(!is.finite(x)))
    stop(name, " must be a finite numeric matrix with sufficient rows and columns.", call. = FALSE)
  storage.mode(x) <- "double"
  x
}

.numeric_vector <- function(x, name = "x") {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)))
    stop(name, " must be numeric and finite; factor level codes are not ages.", call. = FALSE)
  as.numeric(x)
}

.normalise_weights <- function(weights, n_clocks, clock_names = NULL) {
  if (length(n_clocks) != 1L || !is.numeric(n_clocks) || !is.finite(n_clocks) ||
      n_clocks < 1L || n_clocks != as.integer(n_clocks))
    stop("n_clocks must be a positive integer.", call. = FALSE)
  if (!is.null(clock_names) && (length(clock_names) != n_clocks ||
      anyNA(clock_names) || any(!nzchar(clock_names)) || anyDuplicated(clock_names)))
    stop("Clock column names must be unique, nonempty, and match n_clocks.", call. = FALSE)
  if (is.null(weights)) weights <- rep(1 / n_clocks, n_clocks)
  if (!is.null(names(weights))) {
    if (is.null(clock_names))
      stop("Named weights require named clock columns; use an unnamed vector for positional weights.", call. = FALSE)
    if (anyNA(names(weights)) || any(!nzchar(names(weights))) ||
        anyDuplicated(names(weights)) || !setequal(names(weights), clock_names))
      stop("Named weights must identify each requested clock exactly once.", call. = FALSE)
    weights <- weights[clock_names]
  }
  if (!is.numeric(weights) || length(weights) != n_clocks || anyNA(weights) ||
      any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0)
    stop("Weights must be finite, nonnegative, and have positive total mass.", call. = FALSE)
  # Scale before summing: finite entries can otherwise overflow in total.
  weights <- weights / max(weights)
  weights <- weights / sum(weights)
  if (!is.null(clock_names)) names(weights) <- clock_names
  weights
}

epanechnikov_kernel <- function(u) {
  ifelse(abs(u) <= 1, 0.75 * (1 - u^2), 0)
}


# Step 1. Estimate conditional clock percentiles from the spline quantiles.
fit_clock_conditional_ranks <- function(clock_matrix, age, qr_knots = NULL,
                                        qr_degree = 3L,
                                        quantile_grid = seq(0.01, 0.99, by = 0.01),
                                        rank_clip = c(0.001, 0.999)) {
  # Fixed grid/clipping defaults describe the recorded finite implementation.
  # They do not remove numerical approximation error as n grows. To target an
  # untrimmed asymptotic CDF, refine the grid and tail coverage and account for
  # any clipping; endpoint-singular fusers may instead use a declared trimmed
  # population rule on score regions satisfying the density assumptions.
  .require_package("quantreg")
  y <- .numeric_matrix(clock_matrix, "clock_matrix", min_rows = 5L)
  age <- .numeric_vector(age, "age")
  if (length(age) != nrow(y) || any(!is.finite(age)) || diff(range(age)) <= 0)
    stop("Conditional ranks require finite, nonconstant ages.", call. = FALSE)
  tau <- sort(unique(as.numeric(quantile_grid)))
  if (length(tau) < 2L || any(!is.finite(tau)) || min(tau) <= 0 || max(tau) >= 1)
    stop("quantile_grid must contain at least two distinct levels strictly between zero and one.")
  if (length(rank_clip) != 2L || rank_clip[1] < 0 || rank_clip[2] > 1 ||
      rank_clip[1] >= rank_clip[2]) stop("Invalid rank_clip.")
  if (is.null(qr_knots)) qr_knots <- floor(length(age)^(1 / 4))
  qr_knots <- as.integer(qr_knots)
  qr_degree <- as.integer(qr_degree)
  if (qr_knots < 0 || qr_degree < 1 || qr_degree > 3)
    stop("Use qr_knots >= 0 and qr_degree in 1:3.")
  internal <- if (qr_knots) unique(as.numeric(stats::quantile(
    age, seq_len(qr_knots) / (qr_knots + 1), names = FALSE))) else numeric()
  internal <- internal[internal > min(age) & internal < max(age)]
  make_basis <- function(knots) splines::bs(age, knots = knots, degree = qr_degree,
                                          intercept = FALSE, Boundary.knots = range(age))
  basis <- make_basis(internal)
  design <- cbind(intercept = 1, basis)
  while ((qr(design)$rank < ncol(design) || ncol(design) >= length(age)) && length(internal)) {
    internal <- internal[-length(internal)]
    basis <- make_basis(internal)
    design <- cbind(intercept = 1, basis)
  }
  if (qr(design)$rank < ncol(design) || ncol(design) >= length(age))
    stop("Insufficient distinct ages for the requested spline degree; reduce qr_degree.")
  coefficients <- lapply(seq_len(ncol(y)), function(j) {
    vapply(tau, function(t) {

      fit <- quantreg::rq.fit.br(design, y[, j], tau = t)
      as.numeric(fit$coefficients)
    }, numeric(ncol(design)))
  })
  object <- structure(list(age = age, basis = basis, coefficients = coefficients,
                           tau = tau, rank_clip = rank_clip, n_clocks = ncol(y),
                           clock_names = colnames(y)), class = "clock_rank_fit")
  object$training <- predict_clock_conditional_ranks(object, y, age)
  object
}

predict_clock_conditional_ranks <- function(object, clock_matrix, age) {
  # Counting fitted quantiles <= the observed value is the same as sorting
  # them and using findInterval, including when the fitted values are tied.
  values <- as.matrix(clock_matrix)
  design <- cbind(intercept = 1, stats::predict(object$basis, newx = age))
  grid <- c(0, head(object$tau, -1L), 1)
  ranks <- vapply(seq_len(ncol(values)), function(j) {
    fitted <- design %*% object$coefficients[[j]]
    index <- rowSums(fitted <= values[, j]) + 1L
    pmin(object$rank_clip[2], pmax(object$rank_clip[1], grid[index]))
  }, numeric(nrow(values)))
  matrix(ranks, nrow = nrow(values), ncol = ncol(values),
    dimnames = list(rownames(values), object$clock_names))
}

# Step 2. Use the five manuscript weighting rules and the four fusion methods.
fit_clock_normalization <- function(clock_matrix, age, eta = 0.2) {
  # Supplement S.1.5: empirical type-1 age quantiles stretched by 1 + eta.
  y <- .numeric_matrix(clock_matrix, "clock_matrix", min_rows = 2L)
  age <- .numeric_vector(age, "age")
  if (length(age) != nrow(y) || any(!is.finite(age)) || diff(range(age)) <= 0 ||
      length(eta) != 1L || !is.finite(eta) || eta < 0)
    stop("Normalization requires nonconstant finite ages and eta >= 0.", call. = FALSE)
  xmin <- min(age); xrange <- diff(range(age))
  expanded_range <- (1 + eta) * xrange
  lower <- mean(range(age)) - expanded_range / 2
  n <- nrow(y)
  normalized <- vapply(seq_len(ncol(y)), function(j) {
    p <- (rank(y[, j], ties.method = "average") - 0.5) / n
    q <- as.numeric(stats::quantile(age, p, type = 1, names = FALSE))
    lower + (q - xmin) / xrange * expanded_range
  }, numeric(n))
  normalized <- matrix(normalized, nrow = n, ncol = ncol(y), dimnames = dimnames(y))
  structure(list(training = normalized, raw = y, age = age, eta = eta,
                 xmin = xmin, xrange = xrange, lower = lower,
                 expanded_range = expanded_range), class = "clock_normalization")
}


inverse_deviation_weights <- function(deviation) {
  if (!length(deviation) || any(!is.finite(deviation)) || any(deviation < 0))
    stop("Deviations must be nonnegative and finite.")
  if (any(deviation == 0)) return(as.numeric(deviation == 0) / sum(deviation == 0))
  inverse <- min(deviation) / deviation
  inverse / sum(inverse)
}

clock_weights <- function(conditional_ranks, scheme = c("equal", "madm", "vote", "dev_y", "dev_x"),
                           normalized_clocks = NULL, age = NULL,
                           vote_cutoffs = c(0.25, 0.75)) {
  u <- .numeric_matrix(conditional_ranks, "conditional_ranks")
  scheme <- match.arg(scheme)
  if (any(u < 0 | u > 1)) stop("Conditional ranks must lie in [0,1].")
  j <- ncol(u)
  weights <- switch(scheme,
    equal = rep(1 / j, j),
    madm = inverse_deviation_weights(colMeans(abs(u - apply(u, 1L, stats::median)))),
    vote = {
      if (length(vote_cutoffs) != 2L || vote_cutoffs[1] <= 0 ||
          vote_cutoffs[2] >= 1 || vote_cutoffs[1] >= vote_cutoffs[2]) stop("Invalid vote_cutoffs.")
      group <- matrix(2L, nrow(u), j)
      group[u <= vote_cutoffs[1]] <- 1L
      group[u >= vote_cutoffs[2]] <- 3L
      counts <- vapply(1:3, function(k) rowSums(group == k), numeric(nrow(u)))
      counts <- matrix(counts, nrow = nrow(u), ncol = 3L)
      # Ties favor normal, then fast, then slow, exactly as Supplement S.1.4.
      winner <- c(2L, 3L, 1L)[max.col(counts[, c(2, 3, 1), drop = FALSE], ties.method = "first")]
      agreement <- colMeans(group == winner)
      agreement / sum(agreement)
    },
    dev_y = {
      z <- .numeric_matrix(normalized_clocks, "normalized_clocks")
      if (!identical(dim(z), dim(u))) stop("Normalized clocks and conditional ranks must match.")
      inverse_deviation_weights(colMeans(abs(z - apply(z, 1L, stats::median))))
    },
    dev_x = {
      z <- .numeric_matrix(normalized_clocks, "normalized_clocks")
      if (!identical(dim(z), dim(u)) || length(age) != nrow(u) || any(!is.finite(age)))
        stop("Dev-X requires matched normalized clocks and finite ages.")
      inverse_deviation_weights(colMeans(abs(z - as.numeric(age))))
    })
  stats::setNames(weights, colnames(u))
}

brown_fusion <- function(conditional_ranks, weights = NULL, calibration = NULL) {
  u <- .numeric_matrix(conditional_ranks, "conditional_ranks", min_rows = 1L)
  if (any(u < 0 | u > 1)) stop("Conditional ranks must lie in [0,1].")
  u <- pmin(pmax(u, 0.001), 0.999)
  w <- .normalise_weights(weights, ncol(u), colnames(u))
  # Preserve the Supplement's upper-log midrank WORKING covariance. It need
  # not equal Cov(-2 log U) for a general asymmetric joint distribution.
  # The returned value is a fusion score; no p-value validity is asserted.
  if (is.null(calibration)) {
    if (nrow(u) < 2L) stop("Brown calibration requires at least two reference subjects.")
    v <- apply(u, 2L, function(z) -2 * log1p(-(rank(z, ties.method = "average") - 0.5) / length(z)))
    v <- matrix(v, nrow(u), ncol(u))
    variance <- as.numeric(crossprod(w, stats::cov(v) %*% w))
    mu <- 2 * sum(w)
    if (!is.finite(variance) || variance <= 0) stop("Brown reference variance is not positive.")
    calibration <- list(scale = variance / (2 * mu), df = 2 * mu^2 / variance)
  }
  if (!is.list(calibration) || length(calibration$scale) != 1L ||
      length(calibration$df) != 1L || !is.numeric(calibration$scale) ||
      !is.numeric(calibration$df) || !is.finite(calibration$scale) ||
      !is.finite(calibration$df) || calibration$scale <= 0 || calibration$df <= 0)
    stop("Brown calibration requires finite positive scale and df.", call. = FALSE)
  log_score <- as.vector((-2 * log(u)) %*% w)
  score <- stats::pchisq(log_score / calibration$scale,
                         df = calibration$df, lower.tail = FALSE)
  list(score = score, calibration = calibration, increasing_log_score = -log_score,
       reference_is_working = TRUE)
}

msar_fusion <- function(conditional_ranks, weights = NULL, iterations = 10L,
                        covariance_tolerance = 1e-10) {
  # Supplement S.1.3: iterated spatial positions and a shifted weighted norm.
  # This cohort-level score is not guaranteed to preserve coordinatewise order.
  u <- .numeric_matrix(conditional_ranks, "conditional_ranks", min_rows = 2L)
  if (any(u < 0 | u > 1)) stop("Conditional ranks must lie in [0,1].")
  w <- .normalise_weights(weights, ncol(u), colnames(u))
  if (length(iterations) != 1L || !is.numeric(iterations) || !is.finite(iterations) ||
      iterations < 1L || iterations != as.integer(iterations))
    stop("iterations must be a positive integer.")
  if (length(covariance_tolerance) != 1L || !is.finite(covariance_tolerance) ||
      covariance_tolerance <= 0) stop("covariance_tolerance must be finite and positive.")
  n <- nrow(u); j <- ncol(u)
  current <- apply(u, 2L, function(v) (rank(v, ties.method = "average") - 0.5) / n)
  current <- matrix(current, n, j)
  fallback <- logical(iterations)
  for (stage in seq_len(iterations)) {
    covariance <- matrix(stats::cov(current), j, j)
    inverse <- tryCatch({
      if (rcond(covariance) <= covariance_tolerance) stop("Nearly singular covariance")
      solve(covariance)
    }, error = function(e) NULL)
    fallback[stage] <- is.null(inverse)
    next_positions <- matrix(0, n, j)
    for (i in seq_len(n)) {
      difference <- sweep(current, 2L, current[i, ], FUN = function(a, b) b - a)
      transformed <- if (is.null(inverse)) difference else difference %*% inverse
      denominator <- sqrt(pmax(0, rowSums(difference * transformed)))
      good <- denominator > covariance_tolerance
      if (any(good)) next_positions[i, ] <- 4 / (pi * n) *
        colSums(transformed[good, , drop = FALSE] / denominator[good])
    }
    current <- next_positions
  }
  shift <- min(current)
  score <- pi / 4 * sqrt(as.vector((current - shift)^2 %*% w))
  list(score = score, positions = current, euclidean_fallback = fallback,
       iterations = iterations)
}

mk_depth_fusion <- function(conditional_ranks, weights = NULL, seed = 13L,
                            covariance_ridge = 1e-8) {
  # MK-Depth uses a signed projection of the assigned reference points.
  .require_package("transport")
  u <- .numeric_matrix(conditional_ranks, "conditional_ranks", min_rows = 2L)
  if (any(u < 0 | u > 1)) stop("Conditional ranks must lie in [0,1].")
  if (length(covariance_ridge) != 1L || !is.finite(covariance_ridge) || covariance_ridge <= 0)
    stop("covariance_ridge must be finite and positive.")
  n <- nrow(u); j <- ncol(u)
  w <- .normalise_weights(weights, j, colnames(u))
  center <- colMeans(u)
  scale <- apply(u, 2L, stats::sd)
  scale[!is.finite(scale) | scale == 0] <- 1
  standardized <- sweep(sweep(u, 2L, center, "-"), 2L, scale, "/")
  covariance <- matrix(stats::cov(standardized), j, j)
  covariance <- (covariance + t(covariance)) / 2
  w_half <- diag(sqrt(w), nrow = j)
  reference_covariance <- w_half %*% covariance %*% w_half
  eigenvalues <- eigen(reference_covariance, symmetric = TRUE, only.values = TRUE)$values
  if (max(eigenvalues) <= .Machine$double.eps)
    return(list(score = rep(0, n), assignment = seq_len(n), ridge_added = 0,
                reference_covariance = reference_covariance, sign = 1L))
  ridge <- max(0, covariance_ridge * max(1, max(eigenvalues)) - min(eigenvalues))
  reference_covariance <- reference_covariance + diag(ridge, j)
  reference <- .with_local_seed(seed, matrix(stats::rnorm(n * j), n, j)) %*%
    chol(reference_covariance)
  xx <- standardized %*% w_half
  zz <- reference %*% w_half
  cost <- pmax(outer(rowSums(xx^2), rowSums(zz^2), "+") - 2 * tcrossprod(xx, zz), 0)
  # Unit masses are a common rescaling of 1/n and give the same assignment.
  # They avoid artificial tiny split flows from rounding fractional margins.
  plan <- transport::transport(rep(1, n), rep(1, n),
                               costm = cost, method = "revsimplex")
  if (any(pmin(abs(plan$mass), abs(plan$mass - 1)) > 1e-6))
    stop("The transport solver returned nonintegral unit-mass flows.", call. = FALSE)
  positive <- plan$mass > 0.5
  selected <- plan[positive, , drop = FALSE]
  # Equal masses admit an optimal permutation. Do not overwrite split flows.
  if (nrow(selected) != n || anyDuplicated(selected$from) || anyDuplicated(selected$to))
    stop("The transport solver did not return a one-to-one optimal assignment.", call. = FALSE)
  assignment <- integer(n)
  assignment[selected$from] <- selected$to
  leading <- eigen(reference_covariance, symmetric = TRUE)$vectors[, 1L]
  projection <- as.vector(reference[assignment, , drop = FALSE] %*% leading)
  alignment <- suppressWarnings(stats::cor(projection, as.vector(standardized %*% w)))
  direction <- if (is.finite(alignment) && alignment < 0) -1L else 1L
  list(score = direction * projection, assignment = assignment,
       reference_covariance = reference_covariance, ridge_added = ridge,
       sign = direction, center = center, scale = scale,
       reference = reference, cost = sum(cost[cbind(seq_len(n), assignment)]))
}

fuse_conditional_ranks <- function(conditional_ranks,
                                    method = c("weighted", "brown", "msar", "mk_depth"),
                                    weights = NULL, msar_iterations = 10L, seed = 13L,
                                    brown_calibration = NULL, covariance_ridge = 1e-8) {
  method <- match.arg(method)
  u <- .numeric_matrix(conditional_ranks, "conditional_ranks")
  if (any(u < 0 | u > 1)) stop("Conditional ranks must lie in [0,1].")
  w <- .normalise_weights(weights, ncol(u), colnames(u))
  result <- switch(method,
    weighted = list(score = as.vector(u %*% w)),
    brown = brown_fusion(u, w, calibration = brown_calibration),
    msar = msar_fusion(u, w, iterations = msar_iterations),
    mk_depth = mk_depth_fusion(u, w, seed = seed, covariance_ridge = covariance_ridge))
  result$method <- method
  # Step 3 depends on score ordering only. For Brown, use the mathematically
  # equivalent -W ordering, so chi-square tail underflow cannot create ties.
  result$rank_score <- if (method == "brown") result$increasing_log_score else result$score
  result
}

# Step 3. Convert scores to age-conditional percentiles using the Epanechnikov kernel.
step3 <- function(scores, age, h = 5 * length(age)^(-1/5)) {
  # Same full-cohort Epanechnikov CDF as local_conditional_cdf, reusing
  # age weights across methods and computing caps using the same operator.
  scores <- as.matrix(scores)
  age_kernel <- epanechnikov_kernel(outer(age, age, "-") / h)
  mass <- rowSums(age_kernel)
  prediction <- vapply(seq_len(ncol(scores)), function(j) {
    value <- scores[, j]
    rowSums(age_kernel * outer(value, value, ">=")) / mass
  }, numeric(length(age)))
  colnames(prediction) <- colnames(scores)
  prediction
}

# Balanced Gaussian mixed model: one fixed age curve per clock, a shared
# random subject intercept, and one residual variance.
direct_rmem_design <- function(age) {
  knots <- floor(length(age)^(1 / 4))
  boundaries <- range(age)
  internal <- unique(as.numeric(stats::quantile(age, seq_len(knots) / (knots + 1),
    names = FALSE)))
  internal <- internal[internal > boundaries[1L] & internal < boundaries[2L]]
  basis <- splines::bs(age, knots = internal, degree = 3L, Boundary.knots = boundaries)
  decomposition <- qr(cbind(1, basis))
  stopifnot(decomposition$rank == ncol(decomposition$qr), decomposition$rank < length(age))
  decomposition
}

fit_direct_rmem <- function(values, design) {
  stopifnot(is.matrix(values), all(is.finite(values)), ncol(values) >= 2L,
    nrow(values) == nrow(design$qr))
  # The same fixed-effect design applies to each clock. After projecting
  # out the fixed curves, REML splits into the within-subject clock
  # contrasts and the direction of the subject mean.
  raw_residual <- qr.resid(design, values)
  subject_mean <- rowMeans(raw_residual)
  n_clocks <- ncol(values)
  df <- nrow(values) - design$rank
  parallel_variance <- n_clocks * sum(subject_mean^2) / df
  perpendicular_variance <- sum((raw_residual - subject_mean)^2) / (df * (n_clocks - 1L))

  tau <- max(0, (parallel_variance - perpendicular_variance) / n_clocks)
  sigma2 <- perpendicular_variance
  if (tau == 0) {
    sigma2 <- (parallel_variance + (n_clocks - 1L) * perpendicular_variance) / n_clocks
  }
  stopifnot(is.finite(tau), is.finite(sigma2), sigma2 > 0)
  score <- subject_mean * (n_clocks * tau / (sigma2 + n_clocks * tau))
  list(score = score, tau = tau, sigma2 = sigma2)
}

# Mean-EAA and PC1-EAA use the unadjusted order of the pooled aggregate scores.
eaa_scores <- function(values, age, conditional) {
  # Reuse Step 1's fitted cubic spline and its un-rearranged median.
  basis <- cbind(1, stats::predict(conditional$basis, newx = age))
  median_index <- which.min(abs(conditional$tau - 0.50))
  stopifnot(abs(conditional$tau[median_index] - .50) < 1e-12)
  median_coefficients <- vapply(conditional$coefficients,
    function(coef) coef[, median_index], numeric(ncol(basis)))
  residual <- values - basis %*% median_coefficients
  scaling <- apply(residual, 2L, stats::mad)
  # A clock with zero MAD has no usable robust scale.
  retained <- is.finite(scaling) & scaling > 0
  stopifnot(sum(retained) >= 3L)
  standardized <- sweep(residual[, retained, drop = FALSE], 2L, scaling[retained], "/")
  average <- rowMeans(standardized)
  eaa <- scale(standardized, center = TRUE, scale = FALSE)
  orientation <- function(x) if (sum((average - mean(average)) * x) < 0) -x else x
  pc1 <- orientation(drop(eaa %*% eigen(crossprod(eaa), symmetric = TRUE)$vectors[, 1L]))
  cbind("Mean-EAA" = average, "PC1-EAA" = pc1)
}

# Global and local performance measures.
aging_quantile_groups <- function(tau, cutoffs = c(0.25, 0.75)) {
  if (length(cutoffs) != 2L || any(!is.finite(cutoffs)) ||
      cutoffs[1L] <= 0 || cutoffs[2L] >= 1 || diff(cutoffs) <= 0)
    stop("cutoffs must be two increasing probabilities strictly between 0 and 1.")
  if (!is.numeric(tau) || any(!is.finite(tau)) || any(tau < 0 | tau > 1))
    stop("tau must contain finite probabilities in [0,1].")
  factor(ifelse(tau <= cutoffs[1L], "slow", ifelse(tau >= cutoffs[2L], "fast", "middle")),
         levels = c("slow", "middle", "fast"))
}

aging_global_metrics <- function(truth, prediction, cutoffs = c(0.25, 0.75), na_rm = FALSE) {
  if (length(truth) != length(prediction) || !is.numeric(truth) || !is.numeric(prediction))
    stop("truth and prediction must be equal-length numeric vectors.")
  complete <- is.finite(truth) & is.finite(prediction)
  if (!all(complete) && !na_rm) stop("Nonfinite evaluation values; use na_rm=TRUE to report complete cases.")
  truth <- truth[complete]
  prediction <- prediction[complete]
  if (!length(truth)) stop("No complete subjects to evaluate.")
  actual <- aging_quantile_groups(truth, cutoffs)
  predicted <- aging_quantile_groups(prediction, cutoffs)
  f_score <- function(group) {
    true_positive <- sum(actual == group & predicted == group)
    denominator <- sum(actual == group) + sum(predicted == group)
    if (denominator == 0L) return(NA_real_)
    2 * true_positive / denominator
  }
  spearman <- if (length(unique(truth)) > 1L && length(unique(prediction)) > 1L)
    stats::cor(truth, prediction, method = "spearman") else NA_real_
  c(accuracy = mean(actual == predicted), spearman = spearman,
    F_fast = f_score("fast"), F_slow = f_score("slow"), n = length(truth), n_missing = sum(!complete))
}

# Compare only unordered pairs in the same one-year age bin. Truth ties
# are ineligible, while an estimated tie receives half a concordant pair.
local_metrics <- function(truth, prediction, age) {
  bins <- 10:17
  credit <- matrix(0, ncol(prediction), length(bins))
  pairs <- integer(length(bins))
  for (b in seq_along(bins)) {
    rows <- which(age >= bins[b] & age < bins[b] + 1L)
    if (length(rows) < 2L) next
    rows <- rows[order(truth[rows])]
    index <- utils::combn(rows, 2L)
    lower <- index[1L, ]; upper <- index[2L, ]
    keep <- truth[lower] < truth[upper]
    pairs[b] <- sum(keep)
    if (pairs[b] == 0L) next
    delta <- prediction[upper[keep], , drop = FALSE] - prediction[lower[keep], , drop = FALSE]
    credit[, b] <- colSums(delta > 0) + .5 * colSums(delta == 0)
  }
  out <- data.frame(local_c_index = rowSums(credit) / sum(pairs))
  for (b in seq_along(bins)) {
    out[[paste0("local_pairs_", bins[b])]] <- pairs[b]
    out[[paste0("local_credit_", bins[b])]] <- credit[, b]
    out[[paste0("local_c_", bins[b])]] <- if (pairs[b] > 0L) credit[, b] / pairs[b] else NA_real_
  }
  out
}

# Models 1 to 4 and weighting sensitivity ---------------------------------

# Model-based experiments. All parameters are fitted without access to the latent ranks.

# Fit five clock-specific GAMs in the same order as the additive-model errors.
fit_trajectories <- function(training, sex) {
  clocks <- c("DNAmAge", "DNAmAgeHannum", "DNAmPhenoAge", "McEwenL2019", "ZhangQ2019")
  d <- training[training$AC_SexH == if (sex == "female") 2 else 1, ]
  stopifnot(nrow(d) > 10L, all(is.finite(as.matrix(d[c("C_age", clocks)]))))
  s <- mgcv::s
  fits <- lapply(clocks, function(clock) {
    dat <- data.frame(y = d[[clock]], x = d$C_age)
    mgcv::gam(y ~ s(x, k = 10L), data = dat, method = "GCV.Cp")
  })
  names(fits) <- clocks
  predict_at <- function(age) {
    vapply(fits, function(fit) as.numeric(predict(fit, newdata = data.frame(x = age))),
           numeric(length(age)))
  }
  # Model 4 needs strictly positive baselines.
  shift <- pmax(0, 2 - apply(predict_at(seq(9, 18, length.out = 10001L)), 2L, min))
  list(predict_at = predict_at, shift = shift)
}

# Reconstruct the experiment's independent seed schedules without storing data.
# Prefixes of a schedule agree for a short run and the full run.
seed_schedule <- function(sex, model, rho2, sensitivity, reps) {
  if (sensitivity) {
    set.seed(if (sex == "female") 1984496333L else 319144880L)
    return(data.frame(seed = sample.int(.Machine$integer.max, 1000L)[seq_len(reps)]))
  }
  if (model == 4L) {
    set.seed(920451923L)
    seeds <- matrix(sample.int(.Machine$integer.max, 12000L), ncol = 3L,
                    dimnames = list(NULL, c("seed", "noise_seed", "shock_seed")))
    index <- 4L * (seq_len(reps) - 1L) + 1L + 2L * (sex == "male") + (rho2 == 1)
    return(as.data.frame(seeds[index, , drop = FALSE]))
  }
  set.seed(if (sex == "female") 903298819L else 1673467749L)
  offset <- 1000L * (model - 1L + 4L * (rho2 == 1))
  data.frame(seed = sample.int(.Machine$integer.max, 8000L)[offset + seq_len(reps)])
}

generate_cohort <- function(trajectories, model, rho2, seeds) {
  n <- 500L
  set.seed(seeds$seed)
  x <- runif(n, 9, 18)
  baseline <- trajectories$predict_at(x)
  if (model == 1L) {
    scale_a <- sqrt(rho2 / 2)
    a <- rnorm(n, sd = scale_a)
    error <- matrix(rnorm(n * 5L, sd = sqrt(1 - rho2 / 2)), n, 5L)
  } else if (model == 2L) {
    scale_a <- sqrt(rho2)
    a <- rnorm(n, sd = scale_a)
    error <- cbind(rnorm(n), 0.7 * rt(n, 1), rgamma(n, shape = 2, rate = 1.2),
                   rchisq(n, 1) - 1, 0.8 * rlnorm(n, meanlog = 0, sdlog = 1))
  } else if (model == 3L) {
    scale_a <- sqrt(rho2) * 1.2 * exp(0.04 * x)
    a <- rnorm(n, sd = scale_a)
    error <- cbind(rnorm(n, sd = sqrt(log(x))), rnorm(n, sd = sqrt(x / 4)),
                   rchisq(n, x / 4) - x / 4, rchisq(n, sqrt(x)) - sqrt(x),
                   rchisq(n, x / 5) - x / 5)
  } else {
    # The probability integral transform yields Uniform(0,1) and preserves
    # the order of draws used in the study.
    a <- pcauchy(0.5 * rho2 * rcauchy(n, scale = 1.5), scale = 0.5 * rho2 * 1.5)
    set.seed(seeds$noise_seed)
    error <- sweep(matrix(rnorm(n * 5L), n, 5L), 2, c(rep(0.04, 4), 0.16), "*")
    set.seed(seeds$shock_seed)
    shock <- matrix(runif(n * 5L) < 0.04, n, 5L)
    size <- matrix(runif(n * 5L, log(1.35), log(1.80)), n, 5L)
    signal <- outer(0.10 * sqrt(rho2) * (2 * a - 1), c(1, 1, 1, 1, 0.4))
    y <- sweep(baseline, 2, trajectories$shift, "+") * exp(signal + error + shock * size)
    stopifnot(all(is.finite(y)), all(y > 0))
    return(list(age = x, values = y, truth = a))
  }
  y <- pmin(pmax(baseline + a + error, -15), 40)
  list(age = x, values = y, truth = pnorm(a, sd = scale_a))
}

# For the five weighting rules, use the same subjects and MK reference draws.
# MSAR positions depend on the ranks only, so calculate them once per cohort.
fusion_scores <- function(u, weights, seed, positions) {
  w <- .normalise_weights(weights, ncol(u), colnames(u))
  msar <- pi / 4 * sqrt(drop((positions - min(positions))^2 %*% w))
  cbind("Weighted Average" = drop(u %*% w),
        Brown = brown_fusion(u, w)$increasing_log_score,
        MSAR = msar,
        "MK-Depth" = mk_depth_fusion(u, w, seed = seed)$score)
}

score_model_cohort <- function(dat, sensitivity, seed) {
  y <- dat$values
  age <- dat$age
  fit <- withCallingHandlers(fit_clock_conditional_ranks(y, age), warning = function(w) {
    if (grepl("nonunique|non-unique", conditionMessage(w), ignore.case = TRUE))
      invokeRestart("muffleWarning")
  })
  u <- fit$training
  positions <- msar_fusion(u)$positions
  schemes <- if (sensitivity) c(Equal = "equal", MADM = "madm", Vote = "vote",
                                 "Dev-Y" = "dev_y", "Dev-X" = "dev_x") else c(Vote = "vote")
  z <- if (sensitivity) fit_clock_normalization(y, age, eta = .2)$training else NULL
  combined <- lapply(schemes, function(scheme) {
    w <- clock_weights(u, scheme, z, age)
    fusion_scores(u, w, seed, positions)
  })
  scores <- do.call(cbind, unname(combined))
  if (!sensitivity) {
    rmem <- fit_direct_rmem(y, direct_rmem_design(age))$score
    scores <- cbind(scores, RMEM = rmem, u)
  }
  prediction <- step3(scores, age)
  ordering <- prediction
  if (!sensitivity) {
    # These two benchmarks use the full cohort without a local age window.
    d <- eaa_scores(y, age, fit)
    m <- d[, "Mean-EAA"]
    p <- cbind("Mean-EAA" = pnorm((m - mean(m)) / sd(m)),
               "PC1-EAA" = rank(d[, "PC1-EAA"], ties.method = "max") / length(age))
    prediction <- cbind(prediction, p)
    # Monotonicity gives the same ordering. Use original scores to avoid
    # artificial ties when a normal CDF rounds to an endpoint.
    ordering <- cbind(ordering, d)
  }
  g <- t(vapply(seq_len(ncol(prediction)), function(j) {
    values <- aging_global_metrics(dat$truth, prediction[, j])[1:4]
    if (!sensitivity && colnames(prediction)[j] %in% c("Mean-EAA", "PC1-EAA"))
      values["spearman"] <- cor(dat$truth, ordering[, j], method = "spearman")
    values
  }, numeric(4)))
  local <- local_metrics(dat$truth, ordering, age)[paste0("local_c_", 10:17)]
  list(metrics = data.frame(method = colnames(prediction),
                            weight = if (sensitivity) rep(names(schemes), each = 4) else "Vote",
                            g, local, row.names = NULL),
       clipping = if (!sensitivity && dat$model < 4L)
         data.frame(clock = colnames(y), upper = colSums(y == 40), lower = colSums(y == -15)))
}

# Means and MCSEs remain on each metric's natural scale. Only the
# manuscript display multiplies them by 100. Clipping counts use SD.
summarize_metrics <- function(d, sensitivity) {
  show <- c("Weighted Average", "Brown", "MSAR", "MK-Depth")
  selected <- NA_character_
  if (!sensitivity) {
    clocks <- setdiff(unique(d$method), c(show, "RMEM", "Mean-EAA", "PC1-EAA"))
    means <- vapply(clocks, function(j) mean(d$accuracy[d$method == j]), numeric(1))
    selected <- clocks[which.max(means)]
    d$method[d$method == selected] <- "Top clock"
    show <- c(show, "RMEM", "Mean-EAA", "PC1-EAA", "Top clock")
  }
  groups <- split(d[d$method %in% show, ], interaction(d$weight[d$method %in% show],
                                                       d$method[d$method %in% show], drop = TRUE))
  report <- function(columns) {
    do.call(rbind, lapply(groups, function(z) {
      x <- as.matrix(z[columns])
      n <- colSums(is.finite(x))
      avg <- colMeans(x, na.rm = TRUE)
      avg[n == 0] <- NA_real_
      se <- apply(x, 2, sd, na.rm = TRUE) / sqrt(n)
      data.frame(method = z$method[1], weight = z$weight[1], metric = columns, mean = avg,
                 mcse = se, replications = n, row.names = NULL)
    }))
  }
  g <- report(c("accuracy", "spearman", "F_fast", "F_slow"))
  l <- report(paste0("local_c_", 10:17))
  l$age <- as.integer(sub("local_c_", "", l$metric, fixed = TRUE))
  l$metric <- NULL
  names(l)[names(l) == "mean"] <- "local_C"
  if (!sensitivity) {
    g$weight <- l$weight <- NULL
    g$top_clock <- ifelse(g$method == "Top clock", selected, NA_character_)
  }
  list(global = g, local = l)
}

run_cell <- function(job, reps, training) {
  sx <- job$sex
  trajectories <- fit_trajectories(training, sx)
  schedule <- seed_schedule(sx, job$model, job$rho2, job$sensitivity, reps)
  trials <- lapply(seq_len(reps), function(i) {
    seeds <- schedule[i, , drop = FALSE]
    d <- generate_cohort(trajectories, job$model, job$rho2, seeds)
    d$model <- job$model
    score_model_cohort(d, job$sensitivity, seeds$seed)
  })
  out <- summarize_metrics(do.call(rbind, lapply(trials, "[[", "metrics")), job$sensitivity)
  cl <- do.call(rbind, lapply(trials, "[[", "clipping"))
  if (!is.null(cl)) {
    out$clip <- do.call(rbind, lapply(unique(cl$clock), function(j) {
      d <- cl[cl$clock == j, ]
      data.frame(clock = j, upper_mean = mean(d$upper), upper_sd = sd(d$upper),
                 lower_mean = mean(d$lower), lower_sd = sd(d$lower), replications = nrow(d))
    }))
  }
  lapply(out, function(x)
    data.frame(sex = sx, rho2 = job$rho2, model = job$model, x, row.names = NULL))
}

# Run the model-based experiments -----------------------------------------

# Cell summaries and MCSEs are on their original scales. Multiply performance
# measures by 100 for table display. Clipping counts are in subjects.
run_simulation <- function(reps = 1000L, workers = 1L) {
  check_run_size(reps, workers)
  reps <- as.integer(reps)
  workers <- as.integer(workers)
  for (package in c("quantreg", "mgcv", "transport")) .require_package(package)
  training <- read.csv("synthetic.csv", check.names = FALSE)
  output <- file.path("results", "simulation")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  jobs <- expand.grid(sex = c("female", "male"), model = 1:4, rho2 = c(.5, 1),
                      sensitivity = FALSE, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  jobs <- rbind(jobs, data.frame(sex = c("female", "male"), model = 1L, rho2 = 1,
                                 sensitivity = TRUE))
  tasks <- split(jobs, seq_len(nrow(jobs)))
  run_experiment <- function() {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    if (workers == 1L) {
      return(lapply(tasks, function(s) {
        message(s$sex, ", model ", s$model, ", rho^2 = ", s$rho2,
                if (s$sensitivity) ", weight comparison" else "")
        run_cell(s, reps, training)
      }))
    }
    cluster <- parallel::makeCluster(min(workers, length(tasks)))
    on.exit(parallel::stopCluster(cluster))
    parallel::clusterEvalQ(cluster, {
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      source("simulation.R")
      NULL
    })
    parallel::parLapplyLB(cluster, tasks, run_cell, reps = reps, training = training)
  }
  message("Running 16 model settings and 2 weight comparisons with ", reps, " replications each.")
  results <- run_experiment()
  save_summary <- function(file, item, sensitivity = FALSE, rows, columns = NULL) {
    selected <- results[jobs$sensitivity == sensitivity]
    d <- do.call(rbind, lapply(selected, "[[", item))
    if (!is.null(columns)) d <- d[columns]
    stopifnot(nrow(d) == rows, all(d$replications <= reps))
    write.csv(d, file.path(output, file), row.names = FALSE)
  }
  save_summary("global.csv", "global", rows = 16 * 8 * 4)
  save_summary("local-c-by-age.csv", "local", rows = 16 * 8 * 8,
               columns = c("sex", "rho2", "model", "method", "age", "local_C", "mcse", "replications"))
  save_summary("clipping.csv", "clip", rows = 12 * 5)
  save_summary("weights-global.csv", "global", TRUE, rows = 2 * 5 * 4 * 4)
  save_summary("weights-local.csv", "local", TRUE, rows = 2 * 5 * 4 * 8)
  message("Simulation summaries written to ", output)
  invisible(output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript simulation.R [replications] [workers]")
  do.call(run_simulation, as.list(as.numeric(args)))
}
