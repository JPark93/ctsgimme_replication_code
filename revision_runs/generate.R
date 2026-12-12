# Tables 4 and 5 use the weak effect size matrices from the original study.
# Aggregate 50 steps of the .01 process to obtain observations at .50.
transition = function(A) {
  I = diag(6)
  B = as.matrix(expm::expm(A * .01))
  H = kronecker(A, I) + kronecker(I, A)
  Q = solve(H, (expm::expm(H * .01) - diag(36)) %*% as.vector(I))
  Q = round(matrix(Q, 6, 6), 5)
  Q = (Q + t(Q)) / 2

  covariance = function(V, steps) {
    for(i in seq_len(steps)) V = B %*% V %*% t(B) + Q
    (V + t(V)) / 2
  }
  F = I
  for(i in 1:50) F = B %*% F
  W = covariance(matrix(0, 6, 6), 50)
  list(F = F, W = W, innovation = t(chol(W)), initial = t(chol(covariance(I, 1000))))
}

# Vary the three common paths in Table 4 and the two subgroup paths in Table 5.
vary_paths = function(A, common, groups) {
  paths = if(groups == 1) common != 0 else A != 0 & common == 0
  diag(paths) = FALSE
  for(i in 1:10000) {
    candidate = A
    if(groups == 1) {
      candidate[paths] = A[paths] * runif(3, .90, 1.10)
    } else {
      candidate[paths] = A[paths] + rnorm(2, 0, .15)
      if(any(sign(candidate[paths]) != sign(A[paths]))) next
    }
    if(max(Re(eigen(candidate, only.values = TRUE)$values)) < 0) return(candidate)
  }
  stop("Unable to draw a stable drift matrix.")
}

stationary_cov = function(model) {
  H = diag(36) - kronecker(model$F, model$F)
  V = matrix(solve(H, as.vector(model$W)), 6, 6)
  (V + t(V)) / 2
}

generate_data = function(groups, condition, rep) {
  stopifnot(length(groups) == 1, length(condition) == 1, length(rep) == 1,
            groups %in% c(1, 3), rep %in% 1:500,
            condition %in% c("reference", "magnitude", "length", "both", "equal_me", "unequal_me"),
            groups == 3 || condition != "both")
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  truth = readRDS(file.path("data", "truth", "Weak.rds"))[[rep]]
  membership = rep(seq_len(groups), each = 60 / groups)
  A = if(groups == 1) truth[(rep - 1) %% 3 + 1] else truth[1:3]
  index = membership
  if(condition %in% c("magnitude", "both")) {
    set.seed(if(groups == 1) 100261123 + rep else 40260904 + rep)
    A = lapply(A[membership], vary_paths, common = truth[[4]], groups = groups)
    index = 1:60
  }
  models = lapply(A, transition)

  nobs = rep(200L, 60)
  if(condition %in% c("length", "both")) {
    set.seed(50260904 + rep)
    u = runif(60, pnorm(100, 200, 50), pnorm(300, 200, 50))
    nobs = as.integer(round(qnorm(u, 200, 50)))
  }

  # Fit the same mean error variances in both measurement error conditions.
  R = diag(1e-5, 6)
  multiplier = rep(1, 60)
  if(condition %in% c("equal_me", "unequal_me")) {
    pooled = Reduce("+", lapply(models, stationary_cov)) / groups
    R = diag(diag(pooled) / 4)
    if(condition == "unequal_me") {
      set.seed(79261129 + rep)
      raw = runif(60, .25, 1.75)
      multiplier = raw / mean(raw)
    }
  }
  error_sd = sqrt(outer(diag(R), multiplier))

  # Use the same standard normal draws across conditions within each replication.
  set.seed(30260904 + rep)
  normal = function() matrix(rnorm(6 * 60), 6, 60)
  z = normal()
  if(length(models) == 1) {
    state = models[[1]]$initial %*% z
  } else {
    state = matrix(0, 6, 60)
    for(i in 1:60) state[, i] = models[[index[i]]]$initial %*% z[, i]
  }
  times = max(nobs)
  offsets = (0:59) * times
  observed = matrix(NA_real_, times * 60, 6)
  for(j in seq_len(times)) {
    observed[offsets + j, ] = t(state + error_sd * normal())
    if(j == times) break
    z = normal()
    if(length(models) == 1) {
      model = models[[1]]
      state = model$F %*% state + model$innovation %*% z
    } else {
      for(i in 1:60) {
        model = models[[index[i]]]
        state[, i] = model$F %*% state[, i] + model$innovation %*% z[, i]
      }
    }
  }

  varnames = paste0("X", 1:6)
  colnames(observed) = varnames
  keep = rep(offsets, nobs) + sequence(nobs)
  data = as.data.frame(observed[keep, , drop = FALSE])
  data$Time = (sequence(nobs) - 1) * .50
  data$id = rep(1:60, nobs)
  list(groups = groups, condition = condition, rep = rep, data = data, varnames = varnames,
       true_membership = setNames(membership, 1:60), observation_counts = nobs,
       drift = A[[1]], measurement_error = R, multiplier = multiplier, fit_seed = 20260904L + rep)
}
