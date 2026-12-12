# Shuffle the series lengths or error multipliers across the 60 individuals.
association = function(membership, values, seed) {
  eta2 = function(x) {
    means = ave(x, membership, FUN = mean)
    sum((means - mean(x))^2) / sum((x - mean(x))^2)
  }
  set.seed(seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  observed = eta2(values)
  reference = replicate(999, eta2(sample(values)))
  (1 + sum(reference >= observed)) / 1000
}

recovery = function(truth, membership) {
  # Match each of the three generating subgroups to a different estimated subgroup.
  counts = table(truth, membership)
  if(ncol(counts) < 3) counts = cbind(counts, matrix(0, 3, 3 - ncol(counts)))
  best = 0
  for(i in seq_len(ncol(counts))) {
    for(j in setdiff(seq_len(ncol(counts)), i)) {
      n = counts[1, i] + counts[2, j] + max(counts[3, -c(i, j)])
      best = max(best, n)
    }
  }
  list(ari = mclust::adjustedRandIndex(truth, membership),
       matched = best / length(truth), exact = best == length(truth))
}

score = function(x, method, fit) {
  labels = fit$membership[names(x$true_membership)]
  stopifnot(length(labels) == 60, !anyNA(labels))
  k = length(unique(labels))
  condition = x$condition
  ari = matched = p = NA_real_
  exact = screened = missed = all_shared = NA

  if(x$groups == 3) {
    accuracy = recovery(x$true_membership, labels)
    ari = accuracy$ari
    matched = accuracy$matched
    exact = accuracy$exact
  } else {
    if(k > 1 && condition == "length")
      p = association(labels, x$observation_counts, 60261117 + x$rep)
    if(k > 1 && condition == "unequal_me")
      p = association(labels, x$multiplier, 8291100 + x$rep)

    if(method == "pam") {
      screened = fit$screen_exit
      if(condition %in% c("reference", "magnitude")) {
        G = readRDS("data/truth/Weak.rds")[[x$rep]][[4]]
        paths = which(G != 0 & row(G) != col(G), arr.ind = TRUE)
        shared = sprintf("OUMod.A[%d,%d]", paths[, 1], paths[, 2])
        all_shared = all(shared %in% fit$group_paths)
      }
      if(condition %in% c("equal_me", "unequal_me"))
        missed = fit$retained_shared > 0
    }
  }
  data.frame(groups = x$groups, condition = condition, rep = x$rep, method = method,
             k = k, ari = ari, matched = matched, exact = exact, p = p,
             all_shared = all_shared, missed = missed, screened = screened)
}
