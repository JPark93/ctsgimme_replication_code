# Tables 4 and 5. Run from the repository root.
summarize_runs = function(x) {
  keys = c("groups", "condition", "rep", "method")
  stopifnot(nrow(x) > 0, !anyNA(x[keys]), !anyDuplicated(x[keys]),
            all(x$groups %in% c(1, 3)), all(x$k %in% 1:60))
  one = x[x$groups == 1, ]
  three = x[x$groups == 3, ]
  order4 = c("reference", "magnitude", "equal_me", "unequal_me", "length")
  order5 = c("reference", "magnitude", "length", "both", "equal_me", "unequal_me")
  stopifnot(all(one$condition %in% order4), all(three$condition %in% order5),
            all(one$method %in% c("pam", "sgimme")),
            all(three$method %in% c("pam", "sgimme", "walktrap")))

  average = function(y, digits = 3) if(length(y)) round(mean(y), digits) else NA_real_
  percent = function(y) average(100 * y, 1)
  by_condition = function(data, conditions, fun) {
    do.call(rbind, lapply(intersect(conditions, data$condition), function(i) {
      d = data[data$condition == i, ]
      if(any(table(d$rep, d$method) == 0)) warning("Unpaired results for ", i)
      data.frame(condition = i, fun(d), row.names = NULL)
    }))
  }

  # How often did each procedure partition a single population?
  table4 = by_condition(one, order4, function(d) {
    pam = d$k[d$method == "pam"]
    sg = d$k[d$method == "sgimme"]
    freq = if(length(pam)) tabulate(pam, 6) else rep(NA_integer_, 6)
    data.frame(samples = length(unique(d$rep)), t(setNames(freq, paste0("k_", 1:6))),
               pam_split = percent(pam > 1), sgimme_split = percent(sg > 1))
  })

  # Full distribution of k, including the singleton subgroups in S-GIMME.
  counts = do.call(rbind, lapply(c("pam", "sgimme"), function(method) {
    by_condition(one[one$method == method, ], order4, function(d) {
      freq = tabulate(d$k, 60)
      data.frame(method = method, samples = nrow(d), k_gt_1_count = sum(d$k > 1),
                 k_gt_1_rate = mean(d$k > 1), k_gt_1_percent = 100 * mean(d$k > 1),
                 t(setNames(freq, paste0("k_", 1:60))))
    })
  }))

  # The permutation tests require at least two estimated subgroups.
  tests = one[one$k > 1 & one$condition %in% c("length", "unequal_me"), ]
  stopifnot(!anyNA(tests$p))
  associations = if(nrow(tests)) {
    aggregate(list(tested = rep(1, nrow(tests)), significant = tests$p <= .05),
              tests[c("condition", "method")], sum)
  }
  pam = one[one$method == "pam", ]
  shared = pam[pam$condition %in% c("reference", "magnitude"), ]
  me = pam[pam$condition %in% c("equal_me", "unequal_me") & pam$k > 1, ]
  diagnostics = if(nrow(pam)) {
    data.frame(single_group = sum(pam$k == 1), screened = sum(pam$screened),
               shared_runs = nrow(shared), all_shared = sum(shared$all_shared),
               me_splits = nrow(me), missed = sum(me$missed))
  }

  # With three generating subgroups, match labels before computing accuracy.
  table5 = by_condition(three, order5, function(d) {
    pam = d[d$method == "pam", ]
    sg = d[d$method == "sgimme", ]
    data.frame(pam_ari = average(pam$ari), matched = percent(pam$matched),
               pam_k3 = percent(pam$k == 3), exact = percent(pam$exact),
               sgimme_ari = average(sg$ari), sgimme_k3 = percent(sg$k == 3),
               walktrap_ari = average(d$ari[d$method == "walktrap"]))
  })
  list(table4 = table4, table5 = table5, associations = associations,
       diagnostics = diagnostics, counts = counts)
}

if(sys.nframe() == 0) {
  args = commandArgs(trailingOnly = TRUE)
  path = if(length(args)) args[1] else "revision_runs/data/results.csv.gz"
  tables = summarize_runs(read.csv(path))
  for(i in c("table4", "table5", "associations", "diagnostics")) {
    if(is.null(tables[[i]])) next
    cat("\n", i, "\n", sep = "")
    print(tables[[i]], row.names = FALSE)
  }
}
