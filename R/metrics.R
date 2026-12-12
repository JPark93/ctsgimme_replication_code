# Recovery of the drift coefficients, paths, and subgroup memberships

compute_simulation_metrics = function(directory, comp_mats, membership,
                                      dt_membership, sig_level = 0.05, digits = 2) {
  truth = rep(1:3, each = 20)
  stopifnot(length(membership) == 60, length(dt_membership) == 60,
            !anyNA(membership), !anyNA(dt_membership))

  # Group and subgroup paths are retained regardless of the individual test.
  paths = function(file) {
    mat = as.matrix(readRDS(file.path(directory, file)))
    stopifnot(all(dim(mat) == c(6, 6)))
    !is.na(mat) & mat != "0"
  }

  G.struc = paths("GStruc.RDS")
  groups = unique(as.character(membership))
  SG.struc = setNames(lapply(paste0("SGStruc", groups, ".RDS"), paths), groups)
  crit = qnorm(1 - sig_level / 2)

  Type1 = Power = RMSE = numeric(60)
  bias = rel.bias = numeric()
  for(i in 1:60) {
    comp.mat = comp_mats[[truth[i]]]
    mod.struc = G.struc | SG.struc[[as.character(membership[i])]]
    model = file.path(directory, "Models", "Individuals", paste0("FinalModel_", i, ".RDS"))
    temp = summary(readRDS(model))$parameters
    stopifnot(all(c("row", "col", "Estimate", "Std.Error") %in% names(temp)))

    index = cbind(temp$row, temp$col)
    sig = is.finite(temp$Estimate) & is.finite(temp$Std.Error) &
          abs(temp$Estimate) > crit * temp$Std.Error
    res.mat = matrix(0, 6, 6)
    res.mat[index] = ifelse(sig | mod.struc[index], temp$Estimate, 0)

    # The 11 nonzero coefficients include the six diagonal elements.
    nz = comp.mat != 0
    dif = comp.mat[nz] - res.mat[nz]
    bias = c(bias, dif)
    rel.bias = c(rel.bias, dif / comp.mat[nz])
    RMSE[i] = sqrt(mean(dif^2, na.rm = TRUE))
    Type1[i] = sum(res.mat[!nz] != 0, na.rm = TRUE) / sum(!nz)
    Power[i] = sum(res.mat[nz] != 0, na.rm = TRUE) / sum(nz)
  }

  # Bias is pooled across coefficients. RMSE is averaged across individuals.
  stats = function(x) c(Mean = mean(x, na.rm = TRUE), Std.Dev = sd(x, na.rm = TRUE))
  errors = data.frame(Type1 = stats(Type1), Power = stats(Power),
                      ABias = stats(abs(bias)), RBias = stats(rel.bias), RMSE = stats(RMSE),
                      ctARI = c(mclust::adjustedRandIndex(membership, truth), 0),
                      dtARI = c(mclust::adjustedRandIndex(dt_membership, truth), 0),
                      Bias = stats(bias))
  return(round(errors, digits))
}

# gimme 0.7-18 assigns a subgroup ID even when there are no subgroup paths.
# Change this one line in the reporting function for the current R session.
gimme_empty_subgroup = function() {
  ns = asNamespace("gimme")
  fun = get("summaryPathsCounts", envir = ns)
  code = deparse(body(fun))
  line = grep("^sub_s_summ\\$mem [^ ]+ s$", trimws(code))
  if(length(line) != 1) stop("Check summaryPathsCounts() in gimme 0.7-18.")
  code[line] = "sub_s_summ$mem = rep.int(s, nrow(sub_s_summ))"
  body(fun) = parse(text = code)[[1]]
  assignInNamespace("summaryPathsCounts", fun, ns = "gimme")
  invisible(NULL)
}
