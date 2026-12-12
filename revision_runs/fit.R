# Both tables use the assignments made before fitting the subgroup and individual models.
fit_data = function(x, method) {
  stopifnot(method %in% c("pam", "walktrap", "sgimme"))
  folder = tempfile("subgroups_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  # Each fit has its own graphics device when several replications run at once.
  devices = dev.list()
  pdf(NULL)
  on.exit(for(i in rev(setdiff(dev.list(), devices))) dev.off(i), add = TRUE)

  if(method == "sgimme") {
    result = fit_sgimme(x, folder)
  } else {
    result = fit_ct(x, method, folder)
  }

  ids = as.character(1:60)
  labels = result$membership
  stopifnot(length(labels) == 60, setequal(names(labels), ids), !anyNA(labels))
  result$membership = setNames(as.integer(labels[ids]), ids)
  result
}

fit_ct = function(x, method, folder) {
  if(packageVersion("ctgimme") != "0.1.0") stop("Use ctgimme 0.1.0.")
  if(packageVersion("OpenMx") != "2.22.10.15")
    warning("The revision analyses used OpenMx 2.22.10.15.")

  # Return after ctgimme saves the assignments. Use a local copy of the function.
  fit = ctgimme::ctgimme
  env = new.env(parent = environment(fit))
  env$.ctgimme_run_subgroup_stages = function(context, ...) invokeRestart("selected", context)
  environment(fit) = env

  pam = method == "pam"
  set.seed(x$fit_seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  context = withRestarts({
    fit(varnames = x$varnames, dataframe = x$data, id = "id", time = "Time",
        cores = getOption("ct.cores", 1L), directory = folder,
        sig.thrsh = .55, sub.sig.thrsh = .55,
        Galpha = .05, S.Galpha = .05, Ialpha = .01, ben.hoch = TRUE,
        ME.var = x$measurement_error, PE.var = diag(1, 6), ME.free = FALSE, PE.free = FALSE,
        subgroup.method = if(pam) "pam" else "legacy", max.subgroups = if(pam) 6 else NULL,
        conduct = TRUE, keep.intermediate = TRUE, verbose = FALSE)
    stop("Missing ctgimme subgroup assignments.")
  }, selected = identity)

  d = readRDS(file.path(folder, "subgroup_detection.rds"))
  G = readRDS(file.path(folder, "GStruc.RDS"))
  info = d$diagnostics
  retained = as.character(colnames(info$scaled.features))
  ids = info$kept.ids
  screen_exit = NA
  shared = NA_integer_

  # Distinguish a one-group decision from a failure to fit the group models.
  if(pam) {
    no_paths = paste0("PAM subgrouping found no recurrent eligible features (",
                      c("No eligible subgroup paths recurred more often than the subject-level null rate after BH correction.",
                        "No subgroup score features were available for recurrence screening."),
                      "); assigning all subjects to one subgroup.")
    screen_exit = isTRUE(info$reason %in% no_paths)
    if(screen_exit) {
      extract = getFromNamespace(".ctgimme_extract_subgroup_score_features", "ctgimme")
      ids = extract(context, G)$kept.ids
    } else {
      ids = rownames(info$raw.features)
    }
    stopifnot(screen_exit == (length(unique(d$membership)) == 1),
              screen_exit == (length(retained) == 0))
  }
  stopifnot(length(ids) == 60, setequal(as.character(ids), as.character(1:60)))

  # A shared path missed in the group search may subsequently enter the partition.
  off = which(row(G) != col(G), arr.ind = TRUE)
  paths = sprintf("OUMod.A[%d,%d]", off[, 1], off[, 2])
  group_paths = paths[G[off] != "0"]
  if(pam && x$groups == 1) {
    stopifnot(all(retained %in% setdiff(paths, group_paths)))
    shared = sum(retained %in% paths[x$drift[off] != 0])
  }
  list(membership = d$membership, group_paths = group_paths, retained_paths = retained,
       screen_exit = screen_exit, retained_shared = shared)
}

fit_sgimme = function(x, folder) {
  if(packageVersion("gimme") != "0.7-18") stop("Use gimme 0.7-18.")
  series = lapply(1:60, function(i) {
    data = x$data[x$data$id == i, x$varnames, drop = FALSE]
    rownames(data) = NULL
    data
  })

  # Keep the default S-GIMME settings and return at the end of determine.subgroups.
  fit = gimme::gimme
  env = new.env(parent = environment(fit))
  env$subgroupStage = getFromNamespace("subgroupStage", "gimme")
  detect = getFromNamespace("determine.subgroups", "gimme")
  env$determine.subgroups = function(...) {
    d = detect(...)
    invokeRestart("selected", d)
  }
  # Record the arguments to gimme() when called within a function.
  env$sys.frame = function(which) parent.frame()
  environment(env$subgroupStage) = env
  environment(fit) = env

  set.seed(x$fit_seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  d = withRestarts({
    fit(data = series, out = folder, subgroup = TRUE)
    stop("Missing S-GIMME subgroup assignments.")
  }, selected = identity)

  # S-GIMME names the individuals by their position in the input list.
  ids = paste0("subj", 1:60)
  stopifnot(all(dim(d$sim) == 60), setequal(rownames(d$sim), ids),
            identical(rownames(d$sim), colnames(d$sim)), all(is.finite(d$sim)),
            nrow(d$sub_mem) == 60, setequal(d$sub_mem$names, ids))
  labels = d$sub_mem$sub_membership[match(ids, d$sub_mem$names)]
  list(membership = setNames(labels, 1:60), group_paths = NA_character_,
       retained_paths = NA_character_, screen_exit = NA, retained_shared = NA_integer_)
}
