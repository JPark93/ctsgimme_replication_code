# Run from the repository root. With no options, fit the first sample in Table 4.
args = commandArgs(TRUE)
if(any(!grepl("^--(groups|condition|method|replications|workers|cores|out-dir)=.+$", args)))
  stop("Check the arguments to revision_runs/run.R.")

option = function(name, default) {
  key = paste0("--", name, "=")
  hit = args[startsWith(args, key)]
  if(length(hit) > 1) stop("Repeated option: ", name)
  if(length(hit)) sub(key, "", hit, fixed = TRUE) else default
}

groups = option("groups", "1")
condition = option("condition", "reference")
method = option("method", "all")
workers = as.integer(option("workers", 1))
cores = as.integer(option("cores", 1))
out = option("out-dir", "results/revision")
ids = option("replications", "1")
if(!grepl("^[0-9]+(:[0-9]+)?$", ids)) stop("Supply a replication or range, e.g., 1:500.")
bounds = as.integer(strsplit(ids, ":", fixed = TRUE)[[1]])
stopifnot(all(bounds %in% 1:500), workers >= 1, cores >= 1)
ids = seq.int(bounds[1], tail(bounds, 1))

# Walktrap was compared with PAM in the first four conditions of Table 5.
design = expand.grid(groups = c(1, 3), condition = c("reference", "magnitude", "length",
                     "both", "equal_me", "unequal_me"), rep = ids, stringsAsFactors = FALSE)
design = subset(design, groups == 3 | (condition != "both" & (condition != "length" | rep <= 220)))
design$walktrap = design$groups == 3 & !design$condition %in% c("equal_me", "unequal_me")
if(groups != "all") design = design[design$groups == groups, ]
if(condition != "all") design = design[design$condition == condition, ]
if(method == "walktrap") design = design[design$walktrap, ]
if(!nrow(design) || !method %in% c("all", "pam", "sgimme", "walktrap"))
  stop("No matching analyses in Tables 4 and 5.")
dir.create(file.path(out, "fits"), recursive = TRUE, showWarnings = FALSE)

setup = function(method, cores) {
  options(ct.cores = cores)
  source("revision_runs/generate.R")
  source("revision_runs/fit.R")
  source("revision_runs/score.R")
  if(method != "sgimme") OpenMx::mxOption(NULL, "Number of Threads", 1)
  invisible(NULL)
}

run_sample = function(job, method, out) {
  methods = if(method == "all") c("pam", "sgimme", if(job$walktrap) "walktrap") else method
  files = sprintf("%d_%s_%03d_%s.rds", job$groups, job$condition, job$rep, methods)
  paths = setNames(file.path(out, "fits", files), methods)
  if(!all(file.exists(paths))) x = generate_data(job$groups, job$condition, job$rep)

  lapply(methods, function(m) {
    path = paths[[m]]
    if(file.exists(path)) return(readRDS(path))
    fit = fit_data(x, m)
    result = list(row = score(x, m, fit), membership = unname(fit$membership))
    saveRDS(result, paste0(path, ".tmp"))
    if(!file.rename(paste0(path, ".tmp"), path)) stop("Cannot save ", path)
    result
  })
}

jobs = split(design, seq_len(nrow(design)))
if(workers == 1) {
  setup(method, cores)
  results = lapply(jobs, run_sample, method = method, out = out)
} else {
  cl = parallel::makeCluster(min(workers, length(jobs)))
  results = tryCatch({
    parallel::clusterCall(cl, setup, method, cores)
    parallel::parLapplyLB(cl, jobs, run_sample, method = method, out = out)
  }, finally = parallel::stopCluster(cl))
}

results = do.call(c, unname(results))
rows = do.call(rbind, lapply(results, function(x) x$row))
members = do.call(rbind, lapply(results, function(x) x$membership))
colnames(members) = paste0("id_", 1:60)
write.csv(rows, file.path(out, "results.csv"), row.names = FALSE)
write.csv(cbind(rows[, 1:4], members), file.path(out, "memberships.csv"), row.names = FALSE)
cat(nrow(rows), "fits saved in", out, "\n")
