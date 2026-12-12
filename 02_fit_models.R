# Fit cts-gimme with PAM and S-GIMME to each sample.

effects = c("Weak", "Mid", "Large")
replications = 1:500
deltas = c(0.5, 1, 5)
data_dir = "generated"
output_dir = "results"
cores = 4L
seed = NULL
settings = list(sig.thrsh = 0.55, sub.sig.thrsh = 0.55, Galpha = 0.05,
                S.Galpha = 0.05, Ialpha = 0.01, ben.hoch = TRUE,
                subgroup.method = "pam", max.subgroups = 6,
                ME.var = diag(1e-5, 6), PE.var = diag(1, 6))

Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")

args = commandArgs(trailingOnly = TRUE)
if(any(!grepl("^--(effects|replications|deltas|data-dir|output-dir|cores|seed|job|phase)=.+$", args)))
  stop("Check the arguments to 02_fit_models.R.")

option = function(name, default) {
  hit = args[startsWith(args, paste0("--", name, "="))]
  if(length(hit) > 1) stop("Repeated option: ", name)
  if(length(hit)) sub(paste0("^--", name, "="), "", tail(hit, 1)) else default
}

parse_ids = function(x) {
  if(!grepl("^[0-9]+(:[0-9]+)?(,[0-9]+(:[0-9]+)?)*$", x))
    stop("Use --replications=1, 1:500, or a comma-separated combination.")
  unlist(lapply(strsplit(x, ",", fixed = TRUE)[[1]], function(part) {
    bounds = as.integer(strsplit(part, ":", fixed = TRUE)[[1]])
    if(length(bounds) == 2L) seq.int(bounds[1], bounds[2]) else bounds
  }), use.names = FALSE)
}

effects = strsplit(option("effects", paste(effects, collapse = ",")), ",", fixed = TRUE)[[1]]
replications = unique(parse_ids(option("replications", paste(replications, collapse = ","))))
deltas = as.numeric(strsplit(option("deltas", paste(deltas, collapse = ",")), ",", fixed = TRUE)[[1]])
data_dir = option("data-dir", data_dir)
output_dir = option("output-dir", output_dir)
cores = as.integer(option("cores", cores))
seed_arg = option("seed", "")
if(nzchar(seed_arg)) seed = as.integer(seed_arg)
if(!is.null(seed) && is.na(seed)) stop("Supply an integer seed.")
stopifnot(all(effects %in% c("Weak", "Mid", "Large")), length(effects) > 0,
          all(replications %in% 1:500), length(replications) > 0,
          all(deltas %in% c(0.5, 1, 5)), length(deltas) > 0,
          length(cores) == 1L, !is.na(cores), cores >= 1L)

required = c("OpenMx", "expm", "gimme", "ctgimme", "mclust")
for(p in required) if(!requireNamespace(p, quietly = TRUE)) stop("Install ", p, ".")
versions = vapply(required, function(p) as.character(utils::packageVersion(p)), "")
if(versions[["gimme"]] != "0.7.18")
  stop("Install gimme 0.7-18.")
source("R/metrics.R")
suppressPackageStartupMessages(library(OpenMx))
OpenMx::mxOption(NULL, "Number of Threads", 1)

subsample = function(data, dt) {
  data = data[order(data$id, data$Time), ]
  data = data[abs(data$Time %% dt) < 1e-8, ]
  data = do.call(rbind, lapply(split(data, data$id), function(x) head(x, 200)))
  rownames(data) = NULL
  return(data)
}

align_membership = function(labels, ids) {
  ids = as.integer(ids)
  if(length(ids) != 60L || length(labels) != 60L || anyNA(ids) ||
      !identical(sort(ids), 1:60) || anyNA(labels))
    stop("Membership must contain exactly one nonmissing label for every subject 1:60.")
  return(labels[order(ids)])
}

# Fit each method in a separate R session.
job_file = option("job", "")
if(nzchar(job_file)) {
  job = readRDS(job_file)
  phase = option("phase", "")
  if(!is.null(job$seed)) set.seed(job$seed)
  data = subsample(readRDS(job$dataset), job$delta)
  stopifnot(identical(sort(unique(data$id)), as.numeric(1:60)) ||
              identical(sort(unique(data$id)), 1:60), all(table(data$id) == 200L),
            all(paste0("X", 1:6) %in% names(data)))

  if(phase == "gimme") {
    suppressPackageStartupMessages(library(gimme))
    gimme_empty_subgroup()
    series = lapply(1:60, function(i) data[data$id == i, paste0("X", 1:6), drop = FALSE])
    gimme::gimme(data = series, out = file.path(job$directory, "gimme"), subgroup = TRUE)
  } else if(phase == "ctgimme") {
    suppressPackageStartupMessages({
      library(expm)
      library(gimme)
      library(ctgimme)
    })
    inputs = list(varnames = paste0("X", 1:6), dataframe = data, id = "id",
                  time = "Time", cores = job$cores, directory = job$directory)
    fit = do.call(ctgimme::ctgimme, c(inputs, job$settings))
    membership = attr(fit, "ctgimme.membership")
    if(is.null(membership)) membership = fit$membership
    membership = align_membership(membership, names(membership))
    saveRDS(membership, file.path(job$directory, "ct_membership.rds"))
  } else stop("Unknown internal phase.")
  quit(save = "no")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE)
run_config = list(settings = settings, cores = cores, versions = versions,
                   R = as.character(getRversion()), seed = seed)
config_path = file.path(output_dir, "run-config.rds")

# Resume analyses with the same inputs, settings, and package versions.
condition_dirs = list.dirs(output_dir, recursive = FALSE, full.names = TRUE)
job_dirs = unlist(lapply(condition_dirs, list.dirs, recursive = FALSE, full.names = TRUE),
                   use.names = FALSE)
markers = file.path(job_dirs, "completed.rds")
markers = markers[file.exists(markers)]
if(file.exists(config_path)) {
  if(!identical(readRDS(config_path), run_config))
    stop("Use a new output directory when changing the settings or software.")
} else {
  for(path in markers) if(!identical(readRDS(path)[names(run_config)], run_config))
    stop("Use a new output directory when changing the settings or software.")
  saveRDS(run_config, config_path)
}

script = normalizePath("02_fit_models.R", winslash = "/", mustWork = TRUE)
script_exe = file.path(R.home("bin"), if(.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
all_memberships = setNames(lapply(markers, function(path) {
  if(!identical(readRDS(path)[names(run_config)], run_config))
    stop("Check the settings in ", dirname(path))
  read.csv(file.path(dirname(path), "memberships.csv"))
}), normalizePath(dirname(markers), winslash = "/", mustWork = TRUE))

write_memberships = function() {
  rows = if(length(all_memberships)) do.call(rbind, all_memberships) else
    data.frame(signal = character(), effect = numeric(), delta = numeric(),
               replication = integer(), subject = integer(), truth = integer(),
               ct_group = integer(), dt_group = integer())
  write.csv(rows, file.path(output_dir, "memberships.csv"), row.names = FALSE)
}
write_memberships()

# Fit the two models to the same observations.
effect_values = c(Weak = 0.3, Mid = 0.6, Large = 0.9)
delta_codes = c(`0.5` = "0_5", `1` = "1_0", `5` = "5_0")
for(effect in effects) for(replication in replications) {
  folder = file.path(data_dir, paste0("Simulations_", effect))
  dataset = file.path(folder, paste0("Dataset ", replication, ".RDS"))
  truth_path = file.path(folder, paste0("Trues ", replication, ".RDS"))
  dataset = normalizePath(dataset, winslash = "/", mustWork = TRUE)
  truth_path = normalizePath(truth_path, winslash = "/", mustWork = TRUE)
  hashes = unname(tools::md5sum(c(dataset, truth_path)))

  for(delta in deltas) {
    condition = paste(effect, delta_codes[[as.character(delta)]], sep = "_")
    directory = file.path(output_dir, condition, paste0("ctsgtest", replication))
    signature = c(list(inputs = hashes, delta = delta), run_config)
    complete = file.path(directory, "completed.rds")

    if(file.exists(complete)) {
      if(!identical(readRDS(complete), signature)) stop("The data or settings changed. Use a new output directory.")
      rows = read.csv(file.path(directory, "memberships.csv"))
    } else {
      if(dir.exists(directory) && length(list.files(directory, all.files = TRUE, no.. = TRUE)))
        stop("Check the logs in ", directory, " and use a new output directory.")
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
      directory = normalizePath(directory, winslash = "/", mustWork = TRUE)
      message(condition, ", replication ", replication)
      job_file = file.path(directory, "job.rds")
      job_seed = if(is.null(seed)) NULL else seed + match(effect, names(effect_values)) * 10000L +
        replication * 10L + match(delta, c(0.5, 1, 5))
      saveRDS(list(dataset = dataset, delta = delta, directory = directory, settings = settings,
                   cores = cores, seed = job_seed), job_file)

      for(phase in c("gimme", "ctgimme")) {
        log = file.path(directory, paste0(phase, ".log"))
        status = system2(script_exe, c(shQuote(script), shQuote(paste0("--job=", job_file)),
                                        paste0("--phase=", phase)), stdout = log, stderr = log)
        if(status != 0) stop(phase, " failed. See ", log)
      }

      ct = readRDS(file.path(directory, "ct_membership.rds"))
      dt = read.csv(file.path(directory, "gimme", "summaryFit.csv"))
      # S-GIMME lists files in alphabetical order. Match individuals by ID.
      id_parts = regmatches(dt$file, gregexpr("[0-9]+", dt$file, perl = TRUE))
      dt_ids = vapply(id_parts, function(x) if(length(x)) as.integer(tail(x, 1)) else NA_integer_, 1L)
      dt_groups = align_membership(dt$sub_membership, dt_ids)

      rows = data.frame(signal = effect, effect = unname(effect_values[effect]), delta = delta,
                         replication = replication, subject = 1:60, truth = rep(1:3, each = 20),
                         ct_group = ct, dt_group = dt_groups)
      metrics = compute_simulation_metrics(directory, readRDS(truth_path), ct, dt_groups)
      saveRDS(metrics, file.path(directory, "metrics.rds"))
      write.csv(rows, file.path(directory, "memberships.csv"), row.names = FALSE)
      saveRDS(signature, complete)
    }
    all_memberships[[directory]] = rows
    write_memberships()
  }
}
message("Subgroup assignments saved in ", file.path(output_dir, "memberships.csv"))
