# Figures 2-5. Use the saved summaries or recalculate them from the memberships.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
})

args = commandArgs(trailingOnly = TRUE)
if(any(!grepl("^(--png|--out-dir=.+|--input-dir=.+|--memberships=.+)$", args)))
  stop("Options: --png --out-dir=PATH --input-dir=PATH --memberships=FILE")
option = function(name, default) {
  value = args[startsWith(args, paste0("--", name, "="))]
  if(length(value) > 1L) stop("Repeated option: ", name)
  if(length(value)) sub(paste0("^--", name, "="), "", value) else default
}
input_dir = option("input-dir", "data/paper")
out_dir = option("out-dir", "figures")
memberships_file = option("memberships", "")
if(nzchar(memberships_file) && any(startsWith(args, "--input-dir=")))
  stop("Choose either --memberships or --input-dir.")
if(!capabilities("cairo")) stop("R requires Cairo support to save the figures.")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

effect_lookup = c(Weak = .30, Mid = .60, Large = .90)
effect_labels = c(Weak = "Weak (0.30)", Mid = "Moderate (0.60)", Large = "Large (0.90)")
method_levels = c("ctS-GIMME", "DT-GIMME (S-GIMME)")
summary_files = c("ari_summary.csv", "paired_ari_summary.csv", "cross_rate_stability_summary.csv")

# Monte Carlo confidence intervals for means and Wilson intervals for proportions
mean_ci = function(x) {
  n = length(x)
  se = sd(x) / sqrt(n)
  half = qt(.975, n - 1L) * se
  data.frame(n = n, mean = mean(x), sd = sd(x), mcse = se,
             ci_low = mean(x) - half, ci_high = mean(x) + half)
}

wilson = function(x) {
  n = length(x)
  p = mean(x)
  z = qnorm(.975)
  denominator = 1 + z^2 / n
  center = (p + z^2 / (2 * n)) / denominator
  half = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denominator
  data.frame(prop_gt_070 = p, prop_070_ci_low = max(0, center - half),
             prop_070_ci_high = min(1, center + half))
}

summarize_groups = function(data, keys, fun) {
  bind_rows(lapply(split(data, interaction(data[keys], drop = TRUE)), function(d) {
    values = fun(d)
    labels = d[rep(1L, nrow(values)), keys, drop = FALSE]
    rownames(labels) = NULL
    cbind(labels, values)
  }))
}

# How often was each pair assigned to the same subgroup across intervals?
pair_classification = function(data, column, method, pairs, same) {
  together = sapply(c(0.5, 1, 5), function(dt) {
    subset = data[data$delta == dt, ]
    groups = subset[[column]][order(subset$subject)]
    groups[pairs[1, ]] == groups[pairs[2, ]]
  })
  count = rowSums(together)
  changed = count > 0 & count < 3
  data.frame(signal = data$signal[1], effect = data$effect[1], replication = data$replication[1],
             method = method, relation = c("True same-group pairs", "True different-group pairs"),
             stable_correct = c(mean(count[same] == 3), mean(count[!same] == 0)),
             stable_wrong = c(mean(count[same] == 0), mean(count[!same] == 3)),
             unstable = c(mean(changed[same]), mean(changed[!same])))
}

if(nzchar(memberships_file)) {
  if(!requireNamespace("mclust", quietly = TRUE)) stop("Install mclust to compute ARIs.")
  members = read.csv(memberships_file, check.names = FALSE)
  required = c("signal", "effect", "delta", "replication", "subject", "truth", "ct_group", "dt_group")
  if(!all(required %in% names(members)) || !nrow(members)) stop("Check the column names in the membership file.")
  members = members[required]
  if(anyNA(members) || any(trimws(as.character(members$ct_group)) == "") ||
      any(trimws(as.character(members$dt_group)) == "")) stop("Memberships must be complete.")
  numeric_fields = c("effect", "delta", "replication", "subject", "truth")
  if(any(!vapply(members[numeric_fields], function(x) is.numeric(x) && all(is.finite(x)), logical(1))))
    stop("Effect, delta, replication, subject and truth must be finite numbers.")
  if(!setequal(unique(members$signal), names(effect_lookup)) ||
      any(members$effect != unname(effect_lookup[members$signal])) ||
      !setequal(unique(members$delta), c(.5, 1, 5)) ||
      any(members$replication < 1 | members$replication != as.integer(members$replication)))
    stop("Expected all three paper effects and intervals, with positive integer replication IDs.")
  if(anyDuplicated(members[c("signal", "delta", "replication", "subject")]))
    stop("Duplicate subject within a condition and replication.")
  fits = split(members, interaction(members[c("signal", "delta", "replication")], drop = TRUE))
  if(any(!vapply(fits, function(d) nrow(d) == 60L && setequal(d$subject, 1:60) &&
                 all(d$truth == ceiling(d$subject / 20)), logical(1))))
    stop("Every fit must contain subjects 1:60 with three consecutive true groups of 20.")
  blocks = split(members, interaction(members[c("signal", "replication")], drop = TRUE))
  if(any(!vapply(blocks, function(d) nrow(d) == 180L && setequal(d$delta, c(.5, 1, 5)), logical(1))))
    stop("Every replication must contain all three matched intervals; incomplete fits cannot be plotted.")
  if(any(vapply(split(members$replication, members$signal), function(x) length(unique(x)), integer(1)) < 2L))
    stop("At least two complete replications per effect are needed for confidence intervals.")

  # Compute the paired difference in ARI within replication.
  ari = bind_rows(lapply(fits, function(d) data.frame(
    signal = d$signal[1L], effect = d$effect[1L], delta = d$delta[1L], replication = d$replication[1L],
    ctARI = mclust::adjustedRandIndex(d$ct_group, d$truth),
    dtARI = mclust::adjustedRandIndex(d$dt_group, d$truth))))
  if(any(!is.finite(as.matrix(ari[c("ctARI", "dtARI")])))) stop("Non-finite ARI.")
  ari_long = bind_rows(lapply(seq_along(method_levels), function(i)
    data.frame(ari[c("signal", "effect", "delta", "replication")],
               method = method_levels[i], ARI = ari[[c("ctARI", "dtARI")[i]]])))
  ari_summary = summarize_groups(ari_long, c("signal", "effect", "delta", "method"),
                                  function(d) cbind(mean_ci(d$ARI), wilson(d$ARI > .70)))
  paired_ari_summary = summarize_groups(ari, c("signal", "effect", "delta"),
                                         function(d) mean_ci(d$ctARI - d$dtARI))

  # Keep the true within- and between-subgroup pairs separate.
  pairs = combn(1:60, 2)
  truth = rep(1:3, each = 20)
  same = truth[pairs[1, ]] == truth[pairs[2, ]]
  pair_metrics = bind_rows(lapply(blocks, function(d) {
    bind_rows(pair_classification(d, "ct_group", method_levels[1], pairs, same),
              pair_classification(d, "dt_group", method_levels[2], pairs, same))
  }))
  keys = c("signal", "effect", "method", "relation")
  cross_rate_stability_summary = summarize_groups(pair_metrics, keys, function(d) {
    bind_rows(cbind(metric = "stable_correct", mean_ci(d$stable_correct)),
              cbind(metric = "stable_wrong", mean_ci(d$stable_wrong)),
              cbind(metric = "unstable", mean_ci(d$unstable)))
  })

  summaries = list(ari_summary, paired_ari_summary, cross_rate_stability_summary)
  summaries = lapply(summaries, function(d) {
    d$effect_label = unname(effect_labels[d$signal])
    return(d)
  })
  dir.create(file.path(out_dir, "summaries"), showWarnings = FALSE)
  for(i in seq_along(summaries)) {
    write.csv(summaries[[i]], file.path(out_dir, "summaries", summary_files[i]), row.names = FALSE)
  }
} else summaries = lapply(file.path(input_dir, summary_files), read.csv, check.names = FALSE)

# Order the conditions as in the manuscript.
summaries = lapply(summaries, function(d) {
  d$signal = factor(d$signal, levels = names(effect_lookup))
  d$effect_label = factor(d$effect_label, levels = unname(effect_labels))
  if("method" %in% names(d)) d$method = factor(d$method, levels = method_levels)
  if("relation" %in% names(d))
    d$relation = factor(d$relation, levels = c("True same-group pairs", "True different-group pairs"))
  if("metric" %in% names(d))
    d$metric = factor(d$metric, levels = c("stable_correct", "unstable", "stable_wrong"))
  if(anyNA(d$effect_label) || ("method" %in% names(d) && anyNA(d$method)))
    stop("Unknown effect or method label.")
  d |> arrange(across(any_of(c("signal", "delta", "method", "relation", "metric"))))
})
ari_summary = summaries[[1L]]
paired_ari_summary = summaries[[2L]]
cross_rate_stability_summary = summaries[[3L]]

aggie_blue = "#022851"
aggie_gold = "#FFBF00"
neutral_charcoal = "#595959"
palette_methods = setNames(c(aggie_blue, aggie_gold), method_levels)
theme_report = function(base_size = 10.5) {
  theme_classic(base_size = base_size, base_family = "sans") + theme(
    strip.text = element_text(face = "bold", color = "black", margin = margin(4, 4, 4, 4)),
    strip.background = element_blank(), axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"), axis.line = element_line(color = "black", linewidth = .35),
    axis.ticks = element_line(color = "black", linewidth = .35), legend.position = "top",
    legend.justification = "left", legend.box.just = "left", legend.title = element_blank(),
    legend.key = element_blank(), legend.key.width = grid::unit(1.2, "lines"),
    panel.spacing = grid::unit(.9, "lines"), plot.margin = margin(8, 10, 8, 8))
}

method_scales = function(labels = waiver()) list(
  scale_color_manual(values = palette_methods, labels = labels),
  scale_linetype_manual(values = setNames(c("solid", "22"), method_levels), labels = labels),
  scale_shape_manual(values = setNames(c(16, 17), method_levels), labels = labels))

delta_scale = function() scale_x_continuous(breaks = c(.5, 1, 5), labels = c("0.5", "1", "5"),
                                            limits = c(.35, 5.15), expand = expansion(mult = 0))

save_figure = function(plot, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height,
         device = cairo_pdf, bg = "white")
  if("--png" %in% args) ggsave(file.path(out_dir, paste0(name, ".png")), plot,
                               width = width, height = height, dpi = 320, bg = "white")
}

# Figures 2 and 3. Mean ARI and proportion of replications with ARI > .70
for(threshold in c(FALSE, TRUE)) {
  plot = ggplot(ari_summary, aes(x = delta, color = method, linetype = method,
                                shape = method, group = method))
  if(threshold) {
    plot = plot + aes(y = prop_gt_070, ymin = prop_070_ci_low, ymax = prop_070_ci_high) +
      scale_y_continuous(breaks = seq(0, 1, .2), labels = percent_format(accuracy = 1),
                         limits = c(0, 1.02)) +
      ylab("Replications above 0.70")
    file = "figure_5_ari_above_070"
  } else {
    plot = plot + aes(y = mean, ymin = ci_low, ymax = ci_high) +
      geom_hline(yintercept = .70, color = neutral_charcoal, linetype = "dashed", linewidth = .55) +
      scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, .2)) +
      ylab("Adjusted Rand index")
    file = "figure_1_ari_means"
  }
  plot = plot + geom_line(linewidth = .95) + geom_point(size = 2.3) +
    geom_errorbar(width = .12, linewidth = .65) +
    facet_wrap(~ effect_label, nrow = 1) + method_scales() + delta_scale() +
    xlab(expression(paste("Sampling interval (", Delta, "t)"))) + theme_report()
  save_figure(plot, file, 8.1, 3.45)
}

# Figure 4. Mean difference in ARI (cts-gimme minus S-GIMME)
heatmap_data = paired_ari_summary |> mutate(delta_label = factor(
  paste0("Delta t = ", format(delta, nsmall = 1)),
  levels = paste0("Delta t = ", format(c(.5, 1, 5), nsmall = 1))))
plot = ggplot(heatmap_data, aes(x = delta_label, y = effect_label, fill = mean)) +
  geom_tile(color = "white", linewidth = 1.1) +
  geom_text(aes(label = sprintf("%+.3f", mean)), fontface = "bold",
            color = ifelse(abs(heatmap_data$mean) > .42, "white", "#17202A"), size = 4.1) +
  scale_fill_gradient2(low = aggie_gold, mid = "#F7F7F7", high = aggie_blue, midpoint = 0,
                       limits = c(-.82, .82), labels = number_format(accuracy = .1)) +
  labs(x = NULL, y = "Subgroup-effect magnitude", fill = "CT - DT") + theme_report() +
  theme(legend.position = "right", panel.grid = element_blank(), axis.line = element_blank(),
        axis.ticks = element_blank(), axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"))
save_figure(plot, "figure_4_ari_difference_heatmap", 7.2, 3.8)

# Figure 5. Pairwise classifications across sampling intervals
cross_rate_plot_data = cross_rate_stability_summary |> filter(metric %in% c("stable_correct", "unstable")) |>
  mutate(outcome = factor(recode(as.character(metric), stable_correct = "Correct at every\nsampling interval",
                                 unstable = "Changed across\nsampling intervals"),
                          levels = c("Correct at every\nsampling interval", "Changed across\nsampling intervals")),
         relation_label = factor(recode(as.character(relation),
           `True same-group pairs` = "Pairs from the same\ngenerating subgroup",
           `True different-group pairs` = "Pairs from different\ngenerating subgroups"),
           levels = c("Pairs from the same\ngenerating subgroup", "Pairs from different\ngenerating subgroups")))
plot = ggplot(cross_rate_plot_data, aes(x = effect, y = mean, color = method,
                                        linetype = method, shape = method, group = method)) +
  geom_line(linewidth = .9) + geom_point(size = 2.2) +
  geom_errorbar(aes(ymin = pmax(0, ci_low), ymax = pmin(1, ci_high)), width = .018, linewidth = .62) +
  facet_grid(relation_label ~ outcome) + method_scales(setNames(c("ctS-GIMME", "S-GIMME"), method_levels)) +
  scale_x_continuous(breaks = c(.30, .60, .90), labels = c("0.30", "0.60", "0.90"),
                     limits = c(.25, .95), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 1, .2), labels = percent_format(accuracy = 1), limits = c(0, 1.01)) +
  labs(x = "Continuous-time subgroup-effect magnitude", y = "Mean proportion of pairs") + theme_report(9.5) +
  theme(strip.text.y = element_text(angle = 0), legend.position = "top")
save_figure(plot, "figure_7_cross_rate_stability", 8.1, 5.15)
message("Figures saved in ", normalizePath(out_dir, winslash = "/"))
