# Run from the repository root with easyOmicsCorrect 0.3.3 and ggplot2 >= 3.4.
# TIGERr supplies FF4_qc for the last figure. No study files are downloaded.
library(easyOmicsCorrect)
library(ggplot2)
stopifnot(packageVersion("easyOmicsCorrect") == "0.3.3",
          packageVersion("ggplot2") >= "3.4.0")

# Use the same inputs, candidate set and random seeds as the README quick start.
study <- example_study(707, scenario = "combined", features = 50)
design <- assess_design(study$x, study$metadata, "linear", "Uncorrected simulation")
result <- run_suite(design, seed = 31)
stopifnot(result$selected == "loess_align", sum(result$common) == 50L)

ink <- "#272D33"
blue <- "#196499"
rust <- "#B94E1B"
grid_colour <- "#E4E7EA"

figure_theme <- theme_bw(base_size = 13, base_family = "sans") +
  theme(
    text = element_text(colour = ink),
    axis.text = element_text(colour = ink, size = 11),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.ticks = element_line(colour = "#677078", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = grid_colour, linewidth = 0.35),
    panel.border = element_rect(colour = "#81878D", linewidth = 0.45),
    panel.spacing = grid::unit(0.9, "lines"),
    strip.background = element_rect(fill = "#F1F2F3", colour = "#81878D", linewidth = 0.45),
    strip.text = element_text(colour = ink, size = 11.5),
    plot.margin = margin(12, 15, 10, 12),
    legend.position = "bottom",
    legend.key = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 11.5),
    legend.margin = margin(t = 4),
    legend.spacing.x = grid::unit(6, "pt")
  )

save_plot <- function(plot, name, height) {
  ggsave(file.path("man", "figures", paste0(name, ".png")), plot,
         width = 10, height = height, units = "in", dpi = 220, bg = "white")
}

# The schedule is repeated, but biological groups are randomized within batch.
# Show one row only after verifying identical positions AND roles.
injections <- data.frame(
  batch = factor(design$m$batch, labels = paste("Batch", 1:3)),
  order = design$m$order,
  role = factor(result$plan$role, levels = c("sample", "qc", "check", "reserve"))
)
positions <- split(seq_len(nrow(injections)), injections$batch)
positions <- lapply(positions, function(i) i[order(injections$order[i])])
first <- positions[[1]]
for (i in positions) {
  stopifnot(identical(injections$order[i], injections$order[first]),
            identical(injections$role[i], injections$role[first]))
}
stopifnot(all(table(injections$role[first]) == c(40, 11, 3, 2)))
roles <- c("Biological sample", "Training QC", "Check QC", "Reserved control")
role_colours <- c(sample = "#A6ADB5", qc = blue, check = rust, reserve = "#79538F")
role_shapes <- c(sample = 16, qc = 15, check = 17, reserve = 18)
schedule <- ggplot(injections[first, ], aes(order, 1, colour = role, shape = role)) +
  geom_point(size = 3.3, stroke = 0.7) +
  scale_colour_manual(values = role_colours, labels = roles) +
  scale_shape_manual(values = role_shapes, labels = roles) +
  scale_x_continuous(breaks = c(1, seq(10, 50, 10), 56), expand = expansion(add = 1.5)) +
  scale_y_continuous(limits = c(0.8, 1.2), breaks = NULL) +
  labs(x = "Injection order within batch", y = NULL,
       title = sprintf("56 injections per batch × %d batches", length(positions))) +
  figure_theme +
  theme(plot.title = element_text(size = 12.5, hjust = 0.5, margin = margin(b = 7)))
save_plot(schedule, "pipeline", 2.12)

# Reconstruct the robust local linear model for the plotted feature. Unlike
# geom_smooth(), the fit uses the package's training indices and exact settings.
feature <- "L0003"
raw <- result$fits$raw$log[feature, ]
corrected <- result$fits$loess_align$log[feature, ]
stages <- c("Uncorrected", "LOESS + alignment")
curves <- do.call(rbind, lapply(positions, function(i) {
  train <- i[injections$role[i] == "qc" & is.finite(raw[i])]
  t <- injections$order[train]
  v <- raw[train]
  model <- stats::loess(v ~ t, span = result$plan$span, degree = 1,
                         family = "symmetric",
                         control = stats::loess.control(surface = "direct", statistics = "none"))
  pred <- predict(model, data.frame(t = injections$order[i]))
  # Verify agreement with the actual LOESS-only fit before displaying the curve.
  reconstructed <- raw[i] - pred + median(pred[match(train, i)])
  stopifnot(max(abs(reconstructed - result$fits$loess$log[feature, i])) < 1e-10)
  data.frame(injections[i, c("order", "batch")], intensity = pred,
             stage = factor(stages[1], levels = stages))
}))
qc <- injections$role %in% c("qc", "check")
trajectory <- rbind(
  data.frame(injections[qc, ], stage = stages[1], intensity = raw[qc]),
  data.frame(injections[qc, ], stage = stages[2], intensity = corrected[qc])
)
trajectory$stage <- factor(trajectory$stage, levels = stages)
ranges <- aggregate(intensity ~ batch + stage, trajectory, function(x) diff(range(x)))
ranges$label <- sprintf("Range %.2f", ranges$intensity)
print(ranges)
drift <- ggplot(trajectory, aes(order, intensity)) +
  geom_line(linewidth = 0.38, colour = "#A9B1B9") +
  geom_line(data = curves, aes(linetype = "LOESS fit"), colour = ink, linewidth = 0.9) +
  geom_point(aes(shape = role, colour = role), size = 2.8) +
  geom_text(data = ranges, aes(label = label), x = 1, y = 14.66, hjust = 0,
            colour = ink, size = 3.55, inherit.aes = FALSE) +
  facet_grid(stage ~ batch) +
  scale_linetype_manual(values = c("LOESS fit" = "solid")) +
  scale_shape_manual(values = role_shapes[c("qc", "check")], labels = roles[2:3]) +
  scale_colour_manual(values = role_colours[c("qc", "check")], labels = roles[2:3]) +
  scale_x_continuous(breaks = c(1, 15, 30, 45, 56)) +
  scale_y_continuous(breaks = seq(12.5, 14.5, 0.5), limits = c(12.5, 14.75)) +
  labs(x = "Injection order within batch", y = expression(log[2]~intensity)) +
  figure_theme
save_plot(drift, "drift", 6.0)

# Compare the reference simulation with a second scenario where the one-SE
# rule changes the decision. Use the package's shortlist, never rounded labels.
clean_study <- example_study(707, scenario = "clean", features = 50)
clean_design <- assess_design(clean_study$x, clean_study$metadata, "linear",
                              "Simulation without drift or batch offsets")
clean <- run_suite(clean_design, seed = 31)
stopifnot(clean$selected == "raw", sum(clean$common) == 50L)
methods <- c(raw = "Uncorrected", align = "Alignment", linear = "Linear drift",
             loess = "LOESS", loess_align = "LOESS + alignment")
panels <- c("Drift and batch offsets", "No drift or batch offsets")
score_data <- function(fit, heading) {
  s <- fit$scores
  stopifnot(setequal(s$id, names(methods)), all(is.finite(s$se)), all(s$selector))
  best <- which.min(s$qc_error)
  s$minimum <- s$qc_error[best]
  s$cutoff <- s$minimum + s$se[best]
  stopifnot(all(s$shortlist == (s$qc_error <= s$cutoff)))
  s$choice <- ifelse(s$id == fit$selected, "Selected", "Other candidates")
  s$scenario <- factor(heading, levels = panels)
  s
}
scores <- rbind(score_data(result, panels[1]), score_data(clean, panels[2]))
scores$method <- factor(methods[scores$id], levels = rev(methods[c(
  "loess_align", "align", "loess", "linear", "raw"
)]))
# Label the two examples on their own x scales so the narrow band is visible.
bands <- unique(scores[, c("scenario", "minimum", "cutoff")])
panel_labels <- setNames(sprintf("%s   (cutoff %.4f)", bands$scenario, bands$cutoff),
                         as.character(bands$scenario))
print(bands)
print(scores[scores$shortlist, c("scenario", "id", "qc_error", "choice")])
score_colours <- c("Selected" = blue, "Other candidates" = "#464C52")
score_shapes <- c("Selected" = 18, "Other candidates" = 16)
comparison <- ggplot(scores, aes(qc_error, method)) +
  geom_rect(data = bands, aes(xmin = minimum, xmax = cutoff,
                              ymin = -Inf, ymax = Inf, fill = "Within 1 SE of minimum"),
            inherit.aes = FALSE) +
  geom_vline(data = bands, aes(xintercept = cutoff),
             linetype = "dashed", colour = "#447466", linewidth = 0.5) +
  geom_errorbar(aes(xmin = qc_error - se, xmax = qc_error + se, colour = choice),
                orientation = "y", width = 0.2, linewidth = 0.65) +
  geom_point(aes(shape = choice, colour = choice), size = 3.4) +
  geom_text(aes(x = qc_error + se, label = sprintf("%.3f", qc_error), colour = choice),
            hjust = -0.25, size = 3.8, show.legend = FALSE) +
  facet_wrap(~scenario, scales = "free_x", ncol = 1, labeller = as_labeller(panel_labels)) +
  scale_fill_manual(values = "#D8EBE5") +
  scale_colour_manual(values = score_colours, breaks = names(score_colours)) +
  scale_shape_manual(values = score_shapes, breaks = names(score_shapes)) +
  scale_x_continuous(breaks = function(limits) pretty(limits, n = 6),
                     expand = expansion(mult = c(0.07, 0.14))) +
  labs(x = expression(Mean~batch~error~(log[2]~units)), y = NULL) +
  figure_theme +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())
save_plot(comparison, "scores", 6.35)

# KORA FF4. The three reserve materials play no part in fitting or selection.
if (requireNamespace("TIGERr", quietly = TRUE)) {
  data("FF4_qc", package = "TIGERr")
  samples <- FF4_qc
  x <- t(as.matrix(samples[, -(1:5)]))
  colnames(x) <- samples$sampleID
  pooled <- samples$sampleType == "QC"
  metadata <- data.frame(
    id = samples$sampleID, batch = samples$plateID, order = samples$injectionOrder,
    type = ifelse(pooled, "qc", "reserve"), pool = ifelse(pooled, "common", NA)
  )
  kora <- assess_design(x, metadata, "linear",
                        "KORA FF4 targeted concentrations. Prior corrections unknown.")
  plan <- plan_pipelines(kora, ids = c("P0", "P1"))
  fits <- compare_pipelines(plan)
  counts <- table(metadata$batch, plan$role)
  stopifnot(fits$selected == "P1", all(counts[, "check"] == 1),
            all(counts[, "qc"] == 4), nrow(x) == 103)
  materials <- c("QC1", "QC2", "QC3")
  dispersion <- do.call(rbind, lapply(materials, function(material) {
    keep <- samples$sampleType == material
    stopifnot(sum(keep) == 29, length(unique(metadata$batch[keep])) == 29,
              all(plan$role[keep] == "reserve"))
    # Use the same unscaled MAD for every metabolite as in the README.
    mad_by_feature <- function(id) {
      apply(fits$fits[[id]]$log[, keep, drop = FALSE], 1, mad, constant = 1)
    }
    data.frame(material, feature = rownames(x), supplied = mad_by_feature("P0"),
               aligned = mad_by_feature("P1"))
  }))
  stopifnot(all(is.finite(dispersion$supplied)), all(is.finite(dispersion$aligned)))
  medians <- aggregate(cbind(supplied, aligned) ~ material, dispersion, median)
  print(medians)
  print(colMeans(medians[, c("supplied", "aligned")]))
  lower <- with(dispersion, tapply(aligned < supplied, material, sum))
  higher <- with(dispersion, tapply(aligned > supplied, material, sum))
  stopifnot(all(higher[materials] == c(11, 15, 9)))
  headers <- setNames(sprintf("%s   (%d of %d lower)", materials,
                              lower[materials], nrow(x)), materials)
  # Identical limits and a unit aspect ratio make the diagonal the line of equality.
  upper <- ceiling(max(dispersion$supplied, dispersion$aligned) * 20) / 20
  kora_plot <- ggplot(dispersion, aes(supplied, aligned)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                linewidth = 0.55, colour = "#585F66") +
    geom_point(colour = blue, alpha = 0.62, size = 1.9, stroke = 0) +
    facet_wrap(~material, nrow = 1, labeller = as_labeller(headers)) +
    coord_fixed(xlim = c(0, upper), ylim = c(0, upper), expand = FALSE) +
    labs(x = "MAD as supplied", y = "MAD after QC alignment") +
    figure_theme
  save_plot(kora_plot, "kora", 4.0)
} else {
  message("Install TIGERr to regenerate the KORA FF4 figure.")
}
