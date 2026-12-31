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

# Show injection roles from the plan rather than inferring them from position.
injections <- data.frame(
  batch = factor(design$m$batch, labels = paste("Batch", 1:3)),
  order = design$m$order,
  role = factor(result$plan$role, levels = c("sample", "qc", "check", "reserve"))
)
stopifnot(all(table(injections$role) == c(120, 33, 9, 6)))
order_scale <- scale_x_continuous(breaks = c(1, seq(10, 50, 10), 56),
                                  expand = expansion(add = 1.5))
roles <- c("Biological sample", "Training QC", "Check QC", "Reserved control")
role_colours <- c(sample = "#A6ADB5", qc = blue, check = rust, reserve = "#79538F")
role_shapes <- c(sample = 16, qc = 15, check = 17, reserve = 18)
schedule <- ggplot(injections, aes(order, batch, colour = role, shape = role)) +
  geom_point(size = 2.8, stroke = 0.7) +
  scale_colour_manual(values = role_colours, labels = roles) +
  scale_shape_manual(values = role_shapes, labels = roles) +
  scale_y_discrete(limits = rev(levels(injections$batch))) +
  order_scale +
  labs(x = "Injection order within batch", y = NULL) +
  figure_theme +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())
save_plot(schedule, "pipeline", 2.9)

# Only measured training and check QCs are plotted. Keep one y scale across
# both rows so a vertical shift after alignment remains visible.
qc <- injections$role %in% c("qc", "check")
stages <- c(raw = "Uncorrected", loess_align = "Corrected")
trajectory <- do.call(rbind, lapply(names(stages), function(id) {
  data.frame(injections[qc, ],
             stage = factor(stages[[id]], levels = unname(stages)),
             intensity = result$fits[[id]]$log["L0003", qc])
}))
drift <- ggplot(trajectory, aes(order, intensity)) +
  geom_line(colour = "#586D80", linewidth = 0.6) +
  geom_point(aes(shape = role, colour = role), size = 2.75) +
  facet_grid(stage ~ batch) +
  scale_shape_manual(values = role_shapes[c("qc", "check")], labels = roles[2:3]) +
  scale_colour_manual(values = role_colours[c("qc", "check")], labels = roles[2:3]) +
  scale_x_continuous(breaks = c(1, 15, 30, 45, 56)) +
  scale_y_continuous(breaks = seq(12.5, 14.5, 0.5), limits = c(12.5, 14.5)) +
  labs(x = "Injection order within batch", y = expression(log[2]~intensity)) +
  figure_theme
save_plot(drift, "drift", 5.2)

# The error bars describe variation between batches, not between features.
scores <- result$scores
methods <- c(raw = "Uncorrected", align = "Alignment", linear = "Linear drift",
             loess = "LOESS", loess_align = "LOESS + alignment")
stopifnot(setequal(scores$id, names(methods)), all(is.finite(scores$se)))
scores$method <- reorder(methods[scores$id], -scores$qc_error)
scores$selected <- scores$id == result$selected
comparison <- ggplot(scores, aes(qc_error, method, colour = selected)) +
  geom_errorbar(aes(xmin = qc_error - se, xmax = qc_error + se),
                orientation = "y", width = 0.22, linewidth = 0.65) +
  geom_point(aes(shape = selected), size = 3.1) +
  geom_text(aes(x = qc_error + se, label = sprintf("%.4f", qc_error)),
            nudge_x = 0.007, hjust = 0, size = 4) +
  scale_colour_manual(values = c("FALSE" = ink, "TRUE" = blue), guide = "none") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18), guide = "none") +
  scale_x_continuous(limits = c(0.05, 0.27), breaks = seq(0.05, 0.25, 0.05),
                     expand = expansion(add = 0.003)) +
  labs(x = expression(Mean~batch~error~(log[2]~units)), y = NULL) +
  figure_theme +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())
save_plot(comparison, "scores", 3.35)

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
