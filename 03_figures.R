# Forest plots based on model output, not manually entered effect estimates.
save_forest <- function(results, xlab, file) {
  labels <- c(ade = "ADE", hosp = "Hospitalisation", death = "Death",
              compA = "Hospitalisation or death", compB = "Hospitalisation or ADE",
              compC = "ADE or death", compD = "Any event")
  order <- c("ade", "hosp", "death", "compA", "compB", "compC", "compD")
  results$label <- factor(labels[results$outcome], levels = rev(labels[order]))
  p <- ggplot2::ggplot(results, ggplot2::aes(x = estimate, y = label)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed")
  if ("weight" %in% names(results)) {
    results$weight <- factor(results$weight, levels = c("sw", "sw_trim"),
                             labels = c("Stabilised", "Stabilised + truncated"))
    p$data <- results
    dodge <- ggplot2::position_dodge(width = .6)
    p <- p + ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper, group = weight),
                                    orientation = "y", position = dodge, width = .12) +
      ggplot2::geom_point(ggplot2::aes(shape = weight), position = dodge, size = 2.5)
  } else {
    p <- p + ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper),
                                    orientation = "y", width = .12) +
      ggplot2::geom_point(size = 2.5)
  }
  p <- p + ggplot2::scale_x_log10() + ggplot2::labs(x = xlab, y = NULL, shape = NULL) +
    ggplot2::theme_classic() + ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file, p, width = 8, height = 5)
}
