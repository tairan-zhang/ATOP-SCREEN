# Plot-only regression using a synthetic table. Run from the repository root.
analysis_root <- normalizePath(Sys.getenv("ATOP_PLOT_ROOT", "packages/analysis-engine"))
worker_root <- file.path(analysis_root, "inst/worker")
request_defaults <- jsonlite::fromJSON(file.path(worker_root, "request-defaults.json"), simplifyVector = FALSE)
figure_formats <- jsonlite::fromJSON(file.path(worker_root, "figure-formats.json"), simplifyVector = FALSE)
for (file in c("R/runtime/defaults.R", "R/plotting/common/typography.R", "R/plotting/gene/common.R",
               "R/plotting/sgrna/paired.R", "inst/worker/modules/visualization_commands.R")) {
    source(file.path(analysis_root, file))
}
stopifnot(
    identical(paired_sgrna_labels(c("s_12301", "s_12312")), c("01", "12")),
    identical(paired_sgrna_labels(c("a201", "b301")), c("201", "301")),
    identical(paired_sgrna_labels(c("a01", "b01")), c("a01", "b01")),
    identical(paired_sgrna_labels(c("A", "B")), c("A", "B"))
)
screen <- list(params = list(gRNA_col = "id", gene_col = "label"), normalized_counts = data.frame(
    id = paste0("s_100", 11:17), label = "Demo", First = c(100, 30, 0, 20, 10, 60, 1),
    Second = c(0, 30, 99, 100, 95, 20, NA)
))
request <- list(plotType = "sgrna_paired", targetGene = "Demo", condition1Column = "First", condition2Column = "Second")
old <- resolve_visualization_parameters(request)
stopifnot(!old$showSgrnaNumbers, old$pairedDashDirection == "none")
incomplete <- screen
incomplete$normalized_counts$id[7] <- "s_10111"
labelled <- create_sgrna_plot(modifyList(old, list(showSgrnaNumbers = TRUE)), "Demo", incomplete)
stopifnot(ggplot2::ggplot_build(labelled)$data[[3]]$label[1] == "011")
out <- Sys.getenv("ATOP_PLOT_EXAMPLES", tempdir())
for (axis in c("linear", "log10p1")) {
    for (direction in c("none", "increase", "decrease")) {
        for (numbers in c(FALSE, TRUE)) {
            params <- resolve_visualization_parameters(c(request, list(
                pairedCountScale = axis, pairedDashDirection = direction, showSgrnaNumbers = numbers
            )))
            plot <- create_sgrna_plot(params, "Demo", screen)
            layers <- ggplot2::ggplot_build(plot)$data
            lines <- layers[[1]]
            expected <- switch(direction, none = integer(), increase = 3:5, decrease = c(1L, 6L))
            stopifnot(nrow(lines) == 12L, nrow(layers[[2]]) == 12L, length(layers) == 2L + numbers,
                all(lines$linetype == ifelse(lines$group %in% expected, "dashed", "solid")))
            if (numbers) {
                stopifnot(identical(layers[[3]]$label, as.character(11:16)), all(layers[[3]]$x > 2))
                if (direction == "decrease") {
                    files <- save_plot_assets(plot, out, axis, params$width, params$height, 180)
                    svg <- readLines(files$svg, warn = FALSE)
                    stopifnot(all(file.size(unlist(files)) > 0), sum(grepl("stroke-dasharray:", svg)) == 2,
                        all(vapply(11:16, function(x) any(grepl(paste0(">", x, "</text>"), svg, fixed = TRUE)), logical(1))))
                }
            }
        }
    }
}
message("Paired plot modes, labels, ties, missing values and SVG/PDF/PNG exports passed.")
