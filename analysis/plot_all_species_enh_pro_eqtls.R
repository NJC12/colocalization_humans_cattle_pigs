#!/usr/bin/env Rscript
# Run from any directory: Rscript analysis/plot_all_species_enh_pro_eqtls.R [results_dir]
# Uses the existing native-site selection and hg38 phyloP annotations; no liftover/network.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(jsonlite))

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)
project_root <- dirname(dirname(script_path))
args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) normalizePath(args[1], mustWork = TRUE) else
  file.path(project_root, "notebook/results/all_species_enh_pro_eqtls/results_500bp")
output_dir <- file.path(results_dir, "boxplots")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Exact eQTL colors from color_key in figures_and_tables/figures3and4.ipynb.
species_colors <- c(Human = "firebrick1", Cattle = "purple", Pig = "royalblue1")
species_order <- names(species_colors)
element_order <- c("Promoter", "Enhancer")
file_sha256 <- function(path) {
  value <- system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE)
  stopifnot(is.null(attr(value, "status")))
  strsplit(value[1], " +")[[1]][1]
}

plot_groups <- function(input_name, summary_name, stem) {
  input_path <- file.path(results_dir, input_name)
  raw <- read.delim(gzfile(input_path), stringsAsFactors = FALSE)
  stopifnot(all(raw$species %in% species_order), all(raw$element %in% element_order),
            !anyDuplicated(raw[c("species", "element", "chr", "start", "end")]),
            all((raw$phylop_status == "scored") == is.finite(raw$phylop)))
  data <- raw[is.finite(raw$phylop), ]
  data$species <- factor(data$species, levels = species_order)
  data$element <- factor(data$element, levels = element_order)
  counts <- aggregate(phylop ~ species + element, data, length)
  names(counts)[3] <- "n"
  expected <- read.delim(file.path(results_dir, summary_name))
  check <- merge(counts, expected, by = c("species", "element"))
  stopifnot(nrow(check) == 6L, all(check$n == check$scored_sites))

  common <- ggplot(data, aes(x = element, y = phylop, fill = species)) +
    facet_grid(cols = vars(species)) +
    scale_fill_manual(values = species_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = 0)) +
    labs(x = NULL, y = "Mammalian phyloP") +
    theme_classic(base_size = 11, base_family = "sans") +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          panel.spacing = grid::unit(1.2, "lines"),
          axis.text = element_text(color = "black"),
          plot.margin = margin(8, 10, 8, 8))
  boxes <- common + geom_boxplot(width = .58, coef = 1.5, outlier.shape = NA,
                                 color = "black", linewidth = .45, staplewidth = .45)
  built <- ggplot_build(boxes)
  stats <- built$data[[1]]
  panels <- built$layout$layout
  stats$species <- as.character(panels$species[match(stats$PANEL, panels$PANEL)])
  stats$element <- element_order[as.integer(stats$x)]
  box_summary <- stats[c("species", "element", "ymin", "lower", "middle", "upper", "ymax")]
  names(box_summary)[3:7] <- c("lower_whisker", "q25", "median", "q75", "upper_whisker")
  box_summary <- merge(box_summary, counts, by = c("species", "element"))
  medians <- merge(box_summary, expected, by = c("species", "element"), suffixes = c("_R", "_notebook"))
  stopifnot(all(abs(medians$median_R - medians$median_notebook) < 1e-12))
  write.table(box_summary, file.path(output_dir, paste0(stem, "_summary.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Zoom AFTER box statistics: every finite observation contributes to the quartiles.
  whisker_range <- range(c(stats$ymin, stats$ymax))
  span <- diff(whisker_range)
  counts$label <- paste0("n = ", format(counts$n, big.mark = ",", trim = TRUE))
  focused <- boxes +
    geom_text(data = counts, aes(x = element, y = whisker_range[2] + .11 * span,
                                label = label), inherit.aes = FALSE, size = 3) +
    coord_cartesian(ylim = whisker_range + c(-.08, .20) * span)
  full_range <- range(data$phylop)
  full_span <- diff(full_range)
  full <- common +
    geom_boxplot(width = .58, coef = 1.5, color = "black", linewidth = .45,
                 staplewidth = .45, outlier.size = .65, outlier.alpha = .18) +
    geom_text(data = counts, aes(x = element, y = full_range[2] + .07 * full_span,
                                label = label), inherit.aes = FALSE, size = 3) +
    coord_cartesian(ylim = full_range + c(-.04, .14) * full_span)
  for (suffix in c("", "_full_range")) {
    plot <- if (suffix == "") focused else full
    ggsave(file.path(output_dir, paste0(stem, suffix, ".png")), plot,
           width = 8, height = 4.2, units = "in", dpi = 300, bg = "white")
    ggsave(file.path(output_dir, paste0(stem, suffix, ".pdf")), plot,
           width = 8, height = 4.2, units = "in", device = grDevices::cairo_pdf, bg = "white")
  }
  list(input = input_path, input_sha256 = file_sha256(input_path),
       scored_group_memberships = nrow(data), whisker_view_limits = whisker_range,
       groups = box_summary)
}

main <- plot_groups("proximal_eqtl_sites.tsv.gz", "main_summary.tsv", "phylop_boxplots")
exclusive <- plot_groups("exclusive_eqtl_sites.tsv.gz", "exclusive_summary.tsv", "phylop_boxplots_exclusive")
write_json(list(R = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")),
                colors = as.list(species_colors),
                color_source = "figures_and_tables/figures3and4.ipynb: color_key eQTL entries",
                script_sha256 = file_sha256(script_path), main = main, exclusive = exclusive),
           file.path(output_dir, "plot_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "R_session_info.txt"))
writeLines(c(
  "Boxes show the median and interquartile range of mammalian phyloP at scored eQTL sites.",
  "Whiskers reach the most extreme observations within 1.5 times the interquartile range.",
  "The primary view omits outlier glyphs and displays the complete whisker range; all finite scores contribute to box statistics.",
  "The full_range companion figures show every outlier and the complete observed score range.",
  "Main groups include sites near both element types in both groups. Exclusive figures remove shared sites.",
  "Counts are unique native sites per group. Livestock scores are conditional on successful hg38 mapping.",
  "Colors: human firebrick1; cattle purple; pig royalblue1, matching the project's eQTL color key."
), file.path(output_dir, "figure_legend.txt"))
cat("Saved ggplot2 boxplots and validated all six group counts/medians in:", output_dir, "\n")
