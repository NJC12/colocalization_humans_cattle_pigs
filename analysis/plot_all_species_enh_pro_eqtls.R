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
output_dir <- file.path(results_dir, "density_plots")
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

  summaries <- aggregate(phylop ~ species + element, data, median)
  names(summaries)[3] <- "median"
  summaries <- merge(summaries, counts, by = c("species", "element"))
  medians <- merge(summaries, expected, by = c("species", "element"), suffixes = c("_R", "_notebook"))
  stopifnot(all(abs(medians$median_R - medians$median_notebook) < 1e-12))

  # One Gaussian bandwidth per species, shared by both element groups.
  # Use each native site once when choosing the pooled bandwidth.
  unique_sites <- data[!duplicated(data[c("species", "chr", "start", "end")]), ]
  bandwidths <- vapply(species_order, function(sp)
    bw.nrd0(unique_sites$phylop[unique_sites$species == sp]), numeric(1))
  stopifnot(all(is.finite(bandwidths)), all(bandwidths > 0))
  score_range <- range(data$phylop) + c(-1, 1) * 3 * max(bandwidths)
  curves <- list(); polygons <- list(); density_audit <- list()
  for (sp in species_order) for (element in element_order) {
    values <- data$phylop[data$species == sp & data$element == element]
    kde <- density(values, bw = bandwidths[sp], kernel = "gaussian", n = 2048,
                   from = score_range[1], to = score_range[2])
    integral <- sum(diff(kde$x) * (head(kde$y, -1) + tail(kde$y, -1)) / 2)
    stopifnot(abs(integral - 1) < .005, all(kde$y >= 0))
    side <- if (element == "Promoter") -1 else 1
    key <- paste(sp, element)
    curves[[key]] <- data.frame(species = sp, element = element,
                                score = kde$x, density = kde$y, x = side * kde$y)
    # Both polygons close on x=0: the promoter/right enhancer edges coincide.
    polygons[[key]] <- data.frame(species = sp, element = element,
      score = c(score_range[1], kde$x, score_range[2]), x = c(0, side * kde$y, 0))
    density_audit[[key]] <- data.frame(species = sp, element = element,
      bandwidth = bandwidths[sp], density_integral = integral)
  }
  curves <- do.call(rbind, curves)
  polygons <- do.call(rbind, polygons)
  polygons$species <- factor(polygons$species, levels = species_order)
  polygons$element <- factor(polygons$element, levels = element_order)
  stopifnot(all(curves$x[curves$element == "Promoter"] <= 0),
            all(curves$x[curves$element == "Enhancer"] >= 0))
  summaries <- merge(summaries, do.call(rbind, density_audit), by = c("species", "element"))
  write.table(summaries, file.path(output_dir, paste0(stem, "_summary.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(curves, file.path(output_dir, paste0(stem, "_density.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Use a single density-width scale across all six groups; widths are not counts.
  peak <- max(curves$density)
  counts$x <- ifelse(counts$element == "Promoter", -.56, .56) * peak
  counts$label <- paste0("n = ", format(counts$n, big.mark = ",", trim = TRUE))
  common <- ggplot(polygons, aes(x = x, y = score,
      group = interaction(species, element), fill = species, linetype = element)) +
    geom_polygon(color = "black", linewidth = .4) +
    geom_vline(xintercept = 0, color = "black", linewidth = .35) +
    facet_grid(cols = vars(species)) +
    scale_fill_manual(values = species_colors, guide = "none") +
    scale_linetype_manual(values = c(Promoter = "solid", Enhancer = "dashed"), guide = "none") +
    scale_x_continuous(breaks = c(-.56, .56) * peak, labels = element_order,
                       limits = c(-1.08, 1.08) * peak, expand = expansion(mult = 0)) +
    scale_y_continuous(expand = expansion(mult = 0)) +
    labs(x = NULL, y = "Mammalian phyloP") +
    theme_classic(base_size = 11, base_family = "sans") +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          panel.spacing = grid::unit(1.2, "lines"),
          axis.text = element_text(color = "black"),
          axis.ticks.x = element_blank(),
          plot.margin = margin(8, 10, 8, 8))
  # Zoom only the display; all finite scores contribute to both density estimates.
  focused <- common +
    geom_text(data = counts, aes(x = x, y = 3.55, label = label),
              inherit.aes = FALSE, size = 3) + coord_cartesian(ylim = c(-4, 4))
  full_span <- diff(score_range)
  full <- common +
    geom_text(data = counts, aes(x = x, y = score_range[2] + .07 * full_span,
                                label = label), inherit.aes = FALSE, size = 3) +
    coord_cartesian(ylim = score_range + c(-.02, .14) * full_span)
  for (suffix in c("", "_full_range")) {
    plot <- if (suffix == "") focused else full
    ggsave(file.path(output_dir, paste0(stem, suffix, ".png")), plot,
           width = 8, height = 4.2, units = "in", dpi = 300, bg = "white")
    ggsave(file.path(output_dir, paste0(stem, suffix, ".pdf")), plot,
           width = 8, height = 4.2, units = "in", device = grDevices::cairo_pdf, bg = "white")
  }
  list(input = input_path, input_sha256 = file_sha256(input_path),
       scored_group_memberships = nrow(data), focused_view_limits = c(-4, 4),
       full_density_range = score_range, groups = summaries)
}

main <- plot_groups("proximal_eqtl_sites.tsv.gz", "main_summary.tsv", "phylop_split_density")
run <- read_json(file.path(results_dir, "selection_manifest.json"), simplifyVector = TRUE)
write_json(list(R = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")),
                colors = as.list(species_colors),
                color_source = "figures_and_tables/figures3and4.ipynb: color_key eQTL entries",
                script_sha256 = file_sha256(script_path), selection = run$selection,
                distance_bp = run$distance_bp, main = main),
           file.path(output_dir, "plot_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "R_session_info.txt"))
writeLines(c(
  "Vertical split densities share an edge at x=0: promoters extend left; enhancers extend right.",
  "Gaussian KDEs use a common bw.nrd0 bandwidth within each species, chosen from the pooled unique native sites.",
  "Each group integrates to one; widths use a common density scale across all six groups, independent of sample size.",
  "Promoter outlines are solid; enhancer outlines are dashed. Species colors are identical on both sides.",
  "The primary view displays phyloP from -4 to 4. All finite scores contribute to the KDE, with no trimming or renormalization of the view.",
  "The full_range companions include the full observed score range plus the Gaussian tails.",
  paste0("Selection: ", run$selection, "; native distance <= ", run$distance_bp, " bp."),
  "Sites qualifying for both element types contribute to both groups; distance zero means interval overlap.",
  "Counts are unique native sites per group. Livestock scores are conditional on successful hg38 mapping.",
  "Colors: human firebrick1; cattle purple; pig royalblue1, matching the project's eQTL color key."
), file.path(output_dir, "figure_legend.txt"))
cat("Saved ggplot2 split densities; six group counts/medians and KDE integrals validated in:", output_dir, "\n")
