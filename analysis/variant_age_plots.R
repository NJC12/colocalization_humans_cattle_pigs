# R implementation embedded in figures_and_tables/variant_age_plots.ipynb.
# %% Project paths and parameters
library(data.table)
library(ggplot2)
library(jsonlite)

find_project_root <- function(start = getwd()) {
  current <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(current, "analysis", "plot_albers_mcvean_variant_ages.py"))) return(current)
    parent <- dirname(current)
    if (parent == current) stop("Open this notebook from the project or its figures_and_tables directory.")
    current <- parent
  }
}

project_root <- find_project_root()
input_dir <- path.expand("~/comparative_colocalization/data/intermediate_data/snps_elements_enrichments")
age_cache <- file.path(project_root, "notebook/results/albers_mcvean_2020_variant_ages/matched_variants.tsv")
age_summary_path <- file.path(dirname(age_cache), "summary.json")
cache_dir <- file.path(project_root, "notebook/results/variant_age_plots")
output_dir <- cache_dir
phylop_cutoffs <- c(2.27)  # NULL: no stratification; e.g. c(0, 2.27): three bins.
include_unstratified <- TRUE

variant_files <- c("hgwas.tsv", "hgwas_all_fm.tsv", "heqtls.tsv", "heqtls_all_fm.tsv", "henloc.tsv")
variant_labels <- c("hgwas.tsv" = "GWAS", "hgwas_all_fm.tsv" = "Fine-mapped GWAS",
                    "heqtls.tsv" = "eQTL", "heqtls_all_fm.tsv" = "Fine-mapped eQTL",
                    "henloc.tsv" = "Colocalizing")
# Human palette from color_key in figures_and_tables/figures3and4.ipynb.
variant_colors <- c("Fine-mapped GWAS" = "lightpink1", "eQTL" = "firebrick1",
                    "Fine-mapped eQTL" = "firebrick1", "Colocalizing" = "firebrick4")
distance_labels <- c("<1k", "1k–10k", "10k–100k", "100k+")
joint_distance_cutoffs <- c(1000, 10000)
joint_distance_labels <- c("<1k", "1k–10k", "10k+")

# %% Input validation and annotation joins
file_sha256 <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  output <- system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE)
  if (!is.null(attr(output, "status"))) stop("Cannot fingerprint ", path)
  strsplit(output[1], " +")[[1]][1]
}

variant_keys <- function(x) unique(x[, .(chr, start, end, alleles)])
same_variant_set <- function(a, b) {
  a <- variant_keys(a); b <- variant_keys(b)
  nrow(a) == nrow(b) && nrow(fsetdiff(a, b)) == 0L
}

load_age_data <- function(input_dir, age_cache, age_summary_path, cache_dir) {
  manifest_path <- file.path(cache_dir, "phylop_manifest.json")
  if (!file.exists(manifest_path)) stop("Prepare the phyloP cache first; see the notebook's rebuilding instructions.")
  manifest <- fromJSON(manifest_path, simplifyVector = FALSE)
  stopifnot(manifest$input_build == "GRCh38/hg38", manifest$phyloP_build == "GRCh38/hg38",
            manifest$atlas_build == "GRCh37/hg19")
  if (file_sha256(age_cache) != manifest$age_cache_sha256) stop("Age cache changed: rebuild the phyloP input manifest.")
  score_path <- file.path(cache_dir, "phylop_hg38.tsv")
  if (file_sha256(score_path) != manifest$cache_sha256) stop("phyloP cache fingerprint mismatch.")
  age_summary <- fromJSON(age_summary_path, simplifyVector = FALSE)
  stopifnot(age_summary$input_build == "GRCh38/hg38", age_summary$atlas_build == "GRCh37/hg19",
            age_summary$age_field == "AgeMedian_Jnt", age_summary$age_unit == "generations")
  ages <- fread(age_cache, na.strings = c("", "NA"))
  setnames(ages, c("hg38_chrom", "hg38_pos"), c("chr", "end"))
  ages[, start := end - 1L]
  if (anyDuplicated(ages[, .(file, chr, start, end, alleles)])) stop("Duplicated age-cache variants.")
  if (any(ages$status == "chromosome_not_scanned")) stop("The age cache must cover all autosomes.")
  raw <- list(); filtering <- list()
  for (filename in variant_files) {
    path <- file.path(input_dir, filename)
    if (file_sha256(path) != manifest$input_sha256[[filename]]) stop("Input changed: ", filename, "; regenerate age matching and annotations.")
    columns <- names(fread(path, nrows = 0L))
    x <- fread(path, select = c("chr", "start", "end", "a1", "a2", "tss_dist", "pro_dist", "enh_dist", intersect("gene", columns)),
               na.strings = c("", "NA"))
    autosomal <- x$chr %chin% paste0("chr", 1:22)
    valid_snv <- !is.na(x$start) & !is.na(x$end) & x$end == x$start + 1 &
      x$start >= 0 & x$a1 %chin% c("A", "C", "G", "T") &
      x$a2 %chin% c("A", "C", "G", "T") & x$a1 != x$a2
    valid_snv[is.na(valid_snv)] <- FALSE
    filtering[[filename]] <- data.table(file = filename, input_rows = nrow(x),
      non_autosomal_rows = sum(!autosomal), invalid_autosomal_rows = sum(autosomal & !valid_snv))
    x <- x[autosomal & valid_snv]
    x[, alleles := fifelse(a1 < a2, paste0(a1, a2), paste0(a2, a1))]
    x[, file := filename]
    # Validate exact eligible-variant membership against the accepted allele-aware cache.
    a <- ages[file == filename]
    if (!same_variant_set(x, a)) stop("Stale/incomplete age matches for ", filename)
    raw[[filename]] <- x
  }
  dropped <- character()
  # Count equality alone is insufficient for future inputs: verify exact SNV membership too.
  if (same_variant_set(raw[["heqtls.tsv"]], raw[["heqtls_all_fm.tsv"]])) dropped <- c(dropped, "heqtls.tsv")
  excluded <- "hgwas.tsv"
  retained <- setdiff(variant_files, c(dropped, excluded))
  scores <- fread(score_path, na.strings = c("", "NA"))
  if (anyDuplicated(scores[, .(chr, start, end)])) stop("Duplicated phyloP sites.")
  if (any(scores$end != scores$start + 1L) || any(scores$start < 0) ||
      any(!scores$chr %chin% paste0("chr", 1:22))) stop("Invalid hg38 BED coordinates.")
  if (any((scores$phylop_status == "scored") != is.finite(scores$phylop))) stop("Invalid phyloP missingness status.")
  targets <- unique(ages[, .(chr, start, end)])
  if (nrow(fsetdiff(targets, scores[, .(chr, start, end)])) || nrow(scores) != nrow(targets)) stop("Incomplete phyloP target union.")
  annotated <- merge(ages, scores, by = c("chr", "start", "end"), all.x = TRUE, sort = FALSE)
  annotated[, variant_set := unname(variant_labels[file])]
  annotated[, included_set := file %chin% retained]
  annotated[, age_available := status == "matched" & is.finite(age_median_joint_generations) & age_median_joint_generations > 0]
  if (any(annotated$status == "matched" & !annotated$age_available)) stop("Nonpositive or invalid matched age.")
  matched <- annotated[included_set & age_available]
  coverage <- annotated[, .(eligible_unique_snvs = .N, age_matched = sum(age_available),
     missing_age = sum(!age_available), age_and_phylop = sum(age_available & is.finite(phylop)),
     age_without_phylop = sum(age_available & !is.finite(phylop))), by = .(file, variant_set, included_set)]
  coverage <- merge(rbindlist(filtering), coverage, by = "file", sort = FALSE)
  local <- fread(path.expand("~/comparative_colocalization/data/phylop/scores/hvars_phylop.tsv"),
                 header = FALSE, fill = TRUE, col.names = c("chr", "start", "end", "id", "local_phylop"))
  local <- unique(local[is.finite(local_phylop), .(chr, start, end, local_phylop)])
  if (anyDuplicated(local[, .(chr, start, end)])) stop("Conflicting local phyloP duplicates.")
  concordance <- merge(scores, local, by = c("chr", "start", "end"))
  disagreements <- concordance[!is.finite(phylop) | abs(phylop - local_phylop) > 1e-6]
  if (nrow(disagreements)) stop("O2/local phyloP disagreements: ", nrow(disagreements))
  list(raw = raw, annotated = annotated, matched = matched, retained = retained, dropped = dropped, excluded = excluded,
       coverage = coverage, manifest = manifest, age_summary = age_summary,
       local_concordance_sites = nrow(concordance))
}

# %% phyloP and TSS binning
validate_cutoffs <- function(cutoffs) {
  if (is.null(cutoffs)) return(invisible(NULL))
  if (!is.numeric(cutoffs) || !length(cutoffs) || any(!is.finite(cutoffs)) || any(diff(cutoffs) <= 0))
    stop("phylop_cutoffs must be NULL or strictly increasing finite numbers.")
  invisible(cutoffs)
}

cutoff_text <- function(x) format(x, scientific = FALSE, trim = TRUE, digits = 12)
phylop_labels <- function(cutoffs) {
  validate_cutoffs(cutoffs)
  if (is.null(cutoffs)) return("All variants")
  vals <- vapply(cutoffs, cutoff_text, character(1))
  # A zero boundary belongs to the nonnegative bin; all other boundaries are right-closed.
  upper <- ifelse(cutoffs == 0, " < ", " ≤ ")
  lower <- ifelse(cutoffs == 0, " ≤ phyloP", " < phyloP")
  c(paste0("phyloP", upper[1], vals[1]),
    if (length(vals) > 1) paste0(vals[-length(vals)], lower[-length(vals)], upper[-1], vals[-1]),
    if (tail(cutoffs, 1) == 0) "phyloP ≥ 0" else paste0("phyloP > ", tail(vals, 1)))
}

bin_phylop <- function(scores, cutoffs) {
  validate_cutoffs(cutoffs)
  if (is.null(cutoffs)) return(factor(rep("All variants", length(scores)), levels = "All variants"))
  scores[!is.finite(scores)] <- NA_real_
  index <- cut(scores, breaks = c(-Inf, cutoffs, Inf), labels = FALSE, right = TRUE)
  if (0 %in% cutoffs) index[which(scores == 0)] <- which(cutoffs == 0) + 1L
  factor(index, levels = seq_along(phylop_labels(cutoffs)), labels = phylop_labels(cutoffs))
}

configuration_slug <- function(cutoffs) {
  if (is.null(cutoffs)) return("unstratified")
  validate_cutoffs(cutoffs)
  paste0("phylop_", paste(gsub("-", "minus", gsub("\\.", "p", vapply(cutoffs, cutoff_text, character(1)))), collapse = "_"))
}

bin_distance <- function(distance, cutoffs = c(1000, 10000, 100000), labels = distance_labels) {
  validate_cutoffs(cutoffs)
  if (is.null(cutoffs) || any(cutoffs <= 0) || length(labels) != length(cutoffs) + 1L)
    stop("TSS cutoffs must be positive, with one label per bin.")
  absolute <- abs(suppressWarnings(as.numeric(distance)))
  absolute[!is.finite(absolute)] <- NA_real_
  cut(absolute, breaks = c(0, cutoffs, Inf), labels = labels,
      right = FALSE, include.lowest = TRUE)
}

make_tss_data <- function(data, files = intersect(data$retained, c("heqtls.tsv", "heqtls_all_fm.tsv")),
                          cutoffs = c(1000, 10000, 100000), labels = distance_labels) {
  rows <- lapply(files, function(filename) {
    x <- copy(data$raw[[filename]])
    x[, abs_tss_dist_bp := abs(as.numeric(tss_dist))]
    x[, distance_bin := bin_distance(tss_dist, cutoffs, labels)]
    x <- x[!is.na(distance_bin), .(abs_tss_dist_bp = min(abs_tss_dist_bp)),
           by = .(file, chr, start, end, alleles, distance_bin)]
    merge(x, data$matched[file == filename], by = c("file", "chr", "start", "end", "alleles"))
  })
  rbindlist(rows, use.names = TRUE)
}

distribution_summary <- function(x, groups) {
  x[, {
    age <- age_median_joint_generations
    q <- quantile(age, c(.25, .5, .75), names = FALSE)
    list(n_unique_variants = .N, q1_age_generations = q[1], median_age_generations = q[2], q3_age_generations = q[3],
         log_age_q1 = unname(quantile(log10(age), .25)),
         log_age_median = median(log10(age)), log_age_q3 = unname(quantile(log10(age), .75)))
  }, by = groups]
}

# %% Horizontal violins with common age axes
make_violin_plot <- function(x, group_column, group_levels, colors, facet_levels, age_limits,
                             age_scale = c("log10", "linear")) {
  age_scale <- match.arg(age_scale)
  x <- copy(x)
  x[, group_label := as.character(get(group_column))]
  x[, plot_age := if (age_scale == "log10") log10(age_median_joint_generations) else age_median_joint_generations]
  summary <- distribution_summary(x, c("phylop_bin", "group_label"))
  grid <- CJ(phylop_bin = facet_levels, group_label = group_levels, sorted = FALSE)
  summary[, phylop_bin := as.character(phylop_bin)]
  grid <- merge(grid, summary, by = c("phylop_bin", "group_label"), all.x = TRUE, sort = FALSE)
  grid[is.na(n_unique_variants), n_unique_variants := 0L]
  grid[, `:=`(plot_q1 = if (age_scale == "log10") log_age_q1 else q1_age_generations,
               plot_median = if (age_scale == "log10") log_age_median else median_age_generations,
               plot_q3 = if (age_scale == "log10") log_age_q3 else q3_age_generations)]
  grid[, y := match(group_label, rev(group_levels))]
  x[, y := match(group_label, rev(group_levels))]
  x[, phylop_bin := factor(phylop_bin, levels = facet_levels)]
  grid[, phylop_bin := factor(phylop_bin, levels = facet_levels)]
  density_groups <- x[, .(can_plot = .N >= 2L && uniqueN(plot_age) >= 2L), by = .(phylop_bin, group_label)]
  density_data <- merge(x, density_groups[can_plot == TRUE], by = c("phylop_bin", "group_label"))
  marks <- grid[n_unique_variants > 0L]
  p <- ggplot() +
    geom_blank(data = grid, aes(x = age_limits[1], y = y)) +
    (if (nrow(density_data)) geom_violin(data = density_data, aes(x = plot_age, y = y, fill = group_label,
      group = interaction(phylop_bin, group_label)), orientation = "y", scale = "width", trim = TRUE,
      width = .78, alpha = .85, color = "#344455", linewidth = .3) else NULL) +
    geom_segment(data = marks, aes(x = plot_q1, xend = plot_q3, y = y, yend = y),
                 color = "#172B3A", linewidth = 1.5, lineend = "round") +
    geom_point(data = marks, aes(x = plot_median, y = y), shape = 21, size = 1.9,
               fill = "white", color = "#172B3A", stroke = .35) +
    geom_text(data = grid, aes(x = age_limits[1] + if (age_scale == "log10") .025 else diff(age_limits) * .006,
      y = y + if (age_scale == "log10") .33 else .48,
      label = paste0("n=", format(n_unique_variants, big.mark = ",", trim = TRUE))),
      hjust = 0, size = 2.7, color = "#344455") +
    facet_wrap(vars(phylop_bin), ncol = min(3L, length(facet_levels)), drop = FALSE) +
    scale_fill_manual(values = colors, guide = "none") +
    scale_y_continuous(breaks = seq_along(group_levels), labels = rev(group_levels),
                       limits = c(.5, length(group_levels) + .6), expand = expansion(mult = 0)) +
    (if (age_scale == "log10")
      scale_x_continuous(limits = age_limits, breaks = seq(ceiling(age_limits[1]), floor(age_limits[2])),
        labels = function(z) parse(text = paste0("10^", z)), expand = expansion(mult = 0)) else
      scale_x_continuous(limits = age_limits, breaks = scales::breaks_pretty(n = 4),
        labels = function(z) format(z, big.mark = ",", scientific = FALSE, trim = TRUE),
        expand = expansion(mult = 0))) +
    labs(x = paste0("Estimated alternate allele age (generations; ",
                   if (age_scale == "log10") "log" else "linear", " scale)"), y = NULL) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(panel.grid.major.x = element_line(color = "#DCE2E6", linewidth = .3),
      axis.line.y = element_blank(), axis.ticks.y = element_blank(),
      strip.background = element_blank(), strip.text = element_text(size = 10, face = "plain"),
      panel.spacing = grid::unit(1.1, "lines"), plot.margin = margin(8, 10, 8, 8))
  list(plot = p, summary = copy(grid)[, c("y", "plot_q1", "plot_median", "plot_q3") := NULL],
       age_scale = age_scale,
       height = 4.4 * ceiling(length(facet_levels) / 3L),
       width = 3.8 + 3.9 * min(3L, length(facet_levels)))
}

make_violin_pair <- function(x, group_column, group_levels, colors, facet_levels, age_limits, linear_age_limits) {
  list(log10 = make_violin_plot(x, group_column, group_levels, colors, facet_levels, age_limits),
       linear = make_violin_plot(x, group_column, group_levels, colors, facet_levels, linear_age_limits,
                                age_scale = "linear"))
}

append_violin_pair <- function(figures, pair, stem, output_dir, export) {
  for (scale in names(pair)) {
    name <- if (scale == "log10") stem else paste0(stem, "_linear")
    figures[[name]] <- pair[[scale]]
    if (export) save_violin(pair[[scale]], name, output_dir)
  }
  figures
}

save_violin <- function(result, stem, output_dir) {
  png <- file.path(output_dir, paste0(stem, ".png"))
  pdf <- file.path(output_dir, paste0(stem, ".pdf"))
  ggsave(png, result$plot, width = result$width, height = result$height, dpi = 300, bg = "white")
  ggsave(pdf, result$plot, width = result$width, height = result$height, device = grDevices::cairo_pdf, bg = "white")
  invisible(c(png, pdf))
}

# %% Summaries, exports, and reproducibility
run_variant_age_plots <- function(data, cutoffs = phylop_cutoffs, include_unstratified = TRUE,
                                  output_dir = file.path(project_root, "notebook/results/variant_age_plots"), export = TRUE) {
  validate_cutoffs(cutoffs)
  if (!is.logical(include_unstratified) || length(include_unstratified) != 1L || is.na(include_unstratified))
    stop("include_unstratified must be TRUE or FALSE.")
  if (export) dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  matched <- copy(data$matched)
  tss <- make_tss_data(data)
  levels <- unname(variant_labels[data$retained])
  age_limits <- range(log10(matched$age_median_joint_generations)) + c(-.15, .15)
  linear_age_limits <- c(0, max(matched$age_median_joint_generations) * 1.04)
  configurations <- if (is.null(cutoffs)) list(NULL) else if (include_unstratified) list(NULL, cutoffs) else list(cutoffs)
  figures <- list(); summaries <- list(); tss_summaries <- list()
  for (breaks in configurations) {
    slug <- configuration_slug(breaks)
    x <- copy(matched)
    x[, phylop_bin := bin_phylop(phylop, breaks)]
    x <- x[!is.na(phylop_bin)]
    pair <- make_violin_pair(x, "variant_set", levels, variant_colors, phylop_labels(breaks), age_limits, linear_age_limits)
    figures <- append_violin_pair(figures, pair, paste0("variant_age_", slug), output_dir, export)
    summaries[[slug]] <- copy(pair$log10$summary)[, configuration := slug]
    if (export) {
      fwrite(x, file.path(output_dir, paste0("variants_", slug, ".tsv")), sep = "\t", na = "NA")
    }
    for (eqtl_file in intersect(data$retained, c("heqtls.tsv", "heqtls_all_fm.tsv"))) {
      xt <- copy(tss[file == eqtl_file])
      xt[, phylop_bin := bin_phylop(phylop, breaks)]
      xt <- xt[!is.na(phylop_bin)]
      color <- unname(variant_colors[variant_labels[eqtl_file]])
      pair <- make_violin_pair(xt, "distance_bin", distance_labels,
        setNames(rep(color, length(distance_labels)), distance_labels), phylop_labels(breaks), age_limits, linear_age_limits)
      for (scale in names(pair)) pair[[scale]]$plot <- pair[[scale]]$plot + labs(y = "Absolute TSS distance (bp)")
      stem <- paste0("tss_distance_", sub(".tsv$", "", eqtl_file), "_", slug)
      figures <- append_violin_pair(figures, pair, stem, output_dir, export)
      tss_summaries[[stem]] <- copy(pair$log10$summary)[, `:=`(file = eqtl_file, configuration = slug)]
      if (export) {
        fwrite(xt, file.path(output_dir, paste0(stem, "_variants.tsv")), sep = "\t", na = "NA")
      }
    }
  }
  tss_coverage <- rbindlist(lapply(intersect(data$retained, c("heqtls.tsv", "heqtls_all_fm.tsv")), function(filename) {
    total <- matched[file == filename, .N]
    x <- tss[file == filename]
    with_tss <- uniqueN(x[, .(chr, start, end, alleles)])
    data.table(file = filename, age_matched = total, with_tss = with_tss, without_tss = total - with_tss,
       in_multiple_tss_bins = x[, .N, by = .(chr, start, end, alleles)][N > 1, .N],
       tss_memberships_without_phylop = sum(!is.finite(x$phylop)))
  }))
  summary <- list(configuration = list(phylop_cutoffs = cutoffs, include_unstratified = include_unstratified,
      interval_rule = "Right-closed boundaries except zero, which belongs to the nonnegative bin", missing_phyloP = "Omit from stratified plots; retain in unstratified plots"),
    retained_files = data$retained, excluded_files = data$excluded, omitted_identical_sets = data$dropped,
    coverage = data$coverage, tss_coverage = tss_coverage,
    age_distributions = rbindlist(summaries), tss_distributions = rbindlist(tss_summaries),
    local_concordance_sites = data$local_concordance_sites,
    methods = list(age_field = "AgeMedian_Jnt", unit = "generations", atlas_build = "GRCh37/hg19",
      input_and_phyloP_build = "GRCh38/hg38", age_matching = "Unique hg38-to-hg19 liftover, strand-adjusted unordered alleles; Combined > TGP > SGDP",
      deduplication = "One SNV per set; one SNV per TSS bin; sets and TSS bins can overlap",
      density = "Gaussian KDE of log10 age (log plots) or age in generations (linear plots); equal maximum violin width per group; median/IQR on the corresponding scale",
      age_scales = c("log10", "linear"), linear_age_limits = linear_age_limits,
      source = data$manifest$source_directory, target_sites = data$manifest$target_sites,
      cache_sha256 = data$manifest$cache_sha256))
  if (export) {
    slug <- configuration_slug(cutoffs)
    fwrite(data$annotated, file.path(output_dir, "annotated_variants.tsv"), sep = "\t", na = "NA")
    fwrite(data$coverage, file.path(output_dir, "coverage.tsv"), sep = "\t")
    fwrite(tss_coverage, file.path(output_dir, "tss_coverage.tsv"), sep = "\t")
    write_json(summary, file.path(output_dir, paste0("summary_", slug, ".json")), pretty = TRUE, auto_unbox = TRUE, na = "null")
    writeLines(capture.output(sessionInfo()), file.path(output_dir, "R_session_info.txt"))
  }
  list(figures = figures, summary = summary, tss_data = tss)
}

# %% TSS-distance comparison across variant sets
run_tss_variant_age_plots <- function(data, output_dir = cache_dir, export = TRUE) {
  tss <- make_tss_data(data, files = data$retained, cutoffs = joint_distance_cutoffs,
                       labels = joint_distance_labels)
  coverage <- rbindlist(lapply(data$retained, function(filename) {
    x <- tss[file == filename]
    with_tss <- uniqueN(x[, .(chr, start, end, alleles)])
    data.table(file = filename, age_matched = data$matched[file == filename, .N],
      with_tss = with_tss, without_tss = data$matched[file == filename, .N] - with_tss,
      in_multiple_tss_bins = x[, .N, by = .(chr, start, end, alleles)][N > 1, .N])
  }))
  plotting <- copy(tss)
  panels <- paste0("TSS distance: ", joint_distance_labels, " bp")
  plotting[, phylop_bin := factor(distance_bin, levels = joint_distance_labels, labels = panels)]
  linear_age_limits <- c(0, max(data$matched$age_median_joint_generations) * 1.04)
  pair <- make_violin_pair(plotting, "variant_set", unname(variant_labels[data$retained]),
    variant_colors, panels, range(log10(data$matched$age_median_joint_generations)) + c(-.15, .15),
    linear_age_limits)
  for (scale in names(pair)) {
    pair[[scale]]$summary[, distance_bin := factor(match(as.character(phylop_bin), panels),
      levels = seq_along(joint_distance_labels), labels = joint_distance_labels)]
    pair[[scale]]$summary[, phylop_bin := NULL]
  }
  stem <- "variant_age_tss_1k_10k"
  summary <- list(configuration = list(tss_cutoffs_bp = joint_distance_cutoffs,
      tss_interval_rule = "[0,1000), [1000,10000), [10000,Inf)",
      tss_definition = "Input tss_dist: nearest TSS for GWAS; associated-gene TSS for eQTL and coloc",
      deduplication = "One SNV per set per TSS bin; variants can occur in multiple bins",
      missing = "Omit missing TSS; retain variants regardless of phyloP availability",
      age_scales = c("log10", "linear"), linear_age_limits = linear_age_limits,
      density = "Gaussian KDE of log10 age or raw age, according to axis scale; median/IQR on that scale"),
    retained_files = data$retained, coverage = coverage, age_distributions = pair$log10$summary)
  if (export) dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  figures <- append_violin_pair(list(), pair, stem, output_dir, export)
  if (export) {
    fwrite(tss, file.path(output_dir, paste0(stem, "_variants.tsv")), sep = "\t", na = "NA")
    fwrite(coverage, file.path(output_dir, paste0(stem, "_coverage.tsv")), sep = "\t")
    write_json(summary, file.path(output_dir, paste0("summary_", stem, ".json")),
               pretty = TRUE, auto_unbox = TRUE, na = "null")
  }
  list(figures = figures, summary = summary, tss_data = tss)
}

# %% Mean absolute TSS distance stratified by variant age
make_mean_tss_data <- function(data) {
  rbindlist(lapply(data$retained, function(filename) {
    raw <- copy(data$raw[[filename]])
    raw <- raw[is.finite(tss_dist)]
    raw[, abs_tss_dist_bp := abs(tss_dist)]
    keys <- c("file", "chr", "start", "end", "alleles")
    # A gene repeated across tissues/traits receives one weight per variant.
    associations <- unique(raw[, c(keys, intersect("gene", names(raw)), "abs_tss_dist_bp"), with = FALSE])
    averaged <- associations[, .(mean_abs_tss_dist_bp = mean(abs_tss_dist_bp),
                                  n_tss_associations = .N), by = keys]
    merge(averaged, data$matched[file == filename], by = keys)
  }), use.names = TRUE)
}

run_age_stratified_tss_plots <- function(data, age_cutoffs = c(1000, 10000),
                                        output_dir = cache_dir, export = TRUE) {
  validate_cutoffs(age_cutoffs)
  if (is.null(age_cutoffs) || any(age_cutoffs <= 0)) stop("Age cutoffs must be positive.")
  boundaries <- c(0, age_cutoffs, Inf)
  labels <- vapply(seq_len(length(boundaries) - 1L), function(i) {
    if (i == 1L) paste0("<", format(age_cutoffs[1], big.mark = ",", trim = TRUE)) else
      if (i == length(boundaries) - 1L) paste0("≥", format(boundaries[i], big.mark = ",", trim = TRUE)) else
        paste0(format(boundaries[i], big.mark = ",", trim = TRUE), "–<",
               format(boundaries[i + 1L], big.mark = ",", trim = TRUE))
  }, character(1))
  x <- make_mean_tss_data(data)
  x[, age_bin := cut(age_median_joint_generations, boundaries, labels = labels, right = FALSE)]
  groups <- unname(variant_labels[data$retained])
  summary <- x[, .(n_unique_variants = .N, mean_distance_bp = mean(mean_abs_tss_dist_bp),
    q1_distance_bp = unname(quantile(mean_abs_tss_dist_bp, .25)),
    median_distance_bp = median(mean_abs_tss_dist_bp),
    q3_distance_bp = unname(quantile(mean_abs_tss_dist_bp, .75))), by = .(age_bin, variant_set)]
  summary <- merge(CJ(age_bin = labels, variant_set = groups, sorted = FALSE), summary,
                   by = c("age_bin", "variant_set"), all.x = TRUE, sort = FALSE)
  summary[is.na(n_unique_variants), n_unique_variants := 0L]
  coverage <- rbindlist(lapply(data$retained, function(filename) {
    n <- x[file == filename, .N]
    data.table(file = filename, age_matched = data$matched[file == filename, .N],
               with_tss = n, without_tss = data$matched[file == filename, .N] - n)
  }))
  figures <- list()
  stem <- paste0("mean_tss_distance_age_", paste(age_cutoffs, collapse = "_"))
  if (export) dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  for (scale in c("log10", "linear")) {
    transform <- if (scale == "log10") function(z) log10(1 + z) else identity
    plotting <- copy(x); marks <- copy(summary)
    plotting[, `:=`(value = transform(mean_abs_tss_dist_bp), y = match(variant_set, rev(groups)),
                     age_bin = factor(age_bin, levels = labels))]
    marks[, `:=`(y = match(variant_set, rev(groups)), age_bin = factor(age_bin, levels = labels))]
    density_groups <- plotting[, .(can_plot = .N >= 2L && uniqueN(value) >= 2L), by = .(age_bin, variant_set)]
    density_data <- merge(plotting, density_groups[can_plot == TRUE], by = c("age_bin", "variant_set"))
    limits <- c(0, max(transform(x$mean_abs_tss_dist_bp)) * 1.04)
    p <- ggplot() + geom_blank(data = marks, aes(x = 0, y = y)) +
      (if (nrow(density_data)) geom_violin(data = density_data,
        aes(x = value, y = y, fill = variant_set, group = interaction(age_bin, variant_set)),
        orientation = "y", scale = "width", trim = TRUE, width = .78, alpha = .85,
        color = "#344455", linewidth = .3) else NULL) +
      geom_segment(data = marks[n_unique_variants > 0L],
        aes(x = transform(q1_distance_bp), xend = transform(q3_distance_bp), y = y, yend = y),
        color = "#172B3A", linewidth = 1.5, lineend = "round") +
      geom_point(data = marks[n_unique_variants > 0L], aes(x = transform(median_distance_bp), y = y),
        shape = 21, size = 1.9, fill = "white", color = "#172B3A", stroke = .35) +
      geom_point(data = marks[n_unique_variants > 0L], aes(x = transform(mean_distance_bp), y = y),
        shape = 23, size = 2.3, fill = "#FFD166", color = "#172B3A", stroke = .4) +
      geom_text(data = marks, aes(x = limits[2] * .006, y = y + .48,
        label = paste0("n=", format(n_unique_variants, big.mark = ",", trim = TRUE))),
        hjust = 0, size = 2.7, color = "#344455") +
      facet_wrap(vars(age_bin), ncol = min(3L, length(labels)), drop = FALSE,
        labeller = labeller(age_bin = function(z) paste0("Age: ", z, " generations"))) +
      scale_fill_manual(values = variant_colors, guide = "none") +
      scale_y_continuous(breaks = seq_along(groups), labels = rev(groups),
        limits = c(.5, length(groups) + .6), expand = expansion(mult = 0)) +
      (if (scale == "log10") scale_x_continuous(limits = limits,
        breaks = log10(1 + c(0, 100, 1000, 10000, 100000, 1000000)),
        labels = c("0", "100", "1,000", "10,000", "100,000", "1,000,000"), expand = expansion(mult = 0)) else
        scale_x_continuous(limits = limits, labels = scales::label_comma(), expand = expansion(mult = 0))) +
      labs(x = paste0("Mean absolute TSS distance per variant (bp; ",
        if (scale == "log10") "log10(1 + distance)" else "linear", " scale)"), y = NULL) +
      theme_classic(base_size = 10, base_family = "sans") +
      theme(panel.grid.major.x = element_line(color = "#DCE2E6", linewidth = .3),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 10), panel.spacing = grid::unit(1.1, "lines"),
        plot.margin = margin(8, 10, 8, 8))
    result <- list(plot = p, width = 3.8 + 3.9 * min(3L, length(labels)),
      height = 4.4 * ceiling(length(labels) / 3L), summary = summary, age_scale = scale)
    name <- if (scale == "log10") stem else paste0(stem, "_linear")
    figures[[name]] <- result
    if (export) save_violin(result, name, output_dir)
  }
  metadata <- list(configuration = list(age_cutoffs_generations = age_cutoffs,
    age_interval_rule = "Left-closed, right-open", averaging = "Arithmetic mean absolute distance across unique variant/gene/TSS associations, without repeated tissue/trait weights",
    marks = "White circle: median; dark bar: IQR; gold diamond: arithmetic mean of per-variant mean distances",
    log_transform = "log10(1 + distance_bp), retaining zero distances"),
    coverage = coverage, distance_distributions = summary)
  if (export) {
    fwrite(x, file.path(output_dir, paste0(stem, "_variants.tsv")), sep = "\t", na = "NA")
    write_json(metadata, file.path(output_dir, paste0("summary_", stem, ".json")),
      pretty = TRUE, auto_unbox = TRUE, na = "null")
  }
  list(figures = figures, summary = metadata, tss_data = x)
}

# %% Variant ages by promoter and enhancer proximity
make_regulatory_age_data <- function(data, proximity_bp = 500) {
  if (!is.numeric(proximity_bp) || length(proximity_bp) != 1L ||
      !is.finite(proximity_bp) || proximity_bp < 0) stop("Proximity must be a finite nonnegative distance.")
  minimum_distance <- function(z) {
    usable <- abs(z[is.finite(z)])
    if (length(usable)) min(usable) else NA_real_
  }
  sites <- rbindlist(lapply(data$retained, function(filename) {
    annotations <- data$raw[[filename]][, .(
      promoter_distance_bp = minimum_distance(pro_dist),
      enhancer_distance_bp = minimum_distance(enh_dist)), by = .(file, chr, start, end, alleles)]
    merge(annotations, data$matched[file == filename], by = c("file", "chr", "start", "end", "alleles"))
  }))
  sites[, `:=`(promoter_proximal = is.finite(promoter_distance_bp) & promoter_distance_bp <= proximity_bp,
    enhancer_proximal = is.finite(enhancer_distance_bp) & enhancer_distance_bp <= proximity_bp)]
  sites[, neither := is.finite(promoter_distance_bp) & is.finite(enhancer_distance_bp) &
    !promoter_proximal & !enhancer_proximal]
  groups <- c("Promoter proximal", "Enhancer proximal", "Neither")
  memberships <- rbindlist(list(sites[promoter_proximal == TRUE][, regulatory_group := groups[1]],
    sites[enhancer_proximal == TRUE][, regulatory_group := groups[2]],
    sites[neither == TRUE][, regulatory_group := groups[3]]))
  coverage <- sites[, .(age_matched = .N, promoter_proximal = sum(promoter_proximal),
    enhancer_proximal = sum(enhancer_proximal), both_proximal = sum(promoter_proximal & enhancer_proximal),
    neither = sum(neither), missing_promoter_distance = sum(!is.finite(promoter_distance_bp)),
    missing_enhancer_distance = sum(!is.finite(enhancer_distance_bp)),
    unclassified = sum(!promoter_proximal & !enhancer_proximal & !neither)), by = .(file, variant_set)]
  list(sites = sites, memberships = memberships, coverage = coverage, groups = groups)
}

run_regulatory_variant_age_plots <- function(data, proximity_bp = 500, output_dir = cache_dir, export = TRUE) {
  regulatory <- make_regulatory_age_data(data, proximity_bp)
  plotting <- copy(regulatory$memberships)
  plotting[, phylop_bin := regulatory_group]
  linear_age_limits <- c(0, max(data$matched$age_median_joint_generations) * 1.04)
  pair <- make_violin_pair(plotting, "variant_set", unname(variant_labels[data$retained]),
    variant_colors, regulatory$groups,
    range(log10(data$matched$age_median_joint_generations)) + c(-.15, .15), linear_age_limits)
  for (scale in names(pair)) setnames(pair[[scale]]$summary, "phylop_bin", "regulatory_group")
  stem <- paste0("variant_age_regulatory_proximity_", proximity_bp, "bp")
  summary <- list(configuration = list(proximity_bp = proximity_bp,
    definition = "Minimum finite absolute input pro_dist/enh_dist per variant; distance <= cutoff includes overlap and boundary",
    membership = "Promoter and enhancer groups overlap; neither requires both distances known and above cutoff",
    deduplication = "One SNV per variant set per regulatory group",
    missing = "Known proximal membership retained; otherwise incomplete distances are unclassified; no phyloP filter",
    age_scales = c("log10", "linear"), linear_age_limits = linear_age_limits),
    coverage = regulatory$coverage, age_distributions = pair$log10$summary)
  if (export) dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  figures <- append_violin_pair(list(), pair, stem, output_dir, export)
  if (export) {
    fwrite(regulatory$sites, file.path(output_dir, paste0(stem, "_sites.tsv")), sep = "\t", na = "NA")
    fwrite(regulatory$memberships, file.path(output_dir, paste0(stem, "_variants.tsv")), sep = "\t", na = "NA")
    fwrite(regulatory$coverage, file.path(output_dir, paste0(stem, "_coverage.tsv")), sep = "\t")
    write_json(summary, file.path(output_dir, paste0("summary_", stem, ".json")),
      pretty = TRUE, auto_unbox = TRUE, na = "null")
  }
  list(figures = figures, summary = summary, regulatory_data = regulatory)
}

# %% Joint phyloP and TSS-distance comparison
run_joint_variant_age_plots <- function(data, output_dir = cache_dir, export = TRUE) {
  tss <- make_tss_data(data, files = data$retained, cutoffs = joint_distance_cutoffs,
                       labels = joint_distance_labels)
  tss[, phylop_bin := bin_phylop(phylop, 2.27)]
  coverage <- rbindlist(lapply(data$retained, function(filename) {
    x <- tss[file == filename]
    with_tss <- uniqueN(x[, .(chr, start, end, alleles)])
    data.table(file = filename, age_matched = data$matched[file == filename, .N],
      with_tss = with_tss, without_tss = data$matched[file == filename, .N] - with_tss,
      in_multiple_tss_bins = x[, .N, by = .(chr, start, end, alleles)][N > 1, .N],
      tss_memberships_without_phylop = sum(!is.finite(x$phylop)))
  }))
  x <- tss[!is.na(phylop_bin)]
  panels <- CJ(phylop_bin = phylop_labels(2.27), distance_bin = joint_distance_labels, sorted = FALSE)
  panels[, joint_bin := paste0(phylop_bin, "\nTSS distance: ", distance_bin, " bp")]
  x <- merge(x, panels, by = c("phylop_bin", "distance_bin"), sort = FALSE)
  plotting <- copy(x)
  plotting[, phylop_bin := joint_bin]
  linear_age_limits <- c(0, max(data$matched$age_median_joint_generations) * 1.04)
  pair <- make_violin_pair(plotting, "variant_set", unname(variant_labels[data$retained]),
     variant_colors, panels$joint_bin, range(log10(data$matched$age_median_joint_generations)) + c(-.15, .15),
     linear_age_limits)
  for (scale in names(pair)) {
    setnames(pair[[scale]]$summary, "phylop_bin", "joint_bin")
    pair[[scale]]$summary <- merge(pair[[scale]]$summary, panels, by = "joint_bin", sort = FALSE)
  }
  stem <- "variant_age_phylop_2p27_tss_1k_10k"
  summary <- list(configuration = list(phylop_cutoffs = 2.27, tss_cutoffs_bp = joint_distance_cutoffs,
      tss_interval_rule = "[0,1000), [1000,10000), [10000,Inf)",
      tss_definition = "Input tss_dist: nearest TSS for GWAS; associated-gene TSS for eQTL and coloc",
      deduplication = "One SNV per set per TSS bin; variants can occur in multiple bins",
      missing = "Omit missing TSS or phyloP; report coverage separately",
      age_scales = c("log10", "linear"), linear_age_limits = linear_age_limits,
      density = "Gaussian KDE of log10 age or raw age, according to axis scale; median/IQR on that scale"),
    retained_files = data$retained, coverage = coverage, age_distributions = pair$log10$summary)
  if (export) dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  figures <- append_violin_pair(list(), pair, stem, output_dir, export)
  if (export) {
    fwrite(x, file.path(output_dir, paste0(stem, "_variants.tsv")), sep = "\t", na = "NA")
    fwrite(coverage, file.path(output_dir, paste0(stem, "_coverage.tsv")), sep = "\t")
    write_json(summary, file.path(output_dir, paste0("summary_", stem, ".json")),
               pretty = TRUE, auto_unbox = TRUE, na = "null")
  }
  list(figures = figures, summary = summary, tss_data = tss)
}
