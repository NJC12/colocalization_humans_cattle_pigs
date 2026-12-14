# Boundary, sparse-group, and independent reference checks for the analysis.
source("analysis/variant_age_plots.R")
options(warn = 2)
pdf(NULL)
stopifnot(identical(as.character(bin_phylop(c(-1, 0, 2.27, 3, NA, Inf), c(2.27))),
                    c("phyloP ≤ 2.27", "phyloP ≤ 2.27", "phyloP ≤ 2.27", "phyloP > 2.27", NA, NA)))
stopifnot(identical(as.character(bin_phylop(c(-1, 0, 1, 2.27, 3), c(0, 2.27))),
                    c("phyloP < 0", "0 ≤ phyloP ≤ 2.27", "0 ≤ phyloP ≤ 2.27", "0 ≤ phyloP ≤ 2.27", "phyloP > 2.27")))
stopifnot(all(as.character(bin_phylop(c(NA, Inf, -1), NULL)) == "All variants"))
stopifnot(identical(as.character(bin_distance(c(0, -999, 1000, 10000, 100000, NA, Inf))),
                    c("<1k", "<1k", "1k–10k", "10k–100k", "100k+", NA, NA)))
stopifnot(identical(as.character(bin_distance(c(0, -999, 1000, -10000, 100000, NA, Inf),
                    joint_distance_cutoffs, joint_distance_labels)),
                    c("<1k", "<1k", "1k–10k", "10k+", "10k+", NA, NA)))
for (bad in list(numeric(), c(2, 1), c(1, 1), c(NA_real_), c(Inf), "2.27")) {
  stopifnot(inherits(try(validate_cutoffs(bad), silent = TRUE), "try-error"))
}
sparse <- data.table(age_median_joint_generations = c(10, 100, 100),
                     variant_set = c("singleton", "constant", "constant"), phylop_bin = "phyloP ≤ 2.27")
p <- make_violin_plot(sparse, "variant_set", c("singleton", "constant", "empty"),
     c(singleton = "#577AA6", constant = "#82C4AF", empty = "#AB799D"),
     phylop_labels(2.27), c(0, 3))
stopifnot(nrow(p$summary) == 6L, sum(p$summary$n_unique_variants) == 3L)
invisible(ggplot_build(p$plot))
empty <- sparse[0]
invisible(ggplot_build(make_violin_plot(empty, "variant_set", c("singleton", "constant", "empty"),
     c(singleton = "#577AA6", constant = "#82C4AF", empty = "#AB799D"), phylop_labels(2.27), c(0, 3))$plot))
cat("Boundary and sparse-group checks passed.\n")

# Linear plots must estimate density and quantiles in raw generations, including interpolation.
toy <- data.table(age_median_joint_generations = c(1, 10, 100, 1000),
                  variant_set = "toy", phylop_bin = "All variants")
linear <- make_violin_plot(toy, "variant_set", "toy", c(toy = "lightpink1"),
                           "All variants", c(0, 1040), age_scale = "linear")
built <- ggplot_build(linear$plot)
stopifnot(identical(linear$plot$layers[[2]]$data$plot_age, toy$age_median_joint_generations),
          built$data[[3]]$x == 7.75, built$data[[3]]$xend == 325,
          built$data[[4]]$x == 55, identical(built$layout$panel_params[[1]]$x.range, c(0, 1040)))
for (x in list(sparse, empty)) invisible(ggplot_build(make_violin_plot(x, "variant_set",
  c("singleton", "constant", "empty"), c(singleton = "lightpink1", constant = "firebrick1", empty = "firebrick4"),
  phylop_labels(2.27), c(0, 104), age_scale = "linear")$plot))

check_pairs <- function(figures) {
  stopifnot(length(figures) %% 2L == 0L)
  for (i in seq.int(1L, length(figures), by = 2L)) {
    stopifnot(names(figures)[i + 1L] == paste0(names(figures)[i], "_linear"),
      figures[[i]]$age_scale == "log10", figures[[i + 1L]]$age_scale == "linear",
      identical(figures[[i]]$summary, figures[[i + 1L]]$summary))
  }
}

# Inclusive boundaries, signed distances, overlap, repeated records, and unknown membership.
regulatory_toy <- list(retained = "toy",
  raw = list(toy = data.table(file = "toy", chr = "chr1", start = c(0:6, 0L),
    end = c(1:7, 1L), alleles = "AC", pro_dist = c(-500, 501, 0, NA, NA, 501, 900, 900),
    enh_dist = c(501, -500, 500, 0, 501, NA, 900, 900))),
  matched = data.table(file = "toy", chr = "chr1", start = 0:6, end = 1:7,
    alleles = "AC", variant_set = "Toy", age_median_joint_generations = 10^(0:6)))
regulatory_toy_results <- make_regulatory_age_data(regulatory_toy)
stopifnot(identical(sort(regulatory_toy_results$memberships[regulatory_group == "Promoter proximal", start]), c(0L, 2L)),
  identical(sort(regulatory_toy_results$memberships[regulatory_group == "Enhancer proximal", start]), c(1L, 2L, 3L)),
  identical(regulatory_toy_results$memberships[regulatory_group == "Neither", start], 6L),
  regulatory_toy_results$coverage$both_proximal == 1L,
  regulatory_toy_results$coverage$unclassified == 2L)

if (!"--unit" %in% commandArgs(trailingOnly = TRUE)) {
  data <- load_age_data(input_dir, age_cache, age_summary_path, cache_dir)
  regulatory <- run_regulatory_variant_age_plots(data, export = FALSE)
  check_pairs(regulatory$figures)
  for (figure in regulatory$figures) invisible(ggplot_build(figure$plot))
  membership <- regulatory$regulatory_data$memberships
  stopifnot(!anyDuplicated(membership[, .(file, chr, start, end, alleles, regulatory_group)]),
    nrow(regulatory$summary$age_distributions) == 9L)
  rc <- regulatory$summary$coverage
  stopifnot(all(rc$age_matched == rc$promoter_proximal + rc$enhancer_proximal - rc$both_proximal + rc$neither + rc$unclassified),
    sum(regulatory$summary$age_distributions$n_unique_variants) == nrow(membership))
  # Independently reconcile proximal variants directly from raw records and the age-matched union.
  for (filename in data$retained) for (element in c("pro_dist", "enh_dist")) {
    label <- if (element == "pro_dist") "Promoter proximal" else "Enhancer proximal"
    raw <- data$raw[[filename]]
    keys <- c("file", "chr", "start", "end", "alleles")
    expected <- unique(raw[is.finite(get(element)) & abs(get(element)) <= 500, ..keys])
    expected <- merge(expected, data$matched[file == filename, ..keys], by = keys)
    actual <- membership[file == filename & regulatory_group == label, ..keys]
    stopifnot(nrow(fsetdiff(expected, actual)) == 0L, nrow(fsetdiff(actual, expected)) == 0L)
  }
  distances <- run_age_stratified_tss_plots(data, export = FALSE)
  for (figure in distances$figures) invisible(ggplot_build(figure$plot))
  stopifnot(!anyDuplicated(distances$tss_data[, .(file, chr, start, end, alleles)]),
    nrow(distances$tss_data) == 38124L + 25837L + 5428L,
    sum(distances$summary$distance_distributions$n_unique_variants) == nrow(distances$tss_data))
  # Tissue duplication must not weight a gene twice; absolute distance is averaged before plotting.
  toy_data <- list(retained = "toy", raw = list(toy = data.table(file = "toy", chr = "chr1",
    start = 0L, end = 1L, alleles = "AC", gene = c("a", "a", "b"), tss_dist = c(-100, -100, 900))),
    matched = data.table(file = "toy", chr = "chr1", start = 0L, end = 1L, alleles = "AC",
      age_median_joint_generations = 1000))
  stopifnot(make_mean_tss_data(toy_data)$mean_abs_tss_dist_bp == 500,
    make_mean_tss_data(toy_data)$n_tss_associations == 2L)
  reference_distances <- data$raw[["heqtls_all_fm.tsv"]][is.finite(tss_dist),
    .(abs_distance = abs(tss_dist)), by = .(file, chr, start, end, alleles, gene)]
  reference_distances <- unique(reference_distances)[, .(expected_mean = mean(abs_distance)),
    by = .(file, chr, start, end, alleles)]
  reconciled_distances <- merge(reference_distances, distances$tss_data,
    by = c("file", "chr", "start", "end", "alleles"))
  stopifnot(nrow(reconciled_distances) == 25837L,
    all(reconciled_distances$expected_mean == reconciled_distances$mean_abs_tss_dist_bp))
  stopifnot(identical(as.character(cut(c(999, 1000, 9999, 10000), c(0, 1000, 10000, Inf),
    labels = c("young", "middle", "old"), right = FALSE)), c("young", "middle", "middle", "old")))
  ref <- data.table(file = c("hgwas_all_fm.tsv", "heqtls_all_fm.tsv", "henloc.tsv"),
      expected_n = c(38124L, 29342L, 6397L),
      expected_median = c(2806.3, 33133.35, 34269.5))
  got <- data$matched[, .(n = .N, med = median(age_median_joint_generations)), by = file]
  checked <- merge(ref, got, by = "file")
  stopifnot(nrow(checked) == 3L, all(checked$n == checked$expected_n), all(abs(checked$med - checked$expected_median) < 1e-8),
            identical(data$excluded, "hgwas.tsv"), !"hgwas.tsv" %in% data$matched$file,
            identical(unname(variant_colors[c("Fine-mapped GWAS", "Fine-mapped eQTL", "Colocalizing")]),
                      c("lightpink1", "firebrick1", "firebrick4")))
  for (filename in data$retained) {
    actual <- data$matched[file == filename, quantile(age_median_joint_generations, c(.25, .5, .75), names = FALSE)]
    original <- unlist(data$age_summary$input[[filename]][c("age_q1_generations", "age_median_generations", "age_q3_generations")])
    stopifnot(all(abs(actual - original) < 1e-7))
  }
  stopifnot(identical(data$dropped, "heqtls.tsv"))
  tss <- make_tss_data(data)
  counts <- tss[, .N, by = distance_bin][order(distance_bin)]$N
  stopifnot(identical(counts, c(6622L, 7833L, 10623L, 2175L)))
  previous <- fread(file.path(dirname(age_cache), "tss_distance_binned_variants.tsv"))
  current <- tss[, .(file, chr, end, alleles, distance_bin = as.character(distance_bin), age_median_joint_generations)]
  previous <- previous[file == "heqtls_all_fm.tsv", names(current), with = FALSE]
  stopifnot(nrow(fsetdiff(current, previous)) == 0L, nrow(fsetdiff(previous, current)) == 0L)
  for (cutoffs in list(NULL, 2.27, c(0, 2.27), c(-100, 100))) {
    r <- run_variant_age_plots(data, cutoffs, include_unstratified = TRUE, export = FALSE)
    check_pairs(r$figures)
    for (name in names(r$figures)) invisible(ggplot_build(r$figures[[name]]$plot))
    table <- r$summary$age_distributions[configuration == configuration_slug(cutoffs),
              .(plotted_n = sum(n_unique_variants)), by = .(variant_set = group_label)]
    expected <- data$coverage[included_set == TRUE,
              .(variant_set, expected_n = if (is.null(cutoffs)) age_matched else age_and_phylop)]
    reconciled <- merge(table, expected, by = "variant_set")
    stopifnot(nrow(reconciled) == length(data$retained), all(reconciled$plotted_n == reconciled$expected_n))
    scored <- copy(data$matched)
    scored[, bin := bin_phylop(phylop, cutoffs)]
    stopifnot(sum(!is.na(scored$bin)) == if (is.null(cutoffs)) nrow(scored) else sum(is.finite(scored$phylop)))
  }
  no_baseline <- run_variant_age_plots(data, c(0, 2.27), include_unstratified = FALSE, export = FALSE)
  stopifnot(length(no_baseline$figures) == 4L)
  joint <- run_joint_variant_age_plots(data, export = FALSE)
  tss_only <- run_tss_variant_age_plots(data, export = FALSE)
  check_pairs(tss_only$figures)
  for (figure in tss_only$figures) invisible(ggplot_build(figure$plot))
  stopifnot(nrow(fsetdiff(tss_only$tss_data, joint$tss_data[, !"phylop_bin"])) == 0L,
    nrow(fsetdiff(joint$tss_data[, !"phylop_bin"], tss_only$tss_data)) == 0L,
    nrow(tss_only$summary$age_distributions) == 9L)
  # Pooling phyloP must include scoreless variants and agree with direct age summaries.
  reference <- tss_only$tss_data[, .(expected_n = .N,
    expected_median = median(age_median_joint_generations)), by = .(variant_set, distance_bin)]
  actual <- copy(tss_only$summary$age_distributions)
  setnames(actual, "group_label", "variant_set")
  compared <- merge(reference, actual, by = c("variant_set", "distance_bin"))
  stopifnot(nrow(compared) == 9L, all(compared$expected_n == compared$n_unique_variants),
    all(compared$expected_median == compared$median_age_generations),
    sum(!is.finite(tss_only$tss_data$phylop)) > 0L)
  check_pairs(joint$figures)
  for (figure in joint$figures) invisible(ggplot_build(figure$plot))
  # All linear figures, including joint strata, use the full untruncated age range.
  linear_figures <- c(no_baseline$figures[c(2, 4)], joint$figures[2])
  expected_limits <- c(0, max(data$matched$age_median_joint_generations) * 1.04)
  for (figure in linear_figures) {
    stopifnot(identical(figure$plot$scales$get_scales("x")$limits, expected_limits))
  }
  stopifnot(nrow(joint$summary$age_distributions) == 18L,
    !"hgwas.tsv" %in% joint$tss_data$file,
    identical(levels(joint$tss_data$distance_bin), joint_distance_labels))
  # Independent expected memberships: collapse raw records only after assigning the three bins.
  for (filename in data$retained) {
    raw <- copy(data$raw[[filename]])
    raw <- raw[is.finite(tss_dist)]
    raw[, expected_bin := fifelse(abs(tss_dist) < 1000, "<1k",
                          fifelse(abs(tss_dist) < 10000, "1k–10k", "10k+"))]
    expected <- unique(raw[, .(file, chr, start, end, alleles, distance_bin = expected_bin)])
    expected <- merge(expected, data$matched[file == filename], by = c("file", "chr", "start", "end", "alleles"))
    expected <- expected[, .(file, chr, start, end, alleles, distance_bin)]
    got <- joint$tss_data[file == filename, names(expected), with = FALSE]
    got[, distance_bin := as.character(distance_bin)]
    stopifnot(nrow(fsetdiff(expected, got)) == 0L, nrow(fsetdiff(got, expected)) == 0L)
  }
  expected_n <- joint$tss_data[is.finite(phylop), .(expected_n = .N), by = variant_set]
  got_n <- joint$summary$age_distributions[, .(got_n = sum(n_unique_variants)), by = .(variant_set = group_label)]
  reconciled <- merge(expected_n, got_n, by = "variant_set")
  stopifnot(nrow(reconciled) == 3L, all(reconciled$expected_n == reconciled$got_n))
  cat("Reference counts, exact TSS memberships, all cutoff configurations, and rendered layers passed.\n")
}
invisible(dev.off())
