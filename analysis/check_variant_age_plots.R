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

if (!"--unit" %in% commandArgs(trailingOnly = TRUE)) {
  data <- load_age_data(input_dir, age_cache, age_summary_path, cache_dir)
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
  stopifnot(length(no_baseline$figures) == 2L)
  joint <- run_joint_variant_age_plots(data, export = FALSE)
  invisible(ggplot_build(joint$figures[[1]]$plot))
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
