source("analysis/compare_multiple_eqtls_shared_gene.R")

# Inclusive regulatory thresholds and missing annotation handling.
flags <- regulatory_flags(c(0, 1, 499, 500, 501, Inf, NA_real_))
stopifnot(identical(flags$proximal, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, NA)),
          identical(flags$within, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, NA)))

# Exact coordinate boundaries, group isolation, deduplication, and tie handling.
toy <- data.table(species = "Human", tissue = "A", gene = "G", chr = "chr1",
                  pos = c(100000L, 109999L, 110000L, 110001L, 100001L, 95000L))
toy <- rbind(toy, data.table(species = c("Pig", "Human", "Human", "Human"),
            tissue = c("A", "B", "A", "A"), gene = c("G", "G", "Other", "G"),
            chr = c("chr1", "chr1", "chr1", "chr2"), pos = 100000L))
toy[, row_id := .I]
calls <- data.table(species = "Human", tissue = "A", gene = "G", chr = "chr1", coloc_pos = 100000L)
observed <- add_coloc_distance(toy, rbind(calls, calls))
stopifnot(identical(observed$distance_to_coloc_bp,
                    c(0, 9999, 10000, NA, 1, 5000, NA, NA, NA, NA)),
          all(is.na(observed$nearest_coloc_pos[is.na(observed$distance_to_coloc_bp)])))
tie <- add_coloc_distance(toy[6], rbind(calls, copy(calls)[, coloc_pos := 90000L]))
stopifnot(tie$distance_to_coloc_bp == 5000, tie$nearest_coloc_pos == 90000)
empty <- add_coloc_distance(toy, calls[0])
stopifnot(all(is.na(empty$distance_to_coloc_bp)))

# Random groups and positions: compare each result against an independent scan.
set.seed(8171)
random_queries <- data.table(species = sample(c("Human", "Pig"), 500, TRUE),
    tissue = sample(c("A", "B", "C"), 500, TRUE), gene = sample(c("G", "H", "I"), 500, TRUE),
    chr = sample(c("chr1", "chr2"), 500, TRUE), pos = sample.int(1000000, 500))
random_queries[, row_id := .I]
random_calls <- data.table(species = sample(c("Human", "Pig"), 200, TRUE),
    tissue = sample(c("A", "B", "C"), 200, TRUE), gene = sample(c("G", "H", "I"), 200, TRUE),
    chr = sample(c("chr1", "chr2"), 200, TRUE), coloc_pos = sample.int(1000000, 200))
random_output <- add_coloc_distance(random_queries, random_calls)
for (i in seq_len(nrow(random_queries))) {
  row <- random_queries[i]
  coordinates <- random_calls[species == row$species & tissue == row$tissue & gene == row$gene & chr == row$chr, coloc_pos]
  expected <- if (length(coordinates)) min(abs(row$pos - coordinates)) else NA_real_
  if (!is.na(expected) && expected > 10000) expected <- NA_real_
  stopifnot(identical(as.numeric(random_output$distance_to_coloc_bp[i]), as.numeric(expected)))
}

# Chunk reader with reordered fields; beta matches alleles, MAF can cross genes;
# frequencies above 0.5 become MAF without changing the signed slope.
scratch <- tempfile("eqtl-annotation-test-")
dir.create(scratch)
pair_path <- file.path(scratch, "pairs.txt.gz")
fixture <- data.table(phenotype_id = c("G", "G", "Other", "G"),
    variant_id = c("1_100_A_T", "1_120_C_G", "1_140_G_A", "1_100_A_C"),
    tss_distance = c(10, 30, 40, 10), af = c(0.8, 0.2, 0.7, 0.1),
    slope = c(-0.123456789123456, 0.321, 0.5, 0.9))
con <- gzfile(pair_path, "wt")
writeLines(paste(names(fixture), collapse = "\t"), con)
writeLines(vapply(seq_len(nrow(fixture)), function(i) paste(vapply(fixture, function(column) {
  if (is.numeric(column)) sprintf("%.17g", column[i]) else column[i]
}, character(1)), collapse = "\t"), character(1)), con)
close(con)
target <- data.table(gene = "G", chr = "chr1", variant = c("chr1:100:A:T", "chr1:140:G:A", "chr1:100:A:G"))
old_chunk <- chunk_rows
chunk_rows <- 1L
record <- collect_pair_annotations(pair_path, target, "Pig")
chunk_rows <- old_chunk
stopifnot(nrow(record$pairs) == 1L, record$pairs$variant == "chr1:100:A:T",
     isTRUE(all.equal(record$pairs$beta, fixture$slope[1], tolerance = 1e-13)),
     isTRUE(all.equal(record$frequencies[variant == "chr1:100:A:T", maf], 0.2)),
     isTRUE(all.equal(record$frequencies[variant == "chr1:140:G:A", maf], 0.3)),
     record$tss$tss_pos == 90L, record$scanned_rows == 4L)
bad <- data.table(gene = c("G", "G"), chr = "chr1", tss_pos = c(90L, 91L))
stopifnot(inherits(try(collapse_consistent(bad, c("gene", "chr"), "conflict"), silent = TRUE), "try-error"))
unlink(scratch, recursive = TRUE)
cat("Passed coloc boundaries, ties, absent groups, 500 randomized references, allele-aware chunk joins, MAF conversion, and TSS conflicts.\n")

args <- commandArgs(trailingOnly = TRUE)
if ("--pilot" %in% args) run_assembly(pilot = TRUE)
if ("--full" %in% args) run_assembly(pilot = FALSE)
