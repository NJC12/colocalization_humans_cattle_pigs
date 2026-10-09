# Sectioned source embedded verbatim in the R notebook; no runtime sourcing needed.
# %% Parameters and local sources
suppressPackageStartupMessages(library(data.table))
stopifnot(requireNamespace("digest", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
options(stringsAsFactors = FALSE, warn = 2)
project_root <- normalizePath(if (file.exists("AGENTS.md")) "." else "..", mustWork = TRUE)
comparative_data <- path.expand("~/comparative_colocalization/data")
selection_data <- path.expand("~/eqtl_selection/data")
input_dir <- file.path(comparative_data, "intermediate_data/snps_elements_enrichments")
conservation_dir <- file.path(project_root, "notebook/results/all_species_enh_pro_eqtls/cache")
output_dir <- file.path(project_root, "notebook/results/compare_multiple_eqtls_shared_gene")
human_tar <- file.path(selection_data, "gtex/hgtex/eqtls/GTEx_Analysis_v8_eQTL.tar")
pig_pair_dir <- file.path(selection_data, "gtex/pgtex/eqtls/PigGTEx_v0.significant_eQTL")
cattle_original <- file.path(comparative_data, "gtex/cgtex/cGTEx/finemapping/fine_map_eQTL/cattle_eqtls.all.txt")
distance_limit_bp <- 10000L
chunk_rows <- 100000L
cache_version <- "marginal-annotations-v1"
species_config <- data.table(species = c("Human", "Cattle", "Pig"), prefix = c("h", "c", "p"),
                             native_build = c("hg38", "bosTau9", "susScr11"), autosomes = c(22L, 29L, 18L))
association_key <- c("species", "tissue", "gene", "variant")
pair_key <- c("gene", "variant")
site_key <- c("species", "chr", "start", "end")
coloc_group <- c("species", "tissue", "gene", "chr")

# %% Parsing, provenance, and chunked reads
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
normalize_gene <- function(x) sub("\\.[0-9]+$", "", x)
normalize_variant <- function(x) {
  x <- sub("_b38$", "", x)
  x <- gsub("_", ":", x, fixed = TRUE)
  ifelse(startsWith(x, "chr"), x, paste0("chr", x))
}
variant_coordinates <- function(x) {
  parts <- tstrsplit(x, ":", fixed = TRUE)
  stopifnot(length(parts) == 4L)
  data.table(chr = parts[[1]], pos = as.integer(parts[[2]]))
}
assert_unique <- function(x, key, label) {
  if (anyDuplicated(x, by = key)) stop(label, ": duplicate keys: ", paste(key, collapse = ", "))
  invisible(x)
}
collapse_consistent <- function(x, key, label) {
  x <- unique(x)
  assert_unique(x, key, label)
  x
}
stream_table <- function(path, columns, callback, chunk_size = chunk_rows) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
  if (!all(columns %in% header)) stop("Missing columns in ", path, ": ", paste(setdiff(columns, header), collapse = ", "))
  total <- 0L
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    # Parse bounded chunks rather than loading multi-million-row tissue tables.
    block <- fread(text = paste(lines, collapse = "\n"), header = FALSE, sep = "\t",
                   select = match(columns, header), col.names = columns, showProgress = FALSE)
    total <- total + nrow(block)
    callback(block)
  }
  total
}
source_hashes <- new.env(parent = emptyenv())
source_record <- function(path, role, species = NA_character_, tissue = NA_character_, member = NA_character_) {
  info <- file.info(path)
  if (!file.exists(path) || is.na(info$size)) stop("Missing local source: ", path)
  signature <- paste(normalizePath(path), info$size, as.numeric(info$mtime), sep = "|")
  if (!exists(signature, source_hashes, inherits = FALSE)) source_hashes[[signature]] <- sha256(path)
  data.table(role = role, species = species, tissue = tissue, file = normalizePath(path),
             archive_member = member, bytes = info$size, sha256 = source_hashes[[signature]])
}
read_backbone <- function(pilot = FALSE) {
  rows <- lapply(seq_len(nrow(species_config)), function(i) {
    cfg <- species_config[i]
    x <- fread(file.path(input_dir, paste0(cfg$prefix, "eqtls_all_fm.tsv")), na.strings = "NA")
    if (pilot) x <- x[tissue == sort(unique(tissue))[1]]
    x[, `:=`(species = cfg$species, native_build = cfg$native_build,
             cached_tss_distance_bp = tss_dist, pos = as.integer(end))]
    stopifnot(all(x$end == x$start + 1L), all(x$start >= 0L),
              all(x$variant == paste(x$chr, x$end, x$a1, x$a2, sep = ":")))
    for (column in c("beta", "maf", "pip", "cluster_pip")) if (!column %in% names(x)) x[, (column) := NA_real_]
    x[, .(species, native_build, tissue, gene, chr, start, end, pos, a1, a2, variant,
           pip, cluster_pip, beta, maf, cached_tss_distance_bp)]
  })
  x <- rbindlist(rows)
  assert_unique(x, association_key, "Association backbone")
  x[, row_id := .I]
  x
}

# %% Compact marginal annotation caches
extract_human_members <- function(tissues) {
  members <- unlist(lapply(tissues, function(t) paste0("GTEx_Analysis_v8_eQTL/", t,
                          c(".v8.signif_variant_gene_pairs.txt.gz", ".v8.egenes.txt.gz"))))
  scratch <- tempfile("human-eqtl-members-")
  dir.create(scratch)
  # One archive extraction, not one complete tar scan per tissue.
  status <- utils::untar(human_tar, files = members, exdir = scratch, tar = "internal")
  stopifnot(status == 0L, all(file.exists(file.path(scratch, members))))
  scratch
}
collect_pair_annotations <- function(path, target, species, egene_path = NULL) {
  target_pairs <- unique(target[, ..pair_key])
  target_variants <- unique(target[, .(variant)])
  target_genes <- unique(target[, .(gene, chr)])
  pair_parts <- maf_parts <- tss_parts <- list()
  is_human <- species == "Human"
  gene_column <- if (is_human) "gene_id" else "phenotype_id"
  frequency_column <- if (is_human) "maf" else "af"
  scanned <- stream_table(path, c(gene_column, "variant_id", "tss_distance", frequency_column, "slope"), function(block) {
    setnames(block, c(gene_column, "variant_id", "tss_distance", frequency_column, "slope"),
                    c("gene", "variant", "source_tss_distance", "frequency", "beta"))
    block[, `:=`(gene = normalize_gene(gene), variant = normalize_variant(variant))]
    stopifnot(all(is.finite(block$frequency)), all(block$frequency >= 0 & block$frequency <= 1),
              all(is.finite(block$beta)), all(is.finite(block$source_tss_distance)))
    block[, `:=`(maf = if (is_human) frequency else pmin(frequency, 1 - frequency),
                 pig_alt_af = if (is_human) NA_real_ else frequency)]
    if (is_human) stopifnot(all(block$maf <= 0.5))
    pair_parts[[length(pair_parts) + 1L]] <<- block[target_pairs, on = pair_key, nomatch = 0L,
           .(gene, variant, beta, source_tss_distance)]
    maf_parts[[length(maf_parts) + 1L]] <<- unique(block[target_variants, on = "variant", nomatch = 0L,
           .(variant, maf, pig_alt_af)])
    if (!is_human) {
      positions <- variant_coordinates(block$variant)
      block[, `:=`(chr = positions$chr, pos = positions$pos)]
      tss_parts[[length(tss_parts) + 1L]] <<- unique(block[target_genes, on = c("gene", "chr"), nomatch = 0L,
          .(gene, chr, tss_pos = pos - source_tss_distance)])
    }
  })
  pairs <- collapse_consistent(rbindlist(pair_parts), pair_key, "Marginal pair annotations")
  frequencies <- collapse_consistent(rbindlist(maf_parts), "variant", "Tissue variant frequencies")
  if (is_human) {
    genes <- fread(egene_path, select = c("gene_id", "gene_chr", "gene_start", "gene_end", "strand"), showProgress = FALSE)
    genes[, `:=`(gene = normalize_gene(gene_id), chr = gene_chr,
                  tss_pos = fifelse(strand == "+", gene_start, gene_end))]
    stopifnot(all(genes$strand %in% c("+", "-")))
    tss <- genes[target_genes, on = c("gene", "chr"), nomatch = 0L, .(gene, chr, tss_pos)]
  } else tss <- rbindlist(tss_parts)
  tss <- collapse_consistent(tss, c("gene", "chr"), "Gene TSS annotations")
  # Direct pair distances and recovered gene endpoints must agree exactly.
  if (nrow(pairs)) {
    coords <- variant_coordinates(pairs$variant)
    check <- copy(pairs)[, `:=`(chr = coords$chr, pos = coords$pos)]
    check <- merge(check, tss, by = c("gene", "chr"), all.x = TRUE, sort = FALSE)
    stopifnot(all(!is.na(check$tss_pos)), all(check$pos - check$tss_pos == check$source_tss_distance))
  }
  list(pairs = pairs, frequencies = frequencies, tss = tss, scanned_rows = scanned)
}
load_marginal_annotations <- function(backbone, cache_dir, manifest) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  records <- list()
  jobs <- unique(backbone[species %in% c("Human", "Pig"), .(species, tissue)])
  setorder(jobs, species, tissue)
  fingerprints <- setNames(manifest$sha256, paste(manifest$species, manifest$tissue, manifest$role, sep = "|"))
  human_hash <- manifest[role == "human_marginal_archive", sha256]
  pending <- list()
  for (i in seq_len(nrow(jobs))) {
    sp <- jobs$species[i]; tis <- jobs$tissue[i]
    target <- backbone[species == sp & tissue == tis]
    source_hash <- if (sp == "Human") human_hash else fingerprints[[paste(sp, tis, "pig_marginal_pairs", sep = "|")]]
    fingerprint <- digest::digest(list(cache_version, sp, tis, source_hash,
                         target[, .(gene, chr, variant)]), algo = "sha256")
    path <- file.path(cache_dir, paste0(sp, "__", tis, ".rds"))
    if (file.exists(path)) {
      cached <- readRDS(path)
      if (identical(cached$fingerprint, fingerprint)) {
        records[[paste(sp, tis)]] <- cached$data
        cat("Cache:", sp, tis, "\n")
        next
      }
    }
    pending[[length(pending) + 1L]] <- list(species = sp, tissue = tis, fingerprint = fingerprint, path = path)
  }
  human_tissues <- vapply(Filter(function(j) j$species == "Human", pending), `[[`, character(1), "tissue")
  scratch <- NULL
  if (length(human_tissues)) {
    scratch <- extract_human_members(human_tissues)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  }
  for (job in pending) {
    sp <- job$species; tis <- job$tissue
    target <- backbone[species == sp & tissue == tis]
    if (sp == "Human") {
      path <- file.path(scratch, "GTEx_Analysis_v8_eQTL", paste0(tis, ".v8.signif_variant_gene_pairs.txt.gz"))
      egene <- file.path(scratch, "GTEx_Analysis_v8_eQTL", paste0(tis, ".v8.egenes.txt.gz"))
    } else {
      path <- file.path(pig_pair_dir, paste0(tis, ".cis_qtl_pairs.significant.txt.gz"))
      egene <- NULL
    }
    value <- collect_pair_annotations(path, target, sp, egene)
    value$species <- sp; value$tissue <- tis
    records[[paste(sp, tis)]] <- value
    saveRDS(list(fingerprint = job$fingerprint, data = value), job$path)
    cat("Annotated:", sp, tis, "source rows", value$scanned_rows,
        "beta pairs", nrow(value$pairs), "frequency variants", nrow(value$frequencies), "\n")
  }
  # Restore metadata also on cached objects (cache records include it).
  stopifnot(length(records) == nrow(jobs))
  records
}

# %% Joining annotations without dropping associations
annotate_associations <- function(backbone, annotations) {
  x <- copy(backbone)
  x[, `:=`(pig_alt_af = NA_real_, source_pair_tss_distance_bp = NA_real_, tss_pos = NA_real_,
             tss_source = NA_character_, beta_source = NA_character_, maf_source = NA_character_)]
  x[species == "Cattle", `:=`(beta_source = "cattle_finemapped_slope", maf_source = "cattle_finemapped_maf",
             tss_pos = pos - cached_tss_distance_bp, tss_source = "cattle_finemapped_tss_dist")]
  for (record in annotations) {
    sp <- record$species; tis <- record$tissue
    pairs <- copy(record$pairs)[, `:=`(species = sp, tissue = tis)]
    frequencies <- copy(record$frequencies)[, `:=`(species = sp, tissue = tis)]
    tss <- copy(record$tss)[, `:=`(species = sp, tissue = tis)]
    x[pairs, on = association_key, `:=`(beta = i.beta, source_pair_tss_distance_bp = i.source_tss_distance,
                                        beta_source = "marginal_significant_pair_slope")]
    x[frequencies, on = c("species", "tissue", "variant"),
      `:=`(maf = i.maf, pig_alt_af = i.pig_alt_af, maf_source = if (sp == "Human") "GTEx_tissue_variant_maf" else "min_PigGTEx_af_1_minus_af")]
    x[tss, on = c("species", "tissue", "gene", "chr"),
      `:=`(tss_pos = i.tss_pos, tss_source = if (sp == "Human") "GTEx_egene_endpoint" else "PigGTEx_position_minus_tss_distance")]
  }
  # TSS is a gene/chromosome property: fill an unannotated tissue from an agreeing
  # endpoint in another tissue or an existing published distance, never nearest gene.
  endpoints <- unique(rbindlist(list(x[!is.na(tss_pos), .(species, gene, chr, tss_pos)],
      x[!is.na(cached_tss_distance_bp), .(species, gene, chr, tss_pos = pos - cached_tss_distance_bp)])))
  endpoints <- collapse_consistent(endpoints, c("species", "gene", "chr"), "Cross-tissue TSS endpoints")
  missing <- x[is.na(tss_pos), .(row_id, species, gene, chr)]
  if (nrow(missing)) {
    fills <- merge(missing, endpoints, by = c("species", "gene", "chr"), all.x = TRUE)
    fills <- fills[!is.na(tss_pos)]
    x[fills, on = "row_id", `:=`(tss_pos = i.tss_pos, tss_source = "same_gene_chr_published_endpoint")]
  }
  x[, `:=`(tss_distance_bp = pos - tss_pos, abs_beta = abs(beta),
             beta_status = fifelse(is.na(beta), "not_in_local_marginal_pairs", "available"),
             maf_status = fifelse(is.na(maf), "not_in_local_tissue_variant_records", "available"))]
  x[, abs_tss_distance_bp := abs(tss_distance_bp)]
  x[is.na(tss_source), tss_source := "unavailable"]
  comparable <- x[!is.na(cached_tss_distance_bp) & !is.na(tss_distance_bp)]
  stopifnot(all(comparable$cached_tss_distance_bp == comparable$tss_distance_bp))
  direct <- x[!is.na(source_pair_tss_distance_bp) & !is.na(tss_distance_bp)]
  stopifnot(all(direct$source_pair_tss_distance_bp == direct$tss_distance_bp))
  x
}

# %% Native-coordinate distance to same-gene, same-tissue colocalization
load_colocalizations <- function() {
  calls <- rbindlist(lapply(seq_len(nrow(species_config)), function(i) {
    cfg <- species_config[i]
    x <- fread(file.path(input_dir, paste0(cfg$prefix, "enloc.tsv")), select = c("tissue", "gene", "chr", "start", "end"))
    stopifnot(all(x$end == x$start + 1L))
    x[, .(species = cfg$species, tissue, gene = normalize_gene(gene), chr, coloc_pos = as.integer(end))]
  }))
  unique(calls)
}
add_coloc_distance <- function(x, calls, limit = distance_limit_bp) {
  x <- copy(x)
  calls <- unique(copy(calls))
  assert_unique(calls, c(coloc_group, "coloc_pos"), "Coloc positions")
  calls[, join_pos := coloc_pos]
  setkeyv(calls, c(coloc_group, "join_pos"))
  query <- x[, c(.SD, list(join_pos = pos)), .SDcols = c("row_id", coloc_group)]
  on_key <- c(coloc_group, "join_pos")
  left <- calls[query, on = on_key, roll = Inf, .(row_id = i.row_id, candidate = coloc_pos)]
  right <- calls[query, on = on_key, roll = -Inf, .(row_id = i.row_id, candidate = coloc_pos)]
  stopifnot(identical(left$row_id, x$row_id), identical(right$row_id, x$row_id))
  dl <- abs(x$pos - left$candidate); dr <- abs(x$pos - right$candidate)
  distance <- pmin(dl, dr, na.rm = TRUE)
  # pmin returns NA when both sides are missing. Ties choose the lower coordinate.
  chosen <- fifelse(!is.na(dl) & (is.na(dr) | dl <= dr), left$candidate, right$candidate)
  eligible <- !is.na(distance) & distance <= limit
  x[, `:=`(distance_to_coloc_bp = fifelse(eligible, distance, NA_real_),
             nearest_coloc_pos = fifelse(eligible, as.numeric(chosen), NA_real_),
             coloc_status = fifelse(is.na(distance), "no_same_gene_tissue_chr_call",
                            fifelse(eligible, "within_10kb", "nearest_call_beyond_10kb")))]
  x
}

# %% Native promoter and enhancer interval membership
regulatory_flags <- function(distance) {
  list(proximal = distance <= 500L, within = distance == 0L)
}
add_regulatory_annotations <- function(x) {
  # BED anchors and regulatory intervals are zero-based, half-open. Distances
  # count nearest occupied bases: overlap=0 and immediate adjacency=1.
  for (label in c("promoter", "enhancer")) {
    suffix <- if (label == "promoter") "pro" else "enh"
    distance <- rep(Inf, nrow(x))
    for (i in seq_len(nrow(species_config))) {
      cfg <- species_config[i]
      bed <- fread(file.path(input_dir, paste0(cfg$prefix, suffix, ".tsv")))
      stopifnot(all(!is.na(bed$chr)), all(is.finite(bed$start)),
                all(is.finite(bed$end)), all(bed$start >= 0), all(bed$end > bed$start))
      for (chromosome in unique(x[species == cfg$species, chr])) {
        ids <- which(x$species == cfg$species & x$chr == chromosome)
        intervals <- bed[chr == chromosome][order(start, end)]
        if (!nrow(intervals)) next
        starts <- intervals$start
        ends <- cummax(intervals$end)
        point <- x$start[ids]
        left <- findInterval(point, starts)
        right <- left + 1L
        dl <- dr <- rep(Inf, length(ids))
        valid <- left > 0L
        dl[valid] <- pmax(0, point[valid] - ends[left[valid]] + 1L)
        valid <- right <= length(starts)
        dr[valid] <- starts[right[valid]] - point[valid]
        distance[ids] <- pmin(dl, dr)
      }
    }
    flags <- regulatory_flags(distance)
    x[, (paste0(label, "_proximal")) := flags$proximal]
    x[, (paste0(label, "_within")) := flags$within]
  }
  x
}

# %% Conservation joins through the validated local mappings
add_conservation <- function(x) {
  maps <- fread(file.path(conservation_dir, "mapped_sites.tsv.gz"),
       select = c(site_key, "hg38_chr", "hg38_start", "hg38_end", "mapping_status", "mapping_strand"),
       na.strings = c("NA", ""))
  scores <- fread(file.path(conservation_dir, "phylop_hg38.tsv"), na.strings = c("NA", ""))
  setnames(scores, c("chr", "start", "end"), c("hg38_chr", "hg38_start", "hg38_end"))
  assert_unique(maps, site_key, "Native conservation mappings")
  hgkey <- c("hg38_chr", "hg38_start", "hg38_end")
  assert_unique(scores, hgkey, "Exact hg38 phyloP scores")
  x <- merge(x, maps, by = site_key, all.x = TRUE, sort = FALSE)
  # Human nonautosomal rows were outside the autosomal extraction, not unmapped.
  x[species == "Human" & is.na(mapping_status),
    `:=`(hg38_chr = chr, hg38_start = start, hg38_end = end,
         mapping_status = "native_hg38_outside_autosomal_cache", mapping_strand = "+")]
  x <- merge(x, scores, by = hgkey, all.x = TRUE, sort = FALSE)
  x[mapping_status == "native_hg38_outside_autosomal_cache", phylop_status := "outside_autosomal_score_cache"]
  x[is.na(hg38_chr), phylop_status := "no_usable_mapping"]
  if (any(is.na(x$phylop_status))) stop("Mapped eligible sites missing from final phyloP cache")
  stopifnot(all(is.na(x$phylop) | is.finite(x$phylop)))
  setorder(x, row_id)
  x
}

# %% Source manifest, verification, and reproducible output
build_source_manifest <- function(backbone) {
  manifest <- rbindlist(lapply(seq_len(nrow(species_config)), function(i) {
    cfg <- species_config[i]
    rbind(source_record(file.path(input_dir, paste0(cfg$prefix, "eqtls_all_fm.tsv")), "association_universe", cfg$species),
          source_record(file.path(input_dir, paste0(cfg$prefix, "enloc.tsv")), "colocalization_calls", cfg$species),
          source_record(file.path(input_dir, paste0(cfg$prefix, "pro.tsv")), "promoter_intervals", cfg$species),
          source_record(file.path(input_dir, paste0(cfg$prefix, "enh.tsv")), "enhancer_intervals", cfg$species))
  }))
  manifest <- rbind(manifest, source_record(human_tar, "human_marginal_archive", "Human"),
        source_record(cattle_original, "original_cattle_annotations", "Cattle"))
  for (tis in unique(backbone[species == "Pig", tissue])) manifest <- rbind(manifest,
    source_record(file.path(pig_pair_dir, paste0(tis, ".cis_qtl_pairs.significant.txt.gz")), "pig_marginal_pairs", "Pig", tis))
  for (name in c("mapped_sites.tsv.gz", "phylop_hg38.tsv", "input_manifest.json", "phylop_manifest.json")) {
    manifest <- rbind(manifest, source_record(file.path(conservation_dir, name), "conservation_cache"))
  }
  members <- rbindlist(lapply(unique(backbone[species == "Human", tissue]), function(tis) {
    rbind(source_record(human_tar, "human_marginal_pairs_member", "Human", tis,
       paste0("GTEx_Analysis_v8_eQTL/", tis, ".v8.signif_variant_gene_pairs.txt.gz")),
       source_record(human_tar, "human_egene_tss_member", "Human", tis,
       paste0("GTEx_Analysis_v8_eQTL/", tis, ".v8.egenes.txt.gz")))
  }))
  rbind(manifest, members)
}
verify_conservation_provenance <- function() {
  input_manifest <- jsonlite::read_json(file.path(conservation_dir, "input_manifest.json"), simplifyVector = TRUE)
  final_manifest <- jsonlite::read_json(file.path(conservation_dir, "phylop_manifest.json"), simplifyVector = TRUE)
  stopifnot(identical(final_manifest$track, "phyloP241wayBW"), identical(final_manifest$phyloP_build, "hg38"))
  for (i in seq_len(nrow(species_config))) {
    path <- file.path(input_dir, paste0(species_config$prefix[i], "eqtls_all_fm.tsv"))
    stopifnot(identical(sha256(path), input_manifest$input_sha256[[path]]))
  }
  stopifnot(identical(sha256(file.path(conservation_dir, "mapped_sites.tsv.gz")), input_manifest$mapped_sites_sha256))
  # The final extraction manifest uses cache_sha256, unlike the older mapping cache.
  if (!is.null(final_manifest$cache_sha256)) stopifnot(identical(sha256(file.path(conservation_dir, "phylop_hg38.tsv")), final_manifest$cache_sha256))
}
verify_output <- function(x, backbone, calls) {
  stopifnot(nrow(x) == nrow(backbone), identical(x$row_id, backbone$row_id))
  assert_unique(x, association_key, "Annotated associations")
  stopifnot(identical(x[, ..association_key], backbone[, ..association_key]),
       all(is.na(x$maf) | (is.finite(x$maf) & x$maf >= 0 & x$maf <= 0.5)),
       all(is.na(x$beta) | is.finite(x$beta)), identical(x$abs_beta, abs(x$beta)),
       identical(x$abs_tss_distance_bp, abs(x$tss_distance_bp)),
       all(is.na(x$distance_to_coloc_bp) | (x$distance_to_coloc_bp >= 0 & x$distance_to_coloc_bp <= distance_limit_bp)))
  # Independent brute-force reference on reproducible, species-stratified samples.
  set.seed(20261008)
  indices <- unique(unlist(lapply(species_config$species, function(sp) {
    ids <- which(x$species == sp)
    c(sample(ids, min(length(ids), 200L)), head(ids[!is.na(x$distance_to_coloc_bp[ids])], 50L))
  })))
  for (i in indices) {
    row <- x[i]
    eligible <- calls[species == row$species & tissue == row$tissue & gene == row$gene & chr == row$chr, coloc_pos]
    expected <- if (length(eligible)) min(abs(row$pos - eligible)) else NA_real_
    if (!is.na(expected) && expected > distance_limit_bp) expected <- NA_real_
    stopifnot(identical(as.numeric(row$distance_to_coloc_bp), as.numeric(expected)))
  }
  # Independently check all cattle annotations against their original export.
  cattle <- fread(cattle_original, select = c("tissue", "gene", "snp", "slope", "maf", "tss_dist"))
  cattle[, variant := normalize_variant(snp)]
  assert_unique(cattle, c("tissue", "gene", "variant"), "Original cattle annotations")
  cmp <- merge(x[species == "Cattle"], cattle, by = c("tissue", "gene", "variant"), all.x = TRUE, suffixes = c("", "_original"))
  stopifnot(nrow(cmp) == x[species == "Cattle", .N], all(!is.na(cmp$slope)),
        all(cmp$beta == cmp$slope), all(cmp$maf == cmp$maf_original), all(cmp$tss_distance_bp == cmp$tss_dist))
  data.table(check = c("row_count_and_keys_preserved", "beta_maf_tss_constraints", "indexed_vs_bruteforce_coloc", "original_cattle_annotations"),
             records_checked = c(nrow(x), nrow(x), length(indices), nrow(cmp)), passed = TRUE)
}
run_assembly <- function(pilot = FALSE) {
  started <- Sys.time()
  destination <- if (pilot) file.path(output_dir, "pilot") else output_dir
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  backbone <- read_backbone(pilot)
  if (!pilot) stopifnot(identical(backbone[, .N, by = species]$N, c(99934L, 153031L, 32567L)))
  verify_conservation_provenance()
  manifest <- build_source_manifest(backbone)
  annotations <- load_marginal_annotations(backbone, file.path(output_dir, "cache"), manifest)
  x <- annotate_associations(backbone, annotations)
  calls <- load_colocalizations()
  x <- add_coloc_distance(x, calls)
  x <- add_regulatory_annotations(x)
  x <- add_conservation(x)
  checks <- verify_output(x, backbone, calls)
  qc <- x[, .(associations = .N, beta_available = sum(!is.na(beta)), maf_available = sum(!is.na(maf)),
      tss_available = sum(!is.na(tss_distance_bp)), cached_tss_missing = sum(is.na(cached_tss_distance_bp)),
      tss_recovered = sum(is.na(cached_tss_distance_bp) & !is.na(tss_distance_bp)),
      phylop_available = sum(!is.na(phylop)), coloc_within_10kb = sum(!is.na(distance_to_coloc_bp))), by = .(species, tissue)]
  setorder(qc, species, tissue)
  missingness <- x[, .N, by = .(species, beta_status, maf_status, tss_source, mapping_status, phylop_status, coloc_status)]
  # Source allele order and original marginal slope signs are retained, not harmonized.
  columns <- c("species", "native_build", "tissue", "gene", "chr", "start", "end", "pos", "a1", "a2", "variant", "pip", "cluster_pip",
      "beta", "abs_beta", "maf", "pig_alt_af", "tss_pos", "tss_distance_bp", "abs_tss_distance_bp", "cached_tss_distance_bp",
      "source_pair_tss_distance_bp", "phylop", "distance_to_coloc_bp", "nearest_coloc_pos", "beta_status", "beta_source",
      "maf_status", "maf_source", "tss_source", "coloc_status", "hg38_chr", "hg38_start", "hg38_end", "mapping_status", "mapping_strand", "phylop_status",
      "promoter_proximal", "enhancer_proximal", "promoter_within", "enhancer_within")
  output <- x[, ..columns]
  output[, `:=`(species_order = match(species, species_config$species), chr_order = suppressWarnings(as.integer(sub("^chr", "", chr))))]
  setorderv(output, c("species_order", "tissue", "gene", "chr_order", "chr", "pos", "a1", "a2"), na.last = TRUE)
  output[, c("species_order", "chr_order") := NULL]
  tsv <- file.path(destination, "fine_mapped_eqtls.tsv")
  fwrite(output, tsv, sep = "\t", na = "NA", quote = FALSE)
  restored <- fread(tsv, na.strings = "NA")
  stopifnot(nrow(restored) == nrow(output), identical(names(restored), names(output)),
            identical(restored[, ..association_key], output[, ..association_key]))
  for (column in c("beta", "abs_beta", "maf", "pig_alt_af", "tss_distance_bp", "phylop", "distance_to_coloc_bp"))
    stopifnot(isTRUE(all.equal(as.numeric(restored[[column]]), as.numeric(output[[column]]), tolerance = 1e-13)))
  for (column in c("promoter_proximal", "enhancer_proximal", "promoter_within", "enhancer_within"))
    stopifnot(identical(restored[[column]], output[[column]]))
  stopifnot(all(!output$promoter_within | output$promoter_proximal),
            all(!output$enhancer_within | output$enhancer_proximal))
  fwrite(qc, file.path(destination, "annotation_qc.tsv"), sep = "\t", na = "NA")
  fwrite(missingness, file.path(destination, "annotation_status_counts.tsv"), sep = "\t", na = "NA")
  fwrite(checks, file.path(destination, "validation.tsv"), sep = "\t")
  fwrite(manifest, file.path(destination, "source_manifest.tsv"), sep = "\t", na = "NA")
  capture.output(sessionInfo(), file = file.path(destination, "sessionInfo.txt"))
  summary <- qc[, lapply(.SD, sum), by = species, .SDcols = setdiff(names(qc), c("species", "tissue"))]
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  jsonlite::write_json(list(pilot = pilot, distance_limit_bp = distance_limit_bp, cache_version = cache_version,
      output_rows = nrow(output), output_sha256 = sha256(tsv), elapsed_seconds = elapsed,
      definitions = list(beta = "original marginal association slope; no stepwise/EUR fallback",
         maf = "minor allele frequency; pig=min(af,1-af)", tss = "native variant position minus eGene TSS; genomic sign",
         coloc = "minimum native point distance in same species/chromosome/tissue/eGene; <=10000 bp inclusive",
         phylop = "hg38 Zoonomia phyloP241wayBW; uniquely mapped livestock homologous base",
         regulatory = "native one-base anchor vs pooled tissue regulatory BED intervals; proximal <=500bp inclusive; within=overlap; categories may overlap; absent chromosome intervals give FALSE")),
      file.path(destination, "run_manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  cat("Wrote", nrow(output), "associations in", round(elapsed, 1), "seconds:\n", tsv, "\n")
  print(summary)
  list(summary = summary, qc = qc, checks = checks, output = tsv)
}
