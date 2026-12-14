"""Score hg38 targets, check the project cache, and summarize native site counts."""

import argparse
import csv
import gzip
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from extract import AUTOSOMES
from map_sites import write_table

TRACK = Path("/n/data2/hms/dbmi/sunyaev/lab/emkoch/raKLette/data/phylogenetic_constraint/zoonomia_phylop_mammals")
POPULATIONS = ("all_unique", "reciprocal")


def verify_cache(cache, chrom, pos, scores):
    checked = Counter()
    with cache.open() as cache_file:
        for row in csv.DictReader(cache_file, delimiter="\t"):
            if row["chr"] != chrom:
                continue
            start = int(row["start"])
            index = np.searchsorted(pos, start)
            if index == len(pos) or pos[index] != start:
                continue
            expected = float(row["phylop"]) if row["phylop_status"] == "scored" else np.nan
            value = scores[index]
            if not np.isclose(value, expected, rtol=0, atol=1e-8, equal_nan=True):
                raise ValueError(f"Project cache disagreement {chrom}:{start}: {value} vs {expected}")
            checked["scored" if np.isfinite(value) else "missing"] += 1
    return checked


def score(root, chromosome, track):
    chrom = f"chr{chromosome}"
    mapping = root / "derived/mapping"
    output = root / "derived/score"
    output.mkdir(exist_ok=True)
    score_path = output / f"{chrom}.tsv.gz"
    partial = score_path.with_suffix(".gz.partial")
    subprocess.run([
        str(root / "code/score_sites"), chrom, str(mapping / f"hg38.{chrom}.positions"),
        str(track / f"{chrom}.bed.gz"), str(partial),
    ], check=True)
    with gzip.open(partial, "rt") as scored:
        pos, scores = np.loadtxt(scored, converters={1: lambda x: np.nan if x in (b"NA", "NA") else float(x)}, ndmin=2).T
    pos = pos.astype(np.int32)
    with np.load(mapping / f"hg38.{chrom}.npz") as expected:
        if not np.array_equal(pos, expected["position"]):
            raise ValueError(f"Incomplete score table for {chrom}")
    checks = verify_cache(root / "code/phylop_hg38.tsv", chrom, pos, scores)
    if checks["scored"] < 1:
        raise ValueError(f"No scored overlap for validation on {chrom}")
    counts, hist = [], []
    for species in AUTOSOMES:
        path = mapping / f"{species}.to_hg38.{chrom}.npz"
        if not path.exists():
            continue
        with np.load(path) as mapped:
            site_scores = scores[np.searchsorted(pos, mapped["hg38_position"])]
            reciprocal = mapped["reciprocal"]
        for population, values in zip(POPULATIONS, (site_scores, site_scores[reciprocal])):
            finite = values[np.isfinite(values)]
            counts.append((species, population, len(values), len(finite)))
            distinct, frequencies = np.unique(finite, return_counts=True)
            hist.extend((species, population, value, frequency) for value, frequency in zip(distinct, frequencies))
    partial.replace(score_path)
    write_table(output / f"{chrom}.frequencies.tsv", ("species", "population", "phylop", "sites"), hist)
    write_table(output / f"{chrom}.cache.tsv", ("hg38_chromosome", "scored_overlap", "missing_overlap"),
                [(chrom, checks["scored"], checks["missing"])])
    write_table(output / f"{chrom}.coverage.tsv", ("species", "population", "mapped", "scored"), counts)


def read_tsv(path):
    with path.open() as table:
        return list(csv.DictReader(table, delimiter="\t"))


def summarize(root):
    derived = root / "derived"
    final = derived / "results"
    final.mkdir(exist_ok=True)
    rows = read_tsv(derived / "mapping/mapping.tsv")
    mapping = defaultdict(Counter)
    for row in rows:
        species = row.pop("species")
        row.pop("native_chromosome")
        mapping[species].update({k: int(v) for k, v in row.items()})
    coverage, frequencies, cache = defaultdict(Counter), defaultdict(Counter), []
    for chromosome in range(1, 23):
        prefix = derived / "score" / f"chr{chromosome}"
        for row in read_tsv(prefix.with_suffix(".coverage.tsv")):
            coverage[row["species"], row["population"]].update({k: int(row[k]) for k in ("mapped", "scored")})
        for row in read_tsv(prefix.with_suffix(".frequencies.tsv")):
            frequencies[row["species"], row["population"]][float(row["phylop"])] += int(row["sites"])
        cache.extend(row.values() for row in read_tsv(prefix.with_suffix(".cache.tsv")))
    maps, distributions, hist, sizes = [], [], [], []
    for species, counts in mapping.items():
        native = counts["native_common_sites"]
        unique = coverage[species, "all_unique"]
        reciprocal = coverage[species, "reciprocal"]
        losses = [counts[k] for k in ("unmapped", "multiple_mappings", "target_non_autosomal")]
        if unique["mapped"] != counts["unique_hg38"] or native != sum(losses) + unique["mapped"]:
            raise ValueError(f"Mapping totals do not reconcile for {species}")
        if reciprocal["mapped"] > unique["mapped"] or reciprocal["scored"] > unique["scored"]:
            raise ValueError(f"Reciprocal cases must be a subset of uniquely mapped cases for {species}")
        maps.append((species, native, counts["exact_or_reported_cutoff_only"], *losses, unique["mapped"],
                     unique["mapped"] - reciprocal["mapped"], reciprocal["mapped"]))
        for population in POPULATIONS:
            counts = coverage[species, population]
            values, weights = map(np.array, zip(*sorted(frequencies[species, population].items())))
            total = int(weights.sum())
            if total != counts["scored"] or total > counts["mapped"]:
                raise ValueError(f"Score totals do not reconcile for {species} {population}")
            cumulative = weights.cumsum()
            ranks = [(total - 1) // 2, total // 2]
            median = np.mean(values[np.searchsorted(cumulative, np.asarray(ranks) + 1)])
            distributions.append((species, population, counts["mapped"], total, counts["mapped"] - total,
                                  total / counts["mapped"], total / native, np.average(values, weights=weights),
                                  median, weights[values >= 2.27].sum() / total))
            hist.extend((species, population, x, int(n)) for x, n in zip(values, weights))
        for line in (root / "code" / f"{species}.tsv").read_text().splitlines():
            _, filename, *_ = line.split("\t")
            path = root / "raw" / species / filename
            sizes.append((species, "raw_archive", path.relative_to(root), path.stat().st_size))
        for path in sorted((derived / "tissue" / species).glob("*/*.gz")):
            sizes.append((species, "tissue_position_table", path.relative_to(root), path.stat().st_size))
        for path in sorted((derived / "mapping").glob(f"{species}.*.npz")):
            sizes.append((species, "native_union" if ".native." in path.name else "hg38_mapping",
                          path.relative_to(root), path.stat().st_size))
    for folder in (derived / "mapping", derived / "score"):
        for path in sorted(folder.iterdir()):
            if (path.name.startswith("hg38.") and path.suffix == ".npz") or path.suffix == ".gz":
                sizes.append(("shared", "hg38_targets" if path.suffix == ".npz" else "hg38_scores",
                              path.relative_to(root), path.stat().st_size))
    write_table(final / "mapping_summary.tsv", ("species", "native_common_sites", "cutoff_only_sites", "unmapped",
                "multiple_mappings", "target_non_autosomal", "unique_hg38", "unique_but_nonreciprocal", "reciprocal"), maps)
    write_table(final / "score_coverage.tsv", ("species", "population", "mapped", "scored", "missing_score",
                "fraction_scored_of_mapped", "fraction_scored_of_native", "mean_phylop", "median_phylop",
                "fraction_scored_at_least_2_27"), distributions)
    write_table(final / "score_frequencies.tsv", ("species", "population", "phylop", "sites"), hist)
    write_table(final / "cache_validation.tsv", ("hg38_chromosome", "scored_overlap", "missing_overlap"), cache)
    write_table(final / "compressed_files.tsv", ("species", "kind", "relative_path", "bytes"), sizes)
    totals = Counter()
    for species, kind, _, size in sizes:
        totals[species, kind] += size
    write_table(final / "compressed_sizes.tsv", ("species", "kind", "bytes", "GiB"),
                [(species, kind, size, size / (1 << 30)) for (species, kind), size in sorted(totals.items())])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--chromosome", type=int, choices=range(1, 23))
    parser.add_argument("--track", type=Path, default=TRACK)
    args = parser.parse_args()
    if args.chromosome:
        score(args.root, args.chromosome, args.track)
    else:
        summarize(args.root)
