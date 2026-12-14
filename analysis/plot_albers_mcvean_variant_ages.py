#!/usr/bin/env python3
"""Match hg38 human variants to GEVA GRCh37 ages and draw five violins."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INPUT = Path("/Users/noah/comparative_colocalization/data/intermediate_data/snps_elements_enrichments")
ATLAS = Path("/Users/noah/data/allelic_ages/albers_mcvean_2020")
CHAIN = Path("/Users/noah/data/liftover/hg38ToHg19.over.chain")
OUTPUT = Path("notebook/results/albers_mcvean_2020_variant_ages")
FILES = ("hgwas.tsv", "hgwas_all_fm.tsv", "heqtls.tsv", "heqtls_all_fm.tsv", "henloc.tsv")
SOURCES = ("Combined", "TGP", "SGDP")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def chrom_number(value: str) -> int | None:
    if not value.startswith("chr"):
        return None
    suffix = value[3:]
    return int(suffix) if suffix.isdigit() and 1 <= int(suffix) <= 22 else None


def load_variants() -> tuple[dict, dict]:
    keys_by_file = {}
    input_stats = {}
    for filename in FILES:
        frame = pd.read_csv(INPUT / filename, sep="\t", usecols=["chr", "start", "end", "a1", "a2"], dtype={"chr": str, "a1": str, "a2": str})
        valid_interval = frame.end.eq(frame.start + 1)
        valid_alleles = frame.a1.str.fullmatch("[ACGT]") & frame.a2.str.fullmatch("[ACGT]") & frame.a1.ne(frame.a2)
        autosome = frame.chr.map(chrom_number).notna()
        valid = valid_interval & valid_alleles & autosome
        subset = frame.loc[valid, ["chr", "start", "end", "a1", "a2"]].copy()
        subset["alleles"] = ["".join(sorted((a, b))) for a, b in zip(subset.a1, subset.a2)]
        keys = set(zip(subset.chr, subset.start, subset.end, subset.alleles))
        keys_by_file[filename] = keys
        input_stats[filename] = {
            "rows": len(frame),
            "rows_chrX_or_non_autosomal": int((~autosome).sum()),
            "rows_non_snv_or_invalid_interval": int((autosome & ~(valid_interval & valid_alleles)).sum()),
            "unique_autosomal_snvs": len(keys),
        }
    return keys_by_file, input_stats


def liftover(keys: set, work_dir: Path) -> tuple[dict, Counter]:
    sites = sorted({(chrom, start, end) for chrom, start, end, _ in keys}, key=lambda x: (int(x[0][3:]), x[1]))
    in_bed = work_dir / "hg38.bed"
    out_bed = work_dir / "grch37.bed"
    with in_bed.open("w") as f:
        for idx, (chrom, start, end) in enumerate(sites):
            f.write(f"{chrom}\t{start}\t{end}\t{idx}\t0\t+\n")
    subprocess.run(["CrossMap", "bed", str(CHAIN), str(in_bed), str(out_bed)], check=True)
    mapped = defaultdict(list)
    with out_bed.open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) >= 6:
                mapped[int(row[3])].append(row)
    lifted = {}
    counts = Counter()
    for idx, site in enumerate(sites):
        rows = mapped[idx]
        if len(rows) != 1 or int(rows[0][2]) - int(rows[0][1]) != 1 or chrom_number(rows[0][0]) is None:
            counts["unmapped_or_multimapped_sites"] += 1
            continue
        chrom, _, end, _, _, strand = rows[0][:6]
        lifted[site] = (chrom, int(end), strand)
        counts["mapped_sites"] += 1
    return lifted, counts


def atlas_matches(lifted: dict, keys: set, chromosomes: set[int]) -> tuple[dict, Counter]:
    target_by_position = defaultdict(set)
    lifted_key = {}
    for key in keys:
        site = key[:3]
        if site not in lifted:
            continue
        chrom, pos, strand = lifted[site]
        if chrom_number(chrom) not in chromosomes:
            continue
        alleles = key[3]
        if strand == "-":
            alleles = "".join(sorted(alleles.translate(COMPLEMENT)))
        atlas_key = (chrom_number(chrom), pos, alleles)
        target_by_position[(chrom_number(chrom), pos)].add(alleles)
        lifted_key[key] = atlas_key
    requested = set(lifted_key.values())
    candidates = defaultdict(lambda: defaultdict(list))
    position_hits = set()
    stats = Counter()
    for chrom in sorted(chromosomes):
        source_file = ATLAS / f"atlas.chr{chrom}.csv.gz"
        if not source_file.exists():
            raise FileNotFoundError(source_file)
        positions = {pos for c, pos in target_by_position if c == chrom}
        with gzip.open(source_file, "rt") as f:
            for line in f:
                if line.startswith("##") or line.startswith("VariantID"):
                    continue
                first = line.split(",", 3)
                if len(first) < 4:
                    continue
                try:
                    pos = int(first[2].strip())
                except ValueError:
                    continue
                if pos not in positions:
                    continue
                position_hits.add((chrom, pos))
                fields = [x.strip() for x in line.split(",")]
                if len(fields) < 24:
                    continue
                alleles = "".join(sorted((fields[3], fields[4])))
                key = (chrom, pos, alleles)
                if key not in requested or fields[6] not in SOURCES:
                    continue
                try:
                    age = float(fields[23])  # AgeMedian_Jnt
                except ValueError:
                    continue
                if not math.isfinite(age) or age <= 0:
                    continue
                candidates[key][fields[6]].append((fields[0], age))
                stats["matching_atlas_rows"] += 1
        print(f"chr{chrom}: scanned", flush=True)
    resolved = {}
    for key, sources in candidates.items():
        for source in SOURCES:
            if source not in sources:
                continue
            # Multiple variant IDs or ages for a single genomic allele are ambiguous.
            unique = set(sources[source])
            if len(unique) == 1:
                variant_id, age = next(iter(unique))
                resolved[key] = (variant_id, source, age)
            else:
                stats["ambiguous_atlas_alleles"] += 1
            break
    stats["lifted_alleles"] = len(requested)
    stats["positions_seen_in_atlas"] = len(position_hits)
    stats["matched_alleles"] = len(resolved)
    return {key: (lifted_key[key], resolved.get(lifted_key[key])) for key in lifted_key}, stats


def save_outputs(keys_by_file: dict, input_stats: dict, lifted: dict, matches: dict, lift_stats: Counter,
                 atlas_stats: Counter, output: Path, chromosomes: set[int]) -> None:
    output.mkdir(parents=True, exist_ok=True)
    summary = {"input": input_stats, "liftover": dict(lift_stats), "atlas": dict(atlas_stats),
               "age_field": "AgeMedian_Jnt", "age_unit": "generations",
               "source_priority": list(SOURCES), "input_build": "GRCh38/hg38", "atlas_build": "GRCh37/hg19",
               "chromosomes_scanned": sorted(chromosomes)}
    plot_data = []
    with (output / "matched_variants.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["file", "hg38_chrom", "hg38_pos", "alleles", "grch37_chrom", "grch37_pos",
                         "strand", "atlas_variant_id", "atlas_source", "age_median_joint_generations", "status"])
        for filename in FILES:
            ages = []
            statuses = Counter()
            for key in sorted(keys_by_file[filename], key=lambda x: (int(x[0][3:]), x[2], x[3])):
                site = key[:3]
                if site not in lifted:
                    statuses["liftover_failed"] += 1
                    writer.writerow([filename, key[0], key[2], key[3], "", "", "", "", "", "", "liftover_failed"])
                    continue
                c, pos, strand = lifted[site]
                if chrom_number(c) not in chromosomes:
                    statuses["chromosome_not_scanned"] += 1
                    continue
                candidate = matches.get(key)
                info = candidate[1] if candidate else None
                if info:
                    vid, source, age = info
                    statuses["matched"] += 1
                    statuses[f"source_{source}"] += 1
                    ages.append(age)
                    writer.writerow([filename, key[0], key[2], key[3], c, pos, strand, vid, source, age, "matched"])
                else:
                    statuses["atlas_no_allele_match"] += 1
                    writer.writerow([filename, key[0], key[2], key[3], c, pos, strand, "", "", "", "atlas_no_allele_match"])
            summary["input"][filename]["matching"] = dict(statuses)
            if ages:
                arr = np.asarray(ages)
                summary["input"][filename]["age_median_generations"] = float(np.median(arr))
                summary["input"][filename]["age_q1_generations"] = float(np.percentile(arr, 25))
                summary["input"][filename]["age_q3_generations"] = float(np.percentile(arr, 75))
                plot_data.append(np.log10(arr))
            else:
                plot_data.append(np.array([]))
    if any(len(x) == 0 for x in plot_data):
        raise RuntimeError("No matched ages for one or more files")
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    fig, ax = plt.subplots(figsize=(9, 5.2), layout="constrained")
    positions = np.arange(len(FILES))[::-1] + 1
    violin = ax.violinplot(plot_data, positions=positions, vert=False, widths=0.78,
                           showmeans=False, showmedians=False, showextrema=False)
    colors = ["#577AA6", "#8AABD1", "#4B9B86", "#82C4AF", "#AB799D"]
    for body, color in zip(violin["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("#344455")
        body.set_linewidth(0.6)
        body.set_alpha(0.85)
    for y, values in zip(positions, plot_data):
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.plot([q1, q3], [y, y], color="#172B3A", lw=4, solid_capstyle="round", zorder=3)
        ax.plot(median, y, "o", color="white", mec="#172B3A", mew=0.7, ms=4, zorder=4)
    labels = [f"{name.removesuffix('.tsv')}  (n={summary['input'][name]['matching']['matched']:,})" for name in FILES]
    ax.set_yticks(positions, labels)
    ax.set_xlabel("Estimated alternate allele age (generations; log scale)")
    all_values = np.concatenate(plot_data)
    lo = max(0, int(np.floor(all_values.min())))
    hi = int(np.ceil(all_values.max()))
    ticks = np.arange(lo, hi + 1)
    ax.set_xticks(ticks, [f"10$^{x}$" for x in ticks])
    ax.set_xlim(all_values.min() - 0.15, all_values.max() + 0.15)
    ax.grid(axis="x", color="#DCE2E6", lw=0.7)
    ax.set_axisbelow(True)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    fig.savefig(output / "variant_age_violins.png", dpi=300)
    fig.savefig(output / "variant_age_violins.pdf")
    plt.close(fig)
    print(json.dumps(summary["input"], indent=2), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chromosomes", nargs="+", type=int, default=list(range(1, 23)))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    chromosomes = set(args.chromosomes)
    keys_by_file, input_stats = load_variants()
    all_keys = set().union(*keys_by_file.values())
    with tempfile.TemporaryDirectory() as tmp:
        lifted, lift_stats = liftover(all_keys, Path(tmp))
    matches, atlas_stats = atlas_matches(lifted, all_keys, chromosomes)
    save_outputs(keys_by_file, input_stats, lifted, matches, lift_stats, atlas_stats, args.output, chromosomes)


if __name__ == "__main__":
    main()
