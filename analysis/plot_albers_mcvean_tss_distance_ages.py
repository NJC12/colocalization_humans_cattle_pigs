#!/usr/bin/env python3
"""Plot GEVA ages for eQTL variants stratified by absolute TSS distance."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INPUT = Path("/Users/noah/comparative_colocalization/data/intermediate_data/snps_elements_enrichments")
OUTPUT = Path("notebook/results/albers_mcvean_2020_variant_ages")
MATCHES = OUTPUT / "matched_variants.tsv"
FILES = ("heqtls.tsv", "heqtls_all_fm.tsv")
BINS = ("<1k", "1k–10k", "10k–100k", "100k+")
COLORS = ("#4B9B86", "#82C4AF")


def get_bin(distance: pd.Series) -> pd.Series:
    absolute = distance.abs()
    values = np.select(
        [absolute < 1000, absolute < 10000, absolute < 100000, absolute >= 100000],
        BINS,
        default="",
    )
    return pd.Series(values, index=distance.index).replace("", pd.NA)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    atlas = pd.read_csv(MATCHES, sep="\t", low_memory=False)
    atlas = atlas.loc[atlas.status.eq("matched") & atlas.file.isin(FILES),
                      ["file", "hg38_chrom", "hg38_pos", "alleles", "age_median_joint_generations"]]
    assert not atlas.duplicated(["file", "hg38_chrom", "hg38_pos", "alleles"]).any()
    results = []
    summary = {"method": "Unique variant within each absolute tss_dist bin; variants may occur in multiple bins.",
               "age": "Atlas AgeMedian_Jnt, generations; hg38 to GRCh37 liftover and allele matching inherited from matched_variants.tsv",
               "bin_boundaries_bp": [0, 1000, 10000, 100000, None], "files": {}}
    for filename in FILES:
        frame = pd.read_csv(INPUT / filename, sep="\t", usecols=["chr", "end", "a1", "a2", "tss_dist"])
        frame["alleles"] = ["".join(sorted((str(a), str(b)))) for a, b in zip(frame.a1, frame.a2)]
        frame["abs_tss_dist_bp"] = pd.to_numeric(frame.tss_dist, errors="coerce").abs()
        frame["distance_bin"] = get_bin(frame["abs_tss_dist_bp"])
        frame = frame.loc[frame.distance_bin.notna(), ["chr", "end", "alleles", "abs_tss_dist_bp", "distance_bin"]]
        matched = frame.merge(atlas.loc[atlas.file.eq(filename)],
                              left_on=["chr", "end", "alleles"],
                              right_on=["hg38_chrom", "hg38_pos", "alleles"],
                              how="inner", validate="many_to_one")
        matched = (matched.groupby(["file", "chr", "end", "alleles", "distance_bin"], as_index=False)
                   .agg(abs_tss_dist_bp=("abs_tss_dist_bp", "min"),
                        age_median_joint_generations=("age_median_joint_generations", "first")))
        results.append(matched)
        with_distance = matched[["chr", "end", "alleles"]].drop_duplicates().shape[0]
        total_matched = int(atlas.file.eq(filename).sum())
        multi_bin = int(matched.groupby(["chr", "end", "alleles"]).distance_bin.nunique().gt(1).sum())
        file_summary = {"matched_unique_variants": total_matched,
                        "matched_variants_with_tss_dist": with_distance,
                        "matched_variants_without_tss_dist": total_matched - with_distance,
                        "matched_variants_in_multiple_bins": multi_bin,
                        "bins": {}}
        for label in BINS:
            ages = matched.loc[matched.distance_bin.eq(label), "age_median_joint_generations"].to_numpy()
            if len(ages) == 0:
                raise RuntimeError(f"No matched ages in {filename}: {label}")
            file_summary["bins"][label] = {
                "n_unique_variants": len(ages),
                "median_age_generations": float(np.median(ages)),
                "q1_age_generations": float(np.percentile(ages, 25)),
                "q3_age_generations": float(np.percentile(ages, 75)),
            }
        summary["files"][filename] = file_summary
    data = pd.concat(results, ignore_index=True)
    data.to_csv(OUTPUT / "tss_distance_binned_variants.tsv", sep="\t", index=False)
    summary["identical_binned_variant_age_sets"] = (
        data.loc[data.file.eq(FILES[0]), ["chr", "end", "alleles", "distance_bin", "age_median_joint_generations"]]
        .sort_values(["chr", "end", "alleles", "distance_bin"]).reset_index(drop=True).equals(
        data.loc[data.file.eq(FILES[1]), ["chr", "end", "alleles", "distance_bin", "age_median_joint_generations"]]
        .sort_values(["chr", "end", "alleles", "distance_bin"]).reset_index(drop=True)))
    (OUTPUT / "tss_distance_binned_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharex=True, sharey=True, layout="constrained")
    positions = np.arange(4)[::-1] + 1
    all_log_ages = np.log10(data.age_median_joint_generations.to_numpy())
    for ax, filename, color in zip(axes, FILES, COLORS):
        subset = data.loc[data.file.eq(filename)]
        distributions = [np.log10(subset.loc[subset.distance_bin.eq(label),
                                             "age_median_joint_generations"].to_numpy()) for label in BINS]
        violins = ax.violinplot(distributions, positions=positions, vert=False, widths=0.78,
                                showmeans=False, showmedians=False, showextrema=False)
        for body in violins["bodies"]:
            body.set_facecolor(color)
            body.set_edgecolor("#344455")
            body.set_linewidth(0.6)
            body.set_alpha(0.85)
        for y, values in zip(positions, distributions):
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            ax.plot([q1, q3], [y, y], color="#172B3A", lw=4, solid_capstyle="round", zorder=3)
            ax.plot(median, y, "o", color="white", mec="#172B3A", mew=0.7, ms=4, zorder=4)
        labels = [f"{label}  (n={summary['files'][filename]['bins'][label]['n_unique_variants']:,})"
                  for label in BINS]
        ax.set_yticks(positions, labels)
        ax.set_title(filename.removesuffix(".tsv"), fontsize=12)
        ax.grid(axis="x", color="#DCE2E6", lw=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
    lo = max(0, int(np.floor(all_log_ages.min())))
    hi = int(np.ceil(all_log_ages.max()))
    for ax in axes:
        ax.set_xticks(np.arange(lo, hi + 1), [f"10$^{x}$" for x in range(lo, hi + 1)])
        ax.set_xlim(all_log_ages.min() - 0.1, all_log_ages.max() + 0.1)
        ax.set_xlabel("Estimated alternate allele age (generations; log scale)")
    axes[0].set_ylabel("Absolute TSS distance (bp)")
    fig.savefig(OUTPUT / "tss_distance_binned_age_violins.png", dpi=300)
    fig.savefig(OUTPUT / "tss_distance_binned_age_violins.pdf")
    plt.close(fig)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
