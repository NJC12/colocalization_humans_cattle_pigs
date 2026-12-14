"""Render exact empirical PhyloP distributions and native-site coverage."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

from summarize import read_tsv

COLORS = {"human": "#ff3030", "cattle": "#a020f0", "pig": "#4876ff"}
LINE_STYLES = {"human": "-", "cattle": "--", "pig": ":"}
POPULATIONS = {"all_unique": "Unique hg38 mappings", "reciprocal": "Reciprocal across all three genomes"}


def save(figure, path):
    for extension in ("png", "pdf"):
        figure.savefig(path.with_suffix(f".{extension}"), dpi=300, facecolor="white")
    plt.close(figure)


def report(root):
    results = root / "derived/results"
    frequencies = read_tsv(results / "score_frequencies.tsv")
    mapping = {row["species"]: row for row in read_tsv(results / "mapping_summary.tsv")}
    coverage = {(row["species"], row["population"]): row for row in read_tsv(results / "score_coverage.tsv")}
    domain = [float(row["phylop"]) for row in frequencies]
    span = max(max(domain) - min(domain), 1)
    lower, upper = min(domain) - 0.02 * span, max(domain) + 0.02 * span
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharex=True, sharey=True, layout="constrained")
    for panel, (population, label) in zip(axes, POPULATIONS.items()):
        for species, color in COLORS.items():
            part = sorted((float(row["phylop"]), int(row["sites"])) for row in frequencies
                          if row["species"] == species and row["population"] == population)
            x, counts = np.asarray(part).T
            scored = int(counts.sum())
            panel.step(np.r_[lower, x, upper], np.r_[0, counts.cumsum() / scored, 1], where="post", color=color,
                       linestyle=LINE_STYLES[species], linewidth=1.6, label=f"{species.title()} ({scored:,})")
        panel.set_title(label)
        panel.set_xlabel("hg38 Zoonomia PhyloP")
        panel.set_xlim(lower, upper)
        panel.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        panel.spines[["right", "top"]].set_visible(False)
        panel.legend(loc="lower right", fontsize=8, frameon=False)
    axes[0].set_ylabel("Scored native sites at or below value")
    save(figure, results / "phylop_distributions")

    figure, axes = plt.subplots(2, 1, figsize=(8.5, 5.4), sharex=True, layout="constrained")
    for panel, (population, label) in zip(axes, POPULATIONS.items()):
        for y, species in enumerate(COLORS):
            counts = mapping[species]
            native = int(counts["native_common_sites"])
            scores = coverage[species, population]
            segments = [("Scored", int(scores["scored"]), "#306a75"),
                        ("Mapped, score missing", int(scores["missing_score"]), "#b6d6d3")]
            if population == "reciprocal":
                segments.append(("Unique, reciprocity failed", int(counts["unique_but_nonreciprocal"]), "#dbab68"))
            segments.extend([
                ("No hg38 chain mapping", int(counts["unmapped"]), "#bfc5ca"),
                ("Multiple hg38 mappings", int(counts["multiple_mappings"]), "#827893"),
                ("Mapped outside hg38 autosomes", int(counts["target_non_autosomal"]), "#52616d"),
            ])
            left = 0
            for name, n, color in segments:
                panel.barh(y, n / native, left=left, height=0.65, color=color, label=name if y == 0 else None)
                left += n / native
            assert np.isclose(left, 1.0)
        panel.set_title(label, loc="left")
        panel.set_yticks(range(len(COLORS)), [f"{sp.title()} ({int(mapping[sp]['native_common_sites']):,})" for sp in COLORS])
        panel.invert_yaxis()
        panel.spines[["right", "top", "left"]].set_visible(False)
        panel.tick_params(axis="y", length=0)
        panel.set_xlim(0, 1)
    axes[-1].xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes[-1].set_xlabel("Share of native common SNP sites")
    axes[-1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.40), ncol=3, frameon=False, fontsize=8)
    save(figure, results / "mapping_and_score_coverage")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    report(parser.parse_args().root)
