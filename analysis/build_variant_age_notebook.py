#!/usr/bin/env python3
"""Build the self-contained R notebook from the sectioned, testable R source."""
import argparse
import json
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "figures_and_tables/variant_age_plots.ipynb"


def notebook_client(nb, timeout):
    from nbclient import NotebookClient

    class InstalledRClient(NotebookClient):
        def create_kernel_manager(self):
            manager = super().create_kernel_manager()
            r_binary = shutil.which("R")
            if not r_binary:
                raise RuntimeError("R must be installed and on PATH.")
            # The user's registered ir spec references a removed conda environment.
            # Override only this manager, using installed R and its IRkernel package.
            manager.kernel_spec.argv[0] = str(Path(r_binary).resolve())
            print("Using installed R:", manager.kernel_spec.argv[0])
            return manager

    return InstalledRClient(nb, timeout=timeout, kernel_name="ir",
                            resources={"metadata": {"path": str(ROOT)}})


def markdown(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.splitlines(True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [], "source": text.splitlines(True)}


def build():
    cells = [markdown("""# Human variant ages by phyloP

Compare the ages of fine-mapped GWAS, fine-mapped eQTL, and colocalizing SNVs, with optional stratification by mammalian conservation. Every log-age plot is followed immediately by its linear-age counterpart. Additional sections compare three phyloP strata and jointly stratify by phyloP and absolute TSS distance.

Run all cells in an **R** kernel. Edit the parameters below to change cutoffs; `phylop_cutoffs <- NULL` disables stratification. The default renders unstratified figures and panels for **phyloP ≤ 2.27** and **phyloP > 2.27**. Missing phyloP scores remain in unstratified figures and are counted but omitted from stratified panels.

The supplied executor selects the installed R executable at runtime. From the project root, execute this notebook with `uv run --no-project --with nbclient --with nbformat python analysis/build_variant_age_notebook.py execute`. This runs the saved notebook, including any parameter edits made here; it does not rebuild it from the companion R source.

The two eQTL inputs have identical unique SNV sets, so only fine-mapped eQTLs are displayed. The plotted GWAS input is `hgwas_all_fm.tsv`. Colors match the human palette in `figures3and4.ipynb`: GWAS `lightpink1`, eQTL `firebrick1`, and coloc `firebrick4`. These comparisons are descriptive: sets can share variants.
""")]
    source = (ROOT / "analysis/variant_age_plots.R").read_text()
    for section in source.split("# %% ")[1:]:
        title, body = section.split("\n", 1)
        cells.extend([markdown("## " + title + "\n"), code(body.strip() + "\n")])
    cells.extend([
        markdown("""## Load and audit the inputs

Input intervals and phyloP scores use **GRCh38/hg38, zero-based half-open BED coordinates**. Ages come from **GRCh37/hg19** and are attached through the existing unique liftover and strand-adjusted allele matches. No hg38 coordinate is directly compared with an hg19 Atlas position. The age field is `AgeMedian_Jnt` in generations; Atlas panel priority is Combined, TGP, then SGDP.

The cache contains one score/status for every eligible site in the human input union. Exact keys and SHA-256 fingerprints are checked before plotting. The local historical phyloP table is compared with the new O2 extraction. The [UCSC hg38 Zoonomia track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons241way) identifies the 241-mammal score source; sampled O2 and local values matched the hg38 API exactly.
"""),
        code("data <- load_age_data(input_dir, age_cache, age_summary_path, cache_dir)\ndata$coverage\ncat('Omitted identical sets:', paste(data$dropped, collapse = ', '), '\\n')\ncat('Concordant historical phyloP sites:', data$local_concordance_sites, '\\n')\n"),
        markdown("""## Render the figures and export source data

Every figure appears twice: **log age**, followed directly below by **linear age**. Violins use Gaussian kernel densities of log10 age or raw age in generations, respectively, scaled to equal maximum width. White dots mark medians and dark bars show interquartile ranges computed on the corresponding scale. Both versions use the same variants, bins, and colors. The linear axes begin at zero and include the full age range; axis limits are shared across panels and figure families within each scale. Each variant contributes once per set; sample counts are shown for every panel, including empty groups.

TSS bins are `[0,1,000)`, `[1,000,10,000)`, `[10,000,100,000)`, and `[100,000,∞)` bp. A variant can occur in multiple TSS bins when it is associated with multiple genes, but is counted once within each bin. Missing TSS distances are reported separately.

Inline previews display the exported PNGs directly, preserving Unicode labels and matching the saved figures.
"""),
        code("results <- run_variant_age_plots(data, cutoffs = phylop_cutoffs, include_unstratified = include_unstratified, output_dir = output_dir)\nresults$summary$age_distributions\nresults$summary$tss_coverage\n"),
        code("display_figures <- function(results) {\n  for (name in names(results$figures)) {\n    cat(name, '\\n')\n    figure <- results$figures[[name]]\n    IRdisplay::display_png(file = file.path(output_dir, paste0(name, '.png')),\n      width = round(figure$width * 110), height = round(figure$height * 110))\n  }\n}\ndisplay_figures(results)\n"),
        markdown("""## Three phyloP bins

Compare **phyloP < 0**, **0 ≤ phyloP ≤ 2.27**, and **phyloP > 2.27**. Zero belongs to the middle bin and 2.27 belongs to the middle bin. This section produces both the variant-set comparison and fine-mapped eQTL TSS-distance figure. For other cutoff vectors, boundaries are right-closed except zero, which belongs to the nonnegative bin.
"""),
        code("three_bin_results <- run_variant_age_plots(data, cutoffs = c(0, 2.27), include_unstratified = FALSE, output_dir = output_dir)\nthree_bin_results$summary$age_distributions\ndisplay_figures(three_bin_results)\n"),
        markdown("""## Ages by TSS distance across variant sets

Compare the age distributions of **fine-mapped GWAS**, **fine-mapped eQTL**, and **colocalizing** variants within each absolute TSS-distance bin: **<1k**, **1k–10k**, and **10k+** bp. The intervals are `[0,1,000)`, `[1,000,10,000)`, and `[10,000,∞)` bp; exactly 1,000 and 10,000 bp enter the next bin. These panels pool all phyloP values, including variants without a phyloP score.

Distances use each input's `tss_dist`: nearest-TSS distance for GWAS and associated-gene TSS distance for eQTL and colocalizing records. A variant contributes once per set per distance bin and can occur in multiple bins through different genes. Missing TSS distances are excluded and counted in the coverage table. Log-age and linear-age versions use the same variants, colors, and shared age limits as the other figures.
"""),
        code("tss_results <- run_tss_variant_age_plots(data, output_dir = output_dir)\ntss_results$summary$coverage\ntss_results$summary$age_distributions\ndisplay_figures(tss_results)\n"),
        markdown("""## Mean absolute TSS distance by variant age

These violins compare **fine-mapped GWAS**, **fine-mapped eQTL**, and **colocalizing** variants within age bins **<1,000**, **1,000–<10,000**, and **≥10,000 generations**. Change `age_cutoffs_generations` below to adjust the bins; boundaries belong to the older bin.

Each variant contributes one arithmetic mean absolute TSS distance across its unique gene/TSS associations within its category. Repeated tissue or trait records for the same variant/gene/distance do not add weight. GWAS distances refer to the nearest TSS; eQTL and colocalizing distances refer to associated genes. Missing distances are excluded, and variants without any usable distance are counted in the coverage table. No phyloP filtering is applied.

White circles mark medians, dark bars show interquartile ranges, and **gold diamonds mark category/bin arithmetic means** of the per-variant distances. The log-distance plot uses `log10(1 + distance in bp)` so zero distances remain included; its linear-distance counterpart follows immediately below. Both plots include the full distance range and identical variants.
"""),
        code("age_cutoffs_generations <- c(1000, 10000)\nage_tss_results <- run_age_stratified_tss_plots(data, age_cutoffs = age_cutoffs_generations, output_dir = output_dir)\nage_tss_results$summary$coverage\nage_tss_results$summary$distance_distributions\ndisplay_figures(age_tss_results)\n"),
        markdown("""## Ages by promoter and enhancer proximity

Compare the ages of **fine-mapped GWAS**, **fine-mapped eQTL**, and **colocalizing** variants in three panels: **promoter proximal**, **enhancer proximal**, and **neither**. Proximal means absolute distance **≤500 bp**, including variants overlapping an annotated element and those exactly 500 bp away. Distances use the inputs' `pro_dist` and `enh_dist`, referring to annotated regulatory elements rather than a gene's TSS. For repeated records, use the minimum finite absolute distance per variant and element class.

A variant near both promoters and enhancers contributes once to each proximal panel, following the existing regulatory-element comparison convention. “Neither” requires both distances to be known and greater than 500 bp. Missing distances do not establish absence of proximity: known proximal memberships are retained, and otherwise unclassifiable variants are omitted and counted in the coverage table. No phyloP filtering is applied.

The log-age violin plot is followed by its linear-age counterpart, with the established category colors, white median dots, dark interquartile bars, sample counts, and shared full-range age limits.
"""),
        code("regulatory_results <- run_regulatory_variant_age_plots(data, proximity_bp = 500, output_dir = output_dir)\nregulatory_results$summary$coverage\nregulatory_results$summary$age_distributions\ndisplay_figures(regulatory_results)\n"),
        markdown("""## Joint phyloP and TSS-distance bins

Compare all three variant sets in six panels: phyloP **≤2.27** or **>2.27**, crossed with absolute TSS distances **<1k**, **1k–10k**, and **10k+** bp. Distances of exactly 1,000 or 10,000 bp enter the next bin. There is no 100k boundary in this section.

Distances use each input's `tss_dist`: nearest-TSS distance for GWAS and associated-gene TSS distance for eQTL and colocalizing records. A variant contributes once per set per distance bin and may occur in several bins through different genes. Missing TSS distances and missing phyloP scores are excluded and reported in the coverage table. All panels share the age limits of the other figures.
"""),
        code("joint_results <- run_joint_variant_age_plots(data, output_dir = output_dir)\njoint_results$summary$coverage\njoint_results$summary$age_distributions\ndisplay_figures(joint_results)\n"),
        markdown("""## Rebuilding the annotation cache

Normal reruns read the small local cache and do not contact O2. To refresh upstream inputs:

1. Regenerate allele-aware ages with `analysis/plot_albers_mcvean_variant_ages.py` if the eligible SNV sets change.
2. Run `analysis/prepare_variant_age_phylop.py prepare` with the input directory, age TSV, and output directory. This creates the union BED and input fingerprints.
3. Transfer that BED plus the extractor and `analysis/extract_variant_age_phylop.sbatch` through `o2-rsync`; adjust the task scratch path if needed. Check the bridge/shared connection before using O2. Reuse a healthy master; use bridge RPC where available and sequential `o2-ssh`/`o2-rsync` calls otherwise. Do not open fresh SSH connections per chromosome.
4. Pilot chromosome 22, then run the remaining autosomes with at most four concurrent jobs. The supplied SLURM script uses a container with read-only access to the specified source track. It streams source files without downloading the genome-wide collection.
5. Transfer the small chromosome TSV/JSON files and run the extractor's `combine` command. The combined manifest verifies target and output fingerprints. The notebook refuses stale input/cache combinations.

PNG/PDF figures, per-variant source tables, coverage, medians/quartiles, cutoff settings, extraction provenance, and R session information are saved under `notebook/results/variant_age_plots/`. Configuration-specific filenames distinguish cutoff choices; linear-age figures add `_linear` to the filename. The paired figures share one source table and summary. The companion R source is embedded here; the notebook does not source it at runtime.
"""), code("sessionInfo()\n")
    ])
    for i, cell in enumerate(cells):
        cell["id"] = f"variant-age-{i:02}"
    nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "R", "language": "R", "name": "ir"},
        "language_info": {"name": "R", "file_extension": ".r", "mimetype": "text/x-r-source", "pygments_lexer": "r"}},
        "nbformat": 4, "nbformat_minor": 5}
    NOTEBOOK.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n")
    print(NOTEBOOK)


def check_outputs(nb):
    outputs = [out for cell in nb.cells if cell.cell_type == "code" for out in cell.outputs]
    errors = [out for out in outputs if out.output_type == "error"]
    warnings = [out.text for out in outputs if out.output_type == "stream"
                and out.name == "stderr" and re.search(r"(?m)^Warning\b", out.text)]
    if errors:
        raise RuntimeError(errors)
    if warnings:
        raise RuntimeError("Notebook emitted R warnings:\n" + "\n".join(warnings))


def execute():
    import nbformat
    nb = nbformat.read(NOTEBOOK, as_version=4)
    notebook_client(nb, 600).execute()
    nbformat.write(nb, NOTEBOOK)
    check_outputs(nb)
    print("Executed fresh R kernel without errors or warnings:", NOTEBOOK)


def validate():
    import nbformat
    from jupyter_client.kernelspec import KernelSpecManager
    nb = nbformat.read(NOTEBOOK, as_version=4)
    nbformat.validate(nb)
    check_outputs(nb)
    kernel = KernelSpecManager().get_kernel_spec("ir")
    print("Valid notebook schema; R kernel:", kernel.argv[0])


def check_runtime():
    import nbformat
    nb = nbformat.read(NOTEBOOK, as_version=4)
    definition_count = (ROOT / "analysis/variant_age_plots.R").read_text().count("# %% ")
    definitions = [cell for cell in nb.cells if cell.cell_type == "code"][:definition_count]
    smoke = nbformat.v4.new_notebook(cells=definitions + [nbformat.v4.new_code_cell(
        'stopifnot(capabilities("cairo")); print(R.version.string); '
        'print(sapply(c("data.table", "ggplot2", "jsonlite"), function(p) as.character(packageVersion(p))))')])
    notebook_client(smoke, 120).execute()
    for cell in smoke.cells:
        for output in cell.outputs:
            if output.output_type == "stream":
                print(output.text, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "execute", "validate", "check-runtime"))
    args = parser.parse_args()
    {"build": build, "execute": execute, "validate": validate, "check-runtime": check_runtime}[args.action]()
