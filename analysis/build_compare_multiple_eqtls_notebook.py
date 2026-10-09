"""Build or execute the self-contained R eQTL assembly notebook."""
import argparse
import json
import re
from pathlib import Path

from build_variant_age_notebook import notebook_client

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "figures_and_tables/compare_multiple_eqtls_shared_gene.ipynb"
SOURCE = ROOT / "analysis/compare_multiple_eqtls_shared_gene.R"


def cell(kind, text):
    out = {"cell_type": kind, "metadata": {}, "source": text.splitlines(True)}
    if kind == "code":
        out.update(execution_count=None, outputs=[])
    return out


def build():
    cells = [cell("markdown", """# Fine-mapped human, cattle, and pig eQTL annotations

Assemble every **existing fine-mapped variant–gene–tissue association** in the project's exports: **99,934 human + 153,031 cattle + 32,567 pig = 285,532 rows**. These are the existing high-confidence selections (human/pig PIP ≥0.9; cattle supplied selection without PIP), not every low-PIP credible-set member. Human/pig exports already select representative variants within signals; this notebook preserves their rows without redefining the signal selection. Retain all chromosomes and allele pairs, including indel reference anchors.

Run all cells in an **R kernel**. All R assembly functions are embedded below; no external R source file is needed at runtime. The companion sectioned R script is a reviewable/testable copy. All inputs are local: this notebook performs no downloads, O2 operations, or liftover jobs.

## Definitions and missingness

1. **Effect size:** original marginal regression `slope`, stored as `beta` and `abs_beta`. Preserve source allele order (`a1`, `a2`) and source slope sign. These are source-specific expression regression units, without cross-species rescaling or an assumed common effect-allele convention. Do not substitute stepwise, EUR, posterior-mean, or other-gene effects. Missing betas remain `NA`.
2. **Frequency:** tissue-specific minor allele frequency (`maf`). Human/cattle provide MAF; pig `af` is alternate-allele frequency, retained as `pig_alt_af`, with `maf=min(af,1-af)`. Frequency may be recovered from the same tissue/variant associated with another gene, after consistency checks. It is not necessarily the frequency of beta's effect allele.
3. **eGene TSS distance:** `pos − tss_pos` in the native assembly, with `abs_tss_distance_bp` also supplied. Its sign is genomic, not strand-relative upstream/downstream. The associated gene's TSS is used, never the nearest gene. Recover human endpoints from the published eGene table (gene_start on +, gene_end on −); pig endpoints come from `pos − tss_distance`. Agreeing same-gene/chromosome published endpoints can fill another tissue. Existing nonmissing distances must agree exactly.
4. **Colocalization distance:** nearest **recorded variant position** in the existing Figure 3/4 callsets, within the **same species, tissue, eGene, and chromosome**. Across all GWAS traits, take the minimum absolute distance. Overlap is 0; exactly 10,000 bp is included; farther/no eligible calls give literal `NA`. Retain existing callsets as-is, including their threshold conventions and coverage limitations. Multiple coloc rows/traits do not duplicate eQTL rows.
5. **Conservation:** final local hg38 Zoonomia `phyloP241wayBW` scores. Human uses native hg38; cattle/pig use the uniquely mapped homologous hg38 base from validated caches. Native builds are hg38, ARS-UCD1.2/bosTau9, and Sscrofa11.1/susScr11. TSS and coloc distances never use lifted coordinates. Missing mappings, ambiguous mappings, absent track scores, and human nonautosomal sites outside the extraction remain `NA`, with reason fields. Negative/zero phyloP scores are retained.
6. **Regulatory membership:** `promoter_proximal`, `enhancer_proximal`, `promoter_within`, and `enhancer_within` are TRUE/FALSE annotations of the native one-base variant anchor. Proximal means nearest occupied-base distance ≤500 bp inclusive (adjacency=1 bp); within means overlap with a zero-based, half-open annotated interval (distance=0). Each class is independent, so a variant can qualify for both. Intervals are pooled across tissues, not tissue-specific. A chromosome with no annotated intervals returns FALSE for that class; this describes the supplied annotations, not evidence of biological absence.

## Input file provenance

`C` is `~/comparative_colocalization/data`; `E` is `~/eqtl_selection/data`; `P` is this project. The generated `source_manifest.tsv` records absolute filenames, archive member names, sizes, and SHA-256 hashes.

| Data | Files and source columns |
|---|---|
| Association universe | `C/intermediate_data/snps_elements_enrichments/{heqtls,ceqtls,peqtls}_all_fm.tsv`: tissue, gene, native coordinates, alleles, PIP where available, cached tss_dist; cattle beta and maf |
| Human marginal beta/MAF | `E/gtex/hgtex/eqtls/GTEx_Analysis_v8_eQTL.tar`, members `GTEx_Analysis_v8_eQTL/{tissue}.v8.signif_variant_gene_pairs.txt.gz`: slope, maf, tss_distance |
| Human eGene TSS | Same tar, members `GTEx_Analysis_v8_eQTL/{tissue}.v8.egenes.txt.gz`: gene_id, gene_chr, gene_start, gene_end, strand |
| Pig beta/frequency/TSS | `E/gtex/pgtex/eqtls/PigGTEx_v0.significant_eQTL/{tissue}.cis_qtl_pairs.significant.txt.gz`: phenotype_id, variant_id, slope, af, tss_distance |
| Cattle independent verification | `C/gtex/cgtex/cGTEx/finemapping/fine_map_eQTL/cattle_eqtls.all.txt`: tissue, gene, snp, slope, maf, tss_dist |
| Colocalizations | `C/intermediate_data/snps_elements_enrichments/{henloc,cenloc,penloc}.tsv`: tissue, gene, chr, end (1-based reported variant position) |
| Promoter/enhancer membership | `C/intermediate_data/snps_elements_enrichments/{h,c,p}{pro,enh}.tsv`: native chr/start/end intervals; human EpiMap consensus, cattle Kern E4/E7, pig Pan E1/E6. Indexed nearest occupied-base distances handle overlapping and nested intervals. |
| Native-to-hg38 mapping | `P/notebook/results/all_species_enh_pro_eqtls/cache/mapped_sites.tsv.gz`: native/hg38 coordinates, mapping_status, mapping_strand. Its old embedded score columns are deliberately ignored. |
| Final phyloP | Same cache directory, `phylop_hg38.tsv`: exact hg38 chr/start/end, phylop, phylop_status; `input_manifest.json` and `phylop_manifest.json` verify provenance |

## Output and efficiency

Output: `notebook/results/compare_multiple_eqtls_shared_gene/fine_mapped_eqtls.tsv`. The association key is `(species, tissue, gene, variant)`. `pos=end` is 1-based; `start/end` are zero-based half-open BED anchors. Additional columns preserve PIP, cached/direct-source TSS distances, annotation sources/statuses, nearest coloc position (only within 10 kb), and hg38 mapping provenance. Cattle PIP and human/cattle pig_alt_af remain `NA` because those fields are unavailable/inapplicable.

Read compressed association tables once per tissue in bounded chunks, retain compact matching annotations, and cache them as RDS files keyed by source SHA-256, target keys, and pipeline version. Extract all needed human archive members in one pass to disposable task scratch space. Coloc searches use indexed predecessor/successor joins, not all-pairs expansion. Reruns validate sources and reuse compact caches. `annotation_qc.tsv`, `annotation_status_counts.tsv`, `validation.tsv`, `source_manifest.tsv`, `run_manifest.json`, and `sessionInfo.txt` accompany the TSV.
""")]
    for section in SOURCE.read_text().split("# %% ")[1:]:
        title, body = section.split("\n", 1)
        cells.extend([cell("markdown", "## " + title + "\n"), cell("code", body.strip() + "\n")])
    cells.extend([
        cell("markdown", "## Assemble and validate all associations\n\nThe first uncached run scans the local marginal tables. Subsequent runs reuse fingerprinted compact annotations. Verification checks source hashes, exact TSS agreement, all original cattle annotations, species-stratified brute-force coloc references, output row preservation, and a numeric TSV round trip.\n"),
        cell("code", "result <- run_assembly(pilot = FALSE)\nresult$summary\nresult$checks\n"),
        cell("markdown", "## Inspect coverage and recorded environment\n\nMissing betas are expected for fine-mapped associations absent from significant marginal-pair tables. These associations remain in the output, and MAF/TSS are recovered independently. Conservation coverage in livestock is conditional on alignability. The coverage table below counts association rows, not unique genomic sites.\n"),
        cell("code", "result$qc\nsessionInfo()\n"),
    ])
    for i, item in enumerate(cells):
        item["id"] = f"compare-eqtls-{i:02}"
    nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "R", "language": "R", "name": "ir"},
          "language_info": {"name": "R", "file_extension": ".r", "mimetype": "text/x-r-source", "pygments_lexer": "r"}},
          "nbformat": 4, "nbformat_minor": 5}
    NOTEBOOK.write_text(json.dumps(nb, indent=1) + "\n")
    print("Built:", NOTEBOOK)


def execute():
    import nbformat
    nb = nbformat.read(NOTEBOOK, as_version=4)
    client = notebook_client(nb, 1800)
    original_process = client.process_message

    def report_progress(msg, cell, cell_index):
        if msg.get("msg_type") == "stream":
            print(msg["content"].get("text", ""), end="", flush=True)
        return original_process(msg, cell, cell_index)

    client.process_message = report_progress
    try:
        client.execute()
    finally:
        nbformat.write(nb, NOTEBOOK)
    validate()
    print("Executed in a fresh R kernel:", NOTEBOOK)


def validate():
    import nbformat
    nb = nbformat.read(NOTEBOOK, as_version=4)
    nbformat.validate(nb)
    for item in nb.cells:
        if item.cell_type != "code":
            continue
        for output in item.outputs:
            if output.output_type == "error":
                raise RuntimeError(str(output))
            if output.output_type == "stream" and output.name == "stderr" and re.search(r"(?m)^Warning\b", output.text):
                raise RuntimeError(output.text)
    print("Notebook schema/output checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "execute", "validate"))
    args = parser.parse_args()
    {"build": build, "execute": execute, "validate": validate}[args.action]()
