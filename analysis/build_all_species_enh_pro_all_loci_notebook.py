"""Build/execute the fully local all-base conservation notebook."""
from pathlib import Path
import argparse
import sys
import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT/'figures_and_tables/all_species_enh_pro_all_loci.ipynb'


def build():
    md, code = nbformat.v4.new_markdown_cell, nbformat.v4.new_code_cell
    cells = [md('''# Conservation across all promoter and enhancer bases

Compare **all native autosomal bases within the annotated promoter/enhancer intervals**, regardless of whether they are eQTLs, for human, cattle, and pig. Each native base has unit weight within each class. Bases belonging to both classes enter both distributions. There are no 500-bp flanks. The earlier eQTL notebook is retained separately.

| Species | Native assembly | Regulatory annotation | phyloP coordinate |
|---|---|---|---|
| Human | GRCh38 / hg38 | EpiMap 18-state active promoter/enhancer consensus, coverage ≥41 | Native hg38 base |
| Cattle | ARS-UCD1.2 / bosTau9 | Kern et al. active promoter E4 / enhancer E7 | Unique exact-base hg38 homolog |
| Pig | Sscrofa11.1 / susScr11 | Pan et al. active promoter E1 / enhancer E6 | Unique exact-base hg38 homolog |

The six regulatory annotation unions are identical to the preceding eQTL analysis, with their source files and reconstruction recorded in `cache/annotation_provenance.json`. Coordinates are **zero-based, half-open**. Native autosomes 1–22, 1–29 and 1–18 are retained, respectively. For livestock, every native base is evaluated against all alignment blocks in the existing UCSC chains; gaps remain unmapped, multiple mappings are excluded, and reverse-strand coordinates are transformed exactly. A whole regulatory interval is never stretched across an alignment gap. Independent UCSC single-base liftOver samples and the prior overlapping-eQTL mappings validate this calculation.

Scores are the same **hg38 Zoonomia 241-mammal phyloP track** used previously. Livestock comparisons describe conservation among uniquely aligned human homologs, not lineage-specific scores. Native annotation coverage, cross-species mappability, and annotation definitions differ by species. Missing scores are never replaced by zero; negative scores (including −1) are retained.

All normal notebook execution is local. The complete extracted target scores, native per-base mappings/scores, original interval IDs, manifests, and per-interval summaries are retained under `notebook/results/all_species_enh_pro_all_loci/`. The project environment `.venv-enh-pro/` supplies Python; R requires the existing ggplot2 and jsonlite packages.
'''), code('''from pathlib import Path
import json, sys, subprocess
import numpy as np
import pandas as pd
from IPython.display import display, Image, Markdown

ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p/'analysis').is_dir() and (p/'figures_and_tables').is_dir())
sys.path.insert(0, str(ROOT/'analysis'))
import all_species_enh_pro_all_loci as analysis
OUTPUT = ROOT/'notebook/results/all_species_enh_pro_all_loci'
CACHE = OUTPUT/'cache'
RESULTS = OUTPUT/'results'
SPECIES = list(analysis.SPECIES)
REBUILD_SUMMARIES = False  # Recompute using local caches; never accesses O2.
if REBUILD_SUMMARIES:
    analysis.analyze()
'''), md('''## Input, mapping, and score audits

Native annotations are tissue-pooled unions; each base is counted once per class even when present in multiple tissues. The following coverage table separates native bases, uniquely mapped bases, and finite scored bases. A separate mapping-status audit includes all native union bases, without double-counting promoter/enhancer overlaps. Exact extracted-score and native-cache fingerprints support future verification.
'''), code('''inputs = json.loads((CACHE/'input_manifest.json').read_text())
scores = json.loads((CACHE/'score_manifest.json').read_text())
native = json.loads((CACHE/'native_score_manifest.json').read_text())
assert scores['targets_sha256'] == inputs['targets_sha256']
assert len(scores['chromosomes']) == 22
assert analysis.sha256(CACHE/'intervals.tsv.gz') == inputs['intervals_sha256']
for path, digest in inputs['input_sha256'].items():
    assert analysis.sha256(path) == digest, f'Changed input: {path}'
summary = pd.read_csv(RESULTS/'main_summary.tsv',sep='\\t')
intervals = pd.read_csv(RESULTS/'per_interval_summary.tsv.gz',sep='\\t')
freq = pd.read_csv(RESULTS/'score_frequencies.tsv.gz',sep='\\t')
assert len(summary) == 6 and not intervals.interval_id.duplicated().any()
assert (summary.native_bases>=summary.mapped_bases).all()
assert (summary.mapped_bases>=summary.scored_bases).all()
display(summary[['species','element','intervals','native_bases','mapped_bases','scored_bases',
                 'mapping_fraction','score_fraction_of_mapped']].round(4))
mapping = pd.read_csv(CACHE/'mapping_coverage.tsv',sep='\\t')
display(mapping.groupby(['species','mapping_status']).bases.sum().unstack(fill_value=0).reindex(SPECIES))
display(pd.DataFrame(scores['chromosomes'])[['chromosome','target_bases','scored_bases','missing_bases']])
print(f"Prior overlapping-eQTL exact score checks: {native['existing_eqtl_score_checks']:,}; discrepancies: 0.")
'''), md('''## Vertical split densities (R / ggplot2)

Promoter scores extend left and enhancer scores right from a **shared vertical edge**, with phyloP on the vertical axis. Human `firebrick1`, cattle `purple`, and pig `royalblue1` reproduce the project's eQTL colors; promoter outlines are solid and enhancer outlines dashed.

The primary view spans phyloP −4 to 4, while **all finite scores contribute to the density**, without truncation, sampling, or renormalization of the visible portion. Integer counts at each distinct source score are a lossless representation of the observations. Each species uses a shared Gaussian bandwidth equivalent to R `bw.nrd0` on the scored unique native union bases. Each group integrates to one; all six groups share a density-width scale. Bandwidths reflect the much larger base counts in this analysis, and are not fixed to the earlier eQTL bandwidths. Counts label scored native bases.
'''), code('''subprocess.run(['Rscript',str(ROOT/'analysis/plot_all_species_enh_pro_all_loci.R'),str(RESULTS)],check=True)
display(Image(filename=str(RESULTS/'density_plots/phylop_split_density.png'),width=1100))
'''), md('''### Full score range

This companion view includes all observed values and Gaussian tails using the same density estimates.
'''), code('''display(Image(filename=str(RESULTS/'density_plots/phylop_split_density_full_range.png'),width=1100))
'''), md('''## Category summary tables

Both **3 × 2 tables** use all finite scores, including values outside the central plot. The proportion denominator is scored native bases in that category. These are base-weighted summaries: a longer interval contributes more bases. Missing/unmapped bases are excluded from score calculations, and their counts remain in the coverage tables. Per-interval summaries below support analyses that instead weight each regulatory locus equally.
'''), code('''for label, metric, filename in [
    ('Mean phyloP score','mean_phylop','mean_phylop_by_category.tsv'),
    ('Proportion with phyloP ≥ 2.27','proportion_ge_2_27','proportion_phylop_ge_2_27_by_category.tsv')]:
    table = summary.pivot(index='species',columns='element',values=metric).reindex(
        index=SPECIES,columns=['Promoter','Enhancer'])
    saved = pd.read_csv(RESULTS/filename,sep='\\t',index_col=0).reindex(index=SPECIES,columns=['Promoter','Enhancer'])
    assert np.allclose(table,saved,rtol=0,atol=1e-14)
    display(Markdown(f'**{label}**'))
    display(table.round(4))
'''), md('''## Empirical distributions and descriptive effect sizes

The ECDF uses exact cumulative base counts at each score and does not depend on smoothing. Median difference is promoter minus enhancer. Rank probability assigns half weight to ties; KS distance is the largest ECDF separation. These are descriptive comparisons. Linked bases and shared membership preclude treating all base observations as independent replicates for conventional P values.
'''), code('''import matplotlib.pyplot as plt
fig, axes = plt.subplots(1,3,figsize=(11,3.5),sharex=True,sharey=True,layout='constrained')
for ax, sp in zip(axes,SPECIES):
    for element,color,style in [('Promoter','#262626','-'),('Enhancer','#d98200','--')]:
        part = freq.loc[freq.species.eq(sp)&freq.element.eq(element)].sort_values('phylop')
        ax.step(part.phylop,part.bases.cumsum()/part.bases.sum(),where='post',label=element,color=color,linestyle=style)
    ax.set(title=sp,xlabel='Mammalian phyloP')
axes[0].set_ylabel('Empirical cumulative probability')
axes[-1].legend(frameon=False)
fig.savefig(RESULTS/'phylop_ecdf.png',dpi=300)
fig.savefig(RESULTS/'phylop_ecdf.pdf')
plt.close(fig)
display(Image(filename=str(RESULTS/'phylop_ecdf.png'),width=1100))
comparison = pd.read_csv(RESULTS/'main_comparison.tsv',sep='\\t').set_index('species').reindex(SPECIES)
display(comparison.round(4))
'''), md('''## Reusable per-locus and per-base records

Here a **locus** is one interval in the existing merged promoter/enhancer annotation union, with a stable `interval_id`; it is not an eQTL, gene, or original tissue-specific annotation. `per_interval_summary.tsv.gz` contains every interval, including intervals with no usable score. Columns include native/mapped/scored base counts, separate loss counts, mean/max/min/median phyloP, and the count/proportion with phyloP ≥2.27. Means, maxima, and medians use finite scored bases only; empty intervals retain missing score summaries.

For arbitrary later statistics or subregions, each `cache/{Species}_{chr}_native_scores.npz` preserves every native union base, exact hg38 mapping, orientation, mapping status, and float64 phyloP. Separate mapping NPZs and sorted hg38 target score NPYs preserve the extraction stages. BED4 extraction files retain original source decimals. No random subsampling or score rounding is used. The cache README documents schemas and local retrieval.

The example below loads one entire interval, including missing/unmapped bases, and independently checks its saved mean and maximum. The helper reads local files only. Change `interval_id` or use the native chromosome arrays for other queries; no O2 access is required.
'''), code('''display(intervals.head(6))
example = intervals.loc[intervals.scored_bases.gt(0)].iloc[0]
interval_id = example.interval_id
bases = analysis.load_interval_scores(interval_id)
assert len(bases) == example.native_bases
assert bases.phylop.count() == example.scored_bases
assert np.isclose(bases.phylop.mean(),example.mean_phylop)
assert np.isclose(bases.phylop.max(),example.max_phylop)
display(Markdown(f'**Example locus: `{interval_id}`**'))
display(bases.head(10))
print('Mean:',bases.phylop.mean(),'Maximum:',bases.phylop.max())
'''), md('''## Findings and reproducibility

Interpret promoter/enhancer differences within species, with explicit attention to mapping coverage. This is a base-weighted background conservation comparison; it does not isolate selection on eQTL alleles or show that regulatory class causes conservation differences. Annotation definitions/tissue coverage and alignability can affect the comparisons. The exact-score frequencies and native base caches permit later locus-weighted summaries, threshold changes, subregion analyses, and maxima without re-extracting the O2 track.
'''), code('''for sp in SPECIES:
    r = comparison.loc[sp]
    display(Markdown(f"**{sp}:** promoter-minus-enhancer median phyloP = {r.median_difference:.3f}; "
        f"P(promoter > enhancer), with half-weight ties = {r.probability_promoter_higher:.3f}."))
import importlib.metadata, platform
run = {'python':sys.version,'platform':platform.platform(),
       'packages':{p:importlib.metadata.version(p) for p in ['numpy','pandas','matplotlib','nbformat','nbclient']},
       'selection':'All native autosomal bases within the annotated intervals; no eQTL selection or flanks',
       'input_manifest_sha256':analysis.sha256(CACHE/'input_manifest.json'),
       'score_manifest_sha256':analysis.sha256(CACHE/'score_manifest.json'),
       'native_score_manifest_sha256':analysis.sha256(CACHE/'native_score_manifest.json'),
       'analysis_script_sha256':analysis.sha256(ROOT/'analysis/all_species_enh_pro_all_loci.py'),
       'R_script_sha256':analysis.sha256(ROOT/'analysis/plot_all_species_enh_pro_all_loci.R')}
(RESULTS/'run_manifest.json').write_text(json.dumps(run,indent=2)+'\\n')
display(run)
''')]
    notebook = nbformat.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    nbformat.write(notebook,NOTEBOOK)


def execute():
    class LocalPythonClient(NotebookClient):
        def create_kernel_manager(self):
            km=super().create_kernel_manager()
            km.kernel_spec.argv[0]=sys.executable
            km.transport='ipc'
            return km
    notebook=nbformat.read(NOTEBOOK,as_version=4)
    client=LocalPythonClient(notebook,timeout=1800,kernel_name='python3',resources={'metadata':{'path':str(ROOT)}})
    client.execute()
    nbformat.validate(notebook)
    for cell in notebook.cells:
        for output in cell.get('outputs',[]):
            assert output.output_type!='error'
            if output.output_type=='stream' and output.name=='stderr':
                assert 'Warning' not in output.text,output.text
    nbformat.write(notebook,NOTEBOOK)
    print('Executed and validated:',NOTEBOOK)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['build','execute'])
    args=parser.parse_args()
    globals()[args.mode]()
