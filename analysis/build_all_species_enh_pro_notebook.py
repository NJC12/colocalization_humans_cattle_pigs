"""Build and execute the requested notebook without changing global kernels."""
from pathlib import Path
import argparse
import json
import sys
import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / 'figures_and_tables/all_species_enh_pro_eqtls.ipynb'


def build():
    md, code = nbformat.v4.new_markdown_cell, nbformat.v4.new_code_cell
    source = (ROOT / 'analysis/all_species_enh_pro_eqtls.py').read_text().split("if __name__ == '__main__':")[0]
    cells = [md('''# Promoter- and enhancer-proximal eQTLs across species

Compare mammalian phyloP distributions for fine-mapped eQTL sites within **500 bp** of a promoter or enhancer, separately for human, cattle, and pig. Each genomic site contributes once per species and element class across genes and tissues. A site near both classes enters both main distributions; an exclusive-group sensitivity analysis removes such sites from both groups.

Run all cells in a **Python 3** kernel with NumPy, pandas, SciPy, matplotlib, and IPython. The pinned environment is specified in `analysis/all_species_enh_pro_requirements.txt`. From the project root, the prepared environment can execute the saved notebook with `.venv-enh-pro/bin/python analysis/build_all_species_enh_pro_notebook.py execute`. The executor preserves notebook parameter edits and uses its own Python executable without installing a global kernel.

## Coordinate and source contract

| Species | eQTL and regulatory-element assembly | Regulatory annotations | phyloP lookup |
|---|---|---|---|
| Human | GRCh38 / hg38 | EpiMap 18-state active promoters/enhancers, cached project consensus (coverage ≥41) | Native hg38 site |
| Cattle | ARS-UCD1.2 / bosTau9 | Kern et al., active promoter E4 / enhancer E7 across tissues | Single-base bosTau9 → hg38 chain |
| Pig | Sscrofa11.1 / susScr11 | Pan et al., active promoter E1 / enhancer E6 across tissues | Single-base susScr11 → hg38 chain |

The eQTL inputs are `heqtls_all_fm.tsv`, `ceqtls_all_fm.tsv`, and `peqtls_all_fm.tsv` in the comparative-colocalization project. These retain the project's high-confidence fine-mapped selection (human/pig PIP ≥0.9; cattle preselected fine-mapped export, without a PIP column). They are not all nominally significant eQTLs. Exact file hashes and input counts are recorded. Annotation definitions and tissue coverage differ by species, so the analysis emphasizes **within-species** comparisons.

Native eQTL sites and the cached regulatory intervals use **zero-based, half-open BED** coordinates. Proximity is the shortest distance between occupied bases: overlap is 0, immediate adjacency is 1, and distance exactly 500 is included. Distances are recomputed in the native assembly and checked against the cached absolute distances. This is distance to an annotated interval, not distance to the target gene's TSS; annotations are pooled across tissues.

The mammalian scores come from the **hg38 Zoonomia 241-genome phyloP track**. Livestock scores describe conservation at the homologous human-mapped base, rather than a lineage-specific selection statistic. Native autosomes are retained (22 human, 29 cattle, 18 pig); livestock mappings to human non-autosomal sequence, failed mappings, and multiple mappings are reported and excluded from score comparisons. No missing score is replaced with zero.

The local source notebooks and cattle annotation README establish the cached inputs' provenance. External assembly/track references: [Kern et al.](https://doi.org/10.1038/s41467-021-22100-8), [Pan et al.](https://doi.org/10.1038/s41467-021-26153-7), [CattleGTEx](https://doi.org/10.1038/s41588-022-01153-5), and [UCSC Zoonomia](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons241way).
'''), code('''from pathlib import Path
from IPython.display import display, Image, Markdown

ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents]
            if (p / 'figures_and_tables').is_dir() and (p / 'analysis').is_dir())
COMPARATIVE = Path.home() / 'comparative_colocalization/data'
INPUT_DIR = COMPARATIVE / 'intermediate_data/snps_elements_enrichments'
SCORE_DIR = COMPARATIVE / 'phylop/scores'
CHAIN_DIR = Path.home() / 'data/liftover'
LIFTOVER = Path.home() / 'bin/liftOver'
CACHE = ROOT / 'notebook/results/all_species_enh_pro_eqtls/cache'
DISTANCE_BP = 500
SNV_ONLY = False
REBUILD_MAPPINGS = False
OUTPUT = ROOT / 'notebook/results/all_species_enh_pro_eqtls' / f'results_{DISTANCE_BP}bp'
if SNV_ONLY:
    OUTPUT = OUTPUT.with_name(OUTPUT.name + '_snv_only')
OUTPUT.mkdir(parents=True, exist_ok=True)
assert isinstance(DISTANCE_BP, int) and DISTANCE_BP >= 0
'''), md('''## Reproducible functions

The functions are embedded below so this notebook does not depend on importing the companion source. Normal reruns validate and read the prepared mapping/score caches. Set `REBUILD_MAPPINGS = True` to repeat native distance calculations and UCSC liftover locally. If the target union changes, refresh the score extraction before plotting; source and target fingerprints prevent reuse of stale annotations.

The original tables represent every eQTL by a one-base interval. For indels, this is the reported reference anchor, so its phyloP value is an anchor-base score. `SNV_ONLY = True` restricts to sites having a single-nucleotide eQTL allele pair. The default retains all reported eQTL anchors and reports the number with non-SNV alleles.
'''), code(source), md('''## Validate inputs, mappings, and scores

Single-base BED6 liftover uses `-minMatch=1 -multiple -minSizeQ=1 -minSizeT=1`; every returned mapping is counted and only one unique target is accepted. Reverse-strand mappings query the exact transformed base. Initial scores were located in `~/comparative_colocalization/data/phylop/scores/`, the older human `hsnps.phylop.bed`, and this project's validated `variant_age_plots/phylop_hg38.tsv`. Primate tracks are excluded. To fill gaps at correctly mapped livestock bases, the final hg38 cache was extracted from the existing O2 mammalian track at the complete target union. Every site has a score or an explicit `not_in_track` status, and historical locally available scores are checked for agreement. Normal reruns need no O2 connection.

Cross-species mapping loss remains after filling the local cache gaps. Interpret livestock distributions among **uniquely mapped, scored sites**; sequence alignability may select a nonrepresentative subset of all livestock eQTLs. Coverage is reported before and after liftover for each element class.
'''), code('''if REBUILD_MAPPINGS:
    prepare(ROOT, INPUT_DIR, SCORE_DIR, CHAIN_DIR, LIFTOVER, CACHE)
manifest = json.loads((CACHE / 'input_manifest.json').read_text())
score_manifest = json.loads((CACHE / 'phylop_manifest.json').read_text())
assert len(score_manifest.get('chromosomes', [])) == 22, 'Complete extraction required; this is only a local-score fallback'
for path, expected in manifest['input_sha256'].items():
    assert sha256(path) == expected, f'Input changed; rebuild annotations: {path}'
assert sha256(CACHE / 'mapped_sites.tsv.gz') == manifest['mapped_sites_sha256']
assert sha256(CACHE / 'targets_hg38.bed') == manifest['targets_sha256']
assert score_manifest['targets_sha256'] == manifest['targets_sha256'], 'Refresh score extraction'
assert sha256(CACHE / 'phylop_hg38.tsv') == score_manifest['cache_sha256']

mapped = pd.read_csv(CACHE / 'mapped_sites.tsv.gz', sep='\\t',
                     dtype={'hg38_start': 'Int64', 'hg38_end': 'Int64'})
scores = pd.read_csv(CACHE / 'phylop_hg38.tsv', sep='\\t')
validate_bed(scores, point=True)
targets = pd.read_csv(CACHE / 'targets_hg38.bed', sep='\\t', names=KEY)
assert len(scores) == len(targets) == manifest['target_sites']
assert set(map(tuple, scores[KEY].to_numpy())) == set(map(tuple, targets[KEY].to_numpy()))
assert not scores.duplicated(KEY).any()
historical = mapped.loc[mapped.phylop.notna(), ['hg38_chr', 'hg38_start', 'hg38_end', 'phylop']]
agreement = historical.merge(scores, left_on=['hg38_chr','hg38_start','hg38_end'], right_on=KEY,
                             suffixes=('_old','_new'), validate='many_to_one')
assert agreement.phylop_new.notna().all()
assert np.allclose(agreement.phylop_old, agreement.phylop_new, rtol=0, atol=1e-9)
sites = attach_scores(mapped.drop(columns=['phylop', 'phylop_status']), scores[KEY+['phylop']])
sites.loc[sites.phylop_status.eq('absent_from_score_cache'), 'phylop_status'] = 'not_in_track'
assert not sites.duplicated(['species'] + KEY).any()
input_audit = pd.read_csv(CACHE / 'input_audit.tsv', sep='\\t')
display(input_audit.pivot(index='species', columns='check', values='value').reindex(SPECIES))
annotation_provenance = pd.read_json(CACHE.parent / 'annotation_provenance.json')
display(annotation_provenance[['annotation','intervals','exact_union_match']])
mapping_audit = sites.groupby(['species', 'mapping_status', 'phylop_status']).size().rename('sites').reset_index()
display(mapping_audit)
mapping_audit.to_csv(OUTPUT / 'mapping_coverage.tsv', sep='\\t', index=False)
strand_coverage = sites.groupby(['species','mapping_strand'], dropna=False).agg(
    sites=('site_id','size'), scored_sites=('phylop','count')).reset_index()
strand_coverage.to_csv(OUTPUT / 'strand_coverage.tsv', sep='\\t', index=False)
print(f'Historical score concordance: {len(agreement):,} site records, zero discrepancies.')
if SNV_ONLY:
    sites = sites.loc[sites.has_snv].copy()
'''), md('''## Select proximal eQTL sites

The overlap table counts sites before requiring a phyloP score. The group coverage table then separates mapping loss from absent scores. Different mapping rates can change the composition of the scored livestock subsets, so the full native eQTL sets remain in the exported annotation table.
'''), code('''sites['near_promoter'] = sites.promoter_distance_bp.le(DISTANCE_BP)
sites['near_enhancer'] = sites.enhancer_distance_bp.le(DISTANCE_BP)
sites['proximity_class'] = np.select(
    [sites.near_promoter & sites.near_enhancer, sites.near_promoter, sites.near_enhancer],
    ['Both', 'Promoter only', 'Enhancer only'], default='Neither')
overlap = pd.crosstab(sites.species, sites.proximity_class).reindex(SPECIES)
display(overlap)
main = make_memberships(sites, DISTANCE_BP)
exclusive = make_memberships(sites, DISTANCE_BP, exclusive=True)
coverage = main.groupby(['species','element','mapping_status','phylop_status']).size().rename('sites').reset_index()
display(summarize(main).round(4))
display(coverage)
sites.to_csv(OUTPUT / 'annotated_eqtl_sites.tsv.gz', sep='\\t', index=False)
main.to_csv(OUTPUT / 'proximal_eqtl_sites.tsv.gz', sep='\\t', index=False)
overlap.to_csv(OUTPUT / 'overlap_counts.tsv', sep='\\t')
coverage.to_csv(OUTPUT / 'group_coverage.tsv', sep='\\t', index=False)
'''), md('''## Main comparison: within 500 bp of either element class

Upper panels show Gaussian kernel densities (Scott bandwidth); lower panels show empirical cumulative distributions, which do not depend on smoothing. Axes include the full observed score range and are shared across species. Negative and zero scores are retained. Counts label scored, unique genomic sites. Solid dark lines represent promoters; dashed orange lines represent enhancers.

The table reports the promoter-minus-enhancer median difference, the probability that a random promoter score exceeds a random enhancer score (ties contribute one half), and the maximum ECDF separation (KS distance). These are **descriptive effect sizes**. No independent-site P values are interpreted: sites can be linked, and the main groups overlap. Positive median differences and probabilities above 0.5 indicate higher promoter scores.
'''), code('''main_summary = summarize(main)
main_comparison = compare(main)
display(main_comparison.round(4))
plot_distributions(main, OUTPUT, 'phylop_promoter_vs_enhancer')
display(Image(filename=str(OUTPUT / 'phylop_promoter_vs_enhancer.png'), width=1100))
main_summary.to_csv(OUTPUT / 'main_summary.tsv', sep='\\t', index=False)
main_comparison.to_csv(OUTPUT / 'main_comparison.tsv', sep='\\t', index=False)
'''), md('''## Sensitivity: promoter-only versus enhancer-only sites

Remove every native site within the distance threshold of both element classes, then compare the remaining scored sites. This removes shared membership while preserving the same species, assemblies, score source, and site-counting rule. Linkage disequilibrium and annotation differences still apply.
'''), code('''exclusive_summary = summarize(exclusive)
exclusive_comparison = compare(exclusive)
display(exclusive_summary.round(4))
display(exclusive_comparison.round(4))
plot_distributions(exclusive, OUTPUT, 'phylop_promoter_vs_enhancer_exclusive')
display(Image(filename=str(OUTPUT / 'phylop_promoter_vs_enhancer_exclusive.png'), width=1100))
exclusive.to_csv(OUTPUT / 'exclusive_eqtl_sites.tsv.gz', sep='\\t', index=False)
exclusive_summary.to_csv(OUTPUT / 'exclusive_summary.tsv', sep='\\t', index=False)
exclusive_comparison.to_csv(OUTPUT / 'exclusive_comparison.tsv', sep='\\t', index=False)
'''), md('''## Vertical split densities (R / ggplot2)

The R script `analysis/plot_all_species_enh_pro_eqtls.R` draws all six species/element groups using the project's eQTL colors: **human firebrick1**, **cattle purple**, and **pig royalblue1**, from `color_key` in `figures3and4.ipynb`. Running this cell requires R with ggplot2 and jsonlite.

For each species, **promoter density extends left and enhancer density extends right from the same vertical edge**. PhyloP is on the vertical axis; horizontal width represents probability density. Promoter outlines are solid and enhancer outlines are dashed, with the same species fill color on both sides.

Gaussian KDEs share one bandwidth within each species (`bw.nrd0` on pooled unique native sites). Each group integrates to one, and all six groups use the same width scale. The primary view displays scores from −4 to 4; **all finite scores contribute to each KDE**, without trimming or renormalizing the displayed portion. Companion plots show the full score range and Gaussian tails. Counts and medians are checked against the preceding tables, and the density integrals are checked numerically. PNG/PDF exports, density coordinates, the figure legend, and the R environment record are saved under `OUTPUT / 'density_plots'`.
'''), code('''subprocess.run(['Rscript', str(ROOT / 'analysis/plot_all_species_enh_pro_eqtls.R'), str(OUTPUT)], check=True)
for title, stem in [('Main comparison', 'phylop_split_density'),
                    ('Exclusive-group sensitivity', 'phylop_split_density_exclusive')]:
    display(Markdown(f'### {title}'))
    display(Image(filename=str(OUTPUT / 'density_plots' / f'{stem}.png'), width=1100))
'''), md('''### Full score range

These companion views show the complete score range and Gaussian tails using the same density estimates as above.
'''), code('''for title, stem in [('Main comparison', 'phylop_split_density'),
                    ('Exclusive-group sensitivity', 'phylop_split_density_exclusive')]:
    display(Markdown(f'**{title}**'))
    display(Image(filename=str(OUTPUT / 'density_plots' / f'{stem}_full_range.png'), width=1100))
'''), md('''## Category summary tables

These tables use the **main groups**: a site within 500 bp of both a promoter and an enhancer contributes to both columns. Rows are species and columns are element classes. Means and proportions use all finite phyloP scores, including scores outside the plotted central range. Sites without a phyloP score are excluded from both calculations; the denominator of each proportion is the number of scored sites in that category, as reported above.
'''), code('''scored_main = main.loc[np.isfinite(main.phylop)].copy()
category_stats = scored_main.assign(at_least_2_27=scored_main.phylop.ge(2.27)).groupby(
    ['species', 'element']).agg(mean_phylop=('phylop', 'mean'),
                               proportion_ge_2_27=('at_least_2_27', 'mean'))
mean_phylop_table = category_stats.mean_phylop.unstack('element').reindex(
    index=list(SPECIES), columns=['Promoter', 'Enhancer'])
proportion_phylop_table = category_stats.proportion_ge_2_27.unstack('element').reindex(
    index=list(SPECIES), columns=['Promoter', 'Enhancer'])
for table in [mean_phylop_table, proportion_phylop_table]:
    table.index.name = 'Species'
    table.columns.name = None
    assert table.shape == (3, 2) and table.notna().all().all()
display(Markdown('### Mean phyloP score'))
display(mean_phylop_table.round(4))
display(Markdown('### Proportion with phyloP ≥ 2.27'))
display(proportion_phylop_table.round(4))
mean_phylop_table.to_csv(OUTPUT / 'mean_phylop_by_category.tsv', sep='\\t')
proportion_phylop_table.to_csv(OUTPUT / 'proportion_phylop_ge_2_27_by_category.tsv', sep='\\t')
'''), md('''## Findings and reproducibility

The conclusions below describe the scored subsets. They do not establish that regulatory class causes a conservation difference, or that scores measure selection on the eQTL allele itself. Annotation tissue coverage, eQTL discovery/fine-mapping, and cross-species mappability can affect these distributions.
'''), code('''for row in main_comparison.itertuples():
    sensitivity = exclusive_comparison.set_index('species').loc[row.species]
    display(Markdown(f"**{row.species}:** promoter minus enhancer median phyloP = "
        f"{row.median_difference:.3f}; P(promoter > enhancer), with half-weight ties = "
        f"{row.probability_promoter_higher:.3f}. Exclusive-group median difference = "
        f"{sensitivity.median_difference:.3f}."))
import importlib.metadata
environment = {'python': sys.version, 'platform': platform.platform(),
    'packages': {p: importlib.metadata.version(p) for p in ['numpy','pandas','scipy','matplotlib','nbformat','nbclient']},
    'distance_bp': DISTANCE_BP, 'snv_only': SNV_ONLY,
    'input_manifest_sha256': sha256(CACHE / 'input_manifest.json'),
    'score_manifest_sha256': sha256(CACHE / 'phylop_manifest.json')}
(OUTPUT / 'run_manifest.json').write_text(json.dumps(environment, indent=2) + '\\n')
display(environment)
print('Saved tables and PNG/PDF figures to:', OUTPUT)
'''), md('''### Refreshing source data

1. Run `analysis/all_species_enh_pro_eqtls.py` to rebuild native distances, single-base mappings, fingerprints, and `cache/targets_hg38.bed`.
2. Use an existing persistent O2 session to stage the target BED, `analysis/prepare_variant_age_phylop.py`, and `analysis/extract_all_species_enh_pro_phylop.sbatch`. Pilot one chromosome, then extract the remaining chromosomes. The whole-genome track stays on O2. The supplied task transport disables fresh authentication and preserves the persistent session.
3. Retrieve `parts/` and run `analysis/prepare_variant_age_phylop.py combine --parts notebook/results/all_species_enh_pro_eqtls/cache/parts --output notebook/results/all_species_enh_pro_eqtls/cache`. This checks each chromosome's target and output hashes.
4. Rerun the notebook. Cutoff changes use the same complete target cache and require no network access. `analysis/finalize_local_enh_pro_cache.py` is an explicitly incomplete, local-only fallback; it is not used for the final analysis.

Scientific boundary checks are in `analysis/check_all_species_enh_pro_eqtls.py`; `analysis/validate_enh_pro_sources.py` independently reconstructs all six regulatory interval unions from their original annotations. The executed notebook, source scripts, input fingerprints, mapping files, and tables provide the analysis record under `notebook/results/all_species_enh_pro_eqtls/`.
''')]
    nb = nbformat.v4.new_notebook(cells=cells, metadata={'kernelspec': {
        'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}})
    nbformat.write(nb, NOTEBOOK)
    print(NOTEBOOK)


def execute():
    nb = nbformat.read(NOTEBOOK, as_version=4)
    class LocalPythonClient(NotebookClient):
        def create_kernel_manager(self):
            km = super().create_kernel_manager()
            km.kernel_spec.argv[0] = sys.executable
            km.transport = 'ipc'
            return km
    client = LocalPythonClient(nb, timeout=600, kernel_name='python3',
                               resources={'metadata': {'path': str(ROOT)}})
    client.execute()
    nbformat.validate(nb)
    for cell in nb.cells:
        for output in cell.get('outputs', []):
            assert output.output_type != 'error'
            if output.output_type == 'stream' and output.name == 'stderr':
                assert 'Warning' not in output.text, output.text
    nbformat.write(nb, NOTEBOOK)
    print('Executed and validated:', NOTEBOOK)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('command', choices=['build','execute'])
    args = parser.parse_args()
    build() if args.command == 'build' else execute()
