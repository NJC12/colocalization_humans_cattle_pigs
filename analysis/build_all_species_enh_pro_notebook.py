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

Compare mammalian phyloP distributions for fine-mapped eQTL sites **within 500 bp** of a promoter or enhancer and, separately, **overlapping the annotated intervals**, for human, cattle, and pig. Each genomic site contributes once per species and element class across genes and tissues. A site qualifying for both classes enters both distributions. Both versions reuse the same local mapping and score caches.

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
WITHIN_OUTPUT = OUTPUT.with_name('results_0bp' + ('_snv_only' if SNV_ONLY else ''))
WITHIN_OUTPUT.mkdir(parents=True, exist_ok=True)
ANALYSES = [('Within 500 bp', DISTANCE_BP, OUTPUT),
            ('Within annotated intervals', 0, WITHIN_OUTPUT)]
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
'''), md('''## Select eQTL sites: within 500 bp and within annotated intervals

The overlap table counts sites before requiring a phyloP score. The group coverage table then separates mapping loss from absent scores. Different mapping rates can change the composition of the scored livestock subsets, so the full native eQTL sets remain in the exported annotation table. The second version requires **native distance = 0**, meaning the reported one-base eQTL anchor overlaps the half-open promoter/enhancer interval; adjacent bases are excluded. These memberships are verified to be a subset of the 500 bp memberships, with identical scores.
'''), code('''memberships = {}
summaries = {}
comparisons = {}
for title, distance, output in ANALYSES:
    display(Markdown(f'### {title}'))
    annotated = sites.copy()
    annotated['near_promoter'] = annotated.promoter_distance_bp.le(distance)
    annotated['near_enhancer'] = annotated.enhancer_distance_bp.le(distance)
    annotated['proximity_class'] = np.select(
        [annotated.near_promoter & annotated.near_enhancer,
         annotated.near_promoter, annotated.near_enhancer],
        ['Both', 'Promoter only', 'Enhancer only'], default='Neither')
    overlap = pd.crosstab(annotated.species, annotated.proximity_class).reindex(SPECIES)
    group = make_memberships(annotated, distance)
    coverage = group.groupby(['species','element','mapping_status','phylop_status']).size().rename('sites').reset_index()
    memberships[distance] = group
    summaries[distance] = summarize(group)
    comparisons[distance] = compare(group)
    display(overlap)
    display(summaries[distance].round(4))
    display(coverage)
    annotated.to_csv(output / 'annotated_eqtl_sites.tsv.gz', sep='\\t', index=False)
    group.to_csv(output / 'proximal_eqtl_sites.tsv.gz', sep='\\t', index=False)
    overlap.to_csv(output / 'overlap_counts.tsv', sep='\\t')
    coverage.to_csv(output / 'group_coverage.tsv', sep='\\t', index=False)
    summaries[distance].to_csv(output / 'main_summary.tsv', sep='\\t', index=False)
    comparisons[distance].to_csv(output / 'main_comparison.tsv', sep='\\t', index=False)
    (output / 'selection_manifest.json').write_text(
        json.dumps({'selection': title, 'distance_bp': distance}, indent=2) + '\\n')
    mapping_audit.to_csv(output / 'mapping_coverage.tsv', sep='\\t', index=False)
    strand_coverage.to_csv(output / 'strand_coverage.tsv', sep='\\t', index=False)
membership_key = ['species', 'element', 'site_id']
subset_check = memberships[0].merge(memberships[DISTANCE_BP][membership_key + ['phylop']],
    on=membership_key, how='left', validate='one_to_one', suffixes=('', '_500bp'), indicator=True)
assert subset_check['_merge'].eq('both').all()
assert np.allclose(subset_check.phylop, subset_check.phylop_500bp, equal_nan=True, rtol=0, atol=0)
for element, column in [('Promoter', 'promoter_distance_bp'), ('Enhancer', 'enhancer_distance_bp')]:
    assert memberships[0].loc[memberships[0].element.eq(element), column].eq(0).all()
'''), md('''## Distribution comparisons: within 500 bp and within annotated intervals

Upper panels show Gaussian kernel densities (Scott bandwidth); lower panels show empirical cumulative distributions, which do not depend on smoothing. Axes include the full observed score range and are shared across species. Negative and zero scores are retained. Counts label scored, unique genomic sites. Solid dark lines represent promoters; dashed orange lines represent enhancers.

The table reports the promoter-minus-enhancer median difference, the probability that a random promoter score exceeds a random enhancer score (ties contribute one half), and the maximum ECDF separation (KS distance). These are **descriptive effect sizes**. No independent-site P values are interpreted: sites can be linked, and the main groups overlap. Positive median differences and probabilities above 0.5 indicate higher promoter scores.
'''), code('''for title, distance, output in ANALYSES:
    display(Markdown(f'### {title}'))
    display(comparisons[distance].round(4))
    plot_distributions(memberships[distance], output, 'phylop_promoter_vs_enhancer')
    display(Image(filename=str(output / 'phylop_promoter_vs_enhancer.png'), width=1100))
'''), md('''## Vertical split densities (R / ggplot2)

The R script `analysis/plot_all_species_enh_pro_eqtls.R` draws all six species/element groups using the project's eQTL colors: **human firebrick1**, **cattle purple**, and **pig royalblue1**, from `color_key` in `figures3and4.ipynb`. Running this cell requires R with ggplot2 and jsonlite.

For each species, **promoter density extends left and enhancer density extends right from the same vertical edge**. PhyloP is on the vertical axis; horizontal width represents probability density. Promoter outlines are solid and enhancer outlines are dashed, with the same species fill color on both sides.

Gaussian KDEs share one bandwidth within each species (`bw.nrd0` on pooled unique native sites). Each group integrates to one, and all six groups within a plot use the same width scale. The primary view displays scores from −4 to 4; **all finite scores contribute to each KDE**, without trimming or renormalizing the displayed portion. Companion plots show the full score range and Gaussian tails. Bandwidths and width scales are estimated separately for the 500 bp and interval-overlap versions. Counts and medians are checked against the preceding tables, and the density integrals are checked numerically. PNG/PDF exports, density coordinates, the figure legend, and the R environment record are saved in each version's `density_plots` directory.
'''), code('''for title, distance, output in ANALYSES:
    subprocess.run(['Rscript', str(ROOT / 'analysis/plot_all_species_enh_pro_eqtls.R'), str(output)], check=True)
    display(Markdown(f'### {title}'))
    display(Image(filename=str(output / 'density_plots' / 'phylop_split_density.png'), width=1100))
'''), md('''### Full score range

These companion views show the complete score range and Gaussian tails using the same density estimates as above.
'''), code('''for title, distance, output in ANALYSES:
    display(Markdown(f'**{title}**'))
    display(Image(filename=str(output / 'density_plots' / 'phylop_split_density_full_range.png'), width=1100))
'''), md('''## Category summary tables

Each version has two **3 × 2 tables**, with species as rows and element classes as columns. A site qualifying for both classes contributes to both columns. Means and proportions use all finite phyloP scores, including scores outside the plotted central range. Sites without a phyloP score are excluded from both calculations; the denominator of each proportion is the number of scored sites in that category, as reported above.
'''), code('''for title, distance, output in ANALYSES:
    display(Markdown(f'### {title}'))
    scored = memberships[distance].loc[np.isfinite(memberships[distance].phylop)].copy()
    category_stats = scored.assign(at_least_2_27=scored.phylop.ge(2.27)).groupby(
        ['species', 'element']).agg(mean_phylop=('phylop', 'mean'),
                                   proportion_ge_2_27=('at_least_2_27', 'mean'))
    for label, metric, filename in [
        ('Mean phyloP score', 'mean_phylop', 'mean_phylop_by_category.tsv'),
        ('Proportion with phyloP ≥ 2.27', 'proportion_ge_2_27', 'proportion_phylop_ge_2_27_by_category.tsv')]:
        table = category_stats[metric].unstack('element').reindex(
            index=list(SPECIES), columns=['Promoter', 'Enhancer'])
        table.index.name = 'Species'
        table.columns.name = None
        assert table.shape == (3, 2) and table.notna().all().all()
        display(Markdown(f'**{label}**'))
        display(table.round(4))
        table.to_csv(output / filename, sep='\\t')
'''), md('''## Findings and reproducibility

The conclusions below describe the scored subsets. They do not establish that regulatory class causes a conservation difference, or that scores measure selection on the eQTL allele itself. Annotation tissue coverage, eQTL discovery/fine-mapping, and cross-species mappability can affect these distributions.
'''), code('''for title, distance, output in ANALYSES:
    display(Markdown(f'### {title}'))
    for row in comparisons[distance].itertuples():
        display(Markdown(f"**{row.species}:** promoter minus enhancer median phyloP = "
            f"{row.median_difference:.3f}; P(promoter > enhancer), with half-weight ties = "
            f"{row.probability_promoter_higher:.3f}."))
import importlib.metadata
environment = {'python': sys.version, 'platform': platform.platform(),
    'packages': {p: importlib.metadata.version(p) for p in ['numpy','pandas','scipy','matplotlib','nbformat','nbclient']},
    'distance_thresholds_bp': [DISTANCE_BP, 0], 'snv_only': SNV_ONLY,
    'input_manifest_sha256': sha256(CACHE / 'input_manifest.json'),
    'score_manifest_sha256': sha256(CACHE / 'phylop_manifest.json')}
for title, distance, output in ANALYSES:
    run = dict(environment, distance_bp=distance, selection=title)
    (output / 'run_manifest.json').write_text(json.dumps(run, indent=2) + '\\n')
display(environment)
print('Saved tables and PNG/PDF figures to:', OUTPUT, 'and', WITHIN_OUTPUT)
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
