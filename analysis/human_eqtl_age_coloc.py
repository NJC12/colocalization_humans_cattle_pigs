"""Local human eQTL age-bin colocalization fractions for the all-loci notebook."""
from pathlib import Path
import hashlib
import json
import platform
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = Path.home() / 'comparative_colocalization/data/intermediate_data/snps_elements_enrichments'
OUTPUT = ROOT / 'notebook/results/all_species_enh_pro_all_loci/results/human_eqtl_age_coloc'
GROUPS = ['All variants', 'Promoter proximal', 'Enhancer proximal']
COLORS = dict(zip(GROUPS, ['#ff3030', '#0072B2', '#E69F00']))
SITE = ['chr', 'end', 'alleles']
ASSOCIATION = ['tissue', 'gene', *SITE]


def sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def nearest_coloc_distance(eqtls, calls):
    """Uncensored point distances, preserving eligibility and the query row order."""
    result = np.full(len(eqtls), np.nan)
    groups = ['chr', 'gene', 'tissue']
    positions = {key: np.unique(part.end.to_numpy()) for key, part in calls.groupby(groups)}
    for key, ids in eqtls.groupby(groups).indices.items():
        candidates = positions.get(key)
        if candidates is None or not len(candidates):
            continue
        query = eqtls.iloc[ids].end.to_numpy()
        right = np.searchsorted(candidates, query)
        left_distance = np.full(len(ids), np.inf)
        right_distance = left_distance.copy()
        has_left = right > 0
        has_right = right < len(candidates)
        left_distance[has_left] = query[has_left] - candidates[right[has_left] - 1]
        right_distance[has_right] = candidates[right[has_right]] - query[has_right]
        result[ids] = np.minimum(left_distance, right_distance)
    return result


def regulatory_distance(eqtls, intervals):
    """Distance to nearest occupied BED base: overlap 0, immediate adjacency 1."""
    result = np.full(len(eqtls), np.inf)
    for chrom, ids in eqtls.groupby('chr').indices.items():
        bed = intervals.loc[intervals.chr.eq(chrom)].sort_values(['start', 'end'])
        if bed.empty:
            continue
        starts = bed.start.to_numpy()
        ends = np.maximum.accumulate(bed.end.to_numpy())
        query = eqtls.iloc[ids].start.to_numpy()
        right = np.searchsorted(starts, query, side='right')
        dl = np.full(len(ids), np.inf)
        dr = dl.copy()
        good = right > 0
        dl[good] = np.maximum(0, query[good] - ends[right[good] - 1] + 1)
        good = right < len(starts)
        dr[good] = starts[right[good]] - query[good]
        result[ids] = np.minimum(dl, dr)
    return result


def load_data():
    age_dir = ROOT / 'notebook/results/albers_mcvean_2020_variant_ages'
    age_path = age_dir / 'matched_variants.tsv'
    provenance_path = ROOT / 'notebook/results/variant_age_plots/phylop_manifest.json'
    provenance = json.loads(provenance_path.read_text())
    annotation_path = ROOT / 'notebook/results/all_species_enh_pro_all_loci/cache/input_manifest.json'
    annotation = json.loads(annotation_path.read_text())
    paths = [INPUT / name for name in ['heqtls_all_fm.tsv', 'henloc.tsv', 'hpro.tsv', 'henh.tsv', 'htss.tsv']]
    fingerprints = {str(path): sha256(path) for path in [*paths, age_path, provenance_path, annotation_path]}
    for path in paths[:2]:
        assert fingerprints[str(path)] == provenance['input_sha256'][path.name], f'Changed callset: {path}'
    for path in paths[2:4]:
        assert fingerprints[str(path)] == annotation['input_sha256'][str(path)], f'Changed annotation: {path}'
    assert fingerprints[str(age_path)] == provenance['age_cache_sha256'], 'Changed age cache'
    age_info = json.loads((age_dir / 'summary.json').read_text())
    assert (age_info['input_build'], age_info['atlas_build'], age_info['age_field'], age_info['age_unit']) == (
        'GRCh38/hg38', 'GRCh37/hg19', 'AgeMedian_Jnt', 'generations')
    eqtls = pd.read_csv(paths[0], sep='\t')
    calls = pd.read_csv(paths[1], sep='\t', usecols=['chr', 'end', 'gene', 'tissue'])
    eqtls['gene'] = eqtls.gene.str.replace(r'\.[0-9]+$', '', regex=True)
    calls['gene'] = calls.gene.str.replace(r'\.[0-9]+$', '', regex=True)
    eqtls['alleles'] = [''.join(sorted((a, b))) for a, b in zip(eqtls.a1, eqtls.a2)]
    assert not eqtls.duplicated(ASSOCIATION).any(), 'Duplicate association identities'
    autosome = eqtls.chr.isin([f'chr{i}' for i in range(1, 23)])
    snv = (eqtls.end.eq(eqtls.start + 1) & eqtls.start.ge(0) &
           eqtls.a1.isin(list('ACGT')) & eqtls.a2.isin(list('ACGT')) & eqtls.a1.ne(eqtls.a2))
    ages = pd.read_csv(age_path, sep='\t')
    ages = ages.loc[ages.file.eq('heqtls_all_fm.tsv')].rename(columns={
        'hg38_chrom': 'chr', 'hg38_pos': 'end', 'age_median_joint_generations': 'age_generations',
        'status': 'age_status'})
    ages = ages[[*SITE, 'age_generations', 'age_status', 'atlas_source']]
    assert not ages.duplicated(SITE).any()
    eligible = eqtls.loc[autosome & snv, SITE].drop_duplicates()
    check = eligible.merge(ages[SITE], how='outer', on=SITE, indicator=True, validate='one_to_one')
    assert check['_merge'].eq('both').all(), 'Age cache has different eligible variants'
    eqtls = eqtls.merge(ages, on=SITE, how='left', validate='many_to_one')
    eqtls['age_status'] = eqtls.age_status.fillna('non_autosomal_or_non_snv')
    usable = np.isfinite(eqtls.age_generations) & eqtls.age_generations.gt(0) & eqtls.age_status.eq('matched')
    eqtls['age_available'] = usable
    eqtls['nearest_same_gene_tissue_coloc_bp'] = nearest_coloc_distance(eqtls, calls)
    for element, path in zip(['promoter', 'enhancer', 'nearest_any_tss'], paths[2:]):
        bed = pd.read_csv(path, sep='\t')
        assert bed.start.ge(0).all() and bed.end.gt(bed.start).all()
        if element == 'nearest_any_tss':
            assert bed.end.eq(bed.start+1).all(), 'TSS annotations must be single bases'
        eqtls[f'{element}_distance_bp'] = regulatory_distance(eqtls, bed)
    known_tss = np.isfinite(eqtls.nearest_any_tss_distance_bp)
    assert np.array_equal(eqtls.loc[known_tss, 'nearest_any_tss_distance_bp'],
                          eqtls.loc[known_tss, 'nearest_tss_dist'].abs()), 'Nearest-TSS annotations disagree'
    return eqtls, fingerprints


def bin_labels(edges):
    labels = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if lo == 0:
            labels.append(f'<{hi:,.0f}')
        elif np.isinf(hi):
            labels.append(f'≥{lo:,.0f}')
        else:
            labels.append(f'{lo:,.0f}–<{hi:,.0f}')
    return labels


def equal_count_edges(ages, n_bins=5):
    """Quantiles of associations; keep tied ages together, never split variants."""
    if not isinstance(n_bins, int) or n_bins < 2:
        raise ValueError('n_bins must be an integer >= 2')
    ages = np.asarray(ages, dtype=float)
    ages = ages[np.isfinite(ages) & (ages > 0)]
    if not len(ages):
        raise ValueError('No usable ages for equal-count bins')
    cuts = np.unique(np.quantile(ages, np.arange(1, n_bins) / n_bins))
    return np.r_[0, cuts, np.inf]


def summarize(eqtls, age_edges, coloc_distance_bp=10000, proximity_bp=500, unit='association',
              enhancer_tss_exclusion_bp=10000):
    edges = np.asarray(age_edges, dtype=float)
    if not (len(edges) >= 2 and edges[0] == 0 and np.isposinf(edges[-1]) and
            np.all(np.diff(edges) > 0)):
        raise ValueError('Age edges must increase strictly from 0 to infinity')
    if not (np.isfinite(coloc_distance_bp) and coloc_distance_bp >= 0 and
            np.isfinite(proximity_bp) and proximity_bp >= 0 and
            np.isfinite(enhancer_tss_exclusion_bp) and enhancer_tss_exclusion_bp >= 0):
        raise ValueError('Distance cutoffs must be finite and nonnegative')
    if unit not in ['association', 'variant']:
        raise ValueError('Unit must be association or variant')
    rows = eqtls.copy()
    rows['colocalizing'] = rows.nearest_same_gene_tissue_coloc_bp.le(coloc_distance_bp)
    rows['promoter_proximal'] = rows.promoter_distance_bp.le(proximity_bp)
    rows['enhancer_within_proximity'] = rows.enhancer_distance_bp.le(proximity_bp)
    rows['nearest_tss_available'] = np.isfinite(rows.nearest_any_tss_distance_bp)
    rows['within_tss_exclusion'] = rows.nearest_tss_available & rows.nearest_any_tss_distance_bp.le(enhancer_tss_exclusion_bp)
    rows['enhancer_proximal'] = (rows.enhancer_within_proximity & rows.nearest_tss_available &
                                ~rows.within_tss_exclusion)
    labels = bin_labels(edges)
    rows['age_bin'] = pd.cut(rows.age_generations, edges, labels=labels, right=False)
    units = rows
    if unit == 'variant':
        units = rows.groupby(SITE, as_index=False).agg(
            age_generations=('age_generations', 'first'), age_available=('age_available', 'first'),
            age_status=('age_status', 'first'), colocalizing=('colocalizing', 'any'),
            promoter_proximal=('promoter_proximal', 'any'), enhancer_proximal=('enhancer_proximal', 'any'))
        units['age_bin'] = pd.cut(units.age_generations, edges, labels=labels, right=False)
    summaries, coverage = [], []
    for group, flag in zip(GROUPS, [None, 'promoter_proximal', 'enhancer_proximal']):
        population = units if flag is None else units.loc[units[flag]]
        selected = population.loc[population.age_available]
        coverage.append(dict(panel=group, total_units=len(population), age_available=len(selected),
                             age_missing=len(population) - len(selected)))
        for i, label in enumerate(labels):
            part = selected.loc[selected.age_bin.eq(label)]
            n, k = len(part), int(part.colocalizing.sum())
            p = k / n if n else np.nan
            # Optional Wilson intervals are descriptive under an independent-unit model.
            z = 1.959963984540054
            center = (p + z*z/(2*n))/(1+z*z/n) if n else np.nan
            half = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n) if n else np.nan
            summaries.append(dict(panel=group, bin_index=i, age_bin=label, age_lower=edges[i], age_upper=edges[i+1],
                                  denominator=n, colocalizing=k, fraction=p,
                                  wilson_lower=center-half, wilson_upper=center+half))
    return rows, pd.DataFrame(summaries), pd.DataFrame(coverage)


def draw(summary, output, style='line', y_max=None):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    if style not in ['line', 'bar', 'interval']:
        raise ValueError('Style must be line, bar, or interval')
    fig, ax = plt.subplots(figsize=(10.5, 5.8))
    fig.subplots_adjust(left=.18, right=.98, bottom=.40, top=.88)
    top = summary.wilson_upper.max() if style == 'interval' else summary.fraction.max()
    ymax = min(1, max(.05, top * 1.22)) if np.isfinite(top) else 1
    if y_max is not None:
        if not (np.isfinite(y_max) and 0 < y_max <= 1):
            raise ValueError('y_max must be finite and in (0, 1]')
        ymax = y_max
        if np.isfinite(top) and top > ymax:
            raise ValueError('y_max would clip estimates or intervals; increase the shared limit')
    counts = []
    for offset, group in zip([-.18, 0, .18], GROUPS):
        part = summary.loc[summary.panel.eq(group)].sort_values('bin_index')
        x = np.arange(len(part)) + offset
        color = COLORS[group]
        if style == 'bar':
            ax.bar(x, part.fraction, color=color, width=.17, label=group)
        else:
            ax.plot(x, part.fraction, 'o-', color=color, linewidth=1.5, markersize=5, label=group)
            if style == 'interval':
                ax.errorbar(x, part.fraction, yerr=np.vstack([
                    part.fraction-part.wilson_lower, part.wilson_upper-part.fraction]),
                    fmt='none', color=color, capsize=3)
        counts.append([f'{n:,}' for n in part.denominator])
    bins = summary.loc[summary.panel.eq(GROUPS[0])].sort_values('bin_index')
    def age_text(value):
        return f'{value/1000:.2g}k' if value >= 1000 else f'{value:.2g}'
    labels = [f'{age_text(r.age_lower)}–{age_text(r.age_upper)}' if np.isfinite(r.age_upper)
              else f'≥{age_text(r.age_lower)}' for r in bins.itertuples()]
    ax.set_xticks(np.arange(len(bins)), labels, fontsize=9, rotation=45, ha='right')
    ax.set(xlabel='Variant age (generations)', ylabel='Fraction of eQTL loci colocalizing', ylim=(0,ymax))
    ax.set_xlim(-.5, len(bins)-.5)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(colors='black')
    ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(.5,1.02), ncol=3, fontsize=9)
    table = ax.table(cellText=counts, rowLabels=[f'{g} (n)' for g in GROUPS],
                     cellLoc='center', rowLoc='right', bbox=(0,-.66,1,.27))
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('white')
        cell.get_text().set_color(COLORS[GROUPS[row]])
    output = Path(output)
    for ext in ['png', 'pdf']:
        fig.savefig(output / f'colocalizing_fraction_by_age.{ext}', dpi=300, facecolor='white')
    plt.close(fig)


def run(age_edges=None, n_bins=5, coloc_distance_bp=10000, proximity_bp=500,
        unit='association', style='interval', output=OUTPUT, y_max=None, enhancer_tss_exclusion_bp=10000):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    eqtls, fingerprints = load_data()
    if age_edges is None:
        population = eqtls if unit == 'association' else eqtls.drop_duplicates(SITE)
        age_edges = equal_count_edges(population.loc[population.age_available, 'age_generations'], n_bins)
    rows, summary, coverage = summarize(eqtls, age_edges, coloc_distance_bp, proximity_bp, unit,
                                        enhancer_tss_exclusion_bp=enhancer_tss_exclusion_bp)
    rows.to_csv(output / 'eqtl_associations.tsv.gz', sep='\t', index=False, na_rep='NA')
    summary.to_csv(output / 'age_bin_summary.tsv', sep='\t', index=False, na_rep='NA')
    coverage.to_csv(output / 'age_coverage.tsv', sep='\t', index=False)
    enhancer_audit = pd.DataFrame([
        dict(selection='Within enhancer proximity', associations=int(rows.enhancer_within_proximity.sum()),
             age_available=int((rows.enhancer_within_proximity & rows.age_available).sum())),
        dict(selection='Excluded: within TSS cutoff', associations=int((rows.enhancer_within_proximity & rows.within_tss_exclusion).sum()),
             age_available=int((rows.enhancer_within_proximity & rows.within_tss_exclusion & rows.age_available).sum())),
        dict(selection='Excluded: unavailable nearest TSS', associations=int((rows.enhancer_within_proximity & ~rows.nearest_tss_available).sum()),
             age_available=int((rows.enhancer_within_proximity & ~rows.nearest_tss_available & rows.age_available).sum())),
        dict(selection='Eligible enhancer category', associations=int(rows.enhancer_proximal.sum()),
             age_available=int((rows.enhancer_proximal & rows.age_available).sum()))])
    enhancer_audit.to_csv(output / 'enhancer_tss_exclusion.tsv', sep='\t', index=False)
    rows.groupby('age_status').size().rename('associations').to_csv(output / 'age_status_counts.tsv', sep='\t')
    draw(summary, output, style, y_max=y_max)
    manifest = dict(input_sha256=fingerprints, age_edges=[float(v) if np.isfinite(v) else 'Inf' for v in age_edges],
        coloc_distance_bp=coloc_distance_bp, proximity_bp=proximity_bp, unit=unit, style=style,
        enhancer_tss_exclusion_bp=enhancer_tss_exclusion_bp,
        y_max=y_max,
        colors=COLORS, layout='Single panel; category offsets -0.18/0/+0.18 per bin, connecting lines; denominator table',
        binning='Shared equal-count association-age quantiles unless age_edges supplied; left-closed/right-open; ties retained together',
        intervals='95% Wilson binomial intervals; descriptive independence model, no adjustment for repeated variants or linkage',
        age='Allele-aware hg38 to hg19 Atlas AgeMedian_Jnt, generations; positive finite matched autosomal SNVs',
        colocalizing='At least one existing GWAS–eQTL call with same eGene/tissue/chromosome at <= cutoff bp; no allele requirement on nearby call',
        regulatory='Pooled native hg38 BED intervals, distance to nearest occupied base; promoter <= proximity cutoff; enhancer <= proximity cutoff AND > any-TSS exclusion cutoff with known nearest-TSS distance',
        missing_ages='Excluded from age-bin numerators and denominators; retained in association and coverage tables',
        python=sys.version, platform=platform.platform(), numpy=np.__version__, pandas=pd.__version__,
        script_sha256=sha256(__file__))
    (output / 'run_manifest.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False)+'\n')
    return summary, coverage


if __name__ == '__main__':
    summary, coverage = run()
    print(summary.to_string(index=False))
    print(coverage.to_string(index=False))
