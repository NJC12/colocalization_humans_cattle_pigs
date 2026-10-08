"""Build-aware promoter/enhancer proximity and mammalian phyloP comparisons."""
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

SPECIES = {'Human': ('h', 'hg38', 22), 'Cattle': ('c', 'bosTau9', 29),
           'Pig': ('p', 'susScr11', 18)}
KEY = ['chr', 'start', 'end']


def sha256(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def interval_distances(sites, elements):
    """Distance between nearest occupied bases; overlap=0, adjacent=1.

    Both inputs use 0-based half-open intervals; sites must have width 1.
    Prefix maximum of interval ends handles overlapping/nested elements.
    """
    result = np.full(len(sites), np.nan)
    for chrom in sites.chr.unique():
        indices = np.flatnonzero(sites.chr.eq(chrom).to_numpy())
        pos = sites.iloc[indices].start.to_numpy()
        bed = elements.loc[elements.chr.eq(chrom)].sort_values('start')
        if bed.empty:
            continue
        starts = bed.start.to_numpy()
        ends = np.maximum.accumulate(bed.end.to_numpy())
        left = np.searchsorted(starts, pos, side='right') - 1
        right = left + 1
        dleft = np.full(len(pos), np.inf)
        dright = dleft.copy()
        mask = left >= 0
        dleft[mask] = np.maximum(0, pos[mask] - ends[left[mask]] + 1)
        mask = right < len(starts)
        dright[mask] = starts[right[mask]] - pos[mask]
        result[indices] = np.minimum(dleft, dright)
    return result


def validate_bed(frame, point=False):
    assert frame[KEY].notna().all().all(), 'Missing BED coordinates'
    assert frame.chr.str.startswith('chr').all(), 'Unexpected chromosome names'
    assert (frame.start >= 0).all() and (frame.end > frame.start).all()
    assert np.equal(frame[['start', 'end']], np.floor(frame[['start', 'end']])).all().all()
    if point:
        assert frame.end.eq(frame.start + 1).all(), 'eQTL interval is not a single base'


def load_native_sites(input_dir, limit=None):
    frames, audit, fingerprints = [], [], {}
    for species, (prefix, build, autosomes) in SPECIES.items():
        path = input_dir / f'{prefix}eqtls_all_fm.tsv'
        raw = pd.read_csv(path, sep='\t')
        validate_bed(raw, point=True)
        assert raw.variant.str.split(':').str[0].eq(raw.chr).all()
        assert pd.to_numeric(raw.variant.str.split(':').str[1]).eq(raw.end).all()
        fingerprints[str(path)] = sha256(path)
        eligible = raw.loc[raw.chr.isin([f'chr{i}' for i in range(1, autosomes + 1)])].copy()
        eligible['is_snv'] = (eligible.a1.str.fullmatch('[ACGT]') &
                              eligible.a2.str.fullmatch('[ACGT]') & eligible.a1.ne(eligible.a2))
        sites = eligible.groupby(KEY, as_index=False).agg(
            association_rows=('variant', 'size'), n_tissues=('tissue', 'nunique'),
            n_genes=('gene', 'nunique'), has_snv=('is_snv', 'max'),
            all_alleles_snv=('is_snv', 'min'))
        if limit:
            sites = sites.sample(min(limit, len(sites)), random_state=20261008).sort_values(KEY)
        sites = sites.reset_index(drop=True)
        for label, suffix in [('promoter', 'pro'), ('enhancer', 'enh')]:
            bed_path = input_dir / f'{prefix}{suffix}.tsv'
            bed = pd.read_csv(bed_path, sep='\t')
            validate_bed(bed)
            sites[f'{label}_distance_bp'] = interval_distances(sites, bed)
            fingerprints[str(bed_path)] = sha256(bed_path)
            # Cached distances serve as an independent full-data check, not inputs.
            old = eligible.assign(expected=eligible[f'{suffix}_dist'].abs()).groupby(KEY).expected.agg(['min', 'max']).reset_index()
            assert old['min'].eq(old['max']).all(), 'Inconsistent cached distances within a site'
            old = old[KEY].assign(expected=old['min'])
            check = sites.merge(old, on=KEY, validate='one_to_one')
            comparable = check.expected.notna() & check[f'{label}_distance_bp'].notna()
            mismatches = int((check.loc[comparable, 'expected'] !=
                              check.loc[comparable, f'{label}_distance_bp']).sum())
            audit.append({'species': species, 'check': f'{label}_cached_distance_mismatches',
                          'value': mismatches})
            assert mismatches == 0, f'{species} {label}: unexpected distance discrepancy'
        sites['species'], sites['native_build'] = species, build
        for name, count in [('input_association_rows', len(raw)),
                            ('excluded_non_autosomal_rows', len(raw) - len(eligible)),
                            ('unique_autosomal_sites', len(sites)),
                            ('sites_with_non_snv_alleles', (~sites.all_alleles_snv).sum())]:
            audit.append({'species': species, 'check': name, 'value': int(count)})
        frames.append(sites)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(audit), fingerprints


def lift_sites(sites, chain_dir, executable, work_dir):
    """Map one-base BED6 records; reject nonunique and non-autosomal targets."""
    work_dir.mkdir(parents=True, exist_ok=True)
    outputs, fingerprints = [], {}
    for species, (_, build, _) in SPECIES.items():
        frame = sites.loc[sites.species.eq(species)].copy().reset_index(drop=True)
        frame['site_id'] = [f'{species}_{i}' for i in range(len(frame))]
        if build == 'hg38':
            frame['hg38_chr'], frame['hg38_start'], frame['hg38_end'] = frame.chr, frame.start, frame.end
            frame['mapping_status'], frame['mapping_strand'] = 'native_hg38', '+'
            frame['mapping_candidates'] = 1
            outputs.append(frame)
            continue
        chain = chain_dir / f'{build}ToHg38.over.chain'
        fingerprints[str(chain)] = sha256(chain)
        source, target, unmapped = [work_dir / f'{build}_{s}.bed' for s in ['input', 'hg38', 'unmapped']]
        frame[KEY + ['site_id']].assign(score=0, strand='+').to_csv(source, sep='\t', header=False, index=False)
        command = [str(executable), '-minMatch=1', '-multiple', '-minSizeQ=1', '-minSizeT=1',
                   str(source), str(chain), str(target), str(unmapped)]
        completed = subprocess.run(command, check=True, text=True, capture_output=True)
        (work_dir / f'{build}_command.json').write_text(json.dumps(command, indent=2))
        (work_dir / f'{build}_stderr.txt').write_text(completed.stderr)
        mapping = pd.read_csv(target, sep='\t', header=None,
            names=['hg38_chr', 'hg38_start', 'hg38_end', 'site_id', 'score', 'mapping_strand'])
        counts = mapping.groupby('site_id').size()
        frame['mapping_candidates'] = frame.site_id.map(counts).fillna(0).astype(int)
        single = mapping.loc[~mapping.site_id.duplicated(keep=False)].drop(columns='score')
        frame = frame.merge(single, on='site_id', how='left', validate='one_to_one')
        frame['mapping_status'] = np.select(
            [frame.mapping_candidates.eq(0), frame.mapping_candidates.gt(1),
             ~frame.hg38_chr.isin([f'chr{i}' for i in range(1, 23)]),
             frame.hg38_end.sub(frame.hg38_start).ne(1)],
            ['unmapped', 'multiple_mappings', 'target_non_autosomal', 'target_not_single_base'],
            default='mapped_unique')
        invalid = frame.mapping_status.ne('mapped_unique')
        frame.loc[invalid, ['hg38_chr', 'hg38_start', 'hg38_end', 'mapping_strand']] = np.nan
        outputs.append(frame)
    result = pd.concat(outputs, ignore_index=True)
    for col in ['hg38_start', 'hg38_end']:
        result[col] = result[col].astype('Int64')
    return result, fingerprints


def read_score_union(score_dir, extra_cache=None):
    frames, audit, fingerprints = [], [], {}
    for prefix in 'hcp':
        path = score_dir / f'{prefix}vars_phylop.tsv'
        frame = pd.read_csv(path, sep='\t', header=None,
                            names=KEY + ['id', 'phylop'])
        audit.append({'file': str(path), 'rows': len(frame),
                      'scoreless_rows': int(frame.phylop.isna().sum())})
        frame = frame.loc[frame.phylop.notna(), KEY + ['phylop']]
        validate_bed(frame, point=True)
        frames.append(frame)
        fingerprints[str(path)] = sha256(path)
    if extra_cache is not None and extra_cache.exists():
        frames.append(pd.read_csv(extra_cache, sep='\t')[KEY + ['phylop']].dropna())
        fingerprints[str(extra_cache)] = sha256(extra_cache)
    # Additional local mammalian hg38 annotations; never mix primate tracks.
    for path, columns in [(score_dir.parent / 'hsnps.phylop.bed', [4, 5, 6, 8])]:
        frame = pd.read_csv(path, sep='\t', header=None, usecols=columns)
        frame.columns = KEY + ['phylop']
        # bedtools -wao encodes a non-overlap as '.', -1, -1, -1.
        # A valid phyloP of -1 at a real genomic interval must be retained.
        missing = frame.chr.eq('.') | frame.start.lt(0)
        audit.append({'file':str(path), 'rows':len(frame), 'scoreless_rows':int(missing.sum())})
        frame = frame.loc[~missing].copy()
        validate_bed(frame, point=True)
        frames.append(frame)
        fingerprints[str(path)] = sha256(path)
    union = pd.concat(frames, ignore_index=True)
    assert np.isfinite(union.phylop).all()
    assert union.groupby(KEY).phylop.nunique().max() == 1, 'Conflicting phyloP scores'
    return union.drop_duplicates(KEY), pd.DataFrame(audit), fingerprints


def attach_scores(sites, scores):
    rename = {col: f'hg38_{col}' for col in KEY}
    out = sites.merge(scores.rename(columns=rename), on=list(rename.values()),
                      how='left', validate='many_to_one')
    out['phylop_status'] = np.where(out.phylop.notna(), 'scored',
        np.where(out.hg38_chr.notna(), 'absent_from_score_cache', 'no_usable_mapping'))
    return out


def make_memberships(sites, distance=500, exclusive=False):
    pro = sites.promoter_distance_bp.le(distance)
    enh = sites.enhancer_distance_bp.le(distance)
    outputs = []
    for label, mask in [('Promoter', pro & ~enh if exclusive else pro),
                        ('Enhancer', enh & ~pro if exclusive else enh)]:
        outputs.append(sites.loc[mask].assign(element=label))
    return pd.concat(outputs, ignore_index=True)


def summarize(memberships):
    rows = []
    for (species, element), frame in memberships.groupby(['species', 'element'], sort=False):
        scores = frame.phylop.dropna()
        mapped_count = int(frame.hg38_chr.notna().sum())
        rows.append(dict(species=species, element=element, eligible_sites=len(frame),
            mapped_sites=mapped_count, scored_sites=len(scores), score_coverage=len(scores)/len(frame),
            score_coverage_given_mapping=len(scores)/mapped_count if mapped_count else np.nan,
            median=scores.median(), q25=scores.quantile(.25), q75=scores.quantile(.75),
            mean=scores.mean()))
    return pd.DataFrame(rows)


def compare(memberships):
    rows = []
    for species in SPECIES:
        group = memberships.loc[memberships.species.eq(species)]
        pro = group.loc[group.element.eq('Promoter'), 'phylop'].dropna().to_numpy()
        enh = group.loc[group.element.eq('Enhancer'), 'phylop'].dropna().to_numpy()
        if not len(pro) or not len(enh):
            rows.append(dict(species=species, n_promoter=len(pro), n_enhancer=len(enh),
                median_difference=np.nan, probability_promoter_higher=np.nan, ks_distance=np.nan))
            continue
        u = stats.mannwhitneyu(pro, enh, alternative='two-sided').statistic
        rows.append(dict(species=species, n_promoter=len(pro), n_enhancer=len(enh),
            median_difference=np.median(pro)-np.median(enh),
            probability_promoter_higher=u/(len(pro)*len(enh)),
            ks_distance=stats.ks_2samp(pro, enh, method='asymp').statistic))
    return pd.DataFrame(rows)


def plot_distributions(memberships, output, stem):
    colors = {'Promoter': '#323C52', 'Enhancer': '#D3832B'}
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.3), sharex=True, sharey='row', layout='constrained')
    finite = memberships.phylop.dropna()
    lo, hi = (float(finite.min()), float(finite.max())) if len(finite) else (-1., 1.)
    pad = max((hi-lo)*.02, .1)
    grid = np.linspace(lo-pad, hi+pad, 1500)
    for col, species in enumerate(SPECIES):
        for element, color in colors.items():
            values = memberships.loc[memberships.species.eq(species) &
                                      memberships.element.eq(element), 'phylop'].dropna().to_numpy()
            label = f'{element} (n={len(values):,})'
            if len(values) > 1 and np.ptp(values) > 0:
                density = stats.gaussian_kde(values)(grid)
                axes[0, col].plot(grid, density, color=color, label=label, lw=1.7,
                                   ls='-' if element == 'Promoter' else '--')
            elif len(values):
                axes[0, col].axvline(values[0], color=color, label=label)
            else:
                axes[0, col].plot([], [], color=color, label=label)
            if len(values):
                x = np.sort(values)
                axes[1, col].step(x, np.arange(1, len(x)+1)/len(x), where='post',
                    color=color, lw=1.5, ls='-' if element == 'Promoter' else '--')
        axes[0, col].set_title(species, fontweight='bold')
        axes[0, col].legend(frameon=False, fontsize=8.5)
        axes[1, col].set_xlabel('Mammalian phyloP')
        for ax in axes[:, col]:
            ax.set_xlim(lo-pad, hi+pad)
            ax.spines[['top', 'right']].set_visible(False)
            ax.axvline(0, color='.8', lw=.6, zorder=0)
    axes[0, 0].set_ylabel('Density')
    axes[1, 0].set_ylabel('Cumulative fraction')
    axes[1, 0].set_ylim(0, 1.02)
    for ext in ['png', 'pdf']:
        fig.savefig(output / f'{stem}.{ext}', dpi=180)
    plt.close(fig)


def prepare(root, input_dir, score_dir, chain_dir, executable, output, limit=None):
    output.mkdir(parents=True, exist_ok=True)
    sites, audit, fingerprints = load_native_sites(input_dir, limit=limit)
    sites, chain_fps = lift_sites(sites, chain_dir, executable, output / 'liftover')
    scores, score_audit, score_fps = read_score_union(score_dir,
        root / 'notebook/results/variant_age_plots/phylop_hg38.tsv')
    sites = attach_scores(sites, scores)
    sites.to_csv(output / 'mapped_sites.tsv.gz', sep='\t', index=False)
    audit.to_csv(output / 'input_audit.tsv', sep='\t', index=False)
    score_audit.to_csv(output / 'historical_score_audit.tsv', sep='\t', index=False)
    # All eligible sites are requested, allowing later distance-cutoff changes.
    targets = sites.loc[sites.hg38_chr.notna(), ['hg38_chr', 'hg38_start', 'hg38_end']].drop_duplicates()
    targets.columns = KEY
    targets.sort_values(KEY).to_csv(output / 'targets_hg38.bed', sep='\t', index=False, header=False)
    manifest = {'input_sha256': fingerprints | chain_fps | score_fps,
        'builds': {s: b for s, (_, b, _) in SPECIES.items()},
        'phyloP_build': 'hg38', 'coordinate_convention': '0-based half-open BED',
        'target_sites': len(targets), 'targets_sha256': sha256(output / 'targets_hg38.bed'),
        'mapped_sites_sha256': sha256(output / 'mapped_sites.tsv.gz'),
        'liftover_executable': str(executable), 'liftover_sha256': sha256(executable),
        'source_directory': '/n/data2/hms/dbmi/sunyaev/lab/emkoch/raKLette/data/phylogenetic_constraint/zoonomia_phylop_mammals',
        'track': 'phyloP241wayBW',
        'track_url': 'https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons241way'}
    (output / 'input_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(audit.to_string(index=False))
    print(sites.groupby(['species', 'mapping_status', 'phylop_status']).size().to_string())
    return sites, manifest


def finalize_local_cache(root, score_dir, output):
    """Reconcile every available local mammalian score at exact hg38 coordinates."""
    sites = pd.read_csv(output / 'mapped_sites.tsv.gz', sep='\t',
                        dtype={'hg38_start':'Int64', 'hg38_end':'Int64'})
    scores, audit, fingerprints = read_score_union(score_dir,
        root / 'notebook/results/variant_age_plots/phylop_hg38.tsv')
    targets = pd.read_csv(output / 'targets_hg38.bed', sep='\t', names=KEY)
    cache = targets.merge(scores, on=KEY, how='left', validate='one_to_one')
    cache['phylop_status'] = np.where(cache.phylop.notna(), 'scored', 'absent_from_local_cache')
    cache.to_csv(output / 'phylop_hg38.tsv', sep='\t', index=False)
    manifest = json.loads((output / 'input_manifest.json').read_text())
    manifest['input_sha256'].update(fingerprints)
    (output / 'input_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    score_manifest = {**manifest, 'cache_sha256': sha256(output / 'phylop_hg38.tsv'),
        'source_mode':'union_of_existing_local_mammalian_hg38_annotations',
        'scored_sites':int(cache.phylop.notna().sum()),
        'missing_interpretation':'Absent from available local annotations; not evidence of absence in full track'}
    (output / 'phylop_manifest.json').write_text(json.dumps(score_manifest, indent=2)+'\n')
    audit.to_csv(output / 'historical_score_audit.tsv', sep='\t', index=False)
    final = attach_scores(sites.drop(columns=['phylop','phylop_status']), cache[KEY+['phylop']])
    print(summarize(make_memberships(final)).to_string(index=False))
    return final


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    comparative = Path.home() / 'comparative_colocalization/data'
    prepare(root, comparative / 'intermediate_data/snps_elements_enrichments',
        comparative / 'phylop/scores', Path.home() / 'data/liftover',
        Path.home() / 'bin/liftOver', root / 'notebook/results/all_species_enh_pro_eqtls' /
        ('pilot' if args.pilot else 'cache'), limit=100 if args.pilot else None)
