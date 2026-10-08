"""Local, base-resolved promoter/enhancer conservation caches and summaries.

All coordinates are zero-based half-open. Livestock mappings are evaluated at
each occupied native base, never by stretching a lifted regulatory interval.
"""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
import time
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'notebook/results/all_species_enh_pro_all_loci'
INPUT = Path.home() / 'comparative_colocalization/data/intermediate_data/snps_elements_enrichments'
CHAINS = Path.home() / 'data/liftover'
SPECIES = {'Human': ('h', 'hg38', 22), 'Cattle': ('c', 'bosTau9', 29), 'Pig': ('p', 'susScr11', 18)}
STATUS = {0: 'unmapped', 1: 'mapped_unique', 2: 'multiple_mappings', 3: 'target_non_autosomal'}


def sha256(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + '\n')


def union_intervals(starts, ends):
    order = np.argsort(starts, kind='stable')
    starts, ends = np.asarray(starts)[order], np.asarray(ends)[order]
    prior = np.maximum.accumulate(ends)
    first = np.r_[True, starts[1:] > prior[:-1]]
    indices = np.flatnonzero(first)
    return starts[indices], np.maximum.reduceat(ends, indices)


def search_positions(positions, query):
    # Matching dtypes is consequential: NumPy otherwise casts the ENTIRE
    # int32 native chromosome array for each int64/Python-int query.
    return np.searchsorted(positions,np.asarray(query,dtype=positions.dtype))


def load_intervals():
    rows, fingerprints = [], {}
    for sp, (prefix, build, nchrom) in SPECIES.items():
        for element, suffix in [('Promoter', 'pro'), ('Enhancer', 'enh')]:
            path = INPUT / f'{prefix}{suffix}.tsv'
            bed = pd.read_csv(path, sep='\t')
            assert (bed.start >= 0).all() and (bed.end > bed.start).all()
            autosomes = [f'chr{i}' for i in range(1, nchrom + 1)]
            bed = bed.loc[bed.chr.isin(autosomes)].copy()
            # Existing annotations are already unions within each class.
            for _, part in bed.groupby('chr'):
                part = part.sort_values('start')
                assert np.all(part.start.to_numpy()[1:] >= part.end.to_numpy()[:-1])
            bed['species'], bed['element'], bed['native_build'] = sp, element, build
            bed['interval_id'] = [f'{prefix}_{suffix}_{i:06d}' for i in range(len(bed))]
            rows.append(bed)
            fingerprints[str(path)] = sha256(path)
    return pd.concat(rows, ignore_index=True), fingerprints


def prepare():
    """Pack the native annotation union and apply every chain alignment block."""
    started = time.monotonic()
    cache = OUT / 'cache'
    cache.mkdir(parents=True, exist_ok=True)
    intervals, fingerprints = load_intervals()
    prior = pd.read_csv(cache/'intervals.tsv.gz',sep='\t') if (cache/'intervals.tsv.gz').exists() else None
    reuse_human = prior is not None and prior.loc[prior.species.eq('Human')].reset_index(drop=True).equals(
        intervals.loc[intervals.species.eq('Human')].reset_index(drop=True))
    intervals.to_csv(cache / 'intervals.tsv.gz', sep='\t', index=False)
    targets = {i: [] for i in range(1, 23)}
    mappings, audit = {}, []
    for sp, (_, build, nchrom) in SPECIES.items():
        selected = intervals.loc[intervals.species.eq(sp)]
        # Human identity maps can safely resume an interrupted preparation.
        if sp == 'Human' and reuse_human and all((cache/f'{sp}_{chrom}_mapping.npz').exists() for chrom in selected.chr.unique()):
            for chrom,bed in selected.groupby('chr',sort=False):
                starts,ends=union_intervals(bed.start.to_numpy(),bed.end.to_numpy())
                targets[int(chrom[3:])].extend(zip(starts.tolist(),ends.tolist()))
                path=cache/f'{sp}_{chrom}_mapping.npz'
                mappings[path.name]=sha256(path)
                for code,label in STATUS.items():
                    audit.append(dict(species=sp,chr=chrom,mapping_status=label,
                        bases=int((ends-starts).sum()) if code==1 else 0))
            print('Reused completed human identity mappings',flush=True)
            continue
        arrays = {}
        for chrom, bed in selected.groupby('chr', sort=False):
            starts, ends = union_intervals(bed.start.to_numpy(), bed.end.to_numpy())
            positions = np.concatenate([np.arange(a, b, dtype=np.int32) for a, b in zip(starts, ends)])
            n = len(positions)
            arrays[chrom] = dict(position=positions, hg38_position=np.full(n, -1, dtype=np.int32),
                                hg38_chromosome=np.zeros(n, dtype=np.uint8),
                                strand=np.zeros(n, dtype=np.int8), candidates=np.zeros(n, dtype=np.uint8))
        if sp == 'Human':
            for chrom, a in arrays.items():
                a['hg38_position'][:] = a['position']
                a['hg38_chromosome'][:] = int(chrom[3:])
                a['strand'][:] = 1
                a['candidates'][:] = 1
        else:
            chain = CHAINS / f'{build}ToHg38.over.chain'
            fingerprints[str(chain)] = sha256(chain)
            # In UCSC .over.chain the native assembly is the t side, hg38 q side.
            with chain.open() as f:
                relevant = False
                for line in f:
                    row = line.split()
                    if not row:
                        continue
                    if row[0] == 'chain':
                        _, _, tname, _, tstrand, tstart, _, qname, qsize, qstrand, qstart, _, _ = row
                        assert tstrand == '+'
                        t, q, qsize = int(tstart), int(qstart), int(qsize)
                        relevant = tname in arrays
                        target_chr = int(qname[3:]) if qname in {f'chr{i}' for i in range(1, 23)} else 0
                        continue
                    size = int(row[0])
                    if relevant:
                        a = arrays[tname]
                        lo, hi = search_positions(a['position'], [t, t + size])
                        if hi > lo:
                            p = a['position'][lo:hi]
                            a['hg38_position'][lo:hi] = q + p - t if qstrand == '+' else qsize - 1 - (q + p - t)
                            a['hg38_chromosome'][lo:hi] = target_chr
                            a['strand'][lo:hi] = 1 if qstrand == '+' else -1
                            # Saturation at two retains the only consequential distinction.
                            a['candidates'][lo:hi] = np.minimum(a['candidates'][lo:hi] + 1, 2)
                    if len(row) == 3:
                        t += size + int(row[1]); q += size + int(row[2])
            print(f'{sp}: chain blocks applied', flush=True)
        for chrom, a in arrays.items():
            status = np.where(a['candidates'] == 0, 0,
                     np.where(a['candidates'] > 1, 2, np.where(a['hg38_chromosome'] == 0, 3, 1))).astype(np.uint8)
            a['mapping_status'] = status
            invalid = status != 1
            a['hg38_position'][invalid] = -1
            a['hg38_chromosome'][invalid] = 0
            a['strand'][invalid] = 0
            path = cache / f'{sp}_{chrom}_mapping.npz'
            np.savez_compressed(path, **a)
            mappings[path.name] = sha256(path)
            for code, label in STATUS.items():
                audit.append(dict(species=sp, chr=chrom, mapping_status=label, bases=int((status == code).sum())))
            for hgchrom in np.unique(a['hg38_chromosome']):
                if not hgchrom:
                    continue
                pos = np.unique(a['hg38_position'][a['hg38_chromosome'] == hgchrom])
                cut = np.r_[0, np.flatnonzero(np.diff(pos) > 1) + 1, len(pos)]
                targets[int(hgchrom)].extend(zip(pos[cut[:-1]].tolist(), (pos[cut[1:] - 1] + 1).tolist()))
            print(sp, chrom, len(status), 'native union bases', flush=True)
        del arrays
    with (cache / 'targets_hg38.bed').open('w') as f:
        total = 0
        for chrom in range(1, 23):
            pairs = np.asarray(targets[chrom], dtype=np.int64)
            starts, ends = union_intervals(pairs[:, 0], pairs[:, 1])
            for lo, hi in zip(starts, ends):
                f.write(f'chr{chrom}\t{lo}\t{hi}\n')
            total += int((ends - starts).sum())
    pd.DataFrame(audit).to_csv(cache / 'mapping_coverage.tsv', sep='\t', index=False)
    provenance = ROOT / 'notebook/results/all_species_enh_pro_eqtls/annotation_provenance.json'
    shutil.copy2(provenance, cache / provenance.name)
    dump(cache / 'input_manifest.json', dict(input_sha256=fingerprints,
        intervals_sha256=sha256(cache / 'intervals.tsv.gz'), mapping_sha256=mappings,
        targets_sha256=sha256(cache / 'targets_hg38.bed'), target_bases=total,
        coordinate_convention='zero-based half-open', native_builds={sp: v[1] for sp, v in SPECIES.items()},
        mapping='Every occupied base; all chain alignment blocks; accept exactly one candidate mapping to hg38 autosomes',
        software=dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__, platform=platform.platform()),
        elapsed_seconds=time.monotonic() - started, script_sha256=sha256(__file__)))
    print('Distinct hg38 target bases:', total, flush=True)


def validate_mapping():
    """Independent UCSC one-base liftover and existing eQTL mapping concordance."""
    cache = OUT / 'cache'; work = OUT / 'validation'
    work.mkdir(exist_ok=True)
    rng = np.random.default_rng(83019)
    old = pd.read_csv(ROOT / 'notebook/results/all_species_enh_pro_eqtls/cache/mapped_sites.tsv.gz', sep='\t')
    audits = []
    for sp in ['Cattle', 'Pig']:
        expected, rows = {}, []
        for path in sorted(cache.glob(f'{sp}_*_mapping.npz')):
            chrom = path.stem.split('_')[1]
            with np.load(path) as source:
                # NpzFile access decompresses on EVERY indexing operation.
                # Materialize once before sampling individual bases.
                a={key:source[key] for key in source.files}
                # Stratify by status, plus random bases; include both orientations.
                indices = list(rng.choice(len(a['position']), min(100, len(a['position'])), replace=False))
                for code in STATUS:
                    candidates = np.flatnonzero(a['mapping_status'] == code)
                    if len(candidates):
                        indices.extend(rng.choice(candidates, min(25, len(candidates)), replace=False))
                existing = old.loc[old.species.eq(sp) & old.chr.eq(chrom)]
                idx = search_positions(a['position'], existing.start.to_numpy())
                found = idx < len(a['position'])
                found[found] &= a['position'][idx[found]] == existing.start.to_numpy()[found]
                idx, existing = idx[found], existing.loc[found]
                status = existing.mapping_status.to_numpy()
                assert np.array_equal(a['mapping_status'][idx], np.array([{'mapped_unique':1, 'unmapped':0,
                    'multiple_mappings':2, 'target_non_autosomal':3}[v] for v in status]))
                good = status == 'mapped_unique'
                assert np.array_equal(a['hg38_position'][idx[good]], existing.loc[good, 'hg38_start'].to_numpy())
                assert np.array_equal(a['hg38_chromosome'][idx[good]], existing.loc[good, 'hg38_chr'].str[3:].astype(int).to_numpy())
                for i in np.unique(indices):
                    ident = f'{chrom}_{int(i)}'; pos = int(a['position'][i])
                    rows.append((chrom, pos, pos+1, ident, 0, '+'))
                    expected[ident] = (int(a['mapping_status'][i]), int(a['hg38_chromosome'][i]),
                                       int(a['hg38_position'][i]), int(a['strand'][i]))
                audits.append(dict(species=sp, chr=chrom, existing_eqtl_checks=len(existing)))
        src, dst, bad = [work / f'{sp}_{kind}.bed' for kind in ['sample', 'lifted', 'unmapped']]
        pd.DataFrame(rows).to_csv(src, sep='\t', header=False, index=False)
        cmd = [str(Path.home()/'bin/liftOver'), '-minMatch=1', '-multiple', '-minSizeQ=1', '-minSizeT=1',
               str(src), str(CHAINS/f'{SPECIES[sp][1]}ToHg38.over.chain'), str(dst), str(bad)]
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        lifted = pd.read_csv(dst, sep='\t', names=['chr','start','end','id','score','strand'])
        by_id = {key: part for key, part in lifted.groupby('id')}
        for ident, (code, chrom, pos, strand) in expected.items():
            part = by_id.get(ident)
            n = 0 if part is None else len(part)
            observed = 0 if n == 0 else 2 if n > 1 else 1 if part.iloc[0]['chr'] in [f'chr{i}' for i in range(1,23)] else 3
            assert observed == code, (sp, ident, observed, code)
            if code == 1:
                r = part.iloc[0]
                assert (r['chr'], r['start'], r['end'], r['strand']) == (f'chr{chrom}', pos, pos+1, '+' if strand == 1 else '-')
        dump(work / f'{sp}_mapping_checks.json', dict(sampled_bases=len(expected), command=cmd,
             result='All candidates, statuses, exact positions and orientations agree with UCSC liftOver', stderr=result.stderr))
    pd.DataFrame(audits).to_csv(work / 'existing_eqtl_mapping_checks.tsv', sep='\t', index=False)
    print('Independent mapping validation passed', flush=True)


def cache_scores(wait_for_parts=False):
    """Convert extracted target BED records to sorted exact-value local arrays."""
    cache = OUT / 'cache'; parts = OUT / 'o2/parts'
    manifest = json.loads((cache/'input_manifest.json').read_text())
    targets=pd.read_csv(cache/'targets_hg38.bed',sep='\t',names=['chr','start','end'])
    audit = []
    for chrom in range(1, 23):
        deadline=time.monotonic()+1800
        while wait_for_parts and not ((parts/f'chr{chrom}.json').exists() and (parts/f'chr{chrom}.bed.gz').exists()):
            if time.monotonic()>deadline:
                raise TimeoutError(f'No completed local transfer for chromosome {chrom}')
            time.sleep(5)
        info = json.loads((parts/f'chr{chrom}.json').read_text())
        source = parts/f'chr{chrom}.bed.gz'
        assert info['targets_sha256'] == manifest['targets_sha256']
        assert info['output_sha256'] == sha256(source)
        bed = pd.read_csv(source, sep='\t', names=['chr','start','end','phylop'])
        assert bed.chr.eq(f'chr{chrom}').all() and bed.end.gt(bed.start).all()
        assert np.isfinite(bed.phylop).all()
        assert np.all(bed.start.to_numpy()[1:] >= bed.end.to_numpy()[:-1])
        requested=targets.loc[targets.chr.eq(f'chr{chrom}')]
        assert int((requested.end-requested.start).sum())==info['target_bases']
        assert int((bed.end-bed.start).sum())==info['scored_bases']
        for low in range(0,len(bed),1_000_000):
            part=bed.iloc[low:low+1_000_000]
            indices=np.searchsorted(requested.start.to_numpy(),part.start.to_numpy(),side='right')-1
            assert (indices>=0).all()
            assert np.all(part.end.to_numpy()<=requested.end.to_numpy()[indices])
        # The track is basewise; permit compressed constant-score runs too.
        lengths = (bed.end-bed.start).to_numpy()
        if np.all(lengths == 1):
            positions, values = bed.start.to_numpy(dtype=np.int32), bed.phylop.to_numpy(dtype=np.float64)
        else:
            positions = np.concatenate([np.arange(a,b,dtype=np.int32) for a,b in zip(bed.start,bed.end)])
            values = np.repeat(bed.phylop.to_numpy(dtype=np.float64), lengths)
        position_path = cache/f'hg38_chr{chrom}_position.npy'
        score_path = cache/f'hg38_chr{chrom}_phylop.npy'
        # Memory-mapped arrays avoid repeatedly decompressing whole human
        # chromosomes when a livestock chromosome spans several human ones.
        np.save(position_path, positions)
        np.save(score_path, values)
        audit.append(dict(chromosome=chrom, target_bases=info['target_bases'], scored_bases=len(values),
                          missing_bases=info['target_bases']-len(values),
                          position_sha256=sha256(position_path), phylop_sha256=sha256(score_path)))
        print('Cached', chrom, len(values), 'scores', flush=True)
        del bed, positions, values
    dump(cache/'score_manifest.json', dict(track='hg38 Zoonomia 241 mammalian phyloP', chromosomes=audit,
        targets_sha256=manifest['targets_sha256'], score_dtype='float64; retain exact source decimal precision',
        missing='Absence from a fully scanned target union is not_in_track; never filled with zero'))


def native_scores(sp, chrom):
    """Reconstruct every native base and score from LOCAL caches only."""
    cache = OUT/'cache'
    with np.load(cache/f'{sp}_{chrom}_mapping.npz') as data:
        a = {k: data[k] for k in data.files}
    values = np.full(len(a['position']), np.nan, dtype=np.float64)
    for hgchrom in np.unique(a['hg38_chromosome']):
        if hgchrom == 0:
            continue
        ix = np.flatnonzero(a['hg38_chromosome'] == hgchrom)
        starts = np.load(cache/f'hg38_chr{hgchrom}_position.npy',mmap_mode='r')
        scores = np.load(cache/f'hg38_chr{hgchrom}_phylop.npy',mmap_mode='r')
        query = a['hg38_position'][ix]
        j = np.searchsorted(starts, query)
        valid = j < len(starts)
        valid[valid] &= starts[j[valid]] == query[valid]
        values[ix[valid]] = scores[j[valid]]
    a['phylop'] = values
    return a


def load_interval_scores(interval_id):
    """Return every base of one saved annotation, using only local NPZ caches.

    Includes failed mappings and missing scores, plus explicit mapping status.
    Overlapping annotations can be queried separately by their stable IDs.
    """
    intervals = pd.read_csv(OUT/'cache/intervals.tsv.gz',sep='\t')
    match = intervals.loc[intervals.interval_id.eq(interval_id)]
    if len(match) != 1:
        raise KeyError(interval_id)
    row = match.iloc[0]
    with np.load(OUT/'cache'/f'{row.species}_{row.chr}_native_scores.npz') as a:
        lo, hi = search_positions(a['position'],[row.start,row.end])
        data = {key:a[key][lo:hi] for key in a.files}
    frame = pd.DataFrame(data).rename(columns={'position':'start'})
    frame['end'] = frame.start+1
    frame['chr'], frame['interval_id'] = row.chr, interval_id
    frame['mapping_status'] = frame.mapping_status.map(STATUS)
    frame['phylop_status'] = np.where(np.isfinite(frame.phylop),'scored',
        np.where(frame.mapping_status.eq('mapped_unique'),'not_in_track',frame.mapping_status))
    return frame


def analyze():
    """Cache native values, interval summaries and lossless score frequency tables."""
    cache = OUT/'cache'; result = OUT/'results'
    result.mkdir(exist_ok=True)
    manifest = json.loads((cache/'input_manifest.json').read_text())
    for path, digest in manifest['input_sha256'].items():
        assert sha256(path) == digest, f'Changed input: {path}'
    intervals = pd.read_csv(cache/'intervals.tsv.gz', sep='\t')
    interval_rows, frequencies, pooled_frequencies = [], [], []
    native_hashes = {}
    # Original selected-site cache gives an independent score concordance check.
    old = pd.read_csv(ROOT/'notebook/results/all_species_enh_pro_eqtls/results_0bp/proximal_eqtl_sites.tsv.gz', sep='\t')
    checked = 0
    for sp in SPECIES:
        for chrom, bed in intervals.loc[intervals.species.eq(sp)].groupby('chr', sort=False):
            a = native_scores(sp, chrom)
            assert np.all(np.diff(a['position']) > 0)
            valid = np.isfinite(a['phylop'])
            assert np.all(a['mapping_status'][valid] == 1)
            values, counts = np.unique(a['phylop'][valid], return_counts=True)
            pooled_frequencies.append(pd.DataFrame(dict(species=sp, phylop=values, bases=counts)))
            native_path = cache/f'{sp}_{chrom}_native_scores.npz'
            np.savez_compressed(native_path, **a)
            native_hashes[native_path.name] = sha256(native_path)
            prior = old.loc[old.species.eq(sp)&old.chr.eq(chrom)].drop_duplicates('start')
            ix = search_positions(a['position'], prior.start.to_numpy())
            assert np.array_equal(a['position'][ix], prior.start.to_numpy())
            assert np.allclose(a['phylop'][ix], prior.phylop.to_numpy(), rtol=0, atol=1e-9, equal_nan=True)
            checked += len(prior)
            for element, group in bed.groupby('element'):
                group_mask = np.zeros(len(a['position']), dtype=bool)
                for row in group.itertuples():
                    lo, hi = search_positions(a['position'], [row.start, row.end])
                    assert hi-lo == row.end-row.start
                    group_mask[lo:hi] = True
                    score = a['phylop'][lo:hi]; x = score[np.isfinite(score)]
                    status = a['mapping_status'][lo:hi]
                    interval_rows.append(dict(interval_id=row.interval_id, species=sp, element=element,
                        chr=chrom, start=row.start, end=row.end, native_build=row.native_build,
                        native_bases=hi-lo, mapped_bases=int((status==1).sum()), scored_bases=len(x),
                        unmapped_bases=int((status==0).sum()), multimapped_bases=int((status==2).sum()),
                        nonautosomal_target_bases=int((status==3).sum()),
                        not_in_track_bases=int(((status==1)&~np.isfinite(score)).sum()),
                        mean_phylop=float(x.mean()) if len(x) else np.nan,
                        max_phylop=float(x.max()) if len(x) else np.nan,
                        min_phylop=float(x.min()) if len(x) else np.nan,
                        median_phylop=float(np.median(x)) if len(x) else np.nan,
                        count_ge_2_27=int((x>=2.27).sum()),
                        proportion_ge_2_27=float((x>=2.27).mean()) if len(x) else np.nan))
                scores, counts = np.unique(a['phylop'][group_mask & valid], return_counts=True)
                frequencies.append(pd.DataFrame(dict(species=sp, element=element, phylop=scores, bases=counts)))
            print('Summarized', sp, chrom, flush=True)
    per_interval = pd.DataFrame(interval_rows)
    per_interval.to_csv(result/'per_interval_summary.tsv.gz', sep='\t', index=False)
    freq = pd.concat(frequencies).groupby(['species','element','phylop'], sort=True).bases.sum().reset_index()
    freq.to_csv(result/'score_frequencies.tsv.gz', sep='\t', index=False)
    pd.concat(pooled_frequencies).groupby(['species','phylop']).bases.sum().reset_index().to_csv(
        result/'bandwidth_score_frequencies.tsv.gz',sep='\t',index=False)
    summary = []
    for (sp, element), group in per_interval.groupby(['species','element']):
        f = freq.loc[freq.species.eq(sp)&freq.element.eq(element)].sort_values('phylop')
        counts, x = f.bases.to_numpy(dtype=np.int64), f.phylop.to_numpy()
        n = int(counts.sum()); cum = counts.cumsum()
        def quantile(q):
            at = (n-1)*q; low, high = int(np.floor(at)), int(np.ceil(at))
            return float(np.interp(at, [low,high] if low!=high else [low,high+1],
                        [x[np.searchsorted(cum,low+1)], x[np.searchsorted(cum,high+1)]]))
        assert n == group.scored_bases.sum()
        summary.append(dict(species=sp, element=element, intervals=len(group),
            native_bases=int(group.native_bases.sum()), mapped_bases=int(group.mapped_bases.sum()),
            scored_bases=n, mean_phylop=float(np.dot(x, counts)/n), median_phylop=quantile(.5),
            q25=quantile(.25), q75=quantile(.75), min_phylop=float(x.min()), max_phylop=float(x.max()),
            count_ge_2_27=int(counts[x>=2.27].sum()), proportion_ge_2_27=float(counts[x>=2.27].sum()/n)))
    summary = pd.DataFrame(summary)
    summary['mapping_fraction'] = summary.mapped_bases/summary.native_bases
    summary['score_fraction_of_mapped'] = summary.scored_bases/summary.mapped_bases
    summary.to_csv(result/'main_summary.tsv', sep='\t', index=False)
    for metric, filename in [('mean_phylop','mean_phylop_by_category.tsv'),
                             ('proportion_ge_2_27','proportion_phylop_ge_2_27_by_category.tsv')]:
        summary.pivot(index='species',columns='element',values=metric).reindex(index=SPECIES,
            columns=['Promoter','Enhancer']).to_csv(result/filename, sep='\t')
    comparison=[]
    for sp in SPECIES:
        part = freq.loc[freq.species.eq(sp)].pivot(index='phylop',columns='element',values='bases').fillna(0).sort_index()
        p=part.Promoter.to_numpy(); e=part.Enhancer.to_numpy(); cp=p.cumsum()/p.sum(); ce=e.cumsum()/e.sum()
        med=summary.loc[summary.species.eq(sp)].set_index('element').median_phylop
        comparison.append(dict(species=sp, median_difference=float(med.Promoter-med.Enhancer),
            probability_promoter_higher=float(np.dot(p, (e.cumsum()-e+.5*e)/e.sum())/p.sum()),
            ks_distance=float(np.max(np.abs(cp-ce)))))
    pd.DataFrame(comparison).to_csv(result/'main_comparison.tsv',sep='\t',index=False)
    dump(cache/'native_score_manifest.json',dict(files=native_hashes,
        existing_eqtl_score_checks=checked, existing_eqtl_score_discrepancies=0,
        source_score_manifest_sha256=sha256(cache/'score_manifest.json')))
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['prepare','validate_mapping','cache_scores','analyze'])
    parser.add_argument('--wait-for-parts',action='store_true',help='Wait for completed local chromosome transfers when caching scores')
    args = parser.parse_args()
    if args.mode=='cache_scores':
        cache_scores(wait_for_parts=args.wait_for_parts)
    else:
        globals()[args.mode]()
