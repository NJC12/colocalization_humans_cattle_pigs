"""Boundary and independent full-data checks for age-binned eQTL fractions."""
from bisect import bisect_left
import json
import numpy as np
import pandas as pd
import human_eqtl_age_coloc as a


def toy():
    calls = pd.DataFrame(dict(chr=['chr1']*3+['chr2'], gene=['g','wrong','g','g'],
                              tissue=['t','t','wrong','t'], end=[10000,20001,20001,20001]))
    queries = pd.DataFrame(dict(chr=['chr1']*5, gene=['g']*4+['absent'], tissue=['t']*5,
                                end=[10000,19999,20000,20001,10000]))
    distance = a.nearest_coloc_distance(queries, calls)
    assert np.array_equal(distance[:4], [0,9999,10000,10001]) and np.isnan(distance[4])
    bed = pd.DataFrame(dict(chr=['chr1']*3, start=[1000,1050,3000], end=[1100,1080,3100]))
    points = pd.DataFrame(dict(chr=['chr1']*7+['chr2'], start=[499,500,999,1000,1099,1100,1599,1000]))
    regulatory = a.regulatory_distance(points, bed)
    assert np.array_equal(regulatory[:7], [501,500,1,0,0,1,500]) and np.isinf(regulatory[7])
    rows = pd.DataFrame(dict(tissue=['t']*5, gene=['g']*5, chr=['chr1']*5,
        end=range(5), alleles=['AC']*5, age_generations=[999,1000,9999,10000,np.nan],
        age_available=[True]*4+[False], age_status=['matched']*4+['unmatched'],
        nearest_same_gene_tissue_coloc_bp=[0,10000,10001,np.nan,0],
        promoter_distance_bp=[500,501,0,600,0], enhancer_distance_bp=[0,600,500,500,0],
        nearest_any_tss_distance_bp=[10001,10000,10001,9999,20000]))
    selected, summary, coverage = a.summarize(rows,[0,1000,10000,np.inf])
    all_bins = summary.loc[summary.panel.eq('All variants')]
    assert list(all_bins.denominator)==[1,2,1] and list(all_bins.colocalizing)==[1,1,0]
    assert list(coverage.age_missing)==[1,1,1]
    assert selected.loc[2,['promoter_proximal','enhancer_proximal']].all()
    # Inclusive any-TSS exclusion, including an enhancer near another gene's TSS.
    boundary=rows.copy()
    boundary['nearest_any_tss_distance_bp']=[10000,10001,10001,np.inf,10000]
    classified,_,_=a.summarize(boundary,[0,1000,10000,np.inf])
    assert list(classified.enhancer_proximal)==[False,False,True,False,False]
    # Tied ages are never split; quantiles can produce unequal bin counts.
    edges = a.equal_count_edges([1,1,1,100,100,100], n_bins=5)
    assert np.array_equal(edges, [0,1,100,np.inf])
    print('Synthetic matching, cutoff, missing-age, overlap and quantile-tie checks passed')


def full(output=a.OUTPUT):
    output = a.Path(output)
    source = a.INPUT
    rows = pd.read_csv(output/'eqtl_associations.tsv.gz', sep='\t')
    manifest=json.loads((output/'run_manifest.json').read_text())
    assert np.array_equal(rows.colocalizing,rows.nearest_same_gene_tissue_coloc_bp.le(manifest['coloc_distance_bp']))
    raw = pd.read_csv(source/'heqtls_all_fm.tsv',sep='\t')
    assert len(rows)==len(raw) and not rows.duplicated(a.ASSOCIATION).any()
    calls = pd.read_csv(source/'henloc.tsv',sep='\t')
    calls['gene']=calls.gene.str.replace(r'\.[0-9]+$','',regex=True)
    by_group = {key: sorted(set(part.end)) for key,part in calls.groupby(['chr','gene','tissue'])}
    expected=[]
    for row in rows.itertuples():
        positions=by_group.get((row.chr,row.gene,row.tissue),[])
        at=bisect_left(positions,row.end)
        neighbors=positions[max(0,at-1):at+1]
        expected.append(min(abs(p-row.end) for p in neighbors) if neighbors else np.nan)
    assert np.allclose(rows.nearest_same_gene_tissue_coloc_bp,expected,equal_nan=True)
    annotations=pd.read_csv(a.ROOT/'notebook/results/compare_multiple_eqtls_shared_gene/fine_mapped_eqtls.tsv',
        sep='\t',usecols=['species','tissue','gene','chr','end','a1','a2','promoter_proximal','enhancer_proximal','distance_to_coloc_bp'])
    annotations=annotations.loc[annotations.species.eq('Human')].copy()
    annotations['alleles']=[''.join(sorted((x,y))) for x,y in zip(annotations.a1,annotations.a2)]
    compared=rows.merge(annotations,on=a.ASSOCIATION,validate='one_to_one',suffixes=('','_existing'))
    assert len(compared)==len(rows)
    assert np.array_equal(compared.promoter_distance_bp.le(500),compared.promoter_proximal_existing)
    assert np.array_equal(compared.enhancer_within_proximity,compared.enhancer_proximal_existing)
    assert np.array_equal(compared.nearest_same_gene_tissue_coloc_bp.le(10000),compared.distance_to_coloc_bp.notna())
    tss=pd.read_csv(source/'htss.tsv',sep='\t')
    by_chr={chrom:sorted(set(part.end)) for chrom,part in tss.groupby('chr')}
    tss_expected=[]
    for row in rows.itertuples():
        positions=by_chr.get(row.chr,[])
        at=bisect_left(positions,row.end)
        neighbors=positions[max(0,at-1):at+1]
        tss_expected.append(min(abs(p-row.end) for p in neighbors) if neighbors else np.inf)
    assert np.array_equal(rows.nearest_any_tss_distance_bp,tss_expected)
    expected_enhancer=(np.isfinite(tss_expected) &
        (np.asarray(tss_expected)>manifest['enhancer_tss_exclusion_bp']) &
        rows.enhancer_distance_bp.le(manifest['proximity_bp']))
    assert np.array_equal(rows.enhancer_proximal,expected_enhancer)
    assert not rows.loc[rows.enhancer_proximal,'nearest_any_tss_distance_bp'].le(10000).any()
    summary=pd.read_csv(output/'age_bin_summary.tsv',sep='\t')
    for row in summary.itertuples():
        selected=rows.loc[rows.age_available & rows.age_generations.ge(row.age_lower) & rows.age_generations.lt(row.age_upper)]
        if row.panel!='All variants':
            selected=selected.loc[selected['promoter_proximal' if row.panel=='Promoter proximal' else 'enhancer_proximal']]
        assert len(selected)==row.denominator and selected.colocalizing.sum()==row.colocalizing
        assert np.isclose(row.fraction,row.colocalizing/row.denominator) if row.denominator else np.isnan(row.fraction)
        if row.denominator:
            assert 0<=row.wilson_lower<=row.fraction<=row.wilson_upper<=1
    ages=pd.read_csv(a.ROOT/'notebook/results/albers_mcvean_2020_variant_ages/matched_variants.tsv',sep='\t')
    ages=ages.loc[ages.file.eq('heqtls_all_fm.tsv') & ages.status.eq('matched')]
    assert rows.loc[rows.age_available,a.SITE].drop_duplicates().shape[0]==len(ages)
    assert not rows.loc[~rows.age_available,'age_bin'].notna().any()
    result=dict(status='passed',associations=len(rows),independent_nearest_distance_checks=len(rows),
                raw_regulatory_flags_match_existing=True,bin_summaries_checked=len(summary),
                independent_any_tss_distance_checks=len(rows),tss_proximal_enhancers_excluded=True,
                age_matched_associations=int(rows.age_available.sum()),age_matched_variants=len(ages))
    (output/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


def versions():
    parent=a.OUTPUT.parent
    tables={}
    for bins in [5,10]:
        for cutoff in [10000,5000]:
            name='human_eqtl_age_coloc'+('_5kb' if cutoff==5000 else '')+('_10bins' if bins==10 else '')
            folder=parent/name
            table=pd.read_csv(folder/'age_bin_summary.tsv',sep='\t')
            assert len(table)==3*bins
            manifest=json.loads((folder/'run_manifest.json').read_text())
            assert manifest['coloc_distance_bp']==cutoff and manifest['enhancer_tss_exclusion_bp']==10000
            assert manifest['y_max']==.30
            tables[bins,cutoff]=table
        wide=tables[bins,10000].merge(tables[bins,5000],on=['panel','bin_index'],validate='one_to_one',suffixes=('_10kb','_5kb'))
        for column in ['age_lower','age_upper','denominator']:
            assert np.array_equal(wide[column+'_10kb'],wide[column+'_5kb'])
        assert wide.colocalizing_5kb.le(wide.colocalizing_10kb).all()
    for cutoff in [10000,5000]:
        detailed=tables[10,cutoff].assign(bin_index=lambda x:x.bin_index//2)
        pooled=detailed.groupby(['panel','bin_index'])[['denominator','colocalizing']].sum().sort_index()
        coarse=tables[5,cutoff].set_index(['panel','bin_index'])[['denominator','colocalizing']].sort_index()
        pd.testing.assert_frame_equal(pooled,coarse)
    result=dict(status='passed',versions=4,shared_denominators_and_edges=True,
                cutoff_numerators_nested=True,ten_bins_pool_exactly_to_five=True,shared_y_max=.30)
    (parent/'human_eqtl_age_versions_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['toy','full','versions'])
    parser.add_argument('--output',type=a.Path,default=a.OUTPUT)
    args=parser.parse_args()
    if args.mode=='full':
        full(args.output)
    elif args.mode=='toy':
        toy()
    else:
        versions()
