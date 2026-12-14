"""Independent boundary, cache, summary and executed-notebook validation."""
from pathlib import Path
import argparse
import gzip
import json
import tempfile
import subprocess
import numpy as np
import pandas as pd
import nbformat
import all_species_enh_pro_all_loci as a
from extract_all_species_enh_pro_all_loci import extract


def toy():
    with tempfile.TemporaryDirectory(prefix='all-loci-check-') as name:
        root=Path(name)
        target=root/'targets.bed'
        target.write_text('chr1\t2\t5\nchr1\t7\t10\n')
        with gzip.open(root/'chr1.bed.gz','wt') as f:
            f.write('chr1\t0\t3\tunused\t-1\nchr1\t3\t4\tunused\t2.27\n'
                    'chr1\t4\t8\tunused\t0.123\nchr1\t9\t11\tunused\t4.5\n')
        extract(1,target,root,root/'result')
        observed=pd.read_csv(root/'result/chr1.bed.gz',sep='\t',header=None)
        expected=pd.DataFrame([['chr1',2,3,-1],['chr1',3,4,2.27],['chr1',4,5,.123],
                               ['chr1',7,8,.123],['chr1',9,10,4.5]])
        pd.testing.assert_frame_equal(observed,expected)
        stats=json.loads((root/'result/chr1.json').read_text())
        assert (stats['target_bases'],stats['scored_bases'],stats['missing_bases'])==(6,5,1)
    print('Synthetic half-open clipping, boundary, gap, -1 and threshold checks passed')


def pilot():
    path=a.OUT/'o2/parts/chr22.bed.gz'
    bed=pd.read_csv(path,sep='\t',names=['chr','start','end','phylop'])
    prior=pd.read_csv(a.ROOT/'notebook/results/all_species_enh_pro_eqtls/cache/phylop_hg38.tsv',sep='\t')
    prior=prior.loc[prior.chr.eq('chr22')]
    # Only previously queried bases that belong to this broader target union.
    targets=pd.read_csv(a.OUT/'cache/targets_hg38.bed',sep='\t',names=['chr','start','end'])
    t=targets.loc[targets.chr.eq('chr22')]
    j=np.searchsorted(t.start,prior.start,side='right')-1
    keep=j>=0; keep[keep] &= prior.start.to_numpy()[keep]<t.end.to_numpy()[j[keep]]
    prior=prior.loc[keep]
    j=np.searchsorted(bed.start,prior.start,side='right')-1
    found=j>=0; found[found] &= prior.start.to_numpy()[found]<bed.end.to_numpy()[j[found]]
    values=np.full(len(prior),np.nan)
    values[found]=bed.phylop.to_numpy()[j[found]]
    assert np.allclose(values,prior.phylop,rtol=0,atol=1e-9,equal_nan=True)
    a.dump(a.OUT/'validation/extraction_pilot.json',dict(chromosome=22,existing_target_score_checks=len(prior),
        discrepancies=0,output_sha256=a.sha256(path)))
    print('Chromosome22 extraction concordance:',len(prior),'prior target bases')


def final():
    cache=a.OUT/'cache'; result=a.OUT/'results'
    input_manifest=json.loads((cache/'input_manifest.json').read_text())
    native_manifest=json.loads((cache/'native_score_manifest.json').read_text())
    score_manifest=json.loads((cache/'score_manifest.json').read_text())
    for filename,digest in {**input_manifest['mapping_sha256'],**native_manifest['files']}.items():
        assert a.sha256(cache/filename)==digest,filename
    for record in score_manifest['chromosomes']:
        chrom=record['chromosome']
        for kind in ['position','phylop']:
            assert a.sha256(cache/f'hg38_chr{chrom}_{kind}.npy')==record[f'{kind}_sha256']
    summary=pd.read_csv(result/'main_summary.tsv',sep='\t')
    intervals=pd.read_csv(result/'per_interval_summary.tsv.gz',sep='\t')
    source_intervals=pd.read_csv(cache/'intervals.tsv.gz',sep='\t')
    assert len(intervals)==len(source_intervals) and not intervals.interval_id.duplicated().any()
    assert set(intervals.interval_id)==set(source_intervals.interval_id)
    assert np.array_equal(intervals.native_bases,intervals.end-intervals.start)
    assert np.array_equal(intervals.native_bases, intervals.mapped_bases+intervals.unmapped_bases+
                          intervals.multimapped_bases+intervals.nonautosomal_target_bases)
    assert np.array_equal(intervals.mapped_bases,intervals.scored_bases+intervals.not_in_track_bases)
    assert intervals.loc[intervals.scored_bases.eq(0),['mean_phylop','max_phylop','median_phylop']].isna().all().all()
    freq=pd.read_csv(result/'score_frequencies.tsv.gz',sep='\t')
    for row in summary.itertuples():
        f=freq.loc[freq.species.eq(row.species)&freq.element.eq(row.element)]
        per=intervals.loc[intervals.species.eq(row.species)&intervals.element.eq(row.element)]
        assert int(f.bases.sum())==row.scored_bases==per.scored_bases.sum()
        assert row.native_bases==per.native_bases.sum() and row.mapped_bases==per.mapped_bases.sum()
        expected_mean=np.dot(f.phylop,f.bases)/f.bases.sum()
        assert np.isclose(row.mean_phylop,expected_mean,rtol=0,atol=1e-12)
        assert np.isclose(row.mean_phylop,np.dot(per.mean_phylop.fillna(0),per.scored_bases)/row.scored_bases,rtol=0,atol=1e-12)
        assert row.count_ge_2_27==f.loc[f.phylop.ge(2.27),'bases'].sum()==per.count_ge_2_27.sum()
        assert np.isclose(row.proportion_ge_2_27,row.count_ge_2_27/row.scored_bases,rtol=0,atol=1e-14)
        assert row.max_phylop==per.max_phylop.max()==f.phylop.max()
    for metric,name in [('mean_phylop','mean_phylop_by_category.tsv'),
                        ('proportion_ge_2_27','proportion_phylop_ge_2_27_by_category.tsv')]:
        saved=pd.read_csv(result/name,sep='\t',index_col=0)
        expected=summary.pivot(index='species',columns='element',values=metric).reindex(index=a.SPECIES,columns=['Promoter','Enhancer'])
        assert saved.shape==(3,2) and np.allclose(saved,expected,rtol=0,atol=1e-14)
    # Independent retrieval checks sample individual complete loci, including
    # zero-score and partly-mapped intervals, without recomputing O2 scores.
    sampled=intervals.groupby(['species','element']).sample(n=5,random_state=13077)
    for row in sampled.itertuples():
        bases=a.load_interval_scores(row.interval_id)
        assert len(bases)==row.native_bases and bases.start.iloc[0]==row.start and bases.end.iloc[-1]==row.end
        x=bases.phylop.dropna()
        assert len(x)==row.scored_bases
        if len(x):
            assert np.isclose(x.mean(),row.mean_phylop,rtol=0,atol=1e-12)
            assert x.max()==row.max_phylop and np.isclose(x.median(),row.median_phylop)
            assert int(x.ge(2.27).sum())==row.count_ge_2_27
    notebook=a.ROOT/'figures_and_tables/all_species_enh_pro_all_loci.ipynb'
    nb=nbformat.read(notebook,as_version=4)
    codes=[cell for cell in nb.cells if cell.cell_type=='code']
    assert all(cell.execution_count is not None for cell in codes)
    outputs=[o for cell in codes for o in cell.outputs]
    assert not any(o.output_type=='error' for o in outputs)
    figures=sum('image/png' in o.get('data',{}) for o in outputs)
    assert figures==7,figures
    for stem in ['density_plots/phylop_split_density','density_plots/phylop_split_density_full_range','phylop_ecdf',
                 'human_eqtl_age_coloc/colocalizing_fraction_by_age',
                 'human_eqtl_age_coloc_5kb/colocalizing_fraction_by_age',
                 'human_eqtl_age_coloc_10bins/colocalizing_fraction_by_age',
                 'human_eqtl_age_coloc_5kb_10bins/colocalizing_fraction_by_age']:
        for ext in ['png','pdf']:
            assert (result/f'{stem}.{ext}').stat().st_size>1000
    audit=dict(status='passed',executed_code_cells=len(codes),embedded_figures=figures,
        notebook_sha256=a.sha256(notebook),intervals=len(intervals),sampled_loci=len(sampled),
        group_memberships_scored=int(summary.scored_bases.sum()),
        existing_eqtl_score_checks=native_manifest['existing_eqtl_score_checks'],
        cached_target_bases=input_manifest['target_bases'],
        cache_fingerprints_checked=True,per_interval_and_baseweighted_summaries_checked=True)
    a.dump(a.OUT/'validation/final_validation.json',audit)
    print(json.dumps(audit,indent=2))


def render():
    output=a.OUT/'visual_qa';output.mkdir(exist_ok=True)
    for name,stem in [('split_density','density_plots/phylop_split_density'),
                      ('split_density_full_range','density_plots/phylop_split_density_full_range'),
                      ('ecdf','phylop_ecdf'),
                      ('human_eqtl_age_coloc','human_eqtl_age_coloc/colocalizing_fraction_by_age'),
                      ('human_eqtl_age_coloc_5kb','human_eqtl_age_coloc_5kb/colocalizing_fraction_by_age'),
                      ('human_eqtl_age_coloc_10bins','human_eqtl_age_coloc_10bins/colocalizing_fraction_by_age'),
                      ('human_eqtl_age_coloc_5kb_10bins','human_eqtl_age_coloc_5kb_10bins/colocalizing_fraction_by_age')]:
        source=a.OUT/'results'/f'{stem}.pdf'
        subprocess.run(['/opt/homebrew/bin/pdftoppm','-png','-singlefile','-r','150',
                        str(source),str(output/name)],check=True)
    print('Rendered all seven PDFs for visual inspection')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['toy','pilot','final','render'])
    args=parser.parse_args(); globals()[args.mode]()
