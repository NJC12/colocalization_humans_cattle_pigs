"""Verify the cached regulatory interval unions against original annotations."""
from pathlib import Path
import json
import pandas as pd
from all_species_enh_pro_eqtls import sha256, KEY

root = Path(__file__).resolve().parents[1]
eqtl = Path.home()/'eqtl_selection/data/chromhmm'
cached = Path.home()/'comparative_colocalization/data/intermediate_data/snps_elements_enrichments'
records = []
for prefix in 'hcp':
    for label in ['pro', 'enh']:
        if prefix == 'h':
            path = eqtl/f'hchromhmm/18_state_model/hg38/genomecov_bg_all_18_state_{label}.bed.gz'
            bed = pd.read_csv(path, sep='\t', names=KEY+['count'])
            bed = bed.loc[bed['count'].ge(41), KEY]
        elif prefix == 'c':
            ending = 'e4_active_promoters' if label == 'pro' else 'e7_active_enhancers'
            path = eqtl/f'cchromhmm/njc_cattle_combined_tissues_{ending}.bed'
            bed = pd.read_csv(path, sep='\t', names=KEY+['state'])[KEY]
        else:
            ending = 'e1_promoters' if label == 'pro' else 'e6_enhancers'
            path = eqtl/f'pchromhmm/pan_2021/pig_{ending}.bed'
            bed = pd.read_csv(path, sep='\t', names=KEY)
        merged = []
        for chrom, frame in bed.groupby('chr', sort=True):
            start, end = None, None
            for s, e in frame.sort_values(['start','end'])[['start','end']].itertuples(index=False, name=None):
                if start is not None and s > end:
                    merged.append((chrom,start,end))
                    start, end = s, e
                else:
                    start = s if start is None else start
                    end = e if end is None else max(end,e)
            if start is not None:
                merged.append((chrom,start,end))
        original = pd.DataFrame(merged, columns=KEY).sort_values(KEY).reset_index(drop=True)
        cache = pd.read_csv(cached/f'{prefix}{label}.tsv', sep='\t').sort_values(KEY).reset_index(drop=True)
        pd.testing.assert_frame_equal(original, cache, check_dtype=False)
        records.append({'annotation': prefix+label, 'source':str(path), 'source_sha256':sha256(path),
            'cached':str(cached/f'{prefix}{label}.tsv'), 'intervals':len(cache), 'exact_union_match':True})
out = root/'notebook/results/all_species_enh_pro_eqtls'
(out/'annotation_provenance.json').write_text(json.dumps(records, indent=2)+'\n')
print(pd.DataFrame(records)[['annotation','intervals','exact_union_match']].to_string(index=False))
