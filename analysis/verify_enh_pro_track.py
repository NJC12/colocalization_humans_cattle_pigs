"""Check sampled locally scored sites against the primary UCSC hg38 track."""
from pathlib import Path
import json
import urllib.request
import pandas as pd
root = Path(__file__).resolve().parents[1]
out = root/'notebook/results/all_species_enh_pro_eqtls'
sites = pd.read_csv(out/'cache/mapped_sites.tsv.gz', sep='\t')
results = []
for species in ['Human','Cattle','Pig']:
    for strand in (['+'] if species=='Human' else ['+','-']):
        site = sites.loc[sites.species.eq(species) & sites.mapping_strand.eq(strand) & sites.phylop.notna()].iloc[0]
        url = ('https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP241wayBW;'
               f'chrom={site.hg38_chr};start={int(site.hg38_start)};end={int(site.hg38_end)}')
        with urllib.request.urlopen(url, timeout=30) as handle:
            data = json.load(handle)
        record = data['phyloP241wayBW'][0]
        assert record['start'] <= site.hg38_start and record['end'] >= site.hg38_end
        assert abs(record['value'] - site.phylop) < 1e-6
        results.append({'species':species, 'strand':strand, 'site_id':site.site_id,
            'hg38_chr':site.hg38_chr,'hg38_start':int(site.hg38_start),'hg38_end':int(site.hg38_end),
            'local_score':site.phylop,'ucsc_score':record['value'],'url':url})
(out/'ucsc_track_spot_checks.json').write_text(json.dumps(results,indent=2)+'\n')
print('Passed',len(results),'UCSC score and coordinate checks, including both livestock strands.')
