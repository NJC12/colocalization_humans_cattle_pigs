"""Check the scientifically consequential interval/mapping/grouping boundaries."""
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from all_species_enh_pro_eqtls import interval_distances, lift_sites, attach_scores, make_memberships, read_score_union, KEY

points = pd.DataFrame({'chr': ['chr1']*8 + ['chr2'],
                      'start': [99, 100, 199, 200, 599, 699, 700, 701, 150]})
points['end'] = points.start + 1
bed = pd.DataFrame([['chr1',100,200], ['chr1',120,140]], columns=KEY)
actual = interval_distances(points, bed)
np.testing.assert_equal(actual, [1, 0, 0, 1, 400, 500, 501, 502, np.nan])

# Independent brute-force oracle exercises nested, overlapping, and shuffled intervals.
rng = np.random.default_rng(42)
for _ in range(20):
    b = pd.DataFrame({'chr': 'chr1', 'start': rng.integers(0, 1000, 50)})
    b['end'] = b.start + rng.integers(1, 200, 50)
    p = pd.DataFrame({'chr': 'chr1', 'start': rng.integers(0, 1200, 100)})
    p['end'] = p.start + 1
    expected = [min(max(s-x, x-e+1, 0) for s, e in zip(b.start, b.end)) for x in p.start]
    np.testing.assert_equal(interval_distances(p, b), expected)

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    # source positions 100..199 map on reverse strand to target 700..799.
    chain = 'chain 1000 chr1 1000 + 100 200 chr2 1000 - 200 300 1\n100\n\n'
    for build in ['bosTau9', 'susScr11']:
        (tmp / f'{build}ToHg38.over.chain').write_text(chain)
    sites = pd.DataFrame([['Human','chr1',100,101], ['Cattle','chr1',100,101],
        ['Cattle','chr1',199,200], ['Pig','chr1',101,102], ['Pig','chr1',99,100]],
        columns=['species']+KEY)
    mapped, _ = lift_sites(sites, tmp, Path.home()/'bin/liftOver', tmp/'work')
    assert mapped.hg38_start.tolist()[:4] == [100, 799, 700, 798]
    assert mapped.mapping_status.tolist()[-1] == 'unmapped'
    score = pd.DataFrame([['chr2',799,800,4.0], ['chr1',799,800,99]], columns=KEY+['phylop'])
    scored = attach_scores(mapped, score)
    assert scored.phylop.notna().sum() == 1 and scored.phylop.dropna().iloc[0] == 4
    # Duplicate target intervals remain ambiguous rather than choosing a mapping.
    for build in ['bosTau9', 'susScr11']:
        (tmp / f'{build}ToHg38.over.chain').write_text(chain + chain.replace('chr2','chr3').replace('300 1','300 2'))
    ambiguous, _ = lift_sites(sites, tmp, Path.home()/'bin/liftOver', tmp/'multiple')
    assert ambiguous.loc[ambiguous.species.eq('Cattle'), 'mapping_status'].eq('multiple_mappings').all()

sites = pd.DataFrame({'site_id': ['a','b','c','d'], 'promoter_distance_bp': [500,501,0,900],
                      'enhancer_distance_bp': [10,500,501,900]})
inc = make_memberships(sites)
exc = make_memberships(sites, exclusive=True)
assert inc.groupby('element').site_id.apply(set).to_dict() == {'Enhancer': {'a','b'}, 'Promoter': {'a','c'}}
assert exc.groupby('element').site_id.apply(set).to_dict() == {'Enhancer': {'b'}, 'Promoter': {'c'}}
with tempfile.TemporaryDirectory() as tmp:
    folder = Path(tmp)/'scores'
    folder.mkdir()
    for prefix in 'hcp':
        (folder/f'{prefix}vars_phylop.tsv').write_text('chr1\t10\t11\nchr1\t20\t21\tid1\t-1\n')
    (folder.parent/'hsnps.phylop.bed').write_text(
        'chr1\t10\t11\t.\t.\t-1\t-1\t.\t-1\n'
        'chr1\t20\t21\t1\tchr1\t20\t21\tid1\t-1\n')
    scores, _, _ = read_score_union(folder)
    assert len(scores) == 1 and scores.phylop.iloc[0] == -1
print('PASS: interval edges, brute-force distances, reverse-strand single-base liftover, ambiguity, exact joins, shared/exclusive groups')
