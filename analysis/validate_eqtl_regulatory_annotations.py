"""Verify native regulatory flags, prior-column preservation, and executed R code."""
import bisect
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'notebook/results/compare_multiple_eqtls_shared_gene'
INPUT = Path.home() / 'comparative_colocalization/data/intermediate_data/snps_elements_enrichments'
FLAGS = ['promoter_proximal', 'enhancer_proximal', 'promoter_within', 'enhancer_within']


def read(path):
    with path.open(newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def intervals(path):
    groups = defaultdict(list)
    for row in read(path):
        groups[row['chr']].append((int(row['start']), int(row['end'])))
    # Merge overlaps for a reference algorithm distinct from the R cumulative-end search.
    result = {}
    for chromosome, entries in groups.items():
        merged = []
        for start, end in sorted(entries):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        result[chromosome] = ([s for s, e in merged], [e for s, e in merged])
    return result


def distance(point, bed):
    starts, ends = bed
    index = bisect.bisect_right(starts, point)
    candidates = []
    if index:
        candidates.append(max(0, point - ends[index - 1] + 1))
    if index < len(starts):
        candidates.append(starts[index] - point)
    return min(candidates, default=float('inf'))


def main(baseline=None):
    # Half-open overlap, adjacency, and inclusive 500bp boundaries on both sides.
    bed = ([1000], [1010])
    assert [distance(p, bed) for p in [499, 500, 999, 1000, 1009, 1010, 1509, 1510]] == [501, 500, 1, 0, 0, 1, 500, 501]
    annotations = {(species, label): intervals(INPUT / f'{prefix}{suffix}.tsv')
                   for species, prefix in [('Human', 'h'), ('Cattle', 'c'), ('Pig', 'p')]
                   for label, suffix in [('promoter', 'pro'), ('enhancer', 'enh')]}
    counts = defaultdict(Counter)
    previous = iter(read(baseline)) if baseline else None
    for row in read(OUT / 'fine_mapped_eqtls.tsv'):
        if previous is not None:
            old = next(previous)
            assert all(row[column] == value for column, value in old.items()), (row['variant'], 'prior values')
            assert set(row) - set(old) == set(FLAGS)
        for label in ['promoter', 'enhancer']:
            d = distance(int(row['start']), annotations[row['species'], label].get(row['chr'], ([], [])))
            for category, expected in [('proximal', d <= 500), ('within', d == 0)]:
                column = f'{label}_{category}'
                assert row[column] == str(expected).upper(), (row['species'], row['variant'], column, d)
                counts[row['species']][column] += int(expected)
        counts[row['species']]['rows'] += 1
    if previous is not None:
        assert next(previous, None) is None
    notebook = json.loads((ROOT / 'figures_and_tables/compare_multiple_eqtls_shared_gene.ipynb').read_text())
    code = [cell for cell in notebook['cells'] if cell['cell_type'] == 'code']
    assert all(cell['execution_count'] is not None for cell in code)
    assert not any(output['output_type'] == 'error' for cell in code for output in cell['outputs'])
    sections = (ROOT / 'analysis/compare_multiple_eqtls_shared_gene.R').read_text().split('# %% ')[1:]
    for cell, section in zip(code, sections):
        assert ''.join(cell['source']) == section.split('\n', 1)[1].strip() + '\n'
    digest = hashlib.sha256((OUT / 'fine_mapped_eqtls.tsv').read_bytes()).hexdigest()
    assert digest == json.loads((OUT / 'run_manifest.json').read_text())['output_sha256']
    result = {'passed': True, 'all_previous_values_unchanged': True if baseline else None, 'boundary_checks_passed': True,
              'flags_verified_against_merged_native_intervals': True, 'species_counts': counts,
              'output_sha256': digest, 'executed_r_cells': len(code)}
    (OUT / 'regulatory_annotation_validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, help='Optional pre-extension TSV to verify every previous value.')
    main(parser.parse_args().baseline)
