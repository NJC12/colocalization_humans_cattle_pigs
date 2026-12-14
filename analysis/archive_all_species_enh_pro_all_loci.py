"""Archive task source and notebook snapshots; preserve complete local caches."""
from pathlib import Path
import hashlib
import json
import shutil
import tarfile

root=Path(__file__).resolve().parents[1]
out=root/'notebook/results/all_species_enh_pro_all_loci'
provenance=out/'provenance';provenance.mkdir(exist_ok=True)
logs=out/'o2/job_logs.tar.gz'
if logs.exists():
    with tarfile.open(logs) as archive:
        assert all(p.name.startswith('logs') and '..' not in Path(p.name).parts and (p.isfile() or p.isdir())
                   for p in archive.getmembers())
        archive.extractall(out/'o2',filter='data')
files=['analysis/all_species_enh_pro_all_loci.py','analysis/build_all_species_enh_pro_all_loci_notebook.py',
       'analysis/plot_all_species_enh_pro_all_loci.R','analysis/extract_all_species_enh_pro_all_loci.py',
       'analysis/extract_all_species_enh_pro_all_loci.sbatch','analysis/check_all_species_enh_pro_all_loci.py',
       'analysis/transfer_all_loci_results.py','analysis/all_loci_transfer_server.py',
       'analysis/archive_all_species_enh_pro_all_loci.py',
       'analysis/human_eqtl_age_coloc.py','analysis/check_human_eqtl_age_coloc.py',
       'analysis/cleanup_all_loci_transfer.py',
       'figures_and_tables/all_species_enh_pro_all_loci.ipynb','analysis/all_species_enh_pro_requirements.txt']
hashes={}
for name in files:
    source=root/name
    shutil.copy2(source,provenance/source.name)
    with source.open('rb') as f:
        hashes[name]=hashlib.file_digest(f,'sha256').hexdigest()
(provenance/'source_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
# Preserve the exact producing source for the earlier mapping phase. Only the
# subsequent local cache/validation implementations changed after preparation.
expected=json.loads((out/'cache/input_manifest.json').read_text())['script_sha256']
saved=provenance/'mapping_preparation_source.py'
if saved.exists() and hashlib.sha256(saved.read_bytes()).hexdigest()==expected:
    print('Archived',len(files),'source/notebook files; exact mapping-phase source already verified; no caches removed.')
    raise SystemExit(0)
current=(root/'analysis/all_species_enh_pro_all_loci.py').read_text()
prepared=current.replace('def cache_scores(wait_for_parts=False):','def cache_scores():')
prepared=prepared.replace('''        deadline=time.monotonic()+1800
        while wait_for_parts and not ((parts/f'chr{chrom}.json').exists() and (parts/f'chr{chrom}.bed.gz').exists()):
            if time.monotonic()>deadline:
                raise TimeoutError(f'No completed local transfer for chromosome {chrom}')
            time.sleep(5)
''','')
prepared=prepared.replace('''            with np.load(path) as source:
                # NpzFile access decompresses on EVERY indexing operation.
                # Materialize once before sampling individual bases.
                a={key:source[key] for key in source.files}
''','''            with np.load(path) as a:
''')
prepared=prepared.replace("    parser.add_argument('--wait-for-parts',action='store_true',help='Wait for completed local chromosome transfers when caching scores')\n",'')
prepared=prepared.replace('''    if args.mode=='cache_scores':
        cache_scores(wait_for_parts=args.wait_for_parts)
    else:
        globals()[args.mode]()
''','''    globals()[args.mode]()
''')
actual=hashlib.sha256(prepared.encode()).hexdigest()
assert actual==expected,('Prepared-source recovery must match the original phase fingerprint',actual,expected)
(provenance/'mapping_preparation_source.py').write_text(prepared)
print('Archived',len(files),'source/notebook files; no per-base cache files removed.')
