"""Stage a small payload for the already-open O2 terminal session."""
from pathlib import Path
import base64
import io
import json
import sys
import tarfile

root = Path(__file__).resolve().parents[1]
out = root/'notebook/results/all_species_enh_pro_eqtls/o2'
out.mkdir(parents=True, exist_ok=True)
payload = out/'upload.tar.gz.b64'
if len(sys.argv) == 1:
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode='w:gz') as archive:
        for path in [root/'analysis/prepare_variant_age_phylop.py',
                     root/'analysis/extract_all_species_enh_pro_phylop.sbatch',
                     out.parent/'cache/targets_hg38.bed']:
            archive.add(path, arcname=path.name)
    (out/'upload.tar.gz').write_bytes(stream.getvalue())
    payload.write_bytes(base64.encodebytes(stream.getvalue()))
    print(json.dumps({'bytes':payload.stat().st_size}))
else:
    offset, size = map(int,sys.argv[1:])
    with payload.open('rb') as f:
        f.seek(offset)
        sys.stdout.buffer.write(f.read(size))
