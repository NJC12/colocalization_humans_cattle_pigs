"""Remove only this task's disposable local transfer credentials/shim."""
from pathlib import Path
root=Path(__file__).resolve().parents[1]
endpoint=root/'notebook/results/all_species_enh_pro_all_loci/o2/transfer_endpoint.json'
endpoint.unlink(missing_ok=True)
shim=root/'notebook/results/all_species_enh_pro_eqtls/o2/reuse_only_bin/ssh'
if shim.exists():
    text=shim.read_text()
    assert 'Fresh SSH connection forbidden for this task' in text and 'ProxyCommand=false' in text
    shim.unlink()
    if not any(shim.parent.iterdir()):
        shim.parent.rmdir()
print('Removed temporary local endpoint and generated reuse shim; all scientific caches retained.')
