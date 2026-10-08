from pathlib import Path
from all_species_enh_pro_eqtls import finalize_local_cache
root = Path(__file__).resolve().parents[1]
finalize_local_cache(root, Path.home()/'comparative_colocalization/data/phylop/scores',
                    root/'notebook/results/all_species_enh_pro_eqtls/cache')
