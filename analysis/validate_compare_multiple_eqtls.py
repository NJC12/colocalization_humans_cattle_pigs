"""Independent, streaming verification of every exported eQTL and coloc distance."""
import bisect
import csv
import gzip
import hashlib
import io
import json
import math
import shutil
import subprocess
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "notebook/results/compare_multiple_eqtls_shared_gene"
INPUT = Path.home() / "comparative_colocalization/data/intermediate_data/snps_elements_enrichments"
SELECTION = Path.home() / "eqtl_selection/data"
CONSERVATION = ROOT / "notebook/results/all_species_enh_pro_eqtls/cache"
CONFIG = {"Human": "h", "Cattle": "c", "Pig": "p"}


def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def key(species, row):
    return species, row["tissue"], row["gene"], row["variant"]


def number(value):
    return None if value in (None, "", "NA") else float(value)


def same(observed, expected):
    observed = number(observed)
    return observed is None if expected is None else observed is not None and math.isclose(observed, expected, rel_tol=1e-13, abs_tol=1e-13)


def normalize_variant(value):
    if value.endswith("_b38"):
        value = value[:-4]
    value = value.replace("_", ":")
    return value if value.startswith("chr") else "chr" + value


def validate_table():
    backbone = {}
    calls = defaultdict(set)
    for species, prefix in CONFIG.items():
        for row in rows(INPUT / f"{prefix}eqtls_all_fm.tsv"):
            association = key(species, row)
            assert association not in backbone
            backbone[association] = {name: row.get(name) for name in
                  ("chr", "start", "end", "a1", "a2", "pip", "cluster_pip", "tss_dist", "beta", "maf")}
        for row in rows(INPUT / f"{prefix}enloc.tsv"):
            calls[species, row["tissue"], row["gene"], row["chr"]].add(int(row["end"]))
    calls = {group: sorted(values) for group, values in calls.items()}
    mappings = {}
    for row in rows(CONSERVATION / "mapped_sites.tsv.gz"):
        site = row["species"], row["chr"], int(row["end"])
        assert site not in mappings
        mapped = (row["hg38_chr"], int(row["hg38_start"]), int(row["hg38_end"])) if row["hg38_chr"] else None
        mappings[site] = (mapped, row["mapping_status"])
    scores = {(row["chr"], int(row["start"]), int(row["end"])):
              (number(row["phylop"]), row["phylop_status"]) for row in rows(CONSERVATION / "phylop_hg38.tsv")}
    counts = Counter()
    coverage = defaultdict(Counter)
    pilot_rows = {}
    for row in rows(OUT / "fine_mapped_eqtls.tsv"):
        species = row["species"]
        association = key(species, row)
        original = backbone.pop(association)
        for name in ("chr", "start", "end", "a1", "a2"):
            assert row[name] == original[name], (association, name)
        for name in ("pip", "cluster_pip"):
            assert same(row[name], number(original[name])), (association, name)
        if number(original["tss_dist"]) is not None:
            assert same(row["tss_distance_bp"], number(original["tss_dist"])), association
        if species == "Cattle":
            assert same(row["beta"], number(original["beta"]))
            assert same(row["maf"], number(original["maf"]))
        pos = int(row["pos"])
        assert pos == int(row["end"]) == int(row["start"]) + 1
        if number(row["beta"]) is not None:
            assert same(row["abs_beta"], abs(float(row["beta"])))
        if number(row["tss_pos"]) is not None:
            assert same(row["tss_distance_bp"], pos - float(row["tss_pos"]))
            assert same(row["abs_tss_distance_bp"], abs(pos - float(row["tss_pos"])))
        if number(row["maf"]) is not None:
            assert 0 <= float(row["maf"]) <= 0.5
        if number(row["pig_alt_af"]) is not None:
            af = float(row["pig_alt_af"])
            assert species == "Pig" and same(row["maf"], min(af, 1-af))
        positions = calls.get((species, row["tissue"], row["gene"], row["chr"]), [])
        index = bisect.bisect_left(positions, pos)
        candidates = positions[max(0, index-1):index+1]
        nearest = min(candidates, key=lambda p: (abs(pos-p), p)) if candidates else None
        distance = abs(pos-nearest) if nearest is not None else None
        if distance is None:
            status = "no_same_gene_tissue_chr_call"
        elif distance > 10000:
            status = "nearest_call_beyond_10kb"
        else:
            status = "within_10kb"
        expected = distance if status == "within_10kb" else None
        assert same(row["distance_to_coloc_bp"], expected), association
        assert row["coloc_status"] == status, association
        assert same(row["nearest_coloc_pos"], nearest if expected is not None else None), association
        site = species, row["chr"], pos
        if site not in mappings:
            assert species == "Human" and row["chr"] not in {f"chr{i}" for i in range(1, 23)}
            expected_score, score_status = None, "outside_autosomal_score_cache"
        else:
            mapped, mapping_status = mappings[site]
            assert row["mapping_status"] == mapping_status
            if mapped is None:
                expected_score, score_status = None, "no_usable_mapping"
            else:
                expected_score, score_status = scores[mapped]
                assert (row["hg38_chr"], int(row["hg38_start"]), int(row["hg38_end"])) == mapped
        assert same(row["phylop"], expected_score), association
        assert row["phylop_status"] == score_status, association
        for name in ("beta", "maf", "tss_distance_bp", "phylop", "distance_to_coloc_bp"):
            coverage[species][name] += number(row[name]) is not None
        counts[species] += 1
        if (species, row["tissue"]) in {("Human", "Adipose_Subcutaneous"), ("Pig", "Adipose")}:
            pilot_rows[association] = row
    assert not backbone, f"Dropped associations: {len(backbone)}"
    assert counts == {"Human": 99934, "Cattle": 153031, "Pig": 32567}
    return counts, coverage, pilot_rows


def check_original_marginal_pairs(pilot_rows):
    summaries = {}
    for species, tissue in (("Human", "Adipose_Subcutaneous"), ("Pig", "Adipose")):
        target = {k: row for k, row in pilot_rows.items() if k[0] == species}
        target_variants = {k[3] for k in target}
        matched = set()
        frequencies = {}
        if species == "Human":
            archive = tarfile.open(SELECTION / "gtex/hgtex/eqtls/GTEx_Analysis_v8_eQTL.tar")
            member = archive.extractfile(f"GTEx_Analysis_v8_eQTL/{tissue}.v8.signif_variant_gene_pairs.txt.gz")
            handle = io.TextIOWrapper(gzip.GzipFile(fileobj=member))
        else:
            archive = None
            handle = gzip.open(SELECTION / f"gtex/pgtex/eqtls/PigGTEx_v0.significant_eQTL/{tissue}.cis_qtl_pairs.significant.txt.gz", "rt")
        with handle:
            for source in csv.DictReader(handle, delimiter="\t"):
                variant = normalize_variant(source["variant_id"])
                if variant not in target_variants:
                    continue
                raw_frequency = float(source["maf" if species == "Human" else "af"])
                maf = raw_frequency if species == "Human" else min(raw_frequency, 1-raw_frequency)
                if variant in frequencies:
                    assert math.isclose(frequencies[variant], maf, rel_tol=1e-13, abs_tol=1e-13)
                frequencies[variant] = maf
                gene = source["gene_id" if species == "Human" else "phenotype_id"].split(".")[0]
                association = species, tissue, gene, variant
                if association in target:
                    output = target[association]
                    assert same(output["beta"], float(source["slope"])), association
                    assert same(output["tss_distance_bp"], float(source["tss_distance"])), association
                    matched.add(association)
        if archive:
            archive.close()
        for association, output in target.items():
            assert (number(output["beta"]) is not None) == (association in matched)
            assert same(output["maf"], frequencies.get(association[3])), association
        summaries[species] = {"tissue": tissue, "associations": len(target), "exact_beta_matches": len(matched),
                              "maf_matches": sum(k[3] in frequencies for k in target)}
    return summaries


if __name__ == "__main__":
    counts, coverage, pilot = validate_table()
    print("Verified every association, all coloc distances, and all final phyloP joins:", dict(counts), flush=True)
    marginal = check_original_marginal_pairs(pilot)
    notebook = json.loads((ROOT / "figures_and_tables/compare_multiple_eqtls_shared_gene.ipynb").read_text())
    code_cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    assert notebook["metadata"]["kernelspec"]["language"] == "R"
    assert all(cell["execution_count"] is not None for cell in code_cells)
    assert not any(out["output_type"] == "error" for cell in code_cells for out in cell["outputs"])
    sections = (ROOT / "analysis/compare_multiple_eqtls_shared_gene.R").read_text().split("# %% ")[1:]
    for cell, section in zip(code_cells, sections):
        assert "".join(cell["source"]) == section.split("\n", 1)[1].strip() + "\n"
    run_manifest = json.loads((OUT / "run_manifest.json").read_text())
    first_run = json.loads((OUT / "first_run_manifest.json").read_text())
    result = {"all_rows_verified": sum(counts.values()), "species_counts": counts, "coverage": coverage,
              "original_marginal_pair_checks": marginal, "passed": True,
              "output_sha256": hashlib.sha256((OUT / "fine_mapped_eqtls.tsv").read_bytes()).hexdigest()}
    assert result["output_sha256"] == run_manifest["output_sha256"] == first_run["output_sha256"]
    result["rerun_identical"] = True
    result["first_run_seconds"] = first_run["elapsed_seconds"]
    result["cached_run_seconds"] = run_manifest["elapsed_seconds"]
    result["executed_r_cells"] = len(code_cells)
    (OUT / "independent_validation.json").write_text(json.dumps(result, indent=2) + "\n")
    provenance = OUT / "provenance"
    provenance.mkdir(exist_ok=True)
    source_hashes = {}
    for relative in ("analysis/compare_multiple_eqtls_shared_gene.R", "analysis/check_compare_multiple_eqtls_shared_gene.R",
                     "analysis/build_compare_multiple_eqtls_notebook.py", "analysis/validate_compare_multiple_eqtls.py",
                     "figures_and_tables/compare_multiple_eqtls_shared_gene.ipynb"):
        path = ROOT / relative
        shutil.copy2(path, provenance / path.name)
        source_hashes[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
    environment = {"main_repo_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                   "main_repo_status": subprocess.check_output(["git", "status", "--short"], cwd=ROOT, text=True).splitlines(),
                   "source_sha256": source_hashes, "output_sha256": result["output_sha256"]}
    (provenance / "source_manifest.json").write_text(json.dumps(environment, indent=2) + "\n")
    print(json.dumps(result, indent=2))
