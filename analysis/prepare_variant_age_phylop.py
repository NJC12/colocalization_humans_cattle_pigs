#!/usr/bin/env python3
"""Prepare targets, stream O2 chromosome scores, and combine audited phyloP caches.

Only the small target/extraction files are transferred. The source track stays on O2.
"""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

FILES = ("hgwas.tsv", "hgwas_all_fm.tsv", "heqtls.tsv", "heqtls_all_fm.tsv", "henloc.tsv")
SOURCE = "/n/data2/hms/dbmi/sunyaev/lab/emkoch/raKLette/data/phylogenetic_constraint/zoonomia_phylop_mammals"
TRACK = "https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons241way"


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + "\n")


def prepare(args):
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    sites = set()
    with Path(args.ages).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sites.add((row["hg38_chrom"], int(row["hg38_pos"]) - 1, int(row["hg38_pos"])))
    targets = output / "targets_hg38.bed"
    with targets.open("w") as f:
        for chrom, start, end in sorted(sites, key=lambda x: (int(x[0][3:]), x[1])):
            f.write(f"{chrom}\t{start}\t{end}\n")
    dump(output / "input_manifest.json", {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input_build": "GRCh38/hg38", "phyloP_build": "GRCh38/hg38",
        "atlas_build": "GRCh37/hg19", "coordinate_convention": "BED zero-based half-open",
        "source_directory": SOURCE, "track_url": TRACK,
        "track": "phyloP241wayBW", "target_sites": len(sites),
        "targets_sha256": sha256(targets), "age_cache_sha256": sha256(args.ages),
        "input_sha256": {name: sha256(Path(args.input) / name) for name in FILES},
        "build_verification": {
            "method": "Exact coordinate/score matches to the UCSC hg38 phyloP241wayBW API",
            "o2_chr22": {"start": 10509922, "scores": [0.267, 0.334, -0.561, 0.334, 0.266]},
            "local_chr22": [{"start": 15691319, "score": 0.337}, {"start": 15740681, "score": -0.720}],
            "checked_date": "2026-10-07"
        }
    })
    print(f"Prepared {len(sites):,} hg38 sites: {targets}")


def extract(args):
    started = time.monotonic()
    chrom = "chr" + str(args.chromosome)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    targets = []
    with Path(args.targets).open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if row[0] == chrom:
                targets.append((row[0], int(row[1]), int(row[2])))
    source = Path(args.source) / f"{chrom}.bed.gz"
    # FILENAME distinguishes inputs even if a chromosome has zero requested sites.
    awk = 'FILENAME==ARGV[1] {if($1==chrom) p[$2 SUBSEP $3]=1; next} $1==chrom && (($2 SUBSEP $3) in p) {print}'
    raw = output / f"{chrom}.raw.tsv"
    with raw.open("wb") as f:
        unzip = subprocess.Popen(["gzip", "-dc", str(source)], stdout=subprocess.PIPE)
        scan = subprocess.Popen(["awk", "-v", f"chrom={chrom}", awk, str(args.targets), "-"], stdin=unzip.stdout, stdout=f)
        unzip.stdout.close()
        scan_code = scan.wait()
        unzip_code = unzip.wait()
    if scan_code or unzip_code:
        raise RuntimeError(f"Extraction failed: awk={scan_code}, gzip={unzip_code}")
    scores = {}
    with raw.open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) != 5:
                raise ValueError(f"Unexpected source fields: {row}")
            key = (row[0], int(row[1]), int(row[2]))
            score = float(row[4])
            if not math.isfinite(score):
                continue
            if key in scores and scores[key] != score:
                raise ValueError(f"Conflicting source scores: {key}")
            scores[key] = score
    result = output / f"{chrom}.tsv"
    with result.open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["chr", "start", "end", "phylop", "phylop_status"])
        for site in targets:
            writer.writerow([*site, scores.get(site, ""), "scored" if site in scores else "not_in_track"])
    stat = source.stat()
    metadata = {"chromosome": chrom, "source": str(source), "source_bytes": stat.st_size,
                "source_mtime": stat.st_mtime, "target_sites": len(targets), "scored_sites": len(scores),
                "missing_sites": len(targets) - len(scores), "elapsed_seconds": time.monotonic() - started,
                "targets_sha256": sha256(args.targets), "extractor_sha256": sha256(__file__),
                "output_sha256": sha256(result)}
    dump(output / f"{chrom}.json", metadata)
    print(json.dumps(metadata), flush=True)


def combine(args):
    output = Path(args.output)
    manifest = json.loads((output / "input_manifest.json").read_text())
    rows = []
    metadata = []
    for chrom in range(1, 23):
        path = Path(args.parts) / f"chr{chrom}.tsv"
        info = json.loads(path.with_suffix(".json").read_text())
        assert info["targets_sha256"] == manifest["targets_sha256"], "Targets changed"
        assert info["output_sha256"] == sha256(path), "Extraction file changed"
        metadata.append(info)
        with path.open() as f:
            rows.extend(csv.DictReader(f, delimiter="\t"))
    keys = {(r["chr"], r["start"], r["end"]) for r in rows}
    assert len(keys) == len(rows) == manifest["target_sites"], "Incomplete or duplicated site union"
    result = output / "phylop_hg38.tsv"
    with result.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=["chr", "start", "end", "phylop", "phylop_status"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    manifest.update({"chromosomes": metadata, "cache_sha256": sha256(result),
                     "scored_sites": sum(r["phylop_status"] == "scored" for r in rows)})
    dump(output / "phylop_manifest.json", manifest)
    print(f"Combined {len(rows):,} sites; {manifest['scored_sites']:,} scored")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--input", required=True)
    p.add_argument("--ages", required=True)
    p.add_argument("--output", required=True)
    p.set_defaults(run=prepare)
    p = sub.add_parser("extract")
    p.add_argument("--chromosome", type=int, choices=range(1, 23), required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--source", default=SOURCE)
    p.add_argument("--output", required=True)
    p.set_defaults(run=extract)
    p = sub.add_parser("combine")
    p.add_argument("--parts", required=True)
    p.add_argument("--output", required=True)
    p.set_defaults(run=combine)
    args = parser.parse_args()
    args.run(args)
