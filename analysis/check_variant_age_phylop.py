#!/usr/bin/env python3
"""Exercise the streaming extractor on coordinate and failure cases."""
import argparse
import csv
import gzip
import importlib.util
import json
import tempfile
from pathlib import Path

spec = importlib.util.spec_from_file_location("prepare", Path(__file__).with_name("prepare_variant_age_phylop.py"))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    targets = root / "targets.bed"
    targets.write_text("chr1\t9\t10\nchr1\t10\t11\nchr1\t12\t13\nchr2\t9\t10\n")
    source = root / "chr1.bed.gz"
    with gzip.open(source, "wt") as f:
        f.write("chr2\t9\t10\tid0\t999\nchr1\t8\t9\tid1\t999\nchr1\t9\t10\tid2\t-1\nchr1\t10\t11\tid3\t2.27\nchr1\t10\t11\tid4\t2.27\n")
    args = argparse.Namespace(chromosome=1, targets=str(targets), source=str(root), output=str(root / "out"))
    module.extract(args)
    with (root / "out/chr1.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["phylop"] for r in rows] == ["-1.0", "2.27", ""]
    assert [r["phylop_status"] for r in rows] == ["scored", "scored", "not_in_track"]
    assert json.loads((root / "out/chr1.json").read_text())["target_sites"] == 3
    # A target file with no records for a chromosome must never select unrelated sites.
    targets.write_text("chr2\t9\t10\n")
    module.extract(args)
    assert json.loads((root / "out/chr1.json").read_text())["scored_sites"] == 0
    targets.write_text("chr1\t9\t10\n")
    with gzip.open(source, "wt") as f:
        f.write("chr1\t9\t10\tid1\t1\nchr1\t9\t10\tid2\t2\n")
    try:
        module.extract(args)
    except ValueError as error:
        assert "Conflicting" in str(error)
    else:
        raise AssertionError("Conflicting source scores were accepted")
print("Streaming coordinates, empty chromosome, duplicates, and missing-score checks passed.")
