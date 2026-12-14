"""Stream all-tested associations into one compressed position table per tissue and chromosome."""

import argparse
import gzip
import shutil
import signal
import subprocess
import tarfile
import tempfile
from pathlib import Path

AUTOSOMES = {"human": 22, "cattle": 29, "pig": 18}
BLOOD_PILOT = {"human": 1, "cattle": 29, "pig": 1}


def extract_cattle(archive, run, tissue, chromosome, output):
    nominal = {f"{tissue}_nominal_eQTL.tar", f"{tissue}_nominal_eQTL.tar.gz"}
    chromosomes = [chromosome] if chromosome else list(range(1, 30))
    expected = {f"{tissue}.cis_qtl_pairs.{chrom}.txt.gz": chrom for chrom in chromosomes}
    audit = []
    with tarfile.open(archive, "r|gz") as outer:
        for member in outer:
            if not member.isfile() or Path(member.name).name not in nominal:
                continue
            with tarfile.open(fileobj=outer.extractfile(member), mode="r|*") as inner:
                for pair_file in inner:
                    name = Path(pair_file.name).name
                    if not pair_file.isfile() or name not in expected:
                        continue
                    chrom = expected.pop(name)
                    with gzip.open(inner.extractfile(pair_file), "rb") as association:
                        result = run(chrom, output, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
                        try:
                            with result.stdin:
                                shutil.copyfileobj(association, result.stdin, 1 << 20)
                        except BrokenPipeError:
                            pass
                        report = result.stdout.read().decode().strip().splitlines()
                        if result.wait():
                            raise RuntimeError(f"Extraction failed in {name}")
                    audit.append((chrom, report))
                    if chromosome and not expected:
                        break
            break
    if expected:
        raise RuntimeError(f"Missing nominal files in {archive}: {sorted(expected)}")
    return "chromosome\t" + audit[0][1][0] + "\n" + "".join(
        f"{chrom}\t{report[1]}\n" for chrom, report in sorted(audit)
    )


def extract(root, species, index, pilot):
    entries = [line.split("\t") for line in (root / "code" / f"{species}.tsv").read_text().splitlines()]
    tissue, filename, *_ = next(row for row in entries if row[0] == "Whole_Blood") if pilot else entries[index]
    chromosome = BLOOD_PILOT[species] if pilot else 0
    archive = root / "raw" / species / filename
    if pilot and not archive.exists():
        archive = archive.with_name(archive.name + ".partial")
    final = root / "derived" / ("pilot" if pilot else "tissue") / species / tissue
    if (final / "cutoff.tsv").exists():
        print(f"Already complete: {final}", flush=True)
        return
    final.parent.mkdir(parents=True, exist_ok=True)

    def run(chrom, output, **pipes):
        return subprocess.Popen([
            str(root / "code" / "tissue_sites"), species, str(AUTOSOMES[species]), str(chrom), str(output),
        ], **pipes)

    with tempfile.TemporaryDirectory(dir=final.parent, prefix=f".{tissue}-") as work:
        output = Path(work) / tissue
        output.mkdir()
        if species == "cattle":
            summary = extract_cattle(archive, run, tissue, chromosome, output)
        else:
            with subprocess.Popen(["gzip", "-dc", archive], stdout=subprocess.PIPE) as unzip:
                with run(chromosome, output, stdin=unzip.stdout, stdout=subprocess.PIPE) as child:
                    unzip.stdout.close()
                    summary = child.communicate()[0].decode()
                unzip_status = unzip.wait()
            accepted = (0, -signal.SIGPIPE, 1) if pilot else (0,)
            if child.returncode or unzip_status not in accepted:
                raise RuntimeError(f"Extraction failed for {archive}: {child.returncode}, {unzip_status}")
        (output / "cutoff.tsv").write_text(summary)
        output.rename(final)
    print(f"Completed {species} {tissue} chromosome {chromosome or 'all'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("species", choices=AUTOSOMES)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pilot", action="store_true")
    mode.add_argument("--index", type=int)
    args = parser.parse_args()
    extract(args.root, args.species, args.index, args.pilot)
