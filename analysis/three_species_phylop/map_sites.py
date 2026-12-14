"""Build tissue unions and find uniquely and reciprocally mapped hg38 bases."""

import argparse
import csv
import gzip
from pathlib import Path

import numpy as np

from extract import AUTOSOMES

BUILDS = {"human": "hg38", "cattle": "bosTau9", "pig": "susScr11"}
NON_SNP = 1 << 16
COMMON = 1 << 17
TIE = 1 << 18
UNMAPPED, MULTIPLE, NON_AUTOSOMAL, UNIQUE = range(4)


def write_table(path, header, rows):
    temporary = path.with_name(path.name + ".partial")
    with temporary.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    temporary.replace(path)


def save_arrays(path, **data):
    temporary = path.with_name(path.name + ".partial")
    with temporary.open("wb") as out:
        np.savez_compressed(out, **data)
    temporary.replace(path)


def tissue_union(root, species, chromosome, tissues):
    files = [root / "derived/tissue" / species / t / f"chr{chromosome}.tsv.gz" for t in tissues]
    rows = np.concatenate([np.loadtxt(f, dtype=np.uint32, ndmin=2) for f in files])
    order = np.argsort(rows[:, 0], kind="stable")
    positions, flags = rows[order].T
    first = np.r_[0, np.flatnonzero(np.diff(positions)) + 1]
    positions = positions[first].astype(np.int32)
    flags = np.bitwise_or.reduceat(flags, first)
    alleles = flags & 0xffff
    biallelic_snp = (alleles != 0) & ((alleles & (alleles - 1)) == 0) & ((flags & NON_SNP) == 0)
    above_cutoff = (flags & COMMON) != 0
    at_cutoff = (flags & TIE) != 0
    common = biallelic_snp & (above_cutoff | at_cutoff)
    cutoff_only = biallelic_snp & at_cutoff & ~above_cutoff
    return positions[common], (len(positions), np.count_nonzero(biallelic_snp), np.count_nonzero(cutoff_only))


def chain_map(path, positions, destination_count):
    """Apply every UCSC chain block, retaining candidate counts including nonautosomes."""
    autosomes = {f"chr{c}": c for c in positions}
    target_autosomes = {f"chr{c}": c for c in range(1, destination_count + 1)}
    result = {
        chrom: (
            np.zeros(len(pos), dtype=np.uint8),
            np.full(len(pos), -1, dtype=np.int32),
            np.zeros(len(pos), dtype=np.int8),
            np.zeros(len(pos), dtype=np.uint8),
        ) for chrom, pos in positions.items()
    }
    active = False
    with gzip.open(path, "rt") as chains:
        for line in chains:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                native = autosomes.get(fields[2])
                active = native is not None and len(positions[native]) > 0
                if active:
                    if fields[4] != "+" or fields[9] not in {"+", "-"}:
                        raise ValueError(f"Unexpected chain orientation in {path}")
                    t_start, q_start, q_size = map(int, (fields[5], fields[10], fields[8]))
                    q_chrom = target_autosomes.get(fields[7], 0)
                    strand = 1 if fields[9] == "+" else -1
                    pos = positions[native]
                    dest_chrom, dest_pos, dest_strand, counts = result[native]
                continue
            if not active:
                continue
            size = int(fields[0])
            lo, hi = np.searchsorted(pos, np.asarray([t_start, t_start + size], dtype=pos.dtype))
            if hi > lo:
                forward = q_start + pos[lo:hi] - t_start
                dest_pos[lo:hi] = forward if strand == 1 else q_size - 1 - forward
                dest_chrom[lo:hi], dest_strand[lo:hi] = q_chrom, strand
                counts[lo:hi] = np.minimum(counts[lo:hi] + 1, 2)
            if len(fields) == 3:
                t_start += size + int(fields[1])
                q_start += size + int(fields[2])
    for chrom, (dest_chrom, dest_pos, dest_strand, counts) in result.items():
        status = np.where(counts == 0, UNMAPPED, np.where(counts == 2, MULTIPLE,
                          np.where(dest_chrom == 0, NON_AUTOSOMAL, UNIQUE)))
        result[chrom] = dest_chrom, dest_pos, dest_strand, status
    return result


def chain(root, source, destination):
    return root / "chains" / f"{source}To{destination[0].upper()}{destination[1:]}.over.chain.gz"


def reciprocal(root, species, human_positions):
    reverse = chain_map(chain(root, "hg38", BUILDS[species]), human_positions, AUTOSOMES[species])
    livestock = {c: [] for c in range(1, AUTOSOMES[species] + 1)}
    for native_chr, native_pos, _, status in reverse.values():
        for chrom in np.unique(native_chr[status == UNIQUE]):
            livestock[chrom].append(native_pos[(status == UNIQUE) & (native_chr == chrom)])
    livestock = {c: np.unique(np.concatenate(parts)) if parts else np.empty(0, dtype=np.int32)
                 for c, parts in livestock.items()}
    forward = chain_map(chain(root, BUILDS[species], "hg38"), livestock, 22)
    passed = {}
    for chrom, (native_chr, native_pos, orientation, status) in reverse.items():
        match = np.zeros(len(status), dtype=bool)
        for c in np.unique(native_chr[status == UNIQUE]):
            mask = (status == UNIQUE) & (native_chr == c)
            index = np.searchsorted(livestock[c], native_pos[mask])
            hg_chr, hg_pos, strand, return_status = forward[c]
            match[mask] = ((return_status[index] == UNIQUE) & (hg_chr[index] == chrom) &
                           (hg_pos[index] == human_positions[chrom][mask]) & (strand[index] == orientation[mask]))
        passed[chrom] = match
    return reverse, passed


def build_targets(root):
    out = root / "derived/mapping"
    out.mkdir(parents=True, exist_ok=True)
    targets = {c: [] for c in range(1, 23)}
    mapped, audit = {}, []
    for species, nchrom in AUTOSOMES.items():
        tissues = [line.split("\t")[0] for line in (root / "code" / f"{species}.tsv").read_text().splitlines()]
        positions, counts = {}, {}
        for chrom in range(1, nchrom + 1):
            positions[chrom], counts[chrom] = tissue_union(root, species, chrom, tissues)
            save_arrays(out / f"{species}.native.chr{chrom}.npz", position=positions[chrom])
        if species == "human":
            hits = {c: (np.full(len(pos), c, dtype=np.uint8), pos, np.ones(len(pos), dtype=np.int8),
                        np.full(len(pos), UNIQUE, dtype=np.uint8)) for c, pos in positions.items()}
        else:
            hits = chain_map(chain(root, BUILDS[species], "hg38"), positions, 22)
        for chrom, (hg_chr, hg_pos, strand, status) in hits.items():
            visit = status == UNIQUE
            audit.append((species, chrom, *counts[chrom], len(status),
                          *(np.count_nonzero(status == x) for x in (UNMAPPED, MULTIPLE, NON_AUTOSOMAL, UNIQUE))))
            for c in np.unique(hg_chr[visit]):
                keep = visit & (hg_chr == c)
                mapped.setdefault((species, c), []).append((
                    np.full(np.count_nonzero(keep), chrom, dtype=np.uint8), positions[chrom][keep],
                    hg_pos[keep], strand[keep],
                ))
                targets[c].append(hg_pos[keep])
        print(f"Mapped {species} tissue union", flush=True)
    targets = {c: np.unique(np.concatenate(parts)) for c, parts in targets.items()}
    cattle_reverse, cattle_pass = reciprocal(root, "cattle", targets)
    pig_reverse, pig_pass = reciprocal(root, "pig", targets)
    reverse = {"cattle": cattle_reverse, "pig": pig_reverse}
    for chrom, pos in targets.items():
        save_arrays(out / f"hg38.chr{chrom}.npz", position=pos)
        for species in AUTOSOMES:
            parts = mapped.get((species, chrom))
            if not parts:
                continue
            native_chr, native_pos, hg_pos, strand = (np.concatenate(arrays) for arrays in zip(*parts))
            indices = np.searchsorted(pos, hg_pos)
            both = cattle_pass[chrom][indices] & pig_pass[chrom][indices]
            if species != "human":
                r_chr, r_pos, r_strand, _ = reverse[species][chrom]
                both &= ((r_chr[indices] == native_chr) & (r_pos[indices] == native_pos) & (r_strand[indices] == strand))
            order = np.lexsort((native_pos, native_chr, hg_pos))
            save_arrays(out / f"{species}.to_hg38.chr{chrom}.npz", native_chromosome=native_chr[order],
                        native_position=native_pos[order], hg38_position=hg_pos[order],
                        strand=strand[order], reciprocal=both[order])
        np.savetxt(out / f"hg38.chr{chrom}.positions", pos, fmt="%d")
    write_table(out / "mapping.tsv", ("species", "native_chromosome", "tested_positions", "biallelic_snp_positions",
                "exact_or_reported_cutoff_only", "native_common_sites", "unmapped", "multiple_mappings",
                "target_non_autosomal", "unique_hg38"), audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    build_targets(parser.parse_args().root)
