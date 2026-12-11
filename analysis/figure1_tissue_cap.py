"""Rebuild Figure 1's trait–locus and coverage tables from the study releases.

Run with --help for source arguments. The R notebook aggregates these tables.
All positions used in the tables are 1-based, inclusive.
"""
import argparse
import csv
import gzip
import re
import subprocess
import tempfile
from bisect import bisect_left
from collections import defaultdict
from io import StringIO
from pathlib import Path
from statistics import NormalDist

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT / "notebook/results/figure1-tissue-cap"


def sample_sizes(path):
    """Named eQTL sample sizes from the validated tissue-size analysis."""
    table = pd.read_csv(path, sep="\t")
    if table.duplicated(["study", "tissue"]).any() or not table.n.gt(0).all():
        raise ValueError("Expected one positive sample size per study and tissue dataset")
    return {study: group.set_index("tissue").n.astype(int).to_dict()
            for study, group in table.groupby("study")}


def barbeira(source, annotation, sizes):
    regions = pd.read_csv(source / "mashr_regions.txt", sep="\t")
    regions = regions.loc[regions.method.eq("gwas"), ["phenotype", "region"]]
    assert not regions.duplicated().any()
    cats = pd.read_csv(source / "count.txt", sep="\t")[["trait", "category"]].drop_duplicates()
    cats = cats.set_index("trait", verify_integrity=True).category
    bounds = defaultdict(list)
    for r in regions.region.unique():
        _, chrom, start, end = r.split("_")
        bounds[chrom].append((int(start), int(end), r))
    starts = {}
    for chrom, intervals in bounds.items():
        intervals.sort()
        assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))
        starts[chrom] = [x[0] for x in intervals]
    gene_region = {}
    with annotation.open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, _, _, _, _, attributes = line.rstrip().split("\t")
            if feature == "gene" and chrom in bounds:
                pos = int(start)
                i = bisect_left(starts[chrom], pos) - 1
                if i >= 0 and pos <= bounds[chrom][i][1]:
                    gene = re.search(r'gene_id "([^"]+)"', attributes)[1]
                    gene_region[gene] = bounds[chrom][i][2]

    rows, tested = [], {}
    for trait, group in regions.groupby("phenotype"):
        hits = {locus: set() for locus in group.region}
        tested[trait] = set()
        for tissue in sizes:
            path = source / "results_eur" / f"{trait}__PM__{tissue}.enloc.rst.gz"
            with gzip.open(path, "rt") as f:
                reader = csv.DictReader(f, delimiter="\t")
                assert {"locus_rcp", "molecular_qtl_trait"} <= set(reader.fieldnames)
                for row in reader:
                    if float(row["locus_rcp"]) > 0.5:
                        locus = gene_region.get(row["molecular_qtl_trait"])
                        if locus in hits:
                            hits[locus].add(tissue)
            tested[trait].add(tissue)
        rows.extend((trait, cats.at[trait], locus, tissues) for locus, tissues in hits.items())
    published = pd.read_csv(source / "mashr_regions_enloc_eqtl.txt", sep="\t")
    positive = regions.merge(published[published.best_rcp > 0.5], on=["phenotype", "region"])
    assert {(t, l) for t, _, l, h in rows if h} == set(zip(positive.phenotype, positive.region))
    assert (len(rows), len(positive)) == (5385, 2303)
    return rows, tested


def hukku(torus, signals, sizes):
    zcut = abs(NormalDist().inv_cdf(5e-8))
    aliases = {"Skin_Sun_Exposed": "Skin_Sun_Exposed_Lower_leg",
               "Skin_Not_Sun_Exposed": "Skin_Not_Sun_Exposed_Suprapubic"}
    rows, tested = [], {}
    for prefix, label, denominator, positives in [
        ("Heights", "Height", 772, 174), ("CAD", "CAD", 47, 25),
        ("LDL", "LDL", 80, 8), ("HDL", "HDL", 98, 8)
    ]:
        eligible = set()
        for block in pd.read_csv(torus / f"{prefix}.torus.zval.gz", sep=r"\s+",
                                 names=["variant", "locus", "z"], usecols=["locus", "z"],
                                 chunksize=500000):
            eligible.update(block.loc[block.z.abs() >= zcut, "locus"])
        hits = {locus: set() for locus in sorted(eligible)}
        tested[label] = set()
        for path in sorted(signals.glob(f"{prefix}_*.enloc.sig.out")):
            tissue = path.name[len(prefix) + 1:].removesuffix(".enloc.sig.out")
            tissue = aliases.get(tissue, tissue)
            calls = pd.read_csv(path, sep=r"\s+", usecols=["RCP", "LCP", "Signal"])
            assert tissue in sizes and tissue not in tested[label]
            tested[label].add(tissue)
            for signal in calls.loc[(calls.RCP > 0.5) & (calls.LCP >= 0.1), "Signal"]:
                locus = signal.split("(@)")[1]
                if locus in hits:
                    hits[locus].add(tissue)
        assert tested[label] == set(sizes)
        assert (len(hits), sum(bool(h) for h in hits.values())) == (denominator, positives)
        rows.extend((label, label, l, h) for l, h in hits.items())
    return rows, tested


def teng(matrix, workbook, sizes):
    data = pd.read_csv(matrix, sep="\t", na_values=".")
    traits = pd.read_excel(workbook, sheet_name="Supplementary Table 18", header=2)
    category = traits.set_index("Abbr. trait names", verify_integrity=True)["Sub category"]
    meta = pd.read_excel(workbook, sheet_name="Supplementary Table 12", header=2)
    assert meta.set_index("Tissue")["Sample size"].to_dict() == sizes
    assert not data.duplicated(["study_symbol", "variant_pgrpid"]).any()
    assert not data.table19_excel_row.duplicated().any()
    # This matrix was constructed only after checking sig and SNP files for every
    # retained trait in every one of the 34 GWAS_and_eQTL archives.
    tissue_names = {t.replace(" ", "_"): t for t in sizes}
    tested = {trait: set(sizes) for trait in data.study_symbol.unique()}
    rows = []
    for row in data.to_dict("records"):
        h = {t for col, t in tissue_names.items() if row[col] > 0.5}
        tr = row["study_symbol"]
        rows.append((tr, category.at[tr], row["variant_pgrpid"], h))
    assert len(rows) == 1507 and sum(bool(h) for _, _, _, h in rows) == 852
    return rows, tested


def lift(bed, chain, executable, directory, prefix):
    source = directory / (prefix + ".bed")
    mapped = directory / (prefix + ".lifted")
    failed = directory / (prefix + ".unmapped")
    bed.to_csv(source, index=False, header=False, sep="\t")
    subprocess.run([str(executable), str(source), str(chain), str(mapped), str(failed)], check=True)
    coords = pd.read_csv(mapped, sep="\t", names=["chrom", "start0", "end", "id"])
    return coords.set_index("id", verify_integrity=True)


def cattle(args, sizes):
    book = args.liu
    meta = pd.read_excel(book, sheet_name="Supplementary Table 4", header=2)
    assert meta.set_index("Tissue").nSamples.dropna().to_dict() == sizes
    traits = pd.read_excel(book, sheet_name="Supplementary Table 10", header=2).dropna(subset=["Categories"])
    key = lambda value: value.casefold().removesuffix("_dyd").removesuffix("_pta")
    names = {key(name): name for name in traits["GWAS Traits"]}
    names["uu_livabitity_final"] = "Livability"  # Spelling in the source locus-plot filenames.

    categories = traits.set_index("GWAS Traits").Categories
    # Liu reports a study-wide 43-trait by 23-tissue analysis (24 datasets).
    # Keep this study-design evidence distinct from the file manifests in humans and pigs.
    tested = {tr: set(sizes) for tr in categories.index}
    assert len(tested) == 43
    calls = pd.read_excel(book, sheet_name="Supplementary Table 12", header=2).rename(columns={
        "GWAS traits": "trait", "Ensembl Gene": "gene", "cis-eQTL tissue": "tissue",
        "Regional colocalization probability (RCP)": "rcp"})
    assert len(calls) == 260 and calls.rcp.gt(0.5).all()
    calls["trait"] = calls.trait.map(lambda t: names[key(t)])
    # Recover the published plot target from each file name. The saved audit also
    # carries these original names so that the match can be rerun without 260 PDFs.
    if args.cattle_targets.is_dir():
        files = sorted(path.name for path in args.cattle_targets.glob("*.plot.pdf"))
    else:
        files = pd.read_csv(args.cattle_targets, sep="\t").plot_file.tolist()
    tissue_labels = {t: t for t in sizes}
    tissue_labels["Muscle_cesar_et_al"] = "Muscle (Cesar et al.)"
    target_rows = []
    for filename in files:
        match = re.fullmatch(r"(.+)_(ENSBTAG\d+)_(.+)\.(\d+)_(\d+)_([^_]+)_([^_]+)\.plot\.pdf", filename)
        if not match:
            raise ValueError(f"Unexpected Liu plot filename {filename}")
        prefix, gene, symbol, chrom, pos, ref, alt = match.groups()
        tissue, = [t for t in tissue_labels if prefix.endswith("_" + t)]
        trait = names[key(prefix.removesuffix("_" + tissue))]
        target_rows.append((trait, tissue_labels[tissue], gene, int(chrom), int(pos), filename))
    targets = pd.DataFrame(target_rows, columns=["trait","tissue","gene","chr","pos","plot_file"])
    assert len(files) == len(set(files)) == 260
    keys = ["trait", "tissue", "gene"]
    pd.testing.assert_series_equal(calls.groupby(keys).size(), targets.groupby(keys).size())
    assert set(targets.tissue) <= set(sizes)
    # Some gene–trait–tissue groups have two signals. All pass the threshold.
    # The union over their target SNPs does not require ordering them by RCP.
    refs = pd.read_excel(args.jiang, sheet_name="Data5", usecols=["Chr", "Start", "End", "Trait"])
    refs = refs.rename(columns={"Trait": "trait", "Chr": "chr", "Start": "start", "End": "end"})
    check = pd.read_excel(args.jiang, sheet_name="Data17")
    assert set(zip(check.Trait, check.Locus)) == {
        (r.trait, f"{r.chr}:{r.start}-{r.end}") for r in refs.itertuples()}
    refs["source"] = "Jiang"
    free = pd.read_html(StringIO(args.freebern.read_text()))[0]
    health = pd.DataFrame({"trait": free["Trait"], "chr": free["Chr"],
                           "start": free.Position.astype(int) - 1000000,
                           "end": free.Position.astype(int) + 1000000, "source": "Freebern"})
    assert (len(refs), len(health)) == (282, 18)
    refs = pd.concat([refs, health], ignore_index=True)
    refs["trait"] = refs.trait.map(lambda t: names[key(t)])
    refs["locus"] = [f"chr{r.chr}:{r.start}-{r.end}" for r in refs.itertuples()]
    assert not refs.duplicated(["trait", "locus"]).any()
    targets["chrom"] = "chr" + targets.chr.astype(str)
    refs["chrom"] = "chr" + refs.chr.astype(str)
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        sites = targets.assign(start0=targets.pos-1, id=targets.index)[["chrom", "start0", "pos", "id"]]
        umd = lift(sites, args.reverse_chain, args.liftover, directory, "sites")
        # Round-trip each mapped base. The cattle assemblies contain local rearrangements,
        # so a pair of lifted interval endpoints alone is insufficient.
        roundtrip = lift(umd.reset_index()[["chrom", "start0", "end", "id"]],
                         args.forward_chain, args.liftover, directory, "roundtrip")
        original = sites.set_index("id").loc[umd.index]
        returned = roundtrip.loc[umd.index]
        assert (original.chrom == returned.chrom).all() and (original.pos == returned.end).all()
        # For a base with no UMD coordinate, search the forward projections of all
        # same-trait reference intervals, including split mappings on other chromosomes.
        missing = targets.index.difference(umd.index)
        missing_traits = set(targets.loc[missing, "trait"])
        relevant = refs[refs.trait.isin(missing_traits)]
        fragments = pd.DataFrame(columns=["chrom", "start0", "end", "id"])
        if len(relevant):
            source = directory / "reference.bed"
            dest = directory / "projected.bed"
            relevant.assign(start0=relevant.start-1, id=relevant.index)[
                ["chrom", "start0", "end", "id"]].to_csv(source, sep="\t", index=False, header=False)
            subprocess.run([str(args.liftover), "-multiple", "-minMatch=0.5", str(source),
                            str(args.forward_chain), str(dest), str(directory/"failed_refs")], check=True)
            fragments = pd.read_csv(dest, sep="\t", names=["chrom","start0","end","id","part"])
            assert set(relevant.index) == set(fragments.id)
    hits = defaultdict(set)
    audit = []
    for r in targets.itertuples():
        candidates = refs[refs.trait.eq(r.trait)]
        if r.Index in umd.index:
            site = umd.loc[r.Index]
            found = candidates[candidates.chrom.eq(site.chrom) &
                               candidates.start.le(site.end) & candidates.end.ge(site.end)]
            reason = "reciprocal SNP"
            chrom, pos = site.chrom, site.end
        else:
            overlap = fragments[fragments.chrom.eq(r.chrom) & fragments.start0.lt(r.pos) &
                                fragments.end.ge(r.pos)]
            found = candidates.loc[candidates.index.isin(overlap.id)]
            # Never assign a locus from a projected interval alone.
            if len(found):
                raise ValueError(f"Ambiguous projected reference interval at {r.chrom}:{r.pos}")
            reason = "unmapped SNP; outside all forward-projected reference intervals"
            chrom, pos = None, None
        if len(found) > 1:
            raise ValueError(f"Overlapping same-trait cattle loci at {r.chrom}:{r.pos}")
        for locus in found.locus:
            hits[r.trait, locus].add(r.tissue)
        audit.append((r.trait, r.tissue, r.gene, r.chrom, r.pos, chrom, pos,
                      "|".join(found.locus), reason, r.plot_file))
    audit = pd.DataFrame(audit, columns=["trait","tissue","gene","ARS_chr","ARS_pos","UMD_chr",
                                          "UMD_pos","matched_locus","coordinate_evidence","plot_file"])
    audit["UMD_pos"] = audit.UMD_pos.astype("Int64")
    intervals = list(refs.itertuples())
    return ([(r.trait, categories.at[r.trait], r.locus, hits[r.trait,r.locus]) for r in intervals],
            tested, audit, calls)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = {
        "barbeira": "Folder with count.txt, mashr_regions*.txt and results_eur/.",
        "gtf": "Uncompressed GTEx GENCODE v26 gene annotation GTF.",
        "torus": "Folder containing the four Hukku *.torus.zval.gz files.",
        "hukku": "Folder with the 196 tissue-specific Hukku *.enloc.sig.out files.",
        "liu": "Liu supplementary workbook 41588_2022_1153_MOESM3_ESM.xlsx.",
        "jiang": "Jiang supplementary workbook 42003_2019_454_MOESM4_ESM.xlsx.",
        "freebern": "Saved HTML page for Freebern Table 2 (lead variant positions).",
        "cattle-targets": "Liu locus-plot PDF folder or the saved cattle_coordinate_audit.tsv.",
        "forward-chain": "UCSC bosTau6ToBosTau9.over.chain.gz.",
        "reverse-chain": "UCSC bosTau9ToBosTau6.over.chain.gz.",
        "liftover": "Path to the UCSC liftOver executable.",
        "teng": "Teng supplementary workbook 41588_2023_1585_MOESM4_ESM.xlsx."
    }
    for name, help_text in inputs.items():
        parser.add_argument("--" + name, required=True, type=Path, help=help_text)
    parser.add_argument("--tissue-sizes", type=Path, default=RESULT / "tissue_sizes.tsv",
                        help="Named tissue sample sizes validated in gtex_tissue_size.ipynb.")
    parser.add_argument("--out", type=Path, default=RESULT)
    args = parser.parse_args()
    sizes = sample_sizes(args.tissue_sizes)
    args.out.mkdir(parents=True, exist_ok=True)
    cattle_rows, cattle_tested, audit, calls = cattle(args, sizes["Liu"])
    print("Cattle targets", len(audit), "matched", audit.matched_locus.ne("").sum(),
          "without a reverse coordinate", audit.UMD_pos.isna().sum(), flush=True)
    datasets = {"Liu": (cattle_rows, cattle_tested)}
    datasets["Barbeira"] = barbeira(args.barbeira, args.gtf, sizes["Barbeira"])
    datasets["Hukku"] = hukku(args.torus, args.hukku, sizes["Hukku"])
    datasets["Teng"] = teng(ROOT/"notebook/results/gtex-tissue-size/pig_locus_tissue_rcp.tsv.gz",
                             args.teng, sizes["Teng"])
    loci, coverage, tissue_rows = [], [], []
    for study, (rows, tested) in datasets.items():
        small = {t for t, n in sizes[study].items() if n <= 500}
        tissue_rows.extend((study, t, n) for t, n in sizes[study].items())
        evidence = {"Liu":"study design","Teng":"validated archive inventory"}.get(study, "result files")
        for tr, tissues in tested.items():
            source = evidence
            if study == "Liu" and (calls.trait.eq(tr) & calls.tissue.isin(small)).any():
                source = "study design and a retained-tissue result"
            coverage.append((study, tr, len(tissues), len(tissues & small), source))
        for tr, cat, locus, h in rows:
            assert h <= tested[tr]
            loci.append((study, tr, cat, locus, "|".join(sorted(h)), len(h), len(h & small)))
    data = pd.DataFrame(loci, columns=["study","trait","category","locus","hit_tissues","n_hit","n_hit_le500"])
    assert not data.duplicated(["study","trait","locus"]).any()
    assert data.n_hit_le500.le(data.n_hit).all()
    cov = pd.DataFrame(coverage, columns=["study","trait","tested","tested_le500","coverage_evidence"])
    trait = data.assign(hit_all=data.n_hit.gt(0),hit_le500=data.n_hit_le500.gt(0)).groupby(
        ["study","trait","category"],as_index=False).agg(loci=("locus","size"),hits_all=("hit_all","sum"),
                                                         hits_le500=("hit_le500","sum"))
    trait = cov.merge(trait,on=["study","trait"],how="left",validate="one_to_one")
    trait["loci"] = trait.loci.fillna(0).astype(int)
    for c in ["hits_all","hits_le500"]:
        trait[c] = trait[c].fillna(0).astype(int)
    assert trait.loc[trait.loci.gt(0),"category"].notna().all()
    # Historical proxy used only traits represented in Liu's significant-hit table,
    # Jiang Data2 single-trait lead counts, and six Freebern livability loci.
    legacy_refs = pd.read_excel(args.jiang, sheet_name="Data2").Trait.dropna().str.casefold().str.removesuffix("_dyd").value_counts().to_dict()
    legacy_refs["livability"] = 6
    pips = ["trait","Cluster PIP of GWAS hits (without eQTL prior)"]
    cat = trait.loc[trait.study.eq("Liu")].set_index("trait").category
    proxy = []
    for category, group in calls.groupby(calls.trait.map(cat)):
        denominator = sum(legacy_refs[t.casefold()] for t in group.trait.unique())
        unique_all = len(group.drop_duplicates(pips))
        keep = group.tissue.map(sizes["Liu"]).le(500)
        unique_small = len(group.loc[keep].drop_duplicates(pips))
        proxy.append((category, denominator, unique_all, unique_small))
    audit.to_csv(args.out/"cattle_coordinate_audit.tsv", sep="\t", index=False, na_rep="NA")
    data.to_csv(args.out/"locus_hits.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    trait.to_csv(args.out/"trait_counts.tsv",sep="\t",index=False)
    pd.DataFrame(tissue_rows,columns=["study","tissue","n"]).to_csv(args.out/"tissue_sizes.tsv",sep="\t",index=False)
    pd.DataFrame(proxy, columns=["category","loci","hits_all","hits_le500"]).to_csv(
        args.out/"cattle_historical_proxy.tsv",sep="\t",index=False)
    print(trait.groupby("study")[["loci","hits_all","hits_le500"]].sum())


if __name__ == "__main__":
    main()
