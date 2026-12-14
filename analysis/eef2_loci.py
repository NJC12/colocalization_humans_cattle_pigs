"""Collect Figure 5 EEF2 lead statistics and posterior results."""

import argparse
import csv
import gzip
import math
import shutil
import subprocess
import tarfile
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

HOME = Path.home()
PROJECT = Path(__file__).resolve().parents[1]
FIGURE_DATA = HOME / "comparative_colocalization/data/eef2_fig"
HUMAN_GWAS = FIGURE_DATA / "human/full_imped_chr19.tsv.gz"
HUMAN_EQTL = FIGURE_DATA / (
    "human/GTEx_Analysis_v8_QTLs_GTEx_Analysis_v8_EUR_eQTL_all_associations_"
    "Muscle_Skeletal.v8.EUR.allpairs.chr19.parquet"
)
PIG_GWAS = FIGURE_DATA / "pig/m_lmdep.chr2.txt.gz"
PIG_EQTL = FIGURE_DATA / "pig/eef2.muscle.txt.gz"
PIG_LEADS = HOME / (
    "eqtl_selection/data/gwas/pgwas/raw_downloads/"
    "pig_biobank.gwas_lead_variants.sus_scrofula11.1.csv.gz"
)
HUMAN_GENE = "ENSG00000167658"
PIG_GENE = "ENSSSCG00000025675"
HUMAN_ANCHORS = {"human_gwas_1": 4453328, "human_eqtl_1": 4028785}
PIG_ANCHORS = {
    "pig_gwas_1": "2_74315322_C_G",
    "pig_gwas_2": "2_74489541_C_T",
    "pig_gwas_3": "2_74643781_G_A",
    "pig_eqtl_1": "2_74285561_T_C",
    "pig_eqtl_2": "2_74501210_C_T",
    "pig_eqtl_3": "2_74678968_C_G",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
MISSING = {"", "NA", "NaN", "nan", ".", "None"}
HUMAN_GWAS_SOURCE = "Pan-UKB 23101, both sexes, IRNT, EUR"
HUMAN_EQTL_SOURCE = "GTEx v8 EUR Muscle_Skeletal all pairs"
PIG_GWAS_SOURCE = "PigBiobank M_LMDEP cross-breed meta-GWAS"
PIG_EQTL_SOURCE = "PigGTEx v0 Muscle cis-eQTL nominal associations"


def records(path, delimiter="\t"):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter=delimiter)


def write_table(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    if value is None or str(value) in MISSING:
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Expected a finite number, got {value!r}")
    return result


def maf(value):
    frequency = number(value)
    if frequency is None:
        return None
    if not 0 <= frequency <= 1:
        raise ValueError(f"Frequency outside [0,1], got {frequency}")
    exact = Decimal(str(value))
    return float(min(exact, 1 - exact))


def variant_parts(variant_id):
    chrom, pos, allele1, allele2, *_ = variant_id.split("_")
    return chrom.removeprefix("chr"), int(pos), allele1, allele2


def variant_key(chrom, pos, allele1, allele2):
    return str(chrom).removeprefix("chr"), int(pos), tuple(sorted((allele1, allele2)))


def snp_key(variant_id):
    return variant_key(*variant_parts(variant_id))


def is_snp(allele1, allele2):
    return allele1 in {"A", "C", "G", "T"} and allele2 in {"A", "C", "G", "T"}


def unique_index(rows, key):
    result = {}
    for row in rows:
        name = key(row)
        if name in result and row != result[name]:
            raise ValueError(f"Discordant records for {name}")
        result[name] = row
    return result


def human_eqtl_rows():
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    columns = ["phenotype_id", "variant_id", "pval_nominal", "slope", "slope_se", "maf"]
    parquet = pq.ParquetFile(HUMAN_EQTL)
    for batch in parquet.iter_batches(columns=columns):
        selected = batch.filter(pc.starts_with(batch.column("phenotype_id"), HUMAN_GENE))
        for row in selected.to_pylist():
            if row["phenotype_id"].split(".")[0] == HUMAN_GENE:
                yield row


def human_gwas_rows():
    for row in records(HUMAN_GWAS):
        if not 2_500_000 <= int(row["pos"]) <= 5_700_000:
            continue
        neglog_p = number(row["neglog10_pval_EUR"])
        yield {
            "chrom": row["chr"].removeprefix("chr"),
            "pos37": int(row["pos"]),
            "ref37": row["ref"],
            "alt37": row["alt"],
            "gwas_p": None if neglog_p is None else 10 ** (-neglog_p),
            "gwas_beta": number(row["beta_EUR"]),
            "gwas_se": number(row["se_EUR"]),
            "gwas_maf": maf(row["af_EUR"]),
            "gwas_low_confidence": row["low_confidence_EUR"],
        }


def lift_human_gwas(rows, work, liftover):
    source = work / "gwas_grch37.bed"
    lifted = work / "gwas_grch38.bed"
    unmapped = work / "gwas_unmapped.bed"
    chain = HOME / "data/liftover/hg19ToHg38.over.chain"
    with source.open("w") as handle:
        for index, row in enumerate(rows):
            pos = row["pos37"]
            end = pos + len(row["ref37"]) - 1
            handle.write(f"chr{row['chrom']}\t{pos - 1}\t{end}\t{index}\t0\t+\n")
    subprocess.run([str(liftover), "-multiple", source, chain, lifted, unmapped], check=True)

    mappings = defaultdict(set)
    with lifted.open() as handle:
        for line in handle:
            chrom, start, end, index, _, strand, *_ = line.rstrip().split("\t")
            mappings[int(index)].add((chrom, int(start) + 1, int(end), strand))
    for index, candidates in mappings.items():
        if len(candidates) != 1:
            continue
        chrom, pos, end, strand = next(iter(candidates))
        row = rows[index]
        ref, alt = row["ref37"], row["alt37"]
        if chrom != "chr19" or end - pos + 1 != len(ref):
            continue
        if strand == "-":
            if not is_snp(ref, alt):
                continue
            ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
        yield dict(row, chrom="19", pos38=pos, lifted_ref=ref, lifted_alt=alt, strand=strand)


HUMAN_GWAS_FIELDS = [
    "chrom", "pos37", "ref37", "alt37", "gwas_p", "gwas_beta", "gwas_se",
    "gwas_maf", "gwas_low_confidence", "pos38", "lifted_ref", "lifted_alt", "strand",
]
HUMAN_EQTL_FIELDS = ["phenotype_id", "variant_id", "pval_nominal", "slope", "slope_se", "maf"]


def prepare_human(work, liftover):
    eqtl = list(human_eqtl_rows())
    gwas = list(lift_human_gwas(list(human_gwas_rows()), work, liftover))
    write_table(work / "human_gwas_lifted.tsv", gwas, HUMAN_GWAS_FIELDS)
    write_table(work / "human_eqtl.tsv", eqtl, HUMAN_EQTL_FIELDS)
    gwas_by_alleles = unique_index(
        (row for row in gwas if row["gwas_p"] is not None),
        lambda row: variant_key("19", row["pos38"], row["lifted_ref"], row["lifted_alt"]),
    )
    rows = []
    for qtl in eqtl:
        chrom, pos, ref, alt = variant_parts(qtl["variant_id"])
        g = gwas_by_alleles.get(variant_key(chrom, pos, ref, alt))
        if g is None:
            continue
        beta, se = g["gwas_beta"], g["gwas_se"]
        if beta is None or se is None or se <= 0 or qtl["slope_se"] <= 0:
            continue
        if g["gwas_low_confidence"].lower() in {"true", "1"}:
            continue
        if not is_snp(ref, alt) and (ref, alt) != (g["lifted_ref"], g["lifted_alt"]):
            continue
        beta = beta if g["lifted_alt"] == alt else -beta
        rows.append((pos, qtl["variant_id"], qtl["slope"], qtl["slope_se"], beta, se))
    if len(rows) != len({line[1] for line in rows}):
        raise ValueError("Duplicate human fastENLOC variant IDs")
    if not set(HUMAN_ANCHORS.values()) <= {line[0] for line in rows}:
        raise ValueError("A Figure 5 human lead is absent from the fastENLOC input")
    with (work / "human_fastenloc_input.tsv").open("w") as handle:
        for _, variant, eq_beta, eq_se, g_beta, g_se in sorted(rows):
            handle.write(f"{HUMAN_GENE}\t{variant}\t{eq_beta}\t{eq_se}\t{g_beta}\t{g_se}\n")
    print(f"Human EEF2 nominal rows: {len(eqtl)}. Allele-matched fastENLOC input: {len(rows)}.")


def scan_pig_archive(work):
    """Read the expression-only archive and identify published LD block evidence."""
    archive = work / "pig_muscle_gene_expression.fastenloc.tar.gz"
    anchors = {snp_key(variant) for variant in PIG_ANCHORS.values()}
    ranges = {}
    exact = defaultdict(set)
    qtl_snps = []
    qtl_signals = []
    qtl_prefix = f"{PIG_GENE}:".encode()
    snp_members = 0
    with tarfile.open(archive, mode="r|gz") as bundle:
        for member in bundle:
            name = Path(member.name).name
            if not member.isfile() or not name.endswith((".enloc.snp.out", ".enloc.sig.out")):
                continue
            trait = name.split(".")[1]
            with bundle.extractfile(member) as handle:
                if name.endswith(".enloc.sig.out"):
                    for line in handle:
                        if line.startswith(qtl_prefix):
                            qtl_signals.append([trait, *line.decode().split()])
                    continue
                snp_members += 1
                for line in handle:
                    is_eef2 = line.startswith(qtl_prefix)
                    if not is_eef2 and b" 2_74" not in line and b"\t2_74" not in line:
                        continue
                    fields = line.decode().split()
                    if is_eef2:
                        qtl_snps.append([trait, *fields])
                    signal, variant = fields[:2]
                    _, separator, gwas_signal = signal.partition("(@)")
                    if not separator or not variant.startswith("2_74"):
                        continue
                    if snp_key(variant) in anchors:
                        exact[(variant, gwas_signal)].add(trait)
                    if gwas_signal.startswith("Loc"):
                        pos = variant_parts(variant)[1]
                        low, high = ranges.get(gwas_signal, (pos, pos))
                        ranges[gwas_signal] = min(pos, low), max(pos, high)

    for name, header, rows in [
        ("pig_archive_eef2_snps.tsv",
         ["trait", "Signal", "SNP", "PIP_qtl", "PIP_gwas_marginal", "PIP_gwas_qtl_prior", "SCP"],
         qtl_snps),
        ("pig_archive_eef2_signals.tsv",
         ["trait", "Signal", "Num_SNP", "CPIP_qtl", "CPIP_gwas_marginal", "CPIP_gwas_qtl_prior", "RCP"],
         qtl_signals),
        ("pig_archive_gwas_blocks.tsv", ["gwas_block", "observed_min", "observed_max"],
         [[block, *positions] for block, positions in sorted(ranges.items())]),
        ("pig_archive_exact_anchors.tsv", ["variant_id", "gwas_block", "traits"],
         [[variant, block, ",".join(sorted(traits))] for (variant, block), traits in sorted(exact.items())]),
    ]:
        with (work / name).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
    if snp_members != 268:
        raise ValueError(f"Expected 268 PigGTEx GWAS SNP outputs, found {snp_members}")
    print(f"Read {snp_members} PigGTEx trait files and {len(qtl_snps)} EEF2 SNP records.")


def space_records(path):
    with path.open() as handle:
        fields = next(handle).split()
        for line in handle:
            yield dict(zip(fields, line.split(), strict=True))


def pig_nominal(work):
    nominal = work / "pig_eef2_full.tsv"
    if not nominal.exists():
        nominal = PIG_EQTL
    rows = (row for row in records(nominal) if row["phenotype_id"] == PIG_GENE)
    return unique_index(rows, lambda row: row["variant_id"])


def lead_statistics(human_gwas, human_eqtl, pig_eqtl, work):
    human_association = unique_index(
        (row for row in human_gwas if row["gwas_p"]),
        lambda row: variant_key("19", row["pos38"], row["lifted_ref"], row["lifted_alt"]),
    )
    leads = []
    for locus, pos in HUMAN_ANCHORS.items():
        (qtl,) = [row for row in human_eqtl.values() if variant_parts(row["variant_id"])[1] == pos]
        variant = qtl["variant_id"]
        g = human_association[snp_key(variant)]
        leads.append({
            "locus": locus, "species": "human", "association": locus.split("_")[1],
            "build": "GRCh38", "chromosome": "19", "position": pos, "gene": HUMAN_GENE,
            "tissue": "Muscle_Skeletal", "variant_id": variant,
            "gwas_variant_id": f"chr19_{g['pos37']}_{g['ref37']}_{g['alt37']}_b37",
            "gwas_p": g["gwas_p"], "gwas_beta": g["gwas_beta"], "gwas_se": g["gwas_se"],
            "gwas_maf": g["gwas_maf"], "gwas_n": 413158,
            "gwas_effect_allele": g["lifted_alt"], "gwas_units": "IRNT phenotype per allele",
            "gwas_source": HUMAN_GWAS_SOURCE, "eqtl_p": qtl["pval_nominal"],
            "eqtl_beta": qtl["slope"], "eqtl_se": qtl["slope_se"], "eqtl_maf": qtl["maf"],
            "eqtl_effect_allele": variant_parts(variant)[3],
            "eqtl_units": "normalized expression per allele", "eqtl_source": HUMAN_EQTL_SOURCE,
        })

    keys = {snp_key(variant) for variant in PIG_ANCHORS.values()}
    gwas = {}
    for row in records(PIG_GWAS):
        key = variant_key(row["chromosome"], row["position"], row["reference_allele"],
                          row["alternate_allele"])
        if key not in keys:
            continue
        if key in gwas and row != gwas[key]:
            raise ValueError(f"Discordant M_LMDEP associations for {key}")
        gwas[key] = row
    pig_full_stats = unique_index(
        (row for row in records(PIG_LEADS, ",")
         if row["study_symbol"] == "M_LMDEP" and snp_key(row["variant_pgrpid"]) in keys),
        lambda row: snp_key(row["variant_pgrpid"]),
    )
    pig_portal = unique_index(
        (row for row in records(work / "pigbiobank_exact_variants.tsv")
         if row["study_symbol"] == "M_LMDEP" and row["version"] == "1"),
        lambda row: variant_key(row["chromosome"], row["position"], row["effect_allele"],
                                row["other_allele"]),
    )
    pig_phewas = unique_index(
        (row for row in records(work / "pigbiobank_exact_phewas.tsv")
         if row["study_symbol"] == "M_LMDEP" and row["release_version"] == "1"),
        lambda row: snp_key(row["variant_id"]),
    )
    for locus, variant in PIG_ANCHORS.items():
        qtl = pig_eqtl[variant]
        key = snp_key(variant)
        g = gwas[key]
        optional = pig_full_stats.get(key, {})
        portal = pig_portal.get(key, {})
        phewas = pig_phewas.get(key, {})
        if optional and not math.isclose(float(optional["pvalue"]), float(g["p_value"]), rel_tol=0.02):
            raise ValueError(f"PigBiobank release P-values disagree for {variant}")
        if portal and not math.isclose(float(portal["pvalue"]), float(g["p_value"]), rel_tol=1e-5):
            raise ValueError(f"PigBiobank public variant query P-value disagrees for {variant}")
        if phewas and not math.isclose(float(phewas["pvalue"]), float(g["p_value"]), rel_tol=1e-5):
            raise ValueError(f"PigBiobank PheWAS P-value disagrees for {variant}")
        beta = number(phewas.get("effect_size") or optional.get("beta"))
        if phewas and portal and beta * float(portal["zscore"]) <= 0:
            raise ValueError(f"PigBiobank PheWAS beta and GWAS Z-score disagree for {variant}")
        frequency = maf(portal.get("effect_allele_frequency") or optional.get("maf"))
        unavailable = [label for label, value in (("beta", beta), ("GWAS MAF", frequency))
                       if value is None]
        source = PIG_GWAS_SOURCE
        if portal:
            source += " and PigBiobank v1 public variant query"
        if phewas:
            source += " and PheWAS export"
        leads.append({
            "locus": locus, "species": "pig", "association": locus.split("_")[1],
            "build": "Sscrofa11.1", "chromosome": "2", "position": key[1], "gene": PIG_GENE,
            "tissue": "Muscle", "variant_id": variant,
            "gwas_variant_id": "_".join((g["chromosome"], g["position"], g["reference_allele"],
                                        g["alternate_allele"])),
            "gwas_p": g["p_value"], "gwas_n": g["sample_size"],
            "gwas_beta": beta, "gwas_se": optional.get("se"), "gwas_maf": frequency,
            "gwas_effect_allele": portal.get("effect_allele"), "gwas_source": source,
            "gwas_units": "M_LMDEP meta-GWAS scale" if beta is not None else "",
            "gwas_missing_reason": f"Matching M_LMDEP {' and '.join(unavailable)} unavailable"
            if unavailable else "",
            "eqtl_p": qtl["pval_nominal"], "eqtl_beta": qtl["slope"], "eqtl_se": qtl["slope_se"],
            "eqtl_maf": maf(qtl["af"]), "eqtl_effect_allele": variant_parts(variant)[3],
            "eqtl_units": "normalized expression per allele", "eqtl_source": PIG_EQTL_SOURCE,
            "eqtl_allele_note": "PigGTEx REF verified against Sscrofa11.1",
        })
    return leads, human_association


def conditional_set(pips, expected_mass):
    ranked = sorted(pips.items(), key=lambda item: (-item[1], item[0]))
    mass = sum(pips.values())
    if not math.isclose(mass, expected_mass, rel_tol=0.001, abs_tol=0.0001):
        raise ValueError(f"Incomplete signal posterior: sum {mass}, expected {expected_mass}")
    selected = {}
    coverage = 0.0
    for variant, pip in ranked:
        if coverage >= 0.95 and pip < next(reversed(selected.values())):
            break
        selected[variant] = pip
        coverage += pip / mass
    return selected, mass


def append_set(output, locus, set_id, method, membership, pips, association, mass=None):
    high = max(pips.values())
    for variant, pip in sorted(pips.items(), key=lambda item: (-item[1], item[0])):
        output.append({
            "locus": locus, "set_id": set_id, "method": method, "membership": membership,
            "variant_id": variant, "pip": pip, "pip_given_signal": None if mass is None else pip / mass,
            "highest_pip": int(pip == high), **association(variant),
        })


def human_posteriors(work, leads, human_eqtl, human_association, sets):
    base = work / "human_eef2_v3.2"
    sig_rows = list(space_records(Path(f"{base}.enloc.sig.out")))
    (signal,) = [row for row in sig_rows if row["Signal"] == HUMAN_GENE]
    snps = {
        row["SNP"].removeprefix(f"{HUMAN_GENE}:"): row
        for row in space_records(Path(f"{base}.enloc.snp.out"))
    }
    input_ids = {line.split("\t")[1] for line in (work / "human_fastenloc_input.tsv").read_text().splitlines()}
    if snps.keys() != input_ids or len(snps) != int(signal["Num_SNP"]):
        raise ValueError("Human fastENLOC output does not cover the full matched cis input")

    def association(variant, kind):
        if kind == "gwas":
            g = human_association[snp_key(variant)]
            return {"beta": g["gwas_beta"], "maf": g["gwas_maf"], "p": g["gwas_p"],
                    "effect_allele": g["lifted_alt"], "association_source": HUMAN_GWAS_SOURCE}
        qtl = human_eqtl[variant]
        return {"beta": qtl["slope"], "maf": qtl["maf"], "p": qtl["pval_nominal"],
                "effect_allele": variant_parts(variant)[3], "association_source": HUMAN_EQTL_SOURCE}

    coloc = []
    for lead in leads:
        locus, variant, kind = lead["locus"], lead["variant_id"], lead["association"]
        pip_field, mass_field = (
            ("PIP_gwas_marginal", "CPIP_gwas_marginal") if kind == "gwas"
            else ("PIP_qtl", "CPIP_qtl")
        )
        pips = {variant_id: float(row[pip_field]) for variant_id, row in snps.items()}
        members, mass = conditional_set(pips, float(signal[mass_field]))
        append_set(sets, locus, f"human_regional_{kind}_95", "fastENLOC single-effect",
                   "derived 95% conditional on a signal", members,
                   lambda v: association(v, kind), mass)
        coloc.append({
            "locus": locus, "status": "estimated_in_new_regional_run", "eqtl_signal": HUMAN_GENE,
            "reported_gwas_label": "shared_EEF2_cis_window", "rcp": signal["RCP"], "lcp": signal["LCP"],
            "lead_scp": snps[variant]["SCP"], "lead_pip_qtl": snps[variant]["PIP_qtl"],
            "lead_pip_gwas_marginal": snps[variant]["PIP_gwas_marginal"],
            "n_snps": signal["Num_SNP"], "cpip_qtl": signal["CPIP_qtl"],
            "cpip_gwas_marginal": signal["CPIP_gwas_marginal"],
            "source": "fastENLOC upstream v3.2 tag, matching EUR nominal summaries",
            "mapping_evidence": "Both Figure 5 leads are in the same modeled cis window",
        })
    return coloc


def pig_posteriors(work, pig_eqtl, sets):
    archive_pips = defaultdict(dict)
    for row in records(work / "pig_archive_eef2_snps.tsv"):
        signal = row["Signal"].partition("(@)")[0]
        variant, pip = row["SNP"], float(row["PIP_qtl"])
        if variant in archive_pips[signal] and archive_pips[signal][variant] != pip:
            raise ValueError(f"Discordant DAP-G PIPs for {signal} and {variant}")
        archive_pips[signal][variant] = pip
    all_signals = list(records(work / "pig_archive_eef2_signals.tsv"))
    susie = unique_index(records(work / "pig_muscle_susie.tsv"), lambda row: row["variant_id"])
    qtl_by_alleles = unique_index(pig_eqtl.values(), lambda row: snp_key(row["variant_id"]))

    def raw_association(variant):
        qtl = qtl_by_alleles[snp_key(variant)]
        return {"beta": qtl["slope"], "maf": maf(qtl["af"]), "p": qtl["pval_nominal"],
                "effect_allele": variant_parts(qtl["variant_id"])[3],
                "association_source": PIG_EQTL_SOURCE}

    known_dap_signals = defaultdict(set)
    for locus, lead in PIG_ANCHORS.items():
        if "_eqtl_" not in locus:
            continue
        susie_row = susie.get(lead)
        if susie_row and int(susie_row["cs"]) > 0:
            cs_id = susie_row["cs"]
            pips = {variant: float(row["prob"]) for variant, row in susie.items() if row["cs"] == cs_id}
            append_set(sets, locus, f"pig_susie_{cs_id}", "PigGTEx SuSiE-inf marginal PIP",
                       "published credible-set membership", pips, raw_association)
        for signal, pips in archive_pips.items():
            if lead not in pips:
                continue
            known_dap_signals[locus].add(signal)
            reported_mass = {
                float(row["CPIP_qtl"]) for row in all_signals
                if row["Signal"].partition("(@)")[0] == signal and int(row["Num_SNP"]) == len(pips)
            }
            if len(reported_mass) == 1:
                members, mass = conditional_set(pips, reported_mass.pop())
                append_set(sets, locus, f"pig_dapg_{signal.split(':')[-1]}", "PigGTEx DAP-G",
                           "derived 95% conditional on a signal", members, raw_association, mass)
    return known_dap_signals, all_signals, archive_pips


def pig_colocalization(work, known_dap_signals, all_signals, archive_pips):
    exact = list(records(work / "pig_archive_exact_anchors.tsv"))
    block_ranges = list(records(work / "pig_archive_gwas_blocks.tsv"))
    signals = [row for row in all_signals if row["trait"] == "M_LMDEP"]
    focal_snps = defaultdict(dict)
    for row in records(work / "pig_archive_eef2_snps.tsv"):
        if row["trait"] == "M_LMDEP":
            focal_snps[row["Signal"]][snp_key(row["SNP"])] = row

    results = []
    for locus, variant in PIG_ANCHORS.items():
        key = snp_key(variant)
        matching_blocks = {
            row["gwas_block"] for row in exact if snp_key(row["variant_id"]) == key
        }
        mapping = "Exact allele-matched membership in the published block across Muscle trait files"
        if not matching_blocks:
            matching_blocks = {
                row["gwas_block"] for row in block_ranges
                if row["gwas_block"].removeprefix("Loc").isdigit()
                and int(row["observed_min"]) <= key[1] <= int(row["observed_max"])
            }
            mapping = "Lead bracketed by observed SNPs in the same published GWAS LD block"
        if len(matching_blocks) > 1:
            raise ValueError(f"Ambiguous PigGTEx block assignment for {variant}")
        anchor_block = next(iter(matching_blocks), None)
        matches = []
        for row in signals:
            signal = row["Signal"]
            eqtl_signal, _, gwas_block = signal.partition("(@)")
            lead_posterior = focal_snps[signal].get(key, {})
            is_gwas_match = "_gwas_" in locus and gwas_block == anchor_block
            is_eqtl_match = "_eqtl_" in locus and eqtl_signal in known_dap_signals[locus]
            if not (is_gwas_match or is_eqtl_match or lead_posterior):
                continue
            lead_qtl_pip = archive_pips[eqtl_signal].get(variant)
            matches.append({
                "locus": locus, "status": "reported_in_archive", "eqtl_signal": eqtl_signal,
                "reported_gwas_label": gwas_block, "anchor_gwas_block": anchor_block,
                "rcp": row["RCP"], "n_snps": row["Num_SNP"], "cpip_qtl": row["CPIP_qtl"],
                "cpip_gwas_marginal": row["CPIP_gwas_marginal"], "lead_scp": lead_posterior.get("SCP"),
                "lead_scp_upper_bound": 1e-4 if is_eqtl_match and not lead_posterior else None,
                "lead_pip_qtl": lead_qtl_pip,
                "lead_pip_gwas_marginal": lead_posterior.get("PIP_gwas_marginal"),
                "source": "PigGTEx V1 GWAS_and_eQTL, Muscle, M_LMDEP",
                "mapping_evidence": "Lead membership in the same DAP-G eQTL signal"
                if is_eqtl_match else mapping,
                "note": "Archive GWAS label differs from the lead SNP's block"
                if is_eqtl_match and anchor_block and anchor_block != gwas_block else "",
            })
        if matches:
            results.extend(matches)
        else:
            results.append({
                "locus": locus, "status": "no_matched_reported_signal", "anchor_gwas_block": anchor_block,
                "source": "PigGTEx V1 GWAS_and_eQTL, Muscle, M_LMDEP",
                "mapping_evidence": mapping if anchor_block else "Lead block unresolved in the archive",
                "note": "The archive does not establish that this EEF2–GWAS signal pair was evaluated",
            })
    return results


def collect(work, output):
    human_gwas = list(records(work / "human_gwas_lifted.tsv"))
    human_eqtl = unique_index(records(work / "human_eqtl.tsv"), lambda row: row["variant_id"])
    pig_eqtl = pig_nominal(work)
    leads, human_association = lead_statistics(human_gwas, human_eqtl, pig_eqtl, work)
    sets = []
    coloc = human_posteriors(work, leads[:2], human_eqtl, human_association, sets)
    known_dap, all_signals, archive_pips = pig_posteriors(work, pig_eqtl, sets)
    coloc += pig_colocalization(work, known_dap, all_signals, archive_pips)
    reference = {row["region"]: row["ref"] for row in records(work / "pig_reference_bases.tsv")}
    pig_variants = set(PIG_ANCHORS.values()) | {
        row["variant_id"] for row in sets if row["locus"].startswith("pig_")
    }
    for variant in pig_variants:
        chrom, pos, ref, _ = variant_parts(variant)
        if reference.get(f"{chrom}:{pos}..{pos}:1") != ref:
            raise ValueError(f"Unverified Sscrofa11.1 reference allele for {variant}")
    for lead in leads:
        locus = lead["locus"]
        set_ids = {row["set_id"] for row in sets if row["locus"] == locus}
        lead["credible_set_status"] = ", ".join(sorted(set_ids)) if set_ids else (
            "No complete marginal TORUS posterior verified for this GWAS association"
        )
        lead["fastenloc_status"] = ", ".join(sorted({
            row["status"] for row in coloc if row["locus"] == locus
        }))
    if len(leads) != 8 or {row["locus"] for row in leads} != set(HUMAN_ANCHORS) | set(PIG_ANCHORS):
        raise ValueError("Lead inventory does not agree with Figure 5")
    for row in leads:
        for field in ("gwas_p", "eqtl_p"):
            if not 0 <= float(row[field]) <= 1:
                raise ValueError(f"{row['locus']} has an invalid {field}")
        for field in ("gwas_maf", "eqtl_maf"):
            value = number(row[field])
            if value is not None and not 0 <= value <= 0.5:
                raise ValueError(f"{row['locus']} has an invalid {field}")
    for row in sets:
        if not 0 <= float(row["pip"]) <= 1 or not 0 <= float(row["maf"]) <= 0.5:
            raise ValueError(f"Invalid posterior probability or MAF in {row['set_id']}")

    write_table(output / "lead_snps.tsv", leads, [
        "locus", "species", "association", "build", "chromosome", "position", "gene", "tissue",
        "variant_id", "gwas_p", "gwas_beta", "gwas_se", "gwas_maf", "gwas_n", "gwas_variant_id",
        "gwas_effect_allele", "gwas_units", "gwas_source", "gwas_missing_reason",
        "eqtl_p", "eqtl_beta", "eqtl_se", "eqtl_maf", "eqtl_effect_allele", "eqtl_units",
        "eqtl_source", "eqtl_allele_note", "fastenloc_status", "credible_set_status",
    ])
    write_table(output / "fastenloc_signal_pairs.tsv", coloc, [
        "locus", "status", "eqtl_signal", "reported_gwas_label", "anchor_gwas_block", "rcp", "lcp",
        "n_snps", "cpip_qtl", "cpip_gwas_marginal", "lead_scp", "lead_scp_upper_bound", "lead_pip_qtl",
        "lead_pip_gwas_marginal", "source", "mapping_evidence", "note",
    ])
    write_table(output / "credible_set_snps.tsv", sets, [
        "locus", "set_id", "method", "membership", "variant_id", "pip", "pip_given_signal",
        "highest_pip", "maf", "beta", "effect_allele", "p", "association_source",
    ])
    audit = output / "provenance"
    audit.mkdir(exist_ok=True)
    for name in ("human_fastenloc_input.tsv", "human_eef2_v3.2.enloc.snp.out",
                 "causaldb_pa00852_chr19.tsv", "pig_muscle_susie.tsv", "pig_archive_eef2_snps.tsv",
                 "pig_archive_eef2_signals.tsv"):
        with (work / name).open("rb") as source, (audit / f"{name}.gz").open("wb") as target:
            with gzip.GzipFile(fileobj=target, mode="wb", filename="", mtime=0) as compressed:
                shutil.copyfileobj(source, compressed)
    for name in ("human_fastenloc.log", "human_eef2_v3.2.enloc.sig.out",
                 "pig_archive_gwas_blocks.tsv", "pig_archive_exact_anchors.tsv",
                 "pig_reference_bases.tsv", "pigbiobank_exact_variants.tsv",
                 "pigbiobank_exact_phewas.tsv"):
        shutil.copyfile(work / name, audit / name)
    print(f"Wrote {len(leads)} leads, {len(coloc)} signal rows, and {len(sets)} credible-set members.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare-human", "scan-pig", "collect"])
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--liftover", type=Path, default=HOME / "bin/liftOver")
    parser.add_argument("--output", type=Path, default=PROJECT / "notebook/results/eef2_loci")
    args = parser.parse_args()
    if args.stage == "prepare-human":
        prepare_human(args.work, args.liftover)
    elif args.stage == "scan-pig":
        scan_pig_archive(args.work)
    else:
        args.output.mkdir(parents=True, exist_ok=True)
        collect(args.work, args.output)


if __name__ == "__main__":
    main()
