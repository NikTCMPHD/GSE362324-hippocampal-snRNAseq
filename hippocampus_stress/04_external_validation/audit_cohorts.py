"""Audit public sample units before including a cohort in external validation."""

import csv
import gzip
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


def read_soft_samples(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        entries = stream.read().split("^SAMPLE = ")[1:]
    for entry in entries:
        lines = entry.splitlines()
        sample = {"geo_sample": lines[0]}
        for line in lines[1:]:
            field, _, value = line.partition(" = ")
            if field == "!Sample_title":
                sample["title"] = value
            elif field == "!Sample_characteristics_ch1":
                key, _, characteristic = value.partition(": ")
                sample[key.lower()] = characteristic
            elif field == "!Sample_relation" and value.startswith("BioSample:"):
                sample["biosample"] = value.rsplit("/", 1)[-1]
        yield sample


def ena_samples(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    groups = defaultdict(list)
    for row in rows:
        groups[row["library_name"]].append(row)
    if sum(len(group) for group in groups.values()) != len({r["run_accession"] for r in rows}):
        raise ValueError("Sequencing runs must be unique.")
    return groups


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def row(cohort, sample, condition, title_condition, timepoint, batch, runs, decision, reason):
    return dict(cohort=cohort, geo_sample=sample["geo_sample"], biosample=sample["biosample"], sex=sample["sex"],
                condition_metadata=condition, condition_title=title_condition, timepoint=timepoint,
                batch=batch, ena_runs=runs, title=sample["title"], decision=decision, reason=reason)


def main(directory):
    reference = directory / "reference"
    output = directory / "data"
    bulk_soft = reference / "GSE125441_family.soft.gz"
    crs_soft = reference / "GSE292239_family.soft.gz"
    scvs_runs = reference / "GSE303470_ENA_runs.tsv"
    crs_runs = reference / "GSE292239_ENA_runs.tsv"
    manifest = []

    bulk = list(read_soft_samples(bulk_soft))
    assert len(bulk) == 64
    hippocampus = [s for s in bulk if s["tissue"].lower() == "hippocampus"]
    assert {s["geo_sample"] for s in hippocampus} == {"GSM{}".format(i) for i in range(3576081, 3576097)}
    assert len({s["biosample"] for s in hippocampus}) == 16
    assert Counter(s["group"] for s in hippocampus) == {"Control": 8, "UCMS": 8}
    for sample in bulk:
        include = sample["tissue"].lower() == "hippocampus"
        manifest.append(row("GSE125441", sample, sample["group"], "", "end_of_protocol", "undocumented", "",
                            "included_bulk" if include else "excluded",
                            "Prespecified hippocampus sample" if include else "Other tissue"))

    scvs = ena_samples(scvs_runs)
    biosamples = set()
    conditions = Counter()
    for gsm, runs in sorted(scvs.items()):
        accessions = {run["sample_accession"] for run in runs}
        labels = {re.search(r"\b([FM]_[CE]\d+)\b", run["experiment_title"]).group(1) for run in runs}
        assert len(accessions) == len(labels) == 1
        code = next(iter(labels))
        biosample = next(iter(accessions))
        sex = {"F": "Female", "M": "Male"}[code[0]]
        group = {"C": "Control", "E": "SCVS"}[code[2]]
        biosamples.add(biosample)
        conditions[sex, group] += 1
        sample = dict(geo_sample=gsm, biosample=biosample, title=code, sex=sex)
        manifest.append(row("GSE303470", sample, group, group, "end_of_protocol", "undocumented", len(runs),
                            "excluded", "Only one addressable BioSample per sex and condition in public run mapping"))
    assert len(biosamples) == len(scvs) == len(conditions) == 4 and all(n == 1 for n in conditions.values())

    crs_ena = ena_samples(crs_runs)
    crs = list(read_soft_samples(crs_soft))
    baseline = [s for s in crs if s["ars timepoint"] == "Control"]
    batches = sorted({s["batch"] for s in baseline})
    assert len(crs) == len(crs_ena) == 23 and len(baseline) == 6 and len(batches) == 6
    for sample in crs:
        gsm = sample["geo_sample"]
        assert {r["sample_accession"] for r in crs_ena[gsm]} == {sample["biosample"]}
        annotated_group = sample["treatment"]
        title_group = "Handling" if "Handling_" in sample["title"] else "10daysChronicRestraint"
        is_baseline = sample["ars timepoint"] == "Control"
        reason = "Outside prespecified baseline contrast"
        if is_baseline:
            reason = "One baseline sample per recorded batch; treatment effect is not estimable with batch"
            if annotated_group != title_group:
                reason += "; title and treatment field disagree"
        manifest.append(row("GSE292239", sample, annotated_group, title_group, sample["ars timepoint"],
                            sample["batch"], len(crs_ena[gsm]), "excluded", reason))
    # Use all six candidate baseline samples as an upper bound even before resolving the conflicting label.
    design = [[1] + [int(s["batch"] == b) for b in batches[1:]] + [int(s["treatment"] != "Handling")]
              for s in baseline]
    rank = int(np.linalg.matrix_rank(design))
    assert rank == 6 and len(design[0]) == 7
    discordant = [r["geo_sample"] for r in manifest if r["cohort"] == "GSE292239" and
                  r["timepoint"] == "Control" and r["condition_title"] != r["condition_metadata"]]
    assert discordant == ["GSM8853935"]

    cohorts = [
        dict(cohort="GSE125441", planned_role="independent_hippocampus_bulk", accessible_samples=64,
             analysed_samples=16, status="model_completed",
             evidence="Hippocampus GSM3576081-GSM3576096: eight Control, eight UCMS; 16 unique BioSamples"),
        dict(cohort="GSE303470", planned_role="primary_external_snRNA", accessible_samples=4,
             analysed_samples=0, status="ineligible_public_replicates",
             evidence="35 public ENA runs map to four GEO and four BioSample IDs; one addressable sample per sex and condition"),
        dict(cohort="GSE292239", planned_role="backup_baseline_external_snRNA", accessible_samples=23,
             analysed_samples=0, status="ineligible_baseline_design",
             evidence="Six baseline samples in six batches; 7-column design rank 6, residual df 0; GSM8853935 title/treatment discordant"),
    ]
    write_tsv(output / "cohort_audit.tsv", cohorts)
    write_tsv(output / "cohort_sample_manifest.tsv", manifest)
    inputs = [bulk_soft, crs_soft, scvs_runs, crs_runs, reference / "GSE125441_HIP_NormReadCounts.csv.gz",
              output / "locked_module.tsv", output / "astrocyte_rankings.tsv.gz"]
    write_tsv(output / "inputs_sha256.tsv", [dict(path=str(p.relative_to(directory)), bytes=p.stat().st_size,
                                                 sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in inputs])
    print("Audited {} GEO sample records across three cohorts.".format(len(manifest)))


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
