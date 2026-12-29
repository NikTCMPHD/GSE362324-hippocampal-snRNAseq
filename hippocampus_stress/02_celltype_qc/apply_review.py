"""Join the cluster review to the count matrix metadata and report sample coverage."""

from collections import Counter
from pathlib import Path

from profile_markers import SAMPLES, read_table, write_table


def main(directory):
    output = directory / "data"
    stage1 = directory.parent / "01_data_prep" / "data"
    nuclei = read_table(stage1 / "nuclei.tsv.gz")
    sample_records = read_table(stage1 / "samples.tsv")
    qc = read_table(output / "nucleus_qc.tsv.gz")
    annotations = read_table(directory / "cluster_annotations.tsv")
    cluster_annotations = {row["cluster"]: row for row in annotations}
    panels = [row for row in read_table(output / "marker_codetection.tsv") if row["sample_id"] == "all"]
    cluster_panels = {row["cluster"]: row for row in panels}
    cluster_sizes = Counter(row["cluster_20221202"] for row in nuclei)
    if (len(cluster_annotations) != len(annotations) or len(cluster_panels) != len(panels)
            or set(cluster_annotations) != set(cluster_sizes) or set(cluster_panels) != set(cluster_sizes)):
        raise ValueError("The review, marker profiles and nucleus metadata must cover the same clusters.")

    barcodes = [row["barcode"] for row in nuclei]
    if len(set(barcodes)) != len(barcodes) or barcodes != [row["barcode"] for row in qc]:
        raise ValueError("Nucleus QC and count matrix metadata must have identical unique barcodes in order.")
    if [row["sample_id"] for row in sample_records] != SAMPLES:
        raise ValueError("Unexpected sample IDs or sample order in the Stage 1 manifest.")

    reviewed_nuclei = []
    for row, metrics in zip(nuclei, qc):
        cluster = row["cluster_20221202"]
        annotation = cluster_annotations[cluster]
        if row["cell_type_vendor_20230203"] != cluster_panels[cluster]["vendor_celltype"]:
            raise ValueError("Original label in the marker profile differs from the input metadata.")
        reviewed_nuclei.append(dict(row, mito_pct_original=metrics["mito_pct_original"],
                                    hb_pct_original=metrics["hb_pct_original"],
                                    reviewed_cell_type=annotation["reviewed_cell_type"],
                                    review_status=annotation["review_status"], analysis_set=annotation["analysis_set"]))

    cluster_by_sample = Counter((r["cluster_20221202"], r["sample_id"]) for r in reviewed_nuclei)
    analysis_by_sample = Counter((r["analysis_set"], r["sample_id"]) for r in reviewed_nuclei)
    sample_sizes = Counter(r["sample_id"] for r in reviewed_nuclei)
    if set(sample_sizes) != set(SAMPLES):
        raise ValueError("Unexpected samples in nucleus metadata.")
    cluster_review = []
    for cluster in sorted(cluster_sizes, key=int):
        profile = cluster_panels[cluster]
        if int(profile["nuclei"]) != cluster_sizes[cluster]:
            raise ValueError("Nucleus count in the marker profile differs from the input metadata.")
        sample_counts = {s: cluster_by_sample[cluster, s] for s in SAMPLES}
        top_sample = max(sample_counts, key=sample_counts.get)
        cluster_review.append(dict(cluster_annotations[cluster], vendor_celltype=profile["vendor_celltype"],
                                   nuclei=cluster_sizes[cluster], **sample_counts, largest_sample=top_sample,
                                   largest_sample_pct=round(100*sample_counts[top_sample]/cluster_sizes[cluster], 4),
                                   **{k: v for k, v in profile.items() if k.startswith("pct_")}))

    coverage = []
    for record in sample_records:
        sample = record["sample_id"]
        n = sample_sizes[sample]
        if n != int(record["after_doublet_qc_nuclei_vendor"]):
            raise ValueError("Nucleus count differs from the Stage 1 manifest.")
        astro = analysis_by_sample["astrocyte_primary", sample]
        oligo = analysis_by_sample["mature_oligodendrocyte_comparator", sample]
        coverage.append(dict(sample_id=sample, condition=record["condition"], batch=record["batch"],
                             total_nuclei=n, astrocyte_primary_nuclei=astro, astrocyte_pct_of_sample=round(astro/n*100, 4),
                             mature_oligodendrocyte_comparator_nuclei=oligo,
                             mature_oligodendrocyte_pct_of_sample=round(oligo/n*100, 4)))

    write_table(output / "nuclei_reviewed.tsv.gz", reviewed_nuclei)
    write_table(output / "cluster_review.tsv", cluster_review)
    write_table(output / "analysis_cell_counts.tsv", coverage)
    print("Reviewed {} nuclei in {} clusters, with {} primary astrocytes and {} mature oligodendrocyte comparators.".format(
        len(reviewed_nuclei), len(cluster_review), sum(r["astrocyte_primary_nuclei"] for r in coverage),
        sum(r["mature_oligodendrocyte_comparator_nuclei"] for r in coverage)))


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
