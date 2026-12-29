"""Sum original integer UMI counts within each reviewed lineage and sample."""

import csv
import gzip
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix


LINEAGES = ("astrocyte_primary", "mature_oligodendrocyte_comparator")
CANDIDATES = {"ENSMUSG00000024222": "Fkbp5", "ENSMUSG00000066687": "Zbtb16"}


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, fields, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def main(directory):
    stage1 = directory.parent / "01_data_prep" / "data"
    stage2 = directory.parent / "02_celltype_qc" / "data"
    output = directory / "data"
    nuclei = read_table(stage2 / "nuclei_reviewed.tsv.gz")
    samples = read_table(stage1 / "samples.tsv")
    sample_index = {r["sample_id"]: r for r in samples}
    coverage = {r["sample_id"]: r for r in read_table(stage2 / "analysis_cell_counts.tsv")}
    if len(sample_index) != len(samples) or set(sample_index) != set(coverage):
        raise ValueError("Stage 1 and Stage 2 sample records differ.")
    for sample in samples:
        row = coverage[sample["sample_id"]]
        if (sample["condition"], sample["batch"]) != (row["condition"], row["batch"]):
            raise ValueError("Sample condition or batch differs between input tables.")

    keys = [(lineage, s["sample_id"]) for lineage in LINEAGES for s in samples]
    sample_columns = ["{}_{}".format(*key) for key in keys]
    key_indices = {key: n for n, key in enumerate(keys)}
    memberships = np.array([key_indices.get((r["analysis_set"], r["sample_id"]), -1) for r in nuclei])
    expected_umi = Counter()
    for row, membership in zip(nuclei, memberships):
        sample = sample_index[row["sample_id"]]
        if (sample["condition"], sample["batch"]) != (row["condition"], row["batch"]):
            raise ValueError("Nucleus condition or batch differs from its sample record.")
        expected_umi[membership] += int(row["umi_count_original"])

    with h5py.File(str(stage1 / "counts.h5"), "r") as handle:
        matrix = handle["matrix"]
        n_features, n_nuclei = matrix["shape"][:]
        barcodes = [b.decode() for b in matrix["barcodes"][:]]
        if len(set(barcodes)) != n_nuclei or [r["barcode"] for r in nuclei] != barcodes:
            raise ValueError("Reviewed nuclei and HDF5 columns differ.")
        feature_ids = [v.decode() for v in matrix["features/id"][:]]
        symbols = [v.decode() for v in matrix["features/name"][:]]
        if len(set(feature_ids)) != n_features:
            raise ValueError("Feature IDs must be unique.")
        candidate_ids = list(CANDIDATES)
        candidate_rows = [feature_ids.index(feature_id) for feature_id in candidate_ids]
        if [symbols[i] for i in candidate_rows] != list(CANDIDATES.values()):
            raise ValueError("Candidate gene IDs and symbols differ.")

        pointers = matrix["indptr"][:]
        counts = np.zeros((n_features, len(keys)), dtype=np.int64)
        detected = np.zeros((len(CANDIDATES), len(keys)), dtype=np.int64)
        for start in range(0, n_nuclei, 2048):
            stop = min(start + 2048, n_nuclei)
            groups = memberships[start:stop]
            if not np.any(groups >= 0):
                continue
            left, right = pointers[start], pointers[stop]
            block = csc_matrix((matrix["data"][left:right], matrix["indices"][left:right],
                                pointers[start:stop+1] - left), shape=(n_features, stop-start))
            for j in set(groups) - {-1}:
                selected = block[:, groups == j]
                counts[:, j] += np.asarray(selected.sum(axis=1, dtype=np.int64)).ravel()
                detected[:, j] += np.asarray((selected[candidate_rows, :] > 0).sum(axis=1)).ravel()

    libraries, detection_rows = [], []
    for j, (lineage, sample_id) in enumerate(keys):
        n = int(np.count_nonzero(memberships == j))
        total = int(counts[:, j].sum())
        if n != int(coverage[sample_id][lineage + "_nuclei"]) or total != expected_umi[j] or total <= 0:
            raise ValueError("Pseudobulk sum or nucleus count differs for {}.".format(sample_columns[j]))
        sample = sample_index[sample_id]
        libraries.append((sample_columns[j], lineage, sample_id, sample["condition"], sample["batch"],
                          n, total, int(np.count_nonzero(counts[:, j])), sample["biological_unit_status"]))
        for k, feature_id in enumerate(candidate_ids):
            n_positive = int(detected[k, j])
            detection_rows.append((sample_columns[j], feature_id, CANDIDATES[feature_id], n_positive,
                                   round(100 * n_positive / n, 6)))

    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "pseudobulk_counts.tsv.gz", ["feature_id", "gene_symbol"] + sample_columns,
                ((feature_id, symbol, *row) for feature_id, symbol, row in zip(feature_ids, symbols, counts)))
    write_table(output / "pseudobulk_libraries.tsv",
                ["library_id", "lineage", "sample_id", "condition", "batch", "nuclei", "total_umi",
                 "detected_features", "biological_unit_status"], libraries)
    write_table(output / "candidate_detection.tsv",
                ["library_id", "feature_id", "gene_symbol", "nuclei_detected", "pct_detected"], detection_rows)
    print("Verified {} features and {} pseudobulk libraries against the original nucleus metadata.".format(
          len(feature_ids), len(libraries)))


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
