"""Build a verified feature-by-nucleus matrix from the six individual 10x outputs."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
import scipy
from scipy.sparse import csc_matrix


SAMPLES = ("M1", "M2", "M3", "C1", "C2", "C3")
SOURCE_H5 = "filtered_feature_bc_matrix.h5"
CHUNK = 262144


def check(condition, message):
    if not condition:
        raise ValueError(message)


def only(paths, description):
    matches = list(paths)
    check(len(matches) == 1, "Expected one {}. Found {}.".format(description, matches))
    return matches[0]


def read_rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def keyed(rows, key):
    index = {row[key]: row for row in rows}
    check(len(index) == len(rows), "Duplicate values in {}.".format(key))
    return index


def barcode_parts(barcode):
    seq, suffix = barcode.rsplit("-", 1)
    check(len(seq) == 16 and set(seq) <= set("ACGTN") and suffix.isdigit(),
          "Invalid 10x barcode: {}".format(barcode))
    return seq, suffix


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def digest_array(array):
    return hashlib.sha256(np.ascontiguousarray(array).view(np.uint8)).hexdigest()


def digest_dataset(dataset, start, end):
    digest = hashlib.sha256()
    for first in range(start, end, CHUNK):
        digest.update(dataset[first:min(first + CHUNK, end)].tobytes())
    return digest.hexdigest()


def write_table(path, rows, compressed=False):
    opener = gzip.open if compressed else open
    with opener(path, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def prepare(source, output):
    report = only(source.glob("DOE20224083_Report*/DOE20224083_Report_2022_12_02"),
                  "single-nucleus report")
    cluster_path = report / "3.Clustering" / "clustering_results.csv"
    umap_path = report / "3.Clustering" / "umap_Dimension_Reduction_coordination.csv"
    batch_path = report / "3.Clustering" / "sampleid-batchid.xls"
    qc_path = report / "2.Count_QC" / "cell_count_before_after_QC.xls"
    annotation_path = only(source.glob("*20230203*/*/new_celltype/new_celltype.metadata.csv"),
                           "2023 annotation table")
    group_evidence = only(source.glob("*\u5f53\u524d\u8fdb\u5c55\u6982\u51b5.docx"),
                          "project progress document")
    aggregate_path = report / "1.CellRanger" / "aggr" / "count" / SOURCE_H5
    clusters = read_rows(cluster_path)
    cluster_index = keyed(clusters, "Barcode")
    umap = keyed(read_rows(umap_path), "Barcode")
    batches = keyed(read_rows(batch_path, "\t"), "sampleid")
    qc = keyed(read_rows(qc_path, "\t"), "sample")
    check(cluster_index.keys() == umap.keys(), "Cluster and UMAP barcodes differ.")
    check(set(SAMPLES) == set(batches) == set(qc), "Sample IDs differ across input tables.")
    check(all(row["sampleid"] in SAMPLES and row["group"] == row["sampleid"][0]
              for row in clusters), "Unexpected sample or condition in cluster table.")

    annotation = read_rows(annotation_path)
    check(all(row["Barcode"] == row["sampleid"] for row in annotation),
          "2023 input no longer uses sample IDs in its Barcode column.")
    cluster_labels = defaultdict(set)
    annotated_counts = Counter()
    for row in annotation:
        check(row["sampleid"] in SAMPLES and row["group"] == row["sampleid"][0],
              "Unexpected sample or condition in the annotation table.")
        cluster_labels[row["clusters"]].add(row["new_celltype"])
        annotated_counts[row["sampleid"], row["clusters"]] += 1
    check(all(len(labels) == 1 and "" not in labels for labels in cluster_labels.values()),
          "At least one cluster does not have a single 2023 cell-type label.")
    label_by_cluster = {cluster: next(iter(labels)) for cluster, labels in cluster_labels.items()}
    expected_annotated = Counter((r["sampleid"], r["clusters"]) for r in clusters
                                 if r["clusters"] in label_by_cluster)
    check(annotated_counts == expected_annotated,
          "2023 annotation counts do not match original counts by sample and cluster.")
    unlabelled = Counter(r["clusters"] for r in clusters if r["clusters"] not in label_by_cluster)
    check(unlabelled == {"25": 160}, "Unexpected unlabelled clusters: {}".format(unlabelled))

    by_sample = defaultdict(list)
    for row in clusters:
        by_sample[row["sampleid"]].append(row)
    check(set(by_sample) == set(SAMPLES), "A sample has no retained nuclei.")
    sample_suffix = {}
    for sample in SAMPLES:
        sample_suffix[sample] = only({barcode_parts(r["Barcode"])[1] for r in by_sample[sample]},
                                     "aggregated barcode suffix for " + sample)
    check(len(set(sample_suffix.values())) == len(SAMPLES), "Aggregated suffixes are not unique.")
    sample_inputs = {s: report / "1.CellRanger" / s / SOURCE_H5 for s in SAMPLES}
    input_paths = [cluster_path, umap_path, batch_path, qc_path, annotation_path,
                   group_evidence, aggregate_path] + list(sample_inputs.values())
    provenance = {str(path.relative_to(source)): file_sha256(path) for path in input_paths}

    with h5py.File(str(aggregate_path), "r") as handle:
        agg = handle["matrix"]
        agg_barcodes = {v.decode("ascii") for v in agg["barcodes"][:]}
        check(set(cluster_index).issubset(agg_barcodes), "Retained barcodes are absent from aggr.")
        before_total = sum(int(qc[s]["Total_cells_beforeQC"]) for s in SAMPLES)
        check(len(agg_barcodes) == before_total, "Unexpected number of aggregated barcodes.")
        reference_features = {key: agg["features"][key][:] for key in agg["features"]}
    feature_ids = reference_features["id"]
    n_genes = len(feature_ids)
    check(len(set(feature_ids)) == n_genes, "Feature IDs are not unique.")
    check(set(reference_features["feature_type"]) == {b"Gene Expression"},
          "Expected only gene expression features.")

    sample_rows, nuclei_rows, blocks = [], [], []
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".prepare-", dir=str(output)) as temporary:
        staging = Path(temporary)
        out_h5 = staging / "counts.h5"
        with h5py.File(str(out_h5), "w") as out:
            out.attrs["count_source"] = "individual Cell Ranger count filtered matrices"
            group = out.create_group("matrix")
            features = group.create_group("features")
            for key, values in reference_features.items():
                features.create_dataset(key, data=values)
            data = group.create_dataset("data", shape=(0,), maxshape=(None,), dtype="<i4",
                                        chunks=(CHUNK,), compression="gzip", compression_opts=1)
            indices = group.create_dataset("indices", shape=(0,), maxshape=(None,), dtype="<i4",
                                           chunks=(CHUNK,), compression="gzip", compression_opts=1)
            pointers = group.create_dataset("indptr", shape=(len(clusters) + 1,), dtype="<i8")
            pointers[0] = 0
            for sample in SAMPLES:
                row, block, nuclei = append_sample(sample, sample_inputs[sample], by_sample[sample],
                                                   qc[sample], batches[sample]["batchid"],
                                                   sample_suffix[sample], label_by_cluster, umap,
                                                   reference_features, data, indices, pointers,
                                                   len(nuclei_rows), source)
                sample_rows.append(row)
                nuclei_rows.extend(nuclei)
                blocks.append(block)
                print("{}: {} retained nuclei; {} UMI".format(sample, len(nuclei), row["umi_count"]),
                      flush=True)
            group.create_dataset("barcodes", data=np.array([r["barcode"] for r in nuclei_rows],
                                                           dtype="S"))
            group.create_dataset("shape", data=np.array([n_genes, len(nuclei_rows)], dtype="<i8"))

        write_table(staging / "samples.tsv", sample_rows)
        write_table(staging / "nuclei.tsv.gz", nuclei_rows, compressed=True)
        verify_outputs(staging, blocks, nuclei_rows, reference_features)
        summary = {
            "features": n_genes,
            "distinct_gene_symbols": len(set(reference_features["name"])),
            "nuclei": len(nuclei_rows),
            "nonzero_entries": sum(b["nnz"] for b in blocks),
            "umi_count": sum(r["umi_count"] for r in sample_rows),
            "cluster_count": len({r["cluster_20221202"] for r in nuclei_rows}),
            "unlabelled_clusters_20230203": dict(unlabelled),
            "vendor_cell_type_counts": dict(Counter(r["cell_type_vendor_20230203"] for r in nuclei_rows)),
            "candidate_feature_ids": {
                symbol: [gid.decode("ascii") for gid, name in zip(feature_ids, reference_features["name"])
                         if name == symbol.encode("ascii")]
                for symbol in ("Zbtb16", "Fkbp5")
            },
            "verified": ["unique aggr barcode for every retained nucleus",
                         "every output column exactly matches source UMI counts and feature indices",
                         "HDF5 and metadata share exact barcode order",
                         "sample and cluster counts match source tables"],
            "sample_blocks": blocks,
            "source_sha256_relative_to_single_cell_seq": provenance,
            "python_environment": {"python": platform.python_version(), "numpy": np.__version__,
                                   "scipy": scipy.__version__, "h5py": h5py.__version__},
        }
        with (staging / "verification.json").open("w", encoding="utf-8") as stream:
            json.dump(summary, stream, indent=2, ensure_ascii=False)
            stream.write("\n")
        for filename in ("counts.h5", "nuclei.tsv.gz", "samples.tsv", "verification.json"):
            os.replace(staging / filename, output / filename)
    print("Verified {} features x {} nuclei.".format(n_genes, len(nuclei_rows)), flush=True)


def append_sample(sample, path, rows, qc, batch, suffix, labels, umap, expected_features,
                  data, indices, pointers, first_column, source):
    with h5py.File(str(path), "r") as handle:
        original = handle["matrix"]
        features = original["features"]
        check(set(features) == set(expected_features) and all(
            np.array_equal(features[key][:], values) for key, values in expected_features.items()),
            "Feature order or identifiers differ for " + sample)
        orig_barcodes = [v.decode("ascii") for v in original["barcodes"][:]]
        by_seq = {barcode_parts(b)[0]: i for i, b in enumerate(orig_barcodes)}
        check(len(by_seq) == len(orig_barcodes) == int(qc["Total_cells_beforeQC"]),
              "Raw barcode check failed for " + sample)
        check(len(rows) == int(qc["Total_cells_after_rmdoublets"]),
              "Retained barcode count differs from QC report for " + sample)
        check(all(barcode_parts(r["Barcode"])[0] in by_seq for r in rows),
              "A retained barcode is absent from " + sample)
        in_columns = [by_seq[barcode_parts(r["Barcode"])[0]] for r in rows]
        check(len(set(in_columns)) == len(rows), "A source column is reused in " + sample)
        values = original["data"][:]
        check(np.issubdtype(values.dtype, np.integer) and (values > 0).all(),
              "Expected positive integer nonzero counts for " + sample)
        original_indices, original_pointers = original["indices"][:], original["indptr"][:]
        matrix = csc_matrix((values, original_indices, original_pointers),
                            shape=tuple(original["shape"][:]))
        selected = matrix[:, in_columns]
        selected.sort_indices()

    selected_values = np.asarray(selected.data, dtype="<i4")
    selected_indices = np.asarray(selected.indices, dtype="<i4")
    for i, original_column in enumerate(in_columns):
        start, end = original_pointers[original_column:original_column+2]
        new_start, new_end = selected.indptr[i:i+2]
        check(np.array_equal(original_indices[start:end], selected_indices[new_start:new_end]) and
              np.array_equal(values[start:end], selected_values[new_start:new_end]),
              "Counts or feature indices changed for " + rows[i]["Barcode"])
    lengths = np.diff(selected.indptr)
    check((lengths > 0).all(), "Empty retained nucleus in " + sample)
    umi = np.asarray(selected.sum(axis=0, dtype=np.int64)).ravel()
    start, end = data.shape[0], data.shape[0] + selected.nnz
    data.resize((end,))
    indices.resize((end,))
    data[start:end], indices[start:end] = selected_values, selected_indices
    pointers[first_column+1:first_column+len(rows)+1] = selected.indptr[1:].astype(np.int64) + start

    condition = "CUMS" if sample.startswith("M") else "Control"
    nuclei = []
    for i, row in enumerate(rows):
        barcode, cluster = row["Barcode"], row["clusters"]
        nuclei.append({
            "barcode": barcode,
            "barcode_10x_original": orig_barcodes[in_columns[i]],
            "sample_id": sample,
            "condition": condition,
            "batch": batch,
            "cluster_20221202": cluster,
            "cell_type_vendor_20230203": labels.get(cluster, "unassigned"),
            "umap_1_vendor": umap[barcode]["UMAP_1"],
            "umap_2_vendor": umap[barcode]["UMAP_2"],
            "umi_count_original": int(umi[i]),
            "detected_features_original": int(lengths[i]),
        })
    typed = sum(r["cell_type_vendor_20230203"] != "unassigned" for r in nuclei)
    manifest = {
        "sample_id": sample,
        "condition": condition,
        "batch": batch,
        "species": "Mus musculus",
        "tissue": "hippocampus",
        "animal_id": "",
        "sex": "",
        "pooling_status": "not_documented",
        "biological_unit_status": "awaiting_source_record",
        "gem_suffix_in_aggr": suffix,
        "cellranger_filtered_nuclei": len(orig_barcodes),
        "after_expression_qc_nuclei_vendor": int(qc["Total_cells_afterQC"]),
        "after_doublet_qc_nuclei_vendor": len(rows),
        "annotated_nuclei_20230203": typed,
        "umi_count": int(umi.sum()),
        "count_matrix_relative_to_single_cell_seq": str(path.relative_to(source)),
    }
    block = {"sample_id": sample, "column_start_0based": first_column,
             "column_end_exclusive": first_column + len(rows), "entry_start_0based": start,
             "entry_end_exclusive": end, "nnz": int(selected.nnz),
             "counts_sha256": digest_array(selected_values),
             "row_indices_sha256": digest_array(selected_indices),
             "column_lengths_sha256": digest_array(np.asarray(lengths, dtype="<i8"))}
    return manifest, block, nuclei


def verify_outputs(staging, blocks, expected_metadata, expected_features):
    with gzip.open(staging / "nuclei.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
        actual_metadata = list(csv.DictReader(stream, delimiter="\t"))
    ordered_ids = [r["barcode"] for r in expected_metadata]
    check(ordered_ids == [r["barcode"] for r in actual_metadata], "Metadata output order changed.")
    check(len(set(ordered_ids)) == len(ordered_ids), "Duplicate output barcodes.")
    with h5py.File(str(staging / "counts.h5"), "r") as handle:
        group = handle["matrix"]
        check(list(group["shape"][:]) == [len(expected_features["id"]), len(ordered_ids)],
              "Invalid output shape.")
        check(ordered_ids == [v.decode("ascii") for v in group["barcodes"][:]],
              "HDF5 and metadata barcodes differ.")
        check(all(np.array_equal(group["features"][key][:], value)
                  for key, value in expected_features.items()), "Output features changed.")
        pointers = group["indptr"][:]
        check(pointers[0] == 0 and pointers[-1] == len(group["data"]) == len(group["indices"]),
              "Invalid output sparse column pointers.")
        for block in blocks:
            first, last = block["entry_start_0based"], block["entry_end_exclusive"]
            a, b = block["column_start_0based"], block["column_end_exclusive"]
            check(digest_dataset(group["data"], first, last) == block["counts_sha256"] and
                  digest_dataset(group["indices"], first, last) == block["row_indices_sha256"] and
                  digest_array(np.asarray(np.diff(pointers[a:b+1]), dtype="<i8")) ==
                  block["column_lengths_sha256"], "Count verification failed for " + block["sample_id"])


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    argument_parser = argparse.ArgumentParser(description=__doc__)
    argument_parser.add_argument("--source", type=Path, default=here.parents[1] / "单细胞测序" / "Single cell seq")
    argument_parser.add_argument("--output", type=Path, default=here / "data")
    args = argument_parser.parse_args()
    prepare(args.source.resolve(), args.output.resolve())
