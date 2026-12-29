"""Prepare the reviewed astrocyte counts and a fixed set of network nodes."""

import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix, hstack


TARGETS = {"ENSMUSG00000024222": "Fkbp5", "ENSMUSG00000066687": "Zbtb16"}
SAMPLES = ("M1", "M2", "M3", "C1", "C2", "C3")


def read_tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def prepare(directory):
    base = directory.parent
    output = directory / "data"
    output.mkdir(exist_ok=True)
    meta = read_tsv(base / "02_celltype_qc" / "data" / "nuclei_reviewed.tsv.gz")
    module = read_tsv(base / "04_external_validation" / "data" / "locked_module.tsv")
    module_ids = {r["feature_id"] for r in module}
    assert len(module_ids) == 140 and not module_ids.intersection(TARGETS)
    chosen = np.asarray([r["analysis_set"] == "astrocyte_primary" for r in meta])
    nuclei = [r for r, include in zip(meta, chosen) if include]
    samples = np.asarray([r["sample_id"] for r in nuclei])
    umi = np.asarray([int(r["umi_count_original"]) for r in nuclei])
    with h5py.File(str(base / "01_data_prep" / "data" / "counts.h5"), "r") as source:
        data = source["matrix"]
        assert [r["barcode"] for r in meta] == [v.decode() for v in data["barcodes"][:]]
        pointers = data["indptr"][:]
        feature_ids = np.asarray([r.decode() for r in data["features/id"][:]])
        symbols = np.asarray([r.decode() for r in data["features/name"][:]])
        blocks = []
        for start in range(0, len(meta), 2048):
            end = min(start + 2048, len(meta))
            mask = chosen[start:end]
            if not mask.any():
                continue
            a, b = pointers[start], pointers[end]
            block = csc_matrix((data["data"][a:b], data["indices"][a:b], pointers[start:end+1]-a),
                               shape=(len(feature_ids), end-start))
            blocks.append(block[:, mask])
    astro = hstack(blocks, format="csc")
    assert astro.shape[1] == len(nuclei) == 6814 and np.array_equal(np.asarray(astro.sum(axis=0)).ravel(), umi)
    mean_cpm, detection, variation, positive = [], [], [], []
    for sample in SAMPLES:
        mask = samples == sample
        subset = astro[:, mask]
        n_positive = np.diff(subset.tocsr().indptr)
        scaled = subset.multiply(10000.0 / umi[mask]).tocsc()
        log_expr = scaled.copy()
        log_expr.data = np.log1p(log_expr.data)
        means = np.asarray(log_expr.mean(axis=1)).ravel()
        var = np.asarray(log_expr.power(2).mean(axis=1)).ravel() - means ** 2
        detection.append(n_positive / mask.sum())
        mean_cpm.append(np.asarray(scaled.mean(axis=1)).ravel() * 100)
        variation.append(var)
        positive.append(n_positive)

    detection = np.asarray(detection)
    mean_cpm = np.asarray(mean_cpm)
    positive = np.asarray(positive)
    variation = np.asarray(variation)[:3].mean(axis=0)
    donor_mean_detection = detection[:3].mean(axis=0)
    is_module = np.isin(feature_ids, list(module_ids))
    is_target = np.isin(feature_ids, list(TARGETS))
    symbol_excluded = np.asarray([s.lower().startswith(("mt-", "rpl", "rps", "hba-", "hbb-")) for s in symbols])
    fixed_nodes = is_target | (is_module & (donor_mean_detection >= 0.01) & (detection[:3].min(axis=0) > 0))
    candidates = np.flatnonzero((donor_mean_detection >= 0.05) & (detection[:3].min(axis=0) >= 0.01)
                                & ~is_module & ~is_target & ~symbol_excluded)
    # Include plausible comparators before ranking the remaining nodes by variance.
    reference_reserve = np.zeros(len(feature_ids), dtype=bool)
    for target_id, strata in (("ENSMUSG00000024222", slice(0, 3)), ("ENSMUSG00000066687", slice(0, 3)),
                              ("ENSMUSG00000066687", slice(3, 6))):
        target_index = np.flatnonzero(feature_ids == target_id)[0]
        group_mean = mean_cpm[strata].mean(axis=0)
        group_detection = detection[strata].mean(axis=0)
        pool = candidates[group_mean[candidates] > 0]
        delta_mean = abs(np.log2(group_mean[pool]/group_mean[target_index]))
        delta_detection = abs(group_detection[pool] - group_detection[target_index])
        expression_match = (delta_mean <= 1.5) & (delta_detection <= 0.12)
        pool = pool[expression_match]
        distance = (delta_mean[expression_match] / 1.5)**2 + (delta_detection[expression_match] / 0.12)**2
        reserve = pool[np.lexsort((feature_ids[pool], distance))[:120]]
        reference_reserve[reserve] = True
        print("Potential expression matches for {} / {}: {}; reserved {}.".format(
              TARGETS[target_id], SAMPLES[strata], len(pool), len(reserve)))
    fixed_nodes |= reference_reserve
    candidates = candidates[~fixed_nodes[candidates]]
    ordered = candidates[np.lexsort((feature_ids[candidates], -variation[candidates]))]
    fixed_nodes[ordered[:800-int(fixed_nodes.sum())]] = True
    indices = np.flatnonzero(fixed_nodes)
    assert len(indices) == 800 and (is_module & fixed_nodes).sum() >= 98
    assert all(symbols[np.where(feature_ids == i)[0][0]] == symbol for i, symbol in TARGETS.items())

    write_tsv(output / "network_features.tsv", ["feature_id", "gene_symbol", "in_module", "in_network", "target", "reference_reserve",
              "mean_within_sample_log_variance", "mean_CUMS_detected_fraction"],
              ((feature_ids[i], symbols[i], int(is_module[i]), int(fixed_nodes[i]), int(is_target[i]),
                int(reference_reserve[i]), variation[i], donor_mean_detection[i]) for i in np.flatnonzero(fixed_nodes | is_module)))
    write_tsv(output / "network_nuclei.tsv", ["barcode", "sample_id", "total_umi"],
              ((r["barcode"], r["sample_id"], u) for r, u in zip(nuclei, umi)))
    selected_symbols = np.asarray([s.encode() for s in feature_ids[indices]])
    selected_barcodes = np.asarray([r["barcode"].encode() for r in nuclei])
    with h5py.File(str(output / "network_counts.h5"), "w") as target:
        target.create_dataset("counts_nuclei_by_genes", data=astro[indices, :].toarray().T, compression="gzip")
        target.create_dataset("feature_ids", data=selected_symbols)
        target.create_dataset("barcodes", data=selected_barcodes)
    write_tsv(output / "expression_profiles.tsv", ["sample_id", "feature_id", "gene_symbol", "nuclei", "n_detected",
              "detected_fraction", "mean_cpm"],
              ((sample, feature_ids[i], symbols[i], int((samples == sample).sum()), positive[j, i],
                detection[j, i], mean_cpm[j, i]) for j, sample in enumerate(SAMPLES) for i in indices))
    print("Prepared {} nuclei, {} nodes, and {}/140 fixed module members.".format(len(nuclei), len(indices),
                                                                                (is_module & fixed_nodes).sum()))


if __name__ == "__main__":
    prepare(Path(__file__).resolve().parent)
