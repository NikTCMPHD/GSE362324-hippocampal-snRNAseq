"""Raise only the M1 Fkbp5 detection rate in copies of the network input."""

import csv
import hashlib
import shutil
from pathlib import Path

import h5py
import numpy as np


TARGET = "ENSMUSG00000024222"
VARIANTS = (("m2_positive_umi", 51061), ("single_umi", 51061), ("m2_positive_umi_resample", 51062))


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare(directory):
    source = directory.parent / "data"
    output = directory / "data"
    output.mkdir(exist_ok=True)
    source_names = ("network_counts.h5", "network_nuclei.tsv", "network_features.tsv", "expression_profiles.tsv")
    originals = [dict(filename=name, sha256=hashlib.sha256((source/name).read_bytes()).hexdigest())
                 for name in source_names]
    write(output / "original_input_sha256.tsv", originals)
    nuclei = read(source / "network_nuclei.tsv")
    expression = read(source / "expression_profiles.tsv")
    with h5py.File(str(source / "network_counts.h5"), "r") as handle:
        counts = handle["counts_nuclei_by_genes"][:]
        feature_ids_raw = handle["feature_ids"][:]
        barcodes_raw = handle["barcodes"][:]
    feature_ids = [g.decode() for g in feature_ids_raw]
    genes = dict(zip(feature_ids, range(len(feature_ids))))
    target = genes[TARGET]
    numbers = np.array([int(r["total_umi"]) for r in nuclei], dtype=np.int64)
    assert [n["barcode"] for n in nuclei] == [b.decode() for b in barcodes_raw]
    assert counts.shape == (6814, 800) and np.all(counts.sum(axis=1) <= numbers)
    sample = np.array([r["sample_id"] for r in nuclei])
    m1 = sample == "M1"
    m2 = sample == "M2"
    observed = counts[:, target]
    m1_n = int(m1.sum())
    m2_positive = np.flatnonzero(m2 & (observed > 0))
    m2_n = int(m2.sum())
    old_positive = int(np.sum(m1 & (observed > 0)))
    n_positive = int(round(len(m2_positive)*m1_n/m2_n))
    n_added = n_positive - old_positive
    eligible = np.flatnonzero(m1 & (observed == 0))
    assert (m1_n, old_positive, m2_n, len(m2_positive), n_positive) == (914, 15, 1545, 450, 266)

    summary, events = [], []
    for variant, seed in VARIANTS:
        folder = output / variant
        folder.mkdir(exist_ok=True)
        rng = np.random.RandomState(seed)
        selected = rng.choice(eligible, size=n_added, replace=False)
        donors = rng.choice(m2_positive, size=n_added, replace=True)
        added = np.ones(n_added, dtype=counts.dtype) if variant == "single_umi" else observed[donors]
        changed = counts.copy()
        changed[selected, target] = added
        sizes = numbers.copy()
        sizes[selected] += added
        assert np.all(changed.sum(axis=1) <= sizes) and np.all(changed[~m1] == counts[~m1])
        assert np.all(changed[:, :target] == counts[:, :target]) and np.all(changed[:, target+1:] == counts[:, target+1:])
        assert int(np.sum(changed[m1, target] > 0)) == n_positive
        for i, j, add in zip(selected, donors, added):
            events.append(dict(variant=variant, seed=seed, m1_barcode=nuclei[i]["barcode"],
                               added_fkbp5_umi=int(add), old_total_umi=int(numbers[i]), new_total_umi=int(sizes[i]),
                               source_m2_positive_barcode="" if variant == "single_umi" else nuclei[j]["barcode"]))

        with h5py.File(str(folder / "network_counts.h5"), "w") as modified:
            modified.create_dataset("counts_nuclei_by_genes", data=changed, compression="gzip")
            modified.create_dataset("feature_ids", data=feature_ids_raw)
            modified.create_dataset("barcodes", data=barcodes_raw)
        write(folder / "network_nuclei.tsv", [dict(row, total_umi=int(size)) for row, size in zip(nuclei, sizes)])
        shutil.copyfile(str(source / "network_features.tsv"), str(folder / "network_features.tsv"))
        m1_counts = changed[m1, :]
        detections = np.sum(m1_counts > 0, axis=0)
        means = (m1_counts * (1e6 / sizes[m1])[:, None]).mean(axis=0)
        updated_expression = []
        for row in expression:
            if row["sample_id"] == "M1":
                idx = genes[row["feature_id"]]
                row = dict(row, n_detected=int(detections[idx]), detected_fraction=detections[idx]/m1_n,
                           mean_cpm=means[idx])
            updated_expression.append(row)
        write(folder / "expression_profiles.tsv", updated_expression)
        summary.append(dict(variant=variant, seed=seed, m1_nuclei=m1_n, original_m1_positive=old_positive,
                            simulated_m1_positive=n_positive, simulated_m1_detection_pct=100*n_positive/m1_n,
                            original_m2_positive=len(m2_positive), original_m2_nuclei=m2_n,
                            original_m2_detection_pct=100*len(m2_positive)/m2_n,
                            nuclei_with_simulated_counts=n_added, added_fkbp5_umi=int(added.sum()),
                            original_m1_fkbp5_umi=int(observed[m1].sum()), simulated_m1_fkbp5_umi=int(m1_counts[:, target].sum()),
                            original_m1_mean_cpm=float(np.mean(1e6*observed[m1]/numbers[m1])),
                            simulated_m1_mean_cpm=float(means[target]),
                            original_m2_mean_cpm=float(np.mean(1e6*observed[m2]/numbers[m2]))))
    write(output / "simulation_design.tsv", summary)
    write(output / "simulated_counts_log.tsv", events)
    print("M1 Fkbp5: 15/914 to 266/914 in each scenario; M2: 450/1545. Original data read only.")


if __name__ == "__main__":
    prepare(Path(__file__).resolve().parent)
