"""Summarize sex-linked RNA as a sample check without assigning animal identities."""

import csv
import gzip
from pathlib import Path

import h5py
import numpy as np


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "01_data_prep" / "data"
MARKERS = ("Xist", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty")


def main():
    with gzip.open(INPUT / "nuclei.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        nuclei = list(csv.DictReader(handle, delimiter="\t"))
    labels = np.array([row["sample_id"] for row in nuclei])
    rows = []
    with h5py.File(INPUT / "counts.h5", "r") as handle:
        matrix = handle["matrix"]
        names = np.array([name.decode("utf-8") for name in matrix["features/name"][:]])
        assert [value.decode("ascii") for value in matrix["barcodes"][:]] == [r["barcode"] for r in nuclei]
        ids = np.array([np.flatnonzero(names == gene).item() for gene in MARKERS])
        pointers = matrix["indptr"][:]
        for sample in dict.fromkeys(labels):
            cells = np.flatnonzero(labels == sample)
            counts = np.zeros((len(cells), len(MARKERS)), dtype=np.int64)
            for start in range(0, len(cells), 500):
                batch = cells[start:start + 500]
                first, last = pointers[batch[0]], pointers[batch[-1] + 1]
                offsets = matrix["indices"][first:last]
                observed = matrix["data"][first:last]
                matching = np.flatnonzero(np.isin(offsets, ids))
                active_cells = np.searchsorted(pointers, first + matching, side="right") - 1
                for j, gene_id in enumerate(ids):
                    mask = (offsets[matching] == gene_id) & np.isin(active_cells, batch)
                    selected = np.searchsorted(cells, active_cells[mask])
                    np.add.at(counts[:, j], selected, observed[matching[mask]])
            for j, marker in enumerate(MARKERS):
                signal = counts[:, j]
                rows.append({"sample_id": sample, "n_nuclei": len(cells), "marker": marker,
                             "marker_umi": signal.sum(), "positive_nuclei": (signal > 0).sum(),
                             "positive_fraction": (signal > 0).mean()})
    (HERE / "data").mkdir(exist_ok=True)
    with (HERE / "data/sample_sex_linked_transcripts.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
