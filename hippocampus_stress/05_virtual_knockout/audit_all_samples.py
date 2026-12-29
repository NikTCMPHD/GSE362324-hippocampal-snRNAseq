"""Use target-independent read-depth controls for six-sample sensitivity analysis."""

import hashlib
import shutil
from pathlib import Path

import h5py
import numpy as np

from summarize_network import read, write


SAMPLES = ("M1", "M2", "M3", "C1", "C2", "C3")


def rarefy(counts, original_umi, depth, seed):
    """Sample molecules without replacement; genes outside the network form one category."""
    rng = np.random.RandomState(seed)
    remaining_umi = original_umi.astype(np.int32)
    remaining_draw = np.full(len(original_umi), depth, dtype=np.int32)
    result = np.zeros_like(counts)
    for j in range(counts.shape[1]):
        x = counts[:, j].astype(np.int32)
        eligible = (x > 0) & (remaining_draw > 0)
        if eligible.any():
            result[eligible, j] = rng.hypergeometric(x[eligible], remaining_umi[eligible] - x[eligible],
                                                      remaining_draw[eligible])
        remaining_umi -= x
        remaining_draw -= result[:, j]
    assert np.all(result <= counts) and np.all(result.sum(axis=1) + remaining_draw == depth)
    assert np.all((remaining_draw >= 0) & (remaining_draw <= remaining_umi))
    return result


def profiles_for(label, counts, depth, samples, ids, symbols):
    rows, summary = [], []
    target_indices = [symbols.index(g) for g in ("Fkbp5", "Zbtb16")]
    non_targets = np.ones(len(ids), dtype=bool)
    non_targets[target_indices] = False
    for sample in SAMPLES:
        mask = samples == sample
        n = int(mask.sum())
        if not n:
            continue
        subset = counts[mask]
        positive = (subset > 0).sum(axis=0)
        means = (subset * (1e6 / depth[mask])[:, None]).mean(axis=0)
        for j, gene in enumerate(ids):
            rows.append(dict(sample_id=sample, feature_id=gene, gene_symbol=symbols[j], nuclei=n,
                             n_detected=int(positive[j]), detected_fraction=positive[j]/n, mean_cpm=means[j]))
        f, z = target_indices
        summary.append(dict(scenario=label, sample_id=sample, nuclei=n, median_umi=np.median(depth[mask]),
                            median_detected_network_other_genes=np.median((subset[:, non_targets] > 0).sum(axis=1)),
                            fkbp5_detected=int(positive[f]), fkbp5_detection_pct=100*positive[f]/n, fkbp5_mean_cpm=means[f],
                            zbtb16_detected=int(positive[z]), zbtb16_detection_pct=100*positive[z]/n, zbtb16_mean_cpm=means[z]))
    return rows, summary


def prepare(stage):
    original = stage / "data"
    output = stage / "all_sample_qc_sensitivity" / "data"
    output.mkdir(parents=True, exist_ok=True)
    names = ("network_counts.h5", "network_nuclei.tsv", "network_features.tsv", "expression_profiles.tsv")
    write(output / "original_input_sha256.tsv", [dict(filename=n, sha256=hashlib.sha256((original/n).read_bytes()).hexdigest())
                                                 for n in names])
    nuclei = read(original / "network_nuclei.tsv")
    features = [r for r in read(original / "network_features.tsv") if r["in_network"] == "1"]
    with h5py.File(str(original / "network_counts.h5"), "r") as h:
        counts = h["counts_nuclei_by_genes"][:]
        raw_ids = h["feature_ids"][:]
        barcodes = h["barcodes"][:]
    assert [r["barcode"] for r in nuclei] == [v.decode() for v in barcodes]
    ids = [v.decode() for v in raw_ids]
    assert ids == [r["feature_id"] for r in features]
    symbols = [r["gene_symbol"] for r in features]
    depth = np.asarray([int(r["total_umi"]) for r in nuclei], dtype=np.int64)
    samples = np.asarray([r["sample_id"] for r in nuclei])
    assert counts.shape == (6814, 800) and np.all(counts.sum(axis=1) <= depth)
    by_barcode = {r["barcode"]: r for r in read(stage.parent / "02_celltype_qc" / "data" / "nuclei_reviewed.tsv.gz")
                  if r["analysis_set"] == "astrocyte_primary"}
    technical = []
    for sample in SAMPLES:
        idx = np.flatnonzero(samples == sample)
        rows = [by_barcode[nuclei[i]["barcode"]] for i in idx]
        assert all(int(row["umi_count_original"]) == depth[i] for i, row in zip(idx, rows))
        technical.append(dict(sample_id=sample, batch=rows[0]["batch"], condition=rows[0]["condition"], nuclei=len(idx),
                              umi_p10=np.percentile(depth[idx], 10), median_umi=np.median(depth[idx]),
                              umi_p90=np.percentile(depth[idx], 90),
                              median_detected_features=np.median([int(r["detected_features_original"]) for r in rows]),
                              median_mito_pct=np.median([float(r["mito_pct_original"]) for r in rows]),
                              median_hb_pct=np.median([float(r["hb_pct_original"]) for r in rows])))
    write(output / "technical_qc.tsv", technical)

    depth_scan = []
    for d in range(1000, int(depth.max())+1, 100):
        n = {s: int(((samples == s) & (depth >= d)).sum()) for s in SAMPLES}
        depth_scan.append(dict(common_depth=d, **n, min_available=min(n.values()), total_available=sum(n.values())))
    chosen = max(r["common_depth"] for r in depth_scan if r["min_available"] >= 375)
    write(output / "depth_selection.tsv", [dict(r, selected=r["common_depth"] == chosen) for r in depth_scan])
    depth_eligible = np.flatnonzero(depth >= chosen)
    bins = np.floor(np.log2(depth) * 4).astype(int)
    overlap = []
    chosen_cums = []
    rng = np.random.RandomState(52130)
    for b in np.unique(bins):
        pools = {s: np.flatnonzero((samples == s) & (bins == b)) for s in SAMPLES}
        cums_n = min(len(pools[s]) for s in SAMPLES[:3])
        overlap.append(dict(depth_stratum=b, lower_umi=2.0**(b/4), upper_umi_exclusive=2.0**((b+1)/4),
                            **{s: len(pools[s]) for s in SAMPLES}, all_sample_cap=min(map(len, pools.values())),
                            cums_cap=cums_n, control_cap=min(len(pools[s]) for s in SAMPLES[3:])))
        if cums_n:
            for s in SAMPLES[:3]:
                chosen_cums.extend(rng.choice(pools[s], cums_n, replace=False))
    write(output / "depth_overlap.tsv", overlap)
    matched = np.asarray(sorted(chosen_cums), dtype=int)
    _, summaries = profiles_for("observed", counts, depth, samples, ids, symbols)

    def save(label, indices, adjusted, totals, stratified=False):
        target = output / label
        target.mkdir(exist_ok=True)
        with h5py.File(str(target / "network_counts.h5"), "w") as h:
            h.create_dataset("counts_nuclei_by_genes", data=adjusted, compression="gzip")
            h.create_dataset("feature_ids", data=raw_ids)
            h.create_dataset("barcodes", data=barcodes[indices])
        metadata = [dict(nuclei[i], total_umi=int(d)) for i, d in zip(indices, totals)]
        if stratified:
            for row, i in zip(metadata, indices):
                row["depth_stratum"] = bins[i]
        write(target / "network_nuclei.tsv", metadata)
        shutil.copyfile(str(original / "network_features.tsv"), str(target / "network_features.tsv"))
        p, diagnostic = profiles_for(label, adjusted, totals, samples[indices], ids, symbols)
        write(target / "expression_profiles.tsv", p)
        summaries.extend(diagnostic)

    save("eligible_raw", depth_eligible, counts[depth_eligible], depth[depth_eligible])
    for label, seed in (("common_depth", 52131), ("common_depth_repeat", 52132)):
        matrix = rarefy(counts[depth_eligible], depth[depth_eligible], chosen, seed)
        save(label, depth_eligible, matrix, np.full(len(depth_eligible), chosen, dtype=int))
    save("depth_matched_cums", matched, counts[matched], depth[matched], stratified=True)
    write(output / "expression_qc_by_scenario.tsv", summaries)
    print("Selected {} UMI with {} eligible nuclei. Unmodified depth-matched pools: {} per CUMS, {} for every sample.".format(
          chosen, len(depth_eligible), sum(r["cums_cap"] for r in overlap), sum(r["all_sample_cap"] for r in overlap)))


if __name__ == "__main__":
    prepare(Path(__file__).resolve().parent)
