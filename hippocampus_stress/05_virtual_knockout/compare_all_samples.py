"""Validate and compare the frozen all-sample sensitivity models."""

import gzip
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import h5py
import numpy as np

from summarize_network import read, write, number


def main(stage):
    original = stage / "data"
    output = stage / "all_sample_qc_sensitivity" / "data"
    for row in read(output / "original_input_sha256.tsv"):
        assert hashlib.sha256((original / row["filename"]).read_bytes()).hexdigest() == row["sha256"]
    config = [r for r in read(stage / "runs.tsv") if r["scenario"] != "pilot"]
    old_nuclei = read(original / "network_nuclei.tsv")
    old_indices = {r["barcode"]: i for i, r in enumerate(old_nuclei)}
    with h5py.File(str(original / "network_counts.h5"), "r") as h:
        old_counts = h["counts_nuclei_by_genes"][:]
        genes = h["feature_ids"][:]
    rows, deltas = [], []
    analysis_sets = ("observed", "eligible_raw", "common_depth", "common_depth_repeat", "depth_matched_cums")
    for method in analysis_sets:
        folder = original if method == "observed" else output / method
        meta = read(folder / "network_nuclei.tsv")
        offsets = [old_indices[r["barcode"]] for r in meta]
        if method != "observed":
            with h5py.File(str(folder / "network_counts.h5"), "r") as h:
                counts = h["counts_nuclei_by_genes"][:]
                assert np.array_equal(h["feature_ids"][:], genes)
                assert [v.decode() for v in h["barcodes"][:]] == [r["barcode"] for r in meta]
            original_subset = old_counts[offsets]
            assert np.all(counts <= original_subset)
            if method.startswith("common_depth"):
                assert all(int(r["total_umi"]) == 1700 for r in meta)
                original_off_panel = np.array([int(old_nuclei[i]["total_umi"]) for i in offsets]) - original_subset.sum(axis=1)
                assert np.all((1700-counts.sum(axis=1) >= 0) & (1700-counts.sum(axis=1) <= original_off_panel))
            else:
                assert np.array_equal(counts, original_subset)
        sample_for_barcode = {r["barcode"]: r["sample_id"] for r in meta}
        for run in config:
            if method not in ("observed", "common_depth") and run["scenario"] != "main":
                continue
            run_dir = folder / "runs" / run["run_id"]
            draw_data = read(run_dir / "draws.tsv.gz")
            assert all(r["barcode"] in sample_for_barcode and r["sample_id"] == sample_for_barcode[r["barcode"]] for r in draw_data)
            assert len({(r["subnetwork"], r["barcode"]) for r in draw_data}) == len(draw_data)
            assert Counter((r["subnetwork"], r["sample_id"]) for r in draw_data) == {
                (str(i), s): int(run["nuclei_per_sample"]) for i in range(1, 7) for s in run["samples"].split(",")}
            if method == "depth_matched_cums":
                lookup = {r["barcode"]: r["depth_stratum"] for r in meta}
                c = Counter((r["subnetwork"], r["sample_id"], lookup[r["barcode"]]) for r in draw_data)
                assert all(c[i, "M1", b] == c[i, "M2", b] == c[i, "M3", b] for i, _, b in c)
            if method in ("common_depth", "common_depth_repeat") and run["scenario"] == "main":
                with gzip.open(output / "eligible_raw" / "runs" / run["run_id"] / "draws.tsv.gz", "rb") as a:
                    with gzip.open(run_dir / "draws.tsv.gz", "rb") as b:
                        assert a.read() == b.read()
            source = {r["candidate"]: r for r in read(original/"runs"/run["run_id"]/"run_result.tsv")}
            results = read(run_dir/"run_result.tsv")
            assert set(source) == {r["candidate"] for r in results}
            for r in results:
                assert int(r["module_nodes"]) == 137
                rows.append(dict(analysis=method, **r))
                if method != "observed":
                    old = number(source[r["candidate"]]["reference_percentile"])
                    new = number(r["reference_percentile"])
                    deltas.append(dict(analysis=method, run_id=r["run_id"], scenario=r["scenario"], candidate=r["candidate"],
                                       original_percentile=old, percentile_after_depth_control=new,
                                       paired_change=new-old, refs=int(r["reference_n"])))
    assert len(rows) == 92 and len(deltas) == 61
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["analysis"], row["scenario"], row["candidate"]].append(row)
    summary = []
    for (method, scenario, candidate), records in grouped.items():
        percentile = [number(r["reference_percentile"]) for r in records if r["matching_sufficient"] == "TRUE"]
        assert all(math.isfinite(v) for v in percentile)
        summary.append(dict(analysis=method, scenario=scenario, candidate=candidate, runs=len(records),
                            valid_match_runs=len(percentile), min_reference_n=min(int(r["reference_n"]) for r in records),
                            median_reference_percentile=median(percentile) if percentile else "NA",
                            min_reference_percentile=min(percentile) if percentile else "NA",
                            max_reference_percentile=max(percentile) if percentile else "NA",
                            n_at_90pct=sum(v >= .9 for v in percentile), n_at_80pct=sum(v >= .8 for v in percentile)))
    technical = []
    by_scenario = read(output / "expression_qc_by_scenario.tsv")
    for method in analysis_sets:
        q = [r for r in by_scenario if r["scenario"] == method]
        depth = [float(r["median_umi"]) for r in q]
        complexity = [float(r["median_detected_network_other_genes"]) for r in q]
        technical.append(dict(analysis=method, samples=len(q), eligible_nuclei=sum(int(r["nuclei"]) for r in q),
                              min_per_sample=min(int(r["nuclei"]) for r in q), max_over_min_median_umi=max(depth)/min(depth),
                              min_median_non_target_genes=min(complexity), max_median_non_target_genes=max(complexity),
                              non_target_complexity_range=max(complexity)-min(complexity)))
    write(output / "all_run_results.tsv", rows)
    write(output / "paired_rank_changes.tsv", deltas)
    write(output / "network_summary.tsv", summary)
    write(output / "design_qc_comparison.tsv", technical)
    print("Verified observed inputs, all 32 additional networks, identical paired draws and exact balanced strata.")


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
