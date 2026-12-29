"""Compare the matching runs on observed and simulated inputs."""

import gzip
import hashlib
import math
from collections import Counter, defaultdict
from statistics import median
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import rankdata

from prepare_simulations import TARGET, VARIANTS, read, write


def as_number(value):
    return math.nan if value == "NA" else float(value)


def load_distances(path):
    import csv

    with gzip.open(path, "rt", newline="", encoding="utf-8") as stream:
        out = defaultdict(dict)
        for row in csv.DictReader(stream, delimiter="\t"):
            out[row["candidate_id"]][row["feature_id"]] = as_number(row["distance"])
    return out


def score_on_common_background(values, background, is_module):
    distances = [values[i] for i in background]
    if not all(math.isfinite(x) for x in distances):
        return math.nan
    quantiles = (rankdata(distances) - 1) / (len(distances) - 1)
    return float(np.mean(quantiles[is_module]))


def summarize(directory):
    stage = directory.parent
    observed = stage / "data"
    data = directory / "data"
    config = read(stage / "runs.tsv")
    features = read(observed / "network_features.tsv")
    network = {r["feature_id"] for r in features if r["in_network"] == "1"}
    module = {r["feature_id"] for r in features if r["in_network"] == "1" and r["in_module"] == "1"}
    targets = {r["feature_id"] for r in features if r["target"] == "1"}
    for r in read(data / "original_input_sha256.tsv"):
        assert hashlib.sha256((observed/r["filename"]).read_bytes()).hexdigest() == r["sha256"]
    observed_nuclei = read(observed / "network_nuclei.tsv")
    m1 = np.array([r["sample_id"] == "M1" for r in observed_nuclei])
    with h5py.File(str(observed / "network_counts.h5"), "r") as source:
        observed_matrix = source["counts_nuclei_by_genes"][:]
        network_feature_order = [r.decode() for r in source["feature_ids"][:]]
        target_i = network_feature_order.index(TARGET)

    comparisons, aggregate, decisions = [], [], []
    count_fits = Counter()
    for variant, _ in VARIANTS:
        root = data / variant
        with h5py.File(str(root / "network_counts.h5"), "r") as source:
            simulated_matrix = source["counts_nuclei_by_genes"][:]
        change = simulated_matrix - observed_matrix
        changed_row, changed_column = np.nonzero(change)
        assert len(changed_row) == 251 and np.all(m1[changed_row]) and set(changed_column) == {target_i}
        assert np.all(observed_matrix[changed_row, target_i] == 0) and np.all(change[changed_row, target_i] > 0)
        assert np.sum(simulated_matrix[m1, target_i] > 0) == 266
        simulated_nuclei = read(root / "network_nuclei.tsv")
        assert [r["barcode"] for r in observed_nuclei] == [r["barcode"] for r in simulated_nuclei]
        sizes_added = np.array([int(n["total_umi"]) - int(o["total_umi"])
                                for n, o in zip(simulated_nuclei, observed_nuclei)])
        assert np.array_equal(sizes_added, change.sum(axis=1))

        grouped = defaultdict(list)
        for row in config:
            scenario = row["scenario"]
            if scenario == "pilot" or (variant != "m2_positive_umi" and scenario != "main"):
                continue
            run_id = row["run_id"]
            old_run = observed / "runs" / run_id
            changed_input = "M1" in row["samples"].split(",")
            new_run = root / "runs" / run_id if changed_input else old_run
            if changed_input:
                count_fits[variant] += 1
                with gzip.open(old_run / "draws.tsv.gz", "rb") as a, gzip.open(new_run / "draws.tsv.gz", "rb") as b:
                    assert a.read() == b.read(), "Matched-seed runs did not use identical nuclei draws."
            base_results = {r["candidate_id"]: r for r in read(old_run / "run_result.tsv")}
            new_results = {r["candidate_id"]: r for r in read(new_run / "run_result.tsv")}
            assert set(base_results) == set(new_results)
            refs = {r["feature_id"] for run in [old_run, new_run] for r in read(run / "matched_references.tsv")}
            background = sorted(network - refs - targets)
            is_module = np.array([i in module for i in background])
            assert is_module.sum() == 137
            before = load_distances(old_run / "candidate_distances.tsv.gz")
            after = load_distances(new_run / "candidate_distances.tsv.gz")
            assert set(before) == set(after) == set(base_results)
            for target, orig in base_results.items():
                new = new_results[target]
                old_pct = as_number(orig["reference_percentile"])
                new_pct = as_number(new["reference_percentile"])
                orig_score = score_on_common_background(before[target], background, is_module)
                sim_score = score_on_common_background(after[target], background, is_module)
                record = dict(variant=variant, run_id=run_id, scenario=scenario, candidate=orig["candidate"],
                              input_comparison="recomputed" if changed_input else "unchanged_M1_absent",
                              baseline_ref_n=int(orig["reference_n"]), simulated_ref_n=int(new["reference_n"]),
                              baseline_reference_percentile=old_pct, simulated_reference_percentile=new_pct,
                              reference_percentile_change=new_pct-old_pct,
                              baseline_module_mean_rank=as_number(orig["module_mean_rank"]),
                              simulated_module_mean_rank=as_number(new["module_mean_rank"]),
                              common_background_nodes=len(background), baseline_rank_common_background=orig_score,
                              simulated_rank_common_background=sim_score, common_background_rank_change=sim_score-orig_score,
                              valid_match=new["matching_sufficient"] == "TRUE")
                comparisons.append(record)
                grouped[record["candidate"], scenario].append(record)

        summary = {}
        for (candidate, scenario), records in grouped.items():
            valid = [r for r in records if r["valid_match"]]
            new_pct = [r["simulated_reference_percentile"] for r in valid]
            old_pct = [r["baseline_reference_percentile"] for r in valid]
            pct_change = [r["reference_percentile_change"] for r in valid]
            common = [r["common_background_rank_change"] for r in records
                      if math.isfinite(r["common_background_rank_change"])]
            entry = dict(variant=variant, candidate=candidate, scenario=scenario, runs=len(records),
                         recomputed_runs=sum(r["input_comparison"] == "recomputed" for r in records),
                         valid_match_runs=len(valid), simulated_ref_n_min=min(r["simulated_ref_n"] for r in records),
                         observed_reference_percentile_median=median(old_pct) if old_pct else "NA",
                         simulated_reference_percentile_median=median(new_pct) if new_pct else "NA",
                         simulated_reference_percentile_min=min(new_pct) if new_pct else "NA",
                         simulated_reference_percentile_max=max(new_pct) if new_pct else "NA",
                         paired_reference_percentile_change_median=median(pct_change) if pct_change else "NA",
                         paired_common_background_rank_change_median=median(common) if common else "NA",
                         n_simulated_at_90pct=sum(v >= .9 for v in new_pct),
                         n_simulated_at_80pct=sum(v >= .8 for v in new_pct))
            aggregate.append(entry)
            summary[candidate, scenario] = entry

        for target in ("Fkbp5", "Zbtb16"):
            primary = summary[target, "main"]["n_simulated_at_90pct"] >= 4
            if variant == "m2_positive_umi":
                lower = summary[target, "lower_nuclei"]["n_simulated_at_80pct"] >= 2
                omitted = [summary[target, "without_"+s] for s in ("M1", "M2", "M3")]
                leave_one = all(x["valid_match_runs"] == 2 and x["simulated_reference_percentile_median"] >= .8
                                for x in omitted)
            else:
                lower = leave_one = "not_run"
            decisions.append(dict(variant=variant, candidate=target, passed_main_4_of_5_at_p90=primary,
                                  passed_lower_nuclei=lower, passed_leave_one=leave_one))
    assert count_fits == {"m2_positive_umi": 12, "single_umi": 5, "m2_positive_umi_resample": 5}
    write(data / "paired_run_comparison.tsv", comparisons)
    write(data / "scenario_comparison.tsv", aggregate)
    write(data / "threshold_review.tsv", decisions)
    print("Verified original-input checksums, 22 refitted networks, identical paired nuclei draws and 5 unchanged runs.")


if __name__ == "__main__":
    summarize(Path(__file__).resolve().parent)
