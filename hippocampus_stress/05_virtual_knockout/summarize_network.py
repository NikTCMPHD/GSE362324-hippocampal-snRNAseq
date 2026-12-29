"""Validate the completed runs and summarize matched-reference comparisons."""

import csv
import gzip
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    return math.nan if value == "NA" else float(value)


def close(a, b):
    return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, abs_tol=1e-12)


def analyze(directory, data=None, locked_file=None, runs_file=None):
    data = data if data is not None else directory / "data"
    locked_file = locked_file if locked_file is not None else directory.parent / "04_external_validation" / "data" / "locked_module.tsv"
    runs_file = runs_file if runs_file is not None else directory / "runs.tsv"
    locked = {r["feature_id"] for r in read(locked_file)}
    expected = read(runs_file)
    features = read(data / "network_features.tsv")
    node_ids = {r["feature_id"] for r in features if r["in_network"] == "1"}
    expected_module = node_ids.intersection(locked)
    target_ids = {r["feature_id"] for r in features if r["target"] == "1"}
    by_group = defaultdict(list)
    main_gene_ranks = defaultdict(lambda: defaultdict(list))
    main_top_counts = defaultdict(Counter)
    observed = []
    for run in expected:
        base = data / "runs" / run["run_id"]
        results = read(base / "run_result.tsv")
        assert {r["candidate"] for r in results} == set(run["candidate_symbols"].split(","))
        draws = read(base / "draws.tsv.gz")
        membership = Counter((r["subnetwork"], r["sample_id"]) for r in draws)
        assert len({(r["subnetwork"], r["barcode"]) for r in draws}) == len(draws)
        assert membership == {(str(i), s): int(run["nuclei_per_sample"])
                              for i in range(1, 7) for s in run["samples"].split(",")}
        references = read(base / "matched_references.tsv")
        distances = read(base / "candidate_distances.tsv.gz")
        ref_ids = {r["feature_id"] for r in references}
        assert not ref_ids.intersection(locked | target_ids)
        assert all(abs(float(r["delta_log2_cpm"])) <= 1.5 and abs(float(r["delta_detection"])) <= 0.12 and
                   abs(float(r["delta_log2_strength"])) <= 1.5 for r in references)
        common = node_ids - target_ids - ref_ids
        assert expected_module <= common
        for result in results:
            assert result["run_id"] == run["run_id"] and result["scenario"] == run["scenario"]
            assert int(result["module_nodes"]) == len(expected_module)
            assert int(result["score_background"]) == len(common)
            candidate_id = result["candidate_id"]
            target = result["candidate"]
            target_distances = [row for row in distances if row["candidate_id"] == candidate_id]
            assert len(target_distances) == len(node_ids)
            ranks = {r["feature_id"]: number(r["rank_percentile"]) for r in target_distances}
            assert set(ranks) == node_ids
            assert all(math.isnan(ranks[i]) for i in node_ids - common)
            score = sum(ranks[i] for i in expected_module) / len(expected_module)
            assert close(score, number(result["module_mean_rank"]))
            ref_scores = [number(r["module_mean_rank"]) for r in references if r["target_id"] == candidate_id and
                          math.isfinite(number(r["module_mean_rank"]))]
            assert len(ref_scores) == int(result["reference_n"])
            if ref_scores and math.isfinite(score):
                score_rounded = number(result["module_mean_rank"])
                tail = (1 + sum(x >= score_rounded for x in ref_scores)) / (1 + len(ref_scores))
                assert close(tail, number(result["reference_upper_tail"]))
            if run["scenario"] == "main" and math.isfinite(score):
                ranked_module = sorted(((i, ranks[i]) for i in expected_module), key=lambda pair: (-pair[1], pair[0]))
                for feature, value in ranked_module:
                    main_gene_ranks[target][feature].append(value)
                main_top_counts[target].update(i for i, _ in ranked_module[:20])
            observed.append(result)
            by_group[target, run["scenario"]].append(result)

    summaries, decisions, top_genes = [], [], []
    symbols = {r["feature_id"]: r["gene_symbol"] for r in features}
    for (target, scenario), rows in by_group.items():
        eligible = [r for r in rows if r["matching_sufficient"] == "TRUE"]
        valid_percentiles = [number(r["reference_percentile"]) for r in eligible]
        all_ranks = [number(r["module_mean_rank"]) for r in rows if math.isfinite(number(r["module_mean_rank"]))]
        reference_n = [int(r["reference_n"]) for r in rows]
        summaries.append(dict(candidate=target, scenario=scenario, runs=len(rows), valid_matching_runs=len(eligible),
                              reference_n_min=min(reference_n), reference_n_max=max(reference_n),
                              module_rank_median=median(all_ranks) if all_ranks else "NA",
                              median_reference_percentile=median(valid_percentiles) if valid_percentiles else "NA",
                              min_reference_percentile=min(valid_percentiles) if valid_percentiles else "NA",
                              max_reference_percentile=max(valid_percentiles) if valid_percentiles else "NA",
                              n_at_90pct=sum(p >= 0.9 for p in valid_percentiles),
                              n_at_80pct=sum(p >= 0.8 for p in valid_percentiles)))
    summary_index = {(r["candidate"], r["scenario"]): r for r in summaries}
    targets = next(r["candidate_symbols"].split(",") for r in expected if r["scenario"] == "main")
    for target in targets:
        main = summary_index[target, "main"]
        lower = summary_index[target, "lower_nuclei"]
        omitted = [summary_index[target, "without_"+s] for s in ("M1", "M2", "M3")]
        primary = main["n_at_90pct"] >= 4
        sample_size = lower["n_at_80pct"] >= 2
        omission = all(r["valid_matching_runs"] == 2 and r["median_reference_percentile"] >= 0.8 for r in omitted)
        if main["valid_matching_runs"] < 4:
            status = "insufficient_matched_reference_coverage"
        elif primary and sample_size and omission:
            status = "stable_prioritization_in_local_network"
        elif primary:
            status = "primary_signal_sensitive_to_network_specification"
        else:
            status = "no_stable_priority_over_matched_references"
        decisions.append(dict(candidate=target, primary_high_reference_rank=primary,
                              lower_nuclei_check=sample_size, leave_one_sample_check=omission, assessment=status))
        entries = sorted(main_gene_ranks[target].items(), key=lambda pair: (-median(pair[1]), pair[0]))
        top_genes.extend(dict(candidate=target, feature_id=i, gene_symbol=symbols[i], main_runs=len(values),
                              median_rank_percentile=median(values), min_rank_percentile=min(values),
                              max_rank_percentile=max(values), top20_runs=main_top_counts[target][i])
                         for i, values in entries)
    write(data / "all_run_results.tsv", observed)
    write(data / "scenario_summary.tsv", summaries)
    write(data / "candidate_assessment.tsv", decisions)
    write(data / "module_gene_rank_stability.tsv", top_genes)
    files = [runs_file, locked_file, data / "network_counts.h5", data / "network_features.tsv",
             data / "network_nuclei.tsv", data / "expression_profiles.tsv"]
    write(data / "inputs_sha256.tsv", [dict(path=str(p.relative_to(directory.parent)), bytes=p.stat().st_size,
                                           sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])
    print("Verified {} runs, {} target-run results and {} fixed module nodes.".format(len(expected), len(observed),
                                                                                    len(expected_module)))
    for r in decisions:
        print("{}: {}".format(r["candidate"], r["assessment"]))


if __name__ == "__main__":
    analyze(Path(__file__).resolve().parent)
