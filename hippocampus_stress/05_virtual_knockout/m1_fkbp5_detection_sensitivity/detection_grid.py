"""Evaluate a fixed, random-detection stress test without retaining simulated count matrices."""

import gzip
import hashlib
import math
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from statistics import median

import h5py
import numpy as np

from prepare_simulations import TARGET, read, write


# The source and M2-matched anchor use observed integer nucleus counts.
LEVELS = (15, 46, 91, 137, 183, 228, 266, 320, 411, 548, 731, 914)
RSCRIPT = "C:/SOFTWARE/R-4.5.2/bin/Rscript.exe"


def prepare_level(folder, original, counts, feature_ids, barcodes, nuclei, profiles, m1, promote, donor_values):
    selected = promote[:len(donor_values)]
    adjusted = counts.copy()
    feature_order = [v.decode() for v in feature_ids]
    feature_index = {v: i for i, v in enumerate(feature_order)}
    target = feature_index[TARGET]
    assert np.all(m1[selected]) and np.all(counts[selected, target] == 0)
    adjusted[selected, target] = donor_values
    sizes = np.array([int(r["total_umi"]) for r in nuclei], dtype=np.int64)
    sizes[selected] += donor_values
    with h5py.File(str(folder / "network_counts.h5"), "w") as handle:
        handle.create_dataset("counts_nuclei_by_genes", data=adjusted, compression="gzip")
        handle.create_dataset("feature_ids", data=feature_ids)
        handle.create_dataset("barcodes", data=barcodes)
    shutil.copyfile(str(original / "network_features.tsv"), str(folder / "network_features.tsv"))
    write(folder / "network_nuclei.tsv", [dict(r, total_umi=int(n)) for r, n in zip(nuclei, sizes)])
    detected = np.sum(adjusted[m1, :] > 0, axis=0)
    mean_cpm = (adjusted[m1, :] * (1e6 / sizes[m1])[:, None]).mean(axis=0)
    new_profiles = []
    for row in profiles:
        if row["sample_id"] == "M1":
            j = feature_index[row["feature_id"]]
            row = dict(row, n_detected=int(detected[j]), detected_fraction=float(detected[j]/m1.sum()),
                       mean_cpm=float(mean_cpm[j]))
        new_profiles.append(row)
    write(folder / "expression_profiles.tsv", new_profiles)
    return int(detected[target]), int(sum(donor_values)), float(mean_cpm[target])


def main(directory):
    stage = directory.parent
    project = stage.parent.parent
    original = stage / "data"
    output = directory / "data"
    original_paths = [original / path for path in ("network_counts.h5", "network_nuclei.tsv", "network_features.tsv",
                                                    "expression_profiles.tsv")]
    original_hashes = {p: hashlib.sha256(p.read_bytes()).digest() for p in original_paths}
    nuclei = read(original / "network_nuclei.tsv")
    profiles = read(original / "expression_profiles.tsv")
    run_ids = [r["run_id"] for r in read(stage / "runs.tsv") if r["scenario"] == "main"]
    with h5py.File(str(original / "network_counts.h5"), "r") as handle:
        counts = handle["counts_nuclei_by_genes"][:]
        feat = handle["feature_ids"][:]
        barcodes = handle["barcodes"][:]
    assert counts.shape == (6814, 800)
    assert [r["barcode"] for r in nuclei] == [b.decode() for b in barcodes]
    target_idx = list(feat).index(TARGET.encode())
    values = counts[:, target_idx]
    samples = np.array([r["sample_id"] for r in nuclei])
    m1, m2 = samples == "M1", samples == "M2"
    m1_zero = np.flatnonzero(m1 & (values == 0))
    m2_pos = np.flatnonzero(m2 & (values > 0))
    assert int(m1.sum()) == 914 and len(m1_zero) == 899 and len(m2_pos) == 450
    anchor = output / "m2_positive_umi"
    runner = stage / "run_network.R"
    panels = {15: original, 266: anchor}
    estimates = {}
    for level, root in panels.items():
        row = next(r for r in read(root / "expression_profiles.tsv") if r["sample_id"] == "M1" and r["feature_id"] == TARGET)
        assert int(row["n_detected"]) == level
        estimates[level] = (level, 0 if level == 15 else 368, float(row["mean_cpm"]))

    def load_fit(level, run_id):
        folder = panels[level]
        path = folder / "runs" / run_id
        source_draws = original / "runs" / run_id / "draws.tsv.gz"
        with gzip.open(source_draws, "rb") as before, gzip.open(path / "draws.tsv.gz", "rb") as after:
            assert before.read() == after.read()
        results = read(path / "run_result.tsv")
        assert {x["candidate"] for x in results} == {"Fkbp5", "Zbtb16"}
        return [dict(positive_nuclei=level, detection_pct=100*level/914, newly_positive=level-15,
                     added_umi=estimates[level][1], mean_m1_cpm=estimates[level][2], **r) for r in results]

    def refit(level, run_id):
        cmd = [RSCRIPT, "--vanilla", str(runner.relative_to(project)), run_id,
               str(panels[level].relative_to(project))]
        result = subprocess.run(cmd, cwd=str(project), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError("Level {}, run {} failed.\n{}".format(level, run_id,
                               result.stdout.decode("utf-8", errors="replace")[-3000:]))
        return load_fit(level, run_id)

    rows = []
    rng = np.random.RandomState(51061)
    promote = rng.choice(m1_zero, size=len(m1_zero), replace=False)
    borrowed = values[rng.choice(m2_pos, size=len(promote), replace=True)]
    with h5py.File(str(anchor / "network_counts.h5"), "r") as handle:
        previous = handle["counts_nuclei_by_genes"][:, target_idx]
    expected = values.copy()
    expected[promote[:251]] = borrowed[:251]
    assert np.array_equal(previous, expected), "The nested sequence does not reproduce the earlier M2-matched anchor."
    # TemporaryDirectory owns only the artificial input and run files created in this invocation.
    with tempfile.TemporaryDirectory(prefix="m1_grid_", dir=str(directory)) as scratch:
        assert Path(scratch).resolve().parent == directory.resolve()
        for level in LEVELS:
            if level not in panels:
                folder = Path(scratch) / str(level)
                folder.mkdir()
                panels[level] = folder
                estimates[level] = prepare_level(folder, original, counts, feat, barcodes, nuclei, profiles,
                                                 m1, promote, borrowed[:level-15])
                assert estimates[level][0] == level
            else:
                for run_id in run_ids:
                    rows.extend(load_fit(level, run_id))
        with ThreadPoolExecutor(max_workers=6) as pool:
            requests = {pool.submit(refit, level, run_id): level for level in LEVELS if level not in (15, 266)
                        for run_id in run_ids}
            completed = {level: 0 for level in LEVELS}
            for future in as_completed(requests):
                level = requests[future]
                rows.extend(future.result())
                completed[level] += 1
                if completed[level] == len(run_ids):
                    print("Completed {} of 914 positive nuclei ({:.2f}%).".format(level, 100*level/914), flush=True)

    assert all(hashlib.sha256(p.read_bytes()).digest() == h for p, h in original_hashes.items())
    rows.sort(key=lambda r: (r["positive_nuclei"], r["candidate"], r["run_id"]))
    write(output / "detection_grid_run_results.tsv", rows)
    summary = []
    for level in LEVELS:
        for target in ("Fkbp5", "Zbtb16"):
            group = [r for r in rows if r["positive_nuclei"] == level and r["candidate"] == target]
            assert len(group) == 5
            ranks = [float(r["reference_percentile"]) for r in group if r["matching_sufficient"] == "TRUE"]
            high = sum(p >= .9 for p in ranks)
            summary.append(dict(positive_nuclei=level, detection_pct=100*level/914, newly_positive=level-15,
                                added_umi=estimates[level][1], mean_m1_cpm=estimates[level][2],
                                candidate=target, evaluable_runs=len(ranks), n_at_90pct=high,
                                min_reference_n=min(int(r["reference_n"]) for r in group),
                                reference_pct_median=median(ranks) if ranks else math.nan,
                                reference_pct_min=min(ranks) if ranks else math.nan,
                                reference_pct_max=max(ranks) if ranks else math.nan,
                                main_threshold_met=high >= 4))
    write(output / "detection_grid_summary.tsv", summary)
    assert len(rows) == 120
    print("Verified 12 prespecified levels, 60 networks including anchors, and all original input hashes.", flush=True)


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
