"""Reconcile the tissue qPCR export with the two existing Prism projects."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev
from xml.etree import ElementTree as ET

import xlrd
from scipy import stats
from statsmodels.stats.multitest import multipletests


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent.parent
INPUT = next(PROJECT.glob("*/Single cell seq/*-PCR/*5119_data.xls"))
OUTPUT = HERE / "data"
CONTROL = ("C1", "C2", "C3", "C4")
CUMS = ("M14", "M16", "BM23", "BM25")
TARGETS = ("miR-10b-5p", "miR-224-5p", "miR-200c-3p", "miR-5119")


def write_tsv(name, rows):
    with (OUTPUT / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_cts(book):
    wells = defaultdict(list)
    plate_settings = []
    for plate, sheet in enumerate(book.sheets()[:2], start=1):
        for i in range(8, sheet.nrows):
            well, sample, name, value = sheet.row_values(i)
            if well == "Endogenous Control":
                plate_settings.append({"plate": plate, "instrument_endogenous_control": sample})
            if sample in CONTROL + CUMS and name.startswith("Mus ") and isinstance(value, float):
                wells[sample, name[4:]].append((plate, well, value))
    assert len(wells) == 40 and all(len(values) == 3 for values in wells.values())
    return wells, plate_settings


def read_processed(book):
    sheet = book.sheet_by_index(2)
    results = {}
    calibrators = defaultdict(list)
    for row in sheet.get_rows():
        for sample_col, target_col, mean_col in ((4, 5, 10), (11, 12, 17)):
            target = row[target_col].value
            value = row[mean_col].value
            delta_ct = row[mean_col - 3].value
            delta_delta_ct = row[mean_col - 2].value
            if target.startswith("Mus ") and isinstance(delta_ct, float) and isinstance(delta_delta_ct, float):
                calibrators[target[4:]].append(delta_ct - delta_delta_ct)
            if isinstance(value, float):
                results[row[sample_col].value, target[4:]] = value
    assert len(results) == 32
    assert all(max(values) - min(values) < 1e-9 for values in calibrators.values())
    return results, {target: mean(values) for target, values in calibrators.items()}


def prism_inclusions(path, processed):
    root = ET.parse(path).getroot()
    namespace = {"p": root.tag[1:].split("}")[0]}
    inclusions = set()
    for table in root.findall("p:Table", namespace):
        target = table.findtext("p:Title", namespaces=namespace)
        for column in table.findall("p:YColumn", namespace):
            group = column.findtext("p:Title", namespaces=namespace)
            if group not in ("Control", "CUMS"):
                continue
            samples = CONTROL if group == "Control" else CUMS
            for entry in column.findall(".//p:d", namespace):
                if entry.text is None:
                    continue
                value = float(entry.text)
                matches = [s for s in samples if abs(processed[s, target] - value) <= 0.00501
                           and (s, target) not in inclusions]
                if len(matches) != 1:
                    raise ValueError(f"Ambiguous Prism value: {path.name}, {target}, {group}, {value}")
                inclusions.add((matches[0], target))
    return inclusions


def mean_ct(wells, sample, target):
    return mean(row[2] for row in wells[sample, target])


def compare(delta_ct, samples_cums, label):
    rows = []
    for target in TARGETS:
        control = [delta_ct[s, target] for s in CONTROL]
        cums = [delta_ct[s, target] for s in samples_cums]
        test = stats.ttest_ind(control, cums, equal_var=False)
        effect = mean(control) - mean(cums)
        vc = stdev(control)**2 / len(control)
        vm = stdev(cums)**2 / len(cums)
        degrees = (vc + vm)**2 / (vc**2 / (len(control) - 1) + vm**2 / (len(cums) - 1))
        half_width = stats.t.ppf(0.975, degrees) * (vc + vm)**0.5
        rows.append({"scenario": label, "target": target, "n_control": len(control),
                     "n_cums": len(cums), "log2_fc_cums_vs_control": effect,
                     "fc_cums_vs_control": 2**effect, "log2_ci_low": effect - half_width,
                     "log2_ci_high": effect + half_width, "welch_p": test.pvalue})
    for row, adjusted in zip(rows, multipletests([r["welch_p"] for r in rows], method="holm")[1]):
        row["holm_p"] = adjusted
    return rows


def main():
    book = xlrd.open_workbook(INPUT)
    wells, settings = read_cts(book)
    processed, recorded_calibrators = read_processed(book)
    original = prism_inclusions(INPUT.parent / "RT.pzfx", processed)
    edited = prism_inclusions(next(INPUT.parent.glob("*edited.pzfx")), processed)
    assert len(original) == 32 and len(edited) == 24
    delta_ct = {(s, t): mean_ct(wells, s, t) - mean_ct(wells, s, "U6") for s, t in processed}
    rows = []
    for target in TARGETS:
        calibrator = recorded_calibrators[target]
        for sample in CONTROL + CUMS:
            key = (sample, target)
            plates = wells[key]
            technical_expression = mean(2**(-(entry[2] - mean_ct(wells, sample, "U6") - calibrator))
                                        for entry in plates)
            assert abs(technical_expression - processed[key]) < 1e-9
            rows.append({"sample_raw_ct": sample, "group": "CUMS" if sample in CUMS else "Control",
                         "target": target, "target_plate": plates[0][0], "u6_plate": 1,
                         "target_ct_mean": mean_ct(wells, sample, target),
                         "target_ct_sd": stdev(entry[2] for entry in plates),
                         "u6_ct_mean": mean_ct(wells, sample, "U6"), "delta_ct": delta_ct[key],
                         "processed_expression_reproduced": technical_expression,
                         "in_original_prism": key in original, "in_edited_prism": key in edited})
    OUTPUT.mkdir(exist_ok=True)
    write_tsv("qpcr_raw_to_prism.tsv", rows)
    write_tsv("qpcr_plate_settings.tsv", settings)
    write_tsv("qpcr_calibrators.tsv", [
        {"target": target, "recorded_calibrator_delta_ct": recorded_calibrators[target],
         "recomputed_control_mean_delta_ct": mean(delta_ct[s, target] for s in CONTROL)} for target in TARGETS
    ])
    write_tsv("qpcr_group_effects.tsv", compare(delta_ct, CUMS, "all_recorded_samples")
              + compare(delta_ct, tuple(s for s in CUMS if s != "M16"), "without_label_discrepant_M16"))


if __name__ == "__main__":
    main()
