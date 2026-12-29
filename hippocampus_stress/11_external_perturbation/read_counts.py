"""Read the author's binary XLS and reconcile its columns with the GEO metadata."""
import csv
import gzip
import re
from pathlib import Path

import xlrd


HERE = Path(__file__).resolve().parent
REFERENCE = HERE / 'reference'
DATA = HERE / 'data'
COUNT_NAME = 'GSE200742_readcount_genename.xls'


def get_metadata():
    lines = gzip.open(REFERENCE / 'GSE200742_family.soft.gz', 'rt', encoding='utf-8').read()
    titles = re.findall(r'^\^SAMPLE = (GSM\d+)\n!Sample_title = (.*)$', lines, re.MULTILINE)
    samples = {}
    for accession, title in titles:
        genotype, cell, treatment, replicate = re.fullmatch(
            r'(WT|Perk KO) (astrocytes|neurons), (Control|TM-treated), Biol\.? Rep\. ([123])',
            title
        ).groups()
        genotype = 'WT' if genotype == 'WT' else 'KO'
        treatment = 'C' if treatment == 'Control' else 'TM'
        sample = f'{cell[0].upper()}{replicate}_{genotype}_{treatment}'
        assert sample not in samples
        samples[sample] = (sample, accession, cell, genotype, treatment, replicate)
    assert len(samples) == 24
    return samples


def main():
    samples = get_metadata()
    raw = gzip.open(REFERENCE / (COUNT_NAME + '.gz'), 'rb').read()
    (REFERENCE / COUNT_NAME).write_bytes(raw)
    workbook = xlrd.open_workbook(file_contents=raw, on_demand=True)
    assert workbook.nsheets == 1
    sheet = workbook.sheet_by_index(0)
    header = sheet.row_values(0)
    column_labels = [re.sub(r'_readcount$', '', str(value)) for value in header]
    columns = [i for i, name in enumerate(column_labels) if name in samples]
    names = [column_labels[i] for i in columns]
    assert len(columns) == 24 and set(names) == set(samples), header
    assert re.fullmatch(r'ENSMUSG\d+', sheet.cell_value(1, 0)), header
    seen = set()
    totals = [0] * 24
    with gzip.open(DATA / 'counts.tsv.gz', 'wt', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['gene_id'] + names)
        for index in range(1, sheet.nrows):
            raw_id = sheet.cell_value(index, 0)
            assert isinstance(raw_id, str) and raw_id and raw_id not in seen
            seen.add(raw_id)
            row = [sheet.cell(index, col) for col in columns]
            assert all(item.ctype == xlrd.XL_CELL_NUMBER and item.value >= 0 and
                       item.value.is_integer() for item in row), raw_id
            counts = [int(item.value) for item in row]
            totals = [total + value for total, value in zip(totals, counts)]
            writer.writerow([raw_id] + counts)
    with (DATA / 'samples.tsv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'gsm', 'cell', 'genotype', 'treatment', 'replicate', 'total_reads'])
        writer.writerows([*samples[name], count] for name, count in zip(names, totals))
    print(f'{sheet.name}: {sheet.nrows - 1} genes x {len(names)} count columns')
    print(header)


if __name__ == '__main__':
    main()
