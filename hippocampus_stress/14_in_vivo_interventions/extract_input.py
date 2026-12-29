"""Verify the original sample labels and extract the public expression values."""
import csv
import gzip
import math
import re
from collections import Counter
from pathlib import Path

import openpyxl


HERE = Path(__file__).resolve().parent
REFERENCE = HERE / 'reference'
DATA = HERE / 'data'


def save(path, header, rows):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'wt', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def extract_array():
    with (REFERENCE / 'GPL13912_self.soft').open(encoding='utf-8') as stream:
        assert any(line.strip() == '!platform_table_begin' for line in stream)
        reader = csv.DictReader(stream, delimiter='\t', quoting=csv.QUOTE_NONE)
        annotations = {}
        for row in reader:
            feature = row['ID']
            if feature == '!platform_table_end':
                break
            entrez = row['GENE_ID']
            if row['CONTROL_TYPE'] == 'FALSE' and entrez and entrez.isdigit():
                assert feature not in annotations
                annotations[feature] = (entrez, row['NAME'])
        else:
            raise ValueError('The platform annotation is incomplete.')

    with gzip.open(REFERENCE / 'GSE84183_series_matrix.txt.gz', 'rt',
                   newline='', encoding='utf-8') as stream:
        reader = csv.reader(stream, delimiter='\t')
        metadata = {}
        for row in reader:
            if not row:
                continue
            if row[0] == '!series_matrix_table_begin':
                break
            if row[0].startswith('!Sample_'):
                metadata[row[0]] = row[1:]
        names = next(reader)[1:]
        assert names == metadata['!Sample_geo_accession'] and len(names) == 64
        lookup = {'NS-T': 'control', 'S-T': 'stress', 'S-FLX': 'stress_flx', 'NS-FLX': 'flx'}
        cols, samples = [], []
        for i, (name, title, source) in enumerate(zip(names, metadata['!Sample_title'],
                                                     metadata['!Sample_supplementary_file'])):
            if not title.startswith('Dent_Gyr-'):
                continue
            condition, animal = re.fullmatch(r'Dent_Gyr-(.+)_(\d+)', title).groups()
            slide, row, col = re.search(r'_(\d{12})_S\d+_GE1_105_Dec08_(\d)_(\d)\.txt\.gz$', source).groups()
            cols.append(i + 1)
            samples.append((name, lookup[condition], animal, slide, row, col))
        assert Counter(r[1] for r in samples) == dict.fromkeys(lookup.values(), 8)
        assert len({r[2] for r in samples}) == 32
        assert len({(r[3], r[4], r[5]) for r in samples}) == 32
        assert all(n == 2 for n in Counter((r[3], r[1]) for r in samples).values())
        selected = []
        seen = set()
        for row in reader:
            if row[0] == '!series_matrix_table_end':
                break
            assert len(row) == 65 and row[0] not in seen
            seen.add(row[0])
            if row[0] in annotations:
                values = [float(row[i]) for i in cols]
                assert all(math.isfinite(x) for x in values)
                selected.append([row[0], *annotations[row[0]], *values])
        else:
            raise ValueError('The array expression matrix is incomplete.')
        assert len(seen) == 59305 and len(selected) > 25000
    save(DATA / 'GSE84183_samples.tsv', ['gsm', 'group', 'animal', 'slide', 'array_row', 'array_col'], samples)
    save(DATA / 'GSE84183_probes.tsv.gz', ['feature', 'entrez', 'probe', *[r[0] for r in samples]], selected)


def extract_ect():
    with gzip.open(REFERENCE / 'GSE123027_family.soft.gz', 'rt', encoding='utf-8') as stream:
        labels = re.findall(r'^\^SAMPLE = (GSM\d+)\n!Sample_title = (\S+): (.*)$',
                            stream.read(), re.MULTILINE)
    categories = {'Control': ('control', 'normal_Control_Control'),
                  'Control Diet, CUS, ECT': ('stress_ect', 'normal_Stress_ECT'),
                  'Control Diet, CUS, SHAM': ('stress', 'normal_Stress_Sham'),
                  'PLX Diet, CUS, ECT': ('plx_ect', 'PLX_Stress_ECT'),
                  'PLX Diet, CUS, SHAM': ('plx_sham', 'PLX_Stress_Sham')}
    rows = {}
    for gsm, key, title in labels:
        group, label = categories[title]
        rows[key] = (gsm, group, key, label)
    assert len(rows) == 24
    with (REFERENCE / 'GSE123027_RazYirimiya.xlsx').open('rb') as stream:
        workbook = openpyxl.load_workbook(stream, read_only=True, data_only=True)
        sheet = workbook['DE2output']
        reader = sheet.values
        assert next(reader)[1] == 'Norm Counts'
        keys = next(reader)[1:]
        labels = next(reader)[1:]
        assert next(reader)[1:] == keys
        assert set(keys) == set(rows) and labels == tuple(rows[k][3] for k in keys)
        cols = [i + 1 for i, k in enumerate(keys) if not rows[k][1].startswith('plx')]
        samples = [rows[keys[i-1]][:3] for i in cols]
        assert Counter(r[1] for r in samples) == {'control': 4, 'stress': 5, 'stress_ect': 6}
        matrix = []
        for row in reader:
            if not row[0]:
                continue
            values = [row[i] for i in cols]
            assert all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0 for x in values)
            matrix.append((row[0], *values))
        assert len(matrix) > 20000
        workbook.close()
    save(DATA / 'GSE123027_samples.tsv', ['gsm', 'group', 'source_sample'], samples)
    save(DATA / 'GSE123027_norm_counts.tsv.gz', ['symbol', *[r[0] for r in samples]], matrix)


if __name__ == '__main__':
    extract_array()
    extract_ect()
