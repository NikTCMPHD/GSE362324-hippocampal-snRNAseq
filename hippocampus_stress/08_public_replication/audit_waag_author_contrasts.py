"""Audit complete, labelled author differential-expression tables in the available RDS prefix."""

import csv
from pathlib import Path
import re
import struct
import zlib

import numpy as np


HERE = Path(__file__).resolve().parent
OBJECT = HERE / 'reference/2025_waag_CRS_snRNA.se.rds'
LABEL = b'CRS (10 or 20days) vs Handling at baseline (no ARS) in '
N_ROWS = 15461


def strings_at(data, offset, length):
    for _ in range(length):
        tag, size = struct.unpack_from('>II', data, offset)
        if tag & 255 != 9 or size > 250 or offset + 8 + size > len(data):
            raise ValueError('Invalid or incomplete serialized character vector.')
        yield data[offset + 8:offset + 8 + size].decode('utf-8')
        offset += 8 + size


def baseline_tables(data):
    count = struct.pack('>I', N_ROWS)
    entry = struct.pack('>II', 0x313, 4) + struct.pack('>I', 14) + count
    names = ['logFC', 'logCPM', 'PValue', 'FDR']
    column_descriptor = struct.pack('>II', 16, len(names)) + b''.join(
        struct.pack('>II', 0x40009, len(name)) + name.encode() for name in names)
    for found in re.finditer(re.escape(LABEL), data):
        position = found.start()
        length = struct.unpack_from('>I', data, position - 4)[0]
        lineage = data[position + len(LABEL):position + length].decode('utf-8')
        if lineage != 'astrocytes' and not lineage.startswith('ExN.') and lineage != 'oligodendrocyte':
            continue
        start = data.rfind(entry, 0, position)
        if start < 0:
            raise ValueError('No matching four-column source table for ' + lineage)
        offset = start + 8
        numeric = []
        for _ in names:
            if data[offset:offset + 8] != struct.pack('>I', 14) + count:
                raise ValueError('Unexpected source table numerics for ' + lineage)
            numeric.append(np.frombuffer(data, dtype='>f8', count=N_ROWS, offset=offset + 8))
            offset += 8 + 8 * N_ROWS
        name_offset = data.index(column_descriptor, offset, position) + len(column_descriptor)
        rows = data.index(struct.pack('>I', 16) + count, name_offset, position) + 8
        symbols = list(strings_at(data, rows, N_ROWS))
        if len(set(symbols)) != N_ROWS or data[rows:position].count(LABEL):
            raise ValueError('Source table rows cannot be identified for ' + lineage)
        yield lineage, symbols, numeric


def main():
    data = zlib.decompressobj(31).decompress(OBJECT.read_bytes())
    source = HERE.parent / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv'
    with source.open(encoding='utf-8') as handle:
        frozen = list(csv.DictReader(handle, delimiter='\t'))
    all_genes = {row['gene_symbol'] for row in frozen}
    shared = {row['gene_symbol'] for row in frozen
              if row['n_stable_positive'] == '4' and row['n_leading_edge'] == '4'}
    assert len(all_genes) == 155 and len(shared) == 15
    out = []
    for lineage, symbols, (logfc, _, p, _) in baseline_tables(data):
        for label, desired in [('fixed_155', all_genes), ('shared_15', shared)]:
            included = np.isin(symbols, list(desired)) & np.isfinite(logfc) & np.isfinite(p)
            values = logfc[included]
            out.append((lineage, label, len(desired), len(values), round(values.mean(), 6),
                        round(np.median(values), 6), int((values > 0).sum()), int((values < 0).sum())))
    if not out:
        raise ValueError('No complete baseline tables available.')
    target = HERE / 'data/gse292239_author_baseline_gene_summary.tsv'
    with target.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['author_lineage', 'set', 'genes', 'tested', 'mean_gene_log2fc', 'median_gene_log2fc',
                         'n_up', 'n_down'])
        writer.writerows(out)
    print(target.read_text(encoding='utf-8'))


if __name__ == '__main__':
    main()
