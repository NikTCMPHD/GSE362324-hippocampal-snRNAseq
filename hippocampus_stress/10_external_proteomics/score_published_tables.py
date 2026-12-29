"""Read the public source workbooks. Never modify their reported abundance values."""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from openpyxl import load_workbook


HERE = Path(__file__).resolve().parent
REFERENCE = HERE / 'reference'
DATA = HERE / 'data'


def read_tsv(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def export(filename, rows):
    with (DATA / filename).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def finite_positive(values):
    return all(isinstance(v, (float, int)) and np.isfinite(v) and v > 0 for v in values)


def huang(fixed, core, accession_map):
    sheet = load_workbook(REFERENCE / 'Huang_s2.xlsx', read_only=True, data_only=True)['Abundance (ALL)']
    rows = iter(sheet.values)
    header = next(rows)
    sample_names = [f'Control{i}' for i in range(1, 5)] + [f'CUMS Model{i}' for i in range(1, 5)]
    assert list(header[1:9]) == sample_names and next(rows)[0] == 'Study'
    accessions = set()
    complete = {}
    for row in rows:
        accession, values = row[0], row[1:9]
        assert isinstance(accession, str) and accession not in accessions
        accessions.add(accession)
        if finite_positive(values):
            complete[accession] = np.log2(values)
    assert len(accessions) == 5367
    abundance = defaultdict(list)
    for accession in set(complete) & accession_map.keys():
        abundance[accession_map[accession]].append(complete[accession])
    median_shift = np.median(list(complete.values()), axis=0)
    results, sample_scores = [], []
    for label, genes in [('fixed_155', fixed), ('shared_15', core)]:
        for mode, shifts in [('published', np.zeros(8)), ('median_centered_sensitivity', median_shift)]:
            observed = sorted(genes & abundance.keys())
            assert len(observed) >= max(10, np.ceil(0.7 * len(genes)))
            matrix = np.array([np.median(abundance[g], axis=0) - shifts for g in observed])
            delta = matrix[:, 4:].mean(axis=1) - matrix[:, :4].mean(axis=1)
            sd = matrix.std(axis=1, ddof=1)
            variable = sd > 0
            z = (matrix[variable] - matrix[variable].mean(axis=1, keepdims=True)) / sd[variable, None]
            score = z.mean(axis=0)
            results.append(dict(set=label, scale=mode, genes=len(genes), covered=len(observed),
                                variable_genes=int(variable.sum()), complete_background=len(complete),
                                mean_log2fc=delta.mean(), median_log2fc=np.median(delta),
                                positive=sum(delta > 0), negative=sum(delta < 0),
                                standardized_score_difference=score[4:].mean()-score[:4].mean()))
            sample_scores.extend(dict(set=label, scale=mode, source_column=n, score=v) for n, v in zip(sample_names, score))
    export('huang_cums_proteome_effects.tsv', results)
    export('huang_cums_proteome_scores.tsv', sample_scores)
    export('huang_cums_proteome_gene_effects.tsv', [
        dict(gene=g, shared_15=g in core, accessions=';'.join(sorted(a for a in complete if accession_map.get(a) == g)),
             log2fc=v[4:].mean()-v[:4].mean())
        for g in sorted(fixed & abundance.keys()) for v in [np.median(abundance[g], axis=0)]])


def acute_contrasts(fixed, core):
    sheet = load_workbook(REFERENCE / 'ziegler_springer.xlsx', read_only=True, data_only=True)['Contrasts']
    rows = iter(sheet.values)
    assert next(rows) == ('Accession', 'Pvalue', 'Log2FC', 'ShortName', 'fdr', 'Region', 'SubRegion')
    regions = defaultdict(dict)
    for accession, p, lfc, gene, fdr, region, subregion in rows:
        if not gene or not isinstance(lfc, (float, int)) or not np.isfinite(lfc):
            continue
        table = regions[region, subregion]
        assert gene not in table
        table[gene] = (lfc, p, fdr, accession)
    assert set(regions) == {(x, y) for x in ('dHC', 'vHC') for y in ('CA1', 'CA3', 'DG')}
    results, items = [], []
    for (region, subregion), data in sorted(regions.items()):
        for label, genes in [('fixed_155', fixed), ('shared_15', core)]:
            matched = sorted(genes & data.keys())
            a = np.array([data[g][0] for g in matched])
            b = np.array([v[0] for name, v in data.items() if name not in genes])
            assert len(matched) > 0
            b.sort()
            lower = np.searchsorted(b, a, side='left')
            upper = np.searchsorted(b, a, side='right')
            results.append(dict(region=region, subregion=subregion, set=label, genes=len(genes), covered=len(matched),
                                coverage_passed=len(matched) >= max(10, np.ceil(0.7 * len(genes))),
                                background=len(data), mean_log2fc=a.mean(), median_log2fc=np.median(a),
                                positive=sum(a > 0), negative=sum(a < 0),
                                competitive_rank_auc=((lower+upper)/2).mean()/len(b)))
        items.extend(dict(region=region, subregion=subregion, gene=g, shared_15=g in core, log2fc=data[g][0],
                          reported_p=data[g][1], reported_fdr=data[g][2], accession=data[g][3])
                     for g in sorted(fixed & data.keys()))
    export('acute_published_contrast_summary.tsv', results)
    export('acute_published_contrast_members.tsv', items)


if __name__ == '__main__':
    genes = read_tsv(HERE.parent / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv')
    fixed = {g['gene_symbol'] for g in genes}
    core = {g['gene_symbol'] for g in genes if g['n_leading_edge'] == g['n_stable_positive'] == '4'}
    assert (len(fixed), len(core)) == (155, 15)
    mapping = {r['UNIPROT']: r['gene_symbol'] for r in read_tsv(DATA / 'fixed_sets_uniprot.tsv')}
    huang(fixed, core, mapping)
    acute_contrasts(fixed, core)
