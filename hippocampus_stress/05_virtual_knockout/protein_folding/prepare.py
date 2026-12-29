"""Freeze raw CUMS inputs for the two-lineage protein folding virtual knockouts."""

from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.sparse import csc_matrix, hstack


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from prepare_network import read_tsv, write_tsv


PROJECT = HERE.parent.parent
SAMPLES = ('M1', 'M2', 'M3')
LINEAGES = ('astrocyte_primary', 'mature_oligodendrocyte_comparator')
TARGETS = {'ENSMUSG00000024222': 'Fkbp5', 'ENSMUSG00000026864': 'Hspa5'}


def load_counts(meta, masks):
    blocks = [[] for _ in masks]
    with h5py.File(str(PROJECT / '01_data_prep/data/counts.h5'), 'r') as handle:
        matrix = handle['matrix']
        assert [r['barcode'] for r in meta] == [b.decode() for b in matrix['barcodes'][:]]
        feature_ids = np.asarray([b.decode() for b in matrix['features/id'][:]])
        symbols = np.asarray([b.decode() for b in matrix['features/name'][:]])
        pointers = matrix['indptr'][:]
        for start in range(0, len(meta), 2048):
            stop = min(start + 2048, len(meta))
            selected = [mask[start:stop] for mask in masks]
            if not any(mask.any() for mask in selected):
                continue
            left, right = pointers[start], pointers[stop]
            block = csc_matrix((matrix['data'][left:right], matrix['indices'][left:right],
                                pointers[start:stop + 1] - left), shape=(len(feature_ids), stop - start))
            for matrices, mask in zip(blocks, selected):
                if mask.any():
                    matrices.append(block[:, mask])
    return feature_ids, symbols, [hstack(matrices, format='csc') for matrices in blocks]


def sample_profiles(counts, nuclei):
    samples = np.asarray([r['sample_id'] for r in nuclei])
    umi = np.asarray([int(r['umi_count_original']) for r in nuclei])
    assert np.array_equal(np.asarray(counts.sum(axis=0)).ravel(), umi)
    detection, cpm, variance, positive, sizes = [], [], [], [], []
    for sample in SAMPLES:
        mask = samples == sample
        subset = counts[:, mask]
        assert subset.shape[1] >= 250
        n_positive = np.diff(subset.tocsr().indptr)
        scaled = subset.multiply(10000.0 / umi[mask]).tocsc()
        cpm.append(np.asarray(scaled.mean(axis=1)).ravel() * 100)
        scaled.data = np.log1p(scaled.data)
        means = np.asarray(scaled.mean(axis=1)).ravel()
        variance.append(np.asarray(scaled.power(2).mean(axis=1)).ravel() - means ** 2)
        detection.append(n_positive / mask.sum())
        positive.append(n_positive)
        sizes.append(mask.sum())
    return tuple(np.asarray(values) for values in (detection, cpm, variance, positive, sizes))


def write_lineage(lineage, features, profiles, counts, nuclei, frozen, module):
    ids, symbols = features
    detection, cpm, variances, positives, sizes = profiles
    average_detection, average_cpm, variance = (data.mean(axis=0) for data in (detection, cpm, variances))
    is_target = np.isin(ids, list(TARGETS))
    excluded = np.asarray([s.lower().startswith(('mt-', 'rpl', 'rps', 'hba-', 'hbb-')) for s in symbols])
    pool = np.flatnonzero((average_detection >= .05) & (detection.min(axis=0) >= .01)
                          & ~frozen & ~is_target & ~excluded)
    reserve = np.zeros(len(ids), dtype=bool)
    for index in np.flatnonzero(is_target):
        delta_cpm = abs(np.log2(average_cpm[pool] / average_cpm[index]))
        delta_detection = abs(average_detection[pool] - average_detection[index])
        eligible = (delta_cpm <= 1.5) & (delta_detection <= .12)
        distance = (delta_cpm[eligible] / 1.5) ** 2 + (delta_detection[eligible] / .12) ** 2
        refs = pool[eligible]
        assert len(refs) >= 19
        reserve[refs[np.lexsort((ids[refs], distance))[:120]]] = True
    network = module | is_target | reserve
    remaining = pool[~network[pool]]
    order = np.lexsort((ids[remaining], -variance[remaining]))
    network[remaining[order[:800 - network.sum()]]] = True
    selected = np.flatnonzero(network)
    assert len(selected) == 800 and not np.any(network & frozen & ~module & ~is_target)
    output = HERE / 'data' / lineage
    output.mkdir(exist_ok=True, parents=True)
    write_tsv(output / 'network_features.tsv',
              ['feature_id', 'gene_symbol', 'in_module', 'in_network', 'target', 'reference_reserve'],
              ((ids[i], symbols[i], int(module[i]), 1, int(is_target[i]), int(reserve[i])) for i in selected))
    write_tsv(output / 'network_nuclei.tsv', ['barcode', 'sample_id', 'total_umi'],
              ((r['barcode'], r['sample_id'], r['umi_count_original']) for r in nuclei))
    write_tsv(output / 'expression_profiles.tsv', ['sample_id', 'feature_id', 'gene_symbol', 'nuclei',
              'n_detected', 'detected_fraction', 'mean_cpm'],
              ((sample, ids[i], symbols[i], sizes[j], positives[j, i], detection[j, i], cpm[j, i])
               for j, sample in enumerate(SAMPLES) for i in selected))
    with h5py.File(str(output / 'network_counts.h5'), 'w') as handle:
        handle.create_dataset('counts_nuclei_by_genes', data=counts[selected, :].toarray().T, compression='gzip')
        handle.create_dataset('feature_ids', data=np.asarray([ids[i].encode() for i in selected]))
        handle.create_dataset('barcodes', data=np.asarray([r['barcode'].encode() for r in nuclei]))
    print('{}: {} nuclei, {} network nodes, {} module nodes'.format(lineage, len(nuclei), len(selected), module.sum()))


def main():
    meta = read_tsv(PROJECT / '02_celltype_qc/data/nuclei_reviewed.tsv.gz')
    members = read_tsv(PROJECT / '04_external_validation/data/shared_glial_pathway_membership.tsv')
    frozen_ids = {r['feature_id'] for r in members if r['set'] == 'protein_folding'
                  and r['scale'] == 'common_gene_z_score' and r['used'] == 'TRUE'}
    assert len(frozen_ids) == 155 and set(TARGETS) <= frozen_ids
    masks = [np.asarray([r['analysis_set'] == lineage and r['sample_id'] in SAMPLES for r in meta])
             for lineage in LINEAGES]
    nuclei = [[r for r, keep in zip(meta, mask) if keep] for mask in masks]
    ids, symbols, counts = load_counts(meta, masks)
    assert all(list(symbols[ids == key]) == [value] for key, value in TARGETS.items())
    profiles = [sample_profiles(matrix, rows) for matrix, rows in zip(counts, nuclei)]
    frozen = np.isin(ids, list(frozen_ids))
    module = frozen & ~np.isin(ids, list(TARGETS))
    for detection, _, _, _, _ in profiles:
        module &= (detection.min(axis=0) > 0) & (detection.mean(axis=0) >= .01)
    assert module.sum() == 134
    for lineage, profile, matrix, rows in zip(LINEAGES, profiles, counts, nuclei):
        write_lineage(lineage, (ids, symbols), profile, matrix, rows, frozen, module)
    write_tsv(HERE / 'data/locked_module.tsv', ['feature_id', 'gene_symbol'],
              ((gene_id, symbol) for gene_id, symbol in zip(ids[module], symbols[module])))
    runs = [r for r in read_tsv(HERE.parent / 'runs.tsv') if r['scenario'] not in ('pilot', 'control')]
    write_tsv(HERE / 'runs.tsv', list(runs[0]),
              ((r['run_id'], r['scenario'], r['seed'], r['samples'], r['nuclei_per_sample'], 'Fkbp5,Hspa5') for r in runs))


if __name__ == '__main__':
    main()
