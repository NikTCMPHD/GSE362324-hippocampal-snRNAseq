"""Build sample-by-lineage pseudobulk data for the fixed pathway comparison."""

from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.sparse import csc_matrix


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT / '03_pseudobulk'))
from aggregate_counts import read_table, write_table


# Labels come from the original marker review; only the last two groups are enriched labels.
GROUPS = {
    'astrocytes': (2,),
    'mature_oligodendrocytes': (5,),
    'excitatory_neurons': (3, 7, 9, 10, 13, 19),
    'neurons_subtype_unresolved': (1, 6),
    'oligodendrocyte_precursors': (11,),
    'microglia': (12,),
    'inhibitory_neuron_enriched': (8,),
    'endothelial_enriched': (15,),
}
EXCITATORY_CHECKS = {'excitatory_cluster_{}'.format(i): (i,) for i in (3, 7, 10)}


def main():
    first = PROJECT / '01_data_prep/data'
    second = PROJECT / '02_celltype_qc/data'
    samples = read_table(first / 'samples.tsv')
    metadata = read_table(second / 'nuclei_reviewed.tsv.gz')
    all_groups = dict(GROUPS, **EXCITATORY_CHECKS)
    keys = [(label, row['sample_id']) for label in all_groups for row in samples]
    positions = {key: i for i, key in enumerate(keys)}
    memberships = []
    for groups in (GROUPS, EXCITATORY_CHECKS):
        names = {str(cluster): label for label, clusters in groups.items() for cluster in clusters}
        assert len(names) == sum(map(len, groups.values()))
        memberships.append(np.array([positions.get((names.get(r['cluster_20221202']), r['sample_id']), -1)
                                     for r in metadata]))
    sizes = sum(np.bincount(membership + 1, minlength=len(keys) + 1)[1:] for membership in memberships)
    assert (sizes >= 50).all()
    umi = [int(r['umi_count_original']) for r in metadata]
    expected_umi = sum(np.bincount(membership + 1, umi, minlength=len(keys) + 1)[1:]
                       for membership in memberships)

    with h5py.File(str(first / 'counts.h5'), 'r') as handle:
        matrix = handle['matrix']
        assert [r['barcode'] for r in metadata] == [b.decode() for b in matrix['barcodes'][:]]
        ids = [v.decode() for v in matrix['features/id'][:]]
        counts = np.zeros((len(ids), len(keys)), dtype=np.int64)
        pointers = matrix['indptr'][:]
        for start in range(0, len(metadata), 2048):
            stop = min(start + 2048, len(metadata))
            left, right = pointers[start], pointers[stop]
            block = csc_matrix((matrix['data'][left:right], matrix['indices'][left:right],
                                pointers[start:stop + 1] - left), shape=(len(ids), stop - start))
            for membership in memberships:
                labels = membership[start:stop]
                for i in set(labels) - {-1}:
                    counts[:, i] += np.asarray(block[:, labels == i].sum(axis=1, dtype=np.int64)).ravel()

    assert np.array_equal(counts.sum(axis=0), expected_umi)
    sample_info = {r['sample_id']: r for r in samples}
    output = HERE / 'data'
    output.mkdir(exist_ok=True)
    columns = ['{}_{}'.format(*key) for key in keys]
    write_table(output / 'lineage_counts.tsv.gz', ['feature_id'] + columns,
                ((gene, *row) for gene, row in zip(ids, counts)))
    write_table(output / 'lineage_libraries.tsv', ['library_id', 'lineage', 'clusters', 'status', 'sample_id',
                                                 'condition', 'batch', 'nuclei', 'total_umi'],
                ((column, label, ','.join(map(str, all_groups[label])),
                  'subcluster' if label in EXCITATORY_CHECKS else
                  'enriched' if label.endswith('_enriched') else 'supported', sample,
                  sample_info[sample]['condition'], sample_info[sample]['batch'], size, int(total))
                 for column, (label, sample), size, total in zip(columns, keys, sizes, expected_umi)))


if __name__ == '__main__':
    main()
