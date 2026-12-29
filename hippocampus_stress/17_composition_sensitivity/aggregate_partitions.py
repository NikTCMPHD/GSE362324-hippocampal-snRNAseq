"""Aggregate each mouse's retained nuclei at the three prespecified resolutions."""

import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT / '07_protein_folding_scope'))
from aggregate_lineages import GROUPS, read_table, write_table


def atlas_partitions(record, atlas):
    cluster = int(record['cluster_20221202'])
    annotation = atlas['subclass'] if float(atlas['bootstrap_support']) >= 0.8 else ''
    if cluster in GROUPS['excitatory_neurons']:
        label = {'016 CA1-ProS Glut': 'CA1_ProS', '017 CA3 Glut': 'CA3'}.get(annotation, 'other_excitatory')
        return 'within_excitatory', label
    if cluster in GROUPS['neurons_subtype_unresolved']:
        label = 'DG' if annotation == '037 DG Glut' else 'other_unresolved'
        return 'within_unresolved', label
    return None


def run():
    source = PROJECT / '01_data_prep/data'
    samples = read_table(source / 'samples.tsv')
    metadata = read_table(PROJECT / '02_celltype_qc/data/nuclei_reviewed.tsv.gz')
    atlas = {r['barcode']: r for r in read_table(PROJECT / '09_atlas_programs/data/allen_atlas_assignments.tsv.gz')}
    broad = {cluster: name for name, clusters in GROUPS.items() for cluster in clusters}
    rows = [(d['sample_id'], broad.get(int(d['cluster_20221202']), 'other_retained'),
             atlas_partitions(d, atlas[d['barcode']])) for d in metadata]
    sample_info = {d['sample_id']: d for d in samples}
    broad_keys = [('all_retained', group, sid) for group in [*GROUPS, 'other_retained'] for sid in sample_info]
    core_keys = sorted({(*subtype, sid) for sid, _, subtype in rows if subtype})
    keys = broad_keys + core_keys
    positions = {key: i for i, key in enumerate(keys)}
    all_idx = np.array([positions[('all_retained', broad_name, sid)] for sid, broad_name, _ in rows])
    sub_idx = np.array([positions[(*subtype, sid)] if subtype else -1 for sid, _, subtype in rows])
    uses = (all_idx, sub_idx)
    expected_cells = sum(np.bincount(labels + 1, minlength=len(keys) + 1)[1:] for labels in uses)
    umis = np.array([int(d['umi_count_original']) for d in metadata])
    expected_umis = sum(np.bincount(labels + 1, weights=umis, minlength=len(keys) + 1)[1:] for labels in uses)

    output = HERE / 'data'
    output.mkdir(exist_ok=True)
    with h5py.File(str(source / 'counts.h5'), 'r') as handle:
        matrix = handle['matrix']
        assert [r['barcode'] for r in metadata] == [x.decode() for x in matrix['barcodes'][:]]
        features = [v.decode() for v in matrix['features/id'][:]]
        counts = np.zeros((len(features), len(keys)), dtype=np.int64)
        pointers = matrix['indptr'][:]
        for first in range(0, len(metadata), 2048):
            stop = min(first + 2048, len(metadata))
            raw_start, raw_stop = pointers[first], pointers[stop]
            block = csc_matrix((matrix['data'][raw_start:raw_stop], matrix['indices'][raw_start:raw_stop],
                                pointers[first:stop + 1] - raw_start), shape=(len(features), stop - first))
            for membership in uses:
                labels = membership[first:stop]
                for position in set(labels) - {-1}:
                    counts[:, position] += np.asarray(block[:, labels == position].sum(axis=1, dtype=np.int64)).ravel()
    assert np.array_equal(counts.sum(axis=0), expected_umis)
    assert expected_cells[:len(broad_keys)].sum() == 50127
    for resolution, broad_name in [('within_excitatory', 'excitatory_neurons'),
                                   ('within_unresolved', 'neurons_subtype_unresolved')]:
        for sid in sample_info:
            subtype_columns = [i for i, key in enumerate(keys) if key[0] == resolution and key[2] == sid]
            lineage_column = positions[('all_retained', broad_name, sid)]
            assert np.array_equal(counts[:, subtype_columns].sum(axis=1), counts[:, lineage_column])
    headers = ['PB{}'.format(i) for i in range(len(keys))]
    write_table(output / 'partition_counts.tsv.gz', ['feature_id', *headers],
                ((gene, *row) for gene, row in zip(features, counts)))
    write_table(output / 'partition_libraries.tsv',
                ['library', 'resolution', 'stratum', 'sample', 'condition', 'batch', 'nuclei', 'umi'],
                ((lib, resolution, stratum, sid, sample_info[sid]['condition'], sample_info[sid]['batch'],
                  n, int(umi)) for lib, (resolution, stratum, sid), n, umi
                 in zip(headers, keys, expected_cells, expected_umis)))


if __name__ == '__main__':
    run()
