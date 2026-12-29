"""Read the checked, integer UMI matrix and attach the reviewed nucleus metadata."""
import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULT = HERE / 'data'
LINEAGES = {
    'astrocytes': (2,),
    'mature_oligodendrocytes': (5,),
    'excitatory_neurons': (3, 7, 9, 10, 13, 19),
    'neurons_subtype_unresolved': (1, 6),
}


def table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(str(path), 'rt', encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def save_rows(name, header, records):
    path = RESULT / name
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(records)


def load_counts():
    meta = table(ROOT / '02_celltype_qc/data/nuclei_reviewed.tsv.gz')
    samples = table(ROOT / '01_data_prep/data/samples.tsv')
    with h5py.File(str(ROOT / '01_data_prep/data/counts.h5'), 'r') as handle:
        m = handle['matrix']
        ids = np.array([v.decode() for v in m['features/id'][:]])
        names = np.array([v.decode() for v in m['features/name'][:]])
        assert [r['barcode'] for r in meta] == [v.decode() for v in m['barcodes'][:]]
        x = csc_matrix((m['data'][:], m['indices'][:], m['indptr'][:]), shape=tuple(m['shape'][:])).T
    assert x.shape == (50127, 32285) and len(set(ids)) == len(ids)
    assert np.array_equal(np.asarray(x.sum(axis=1)).ravel(), [int(r['umi_count_original']) for r in meta])
    return x, meta, samples, ids, names


def export_query():
    from anndata import AnnData
    import pandas as pd

    x, meta, _, ids, names = load_counts()
    obs = pd.DataFrame(meta).set_index('barcode')
    var = pd.DataFrame({'gene_symbol': names}, index=ids)
    query = AnnData(X=x, obs=obs, var=var)
    query.write_h5ad(RESULT / 'allen_query.h5ad')
    pilot = obs.groupby('sample_id', sort=True).sample(n=100, random_state=5917).index
    query[pilot].copy().write_h5ad(RESULT / 'allen_pilot.h5ad')


if __name__ == '__main__':
    export_query()
