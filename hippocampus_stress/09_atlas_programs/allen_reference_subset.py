"""Read a targeted subset of the official Allen expression centroids by byte range."""
import csv
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

from input_data import HERE, RESULT, save_rows


REF = HERE / 'reference'
URL = ('https://allen-brain-cell-atlas.s3.amazonaws.com/mapmycells/WMB-10X/20240831/'
       'precomputed_stats_ABC_revision_230821.h5')
FILE_LENGTH = 1376366584
# Relevant hippocampal neurons plus major alternative neuronal and non-neuronal assignments.
SUBCLASSES = {16, 17, 23, 25, 31, 33, 37, 46, 48, 49, 50, 51, 52, 53, 56,
              19, 21, 24, 318, 319, 320, 321, 323, 326, 327, 333, 334}


def dictionaries(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def fetch_row(spec):
    alias, row, offset, length = spec
    dest = REF / ('allen_row_{}.bin'.format(row))
    headers = dest.with_suffix('.headers')
    pattern = 'bytes {}-{}/{}'.format(offset, offset+length-1, FILE_LENGTH)
    if not (dest.exists() and dest.stat().st_size == length and headers.exists() and
            pattern in headers.read_text(encoding='utf-8', errors='replace')):
        subprocess.run(['curl.exe', '-LfsS', '--max-time', '25', '--retry', '1', '-D', str(headers),
                        '--range', '{}-{}'.format(offset, offset+length-1), '-o', str(dest),
                        URL + '?row={}'.format(row)], check=True)
    assert dest.stat().st_size == length and pattern in headers.read_text(encoding='utf-8', errors='replace')
    return alias, np.fromfile(str(dest), dtype='<f8')


def main():
    clusters = {r['cluster_alias']: r for r in dictionaries(REF/'allen_cluster.csv')}
    taxon = dictionaries(REF/'allen_taxonomy.csv')
    choices = []
    for code in sorted(SUBCLASSES):
        group = [r for r in taxon if r['subclass'].split(' ')[0] == '{:03d}'.format(code) and
                 r['cluster_alias'] in clusters]
        # One large cluster per supertype first, then additional clusters for large subclasses.
        group.sort(key=lambda r: -int(clusters[r['cluster_alias']]['number_of_cells']))
        seen = set()
        unique = []
        for r in group:
            if r['supertype'] not in seen:
                unique.append(r)
                seen.add(r['supertype'])
        choices.extend((unique+[r for r in group if r not in unique])[:3])
    with tempfile.TemporaryDirectory() as work:
        staged = HERE / 'runtime' / 'reference_index.h5'
        with staged.open('wb') as output:
            output.write((REF/'stats.header').read_bytes())
            for start, size in [(1374567000,900516), (1375467516,899068)]:
                chunk = (REF/('stats.tail.{}'.format(start))).read_bytes()
                assert len(chunk) == size
                output.seek(start)
                output.write(chunk)
        with h5py.File(str(staged), 'r') as f:
            mapping = json.loads(f['cluster_to_row'][()])
            genes = json.loads(f['col_names'][()])
            tree = json.loads(f['taxonomy_tree'][()])
            by_alias = {v['alias']: (k, v['name']) for k,v in tree['name_mapper']['CCN20230722_CLUS'].items()}
            counts = f['n_cells'][:]
            offset = f['sum'].id.get_offset()
            ncol = f['sum'].shape[1]
            assert ncol == len(genes) == 32285 and f['sum'].chunks is None
        staged.unlink()
    refs = []
    for r in choices:
        alias = r['cluster_alias']
        match = by_alias.get(alias)
        if not match or match[0] not in mapping or match[1] != r['cluster']:
            continue
        row = mapping[match[0]]
        assert counts[row] > 0
        refs.append((r, row, counts[row]))
    if not refs:
        raise ValueError('No official cluster labels matched the reference centroid rows')
    jobs = [(r['cluster_alias'], row, offset+ncol*8*row, ncol*8) for r, row, _ in refs]
    with ThreadPoolExecutor(max_workers=12) as pool:
        arrays = dict(pool.map(fetch_row, jobs))
    matrix = np.stack([arrays[r['cluster_alias']] / n for r, _, n in refs])
    assert np.isfinite(matrix).all() and (matrix >= 0).all()
    np.savez_compressed(str(RESULT/'allen_reference_subset.npz'), genes=genes, centroids=matrix,
                        aliases=[r['cluster_alias'] for r, _, _ in refs],
                        subclass=[r['subclass'] for r, _, _ in refs])
    save_rows('allen_reference_clusters.tsv', ('alias','subclass','supertype','cluster','n_reference_cells'),
              ((r['cluster_alias'], r['subclass'], r['supertype'], r['cluster'], n) for r, _, n in refs))
    print(matrix.shape, 'verified reference centroids', flush=True)


if __name__ == '__main__':
    main()
