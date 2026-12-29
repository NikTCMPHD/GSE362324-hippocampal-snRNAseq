"""Bootstrap correlations against the locally verified subset of Allen centroids."""
from collections import Counter
import csv
import gzip

import numpy as np

from input_data import LINEAGES, RESULT, ROOT, load_counts, save_rows, table


def compare_centroids(expression, centroids, selected):
    q = expression[:, selected]
    r = centroids[:, selected]
    q = q - q.mean(axis=1, keepdims=True)
    r = r - r.mean(axis=1, keepdims=True)
    q /= np.maximum(np.linalg.norm(q, axis=1, keepdims=True), 1e-10)
    r /= np.maximum(np.linalg.norm(r, axis=1, keepdims=True), 1e-10)
    return q.dot(r.T)


def map_nuclei(x, ids, types):
    ref_positions = {v: i for i, v in enumerate(types['genes'])}
    labels = sorted(set(types['subclass']))
    common = [(i, ref_positions[v]) for i, v in enumerate(ids) if v in ref_positions]
    c = np.asarray(common).T
    centroids = np.stack([types['centroids'][types['subclass'] == label].mean(axis=0)[c[1]]
                          for label in labels])
    abundance = np.asarray((x[:, c[0]] > 0).sum(axis=0)).ravel()
    fixed = {r['feature_id'] for r in table(ROOT/'07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv')}
    use = (abundance >= 30) & np.array([ids[i] not in fixed for i in c[0]])
    contrasts = centroids - np.median(centroids, axis=0)
    contrasts[:, ~use] = -np.inf
    markers = np.unique(np.argsort(-contrasts, axis=1)[:, :30])
    centroids = centroids[:, markers].astype(np.float32)
    total = np.asarray(x.sum(axis=1)).ravel()
    expression = np.log2(1.0 + x[:, c[0][markers]].multiply((1e6/total)[:, None]).toarray()).astype(np.float32)
    rng = np.random.RandomState(49287)
    draws = [np.sort(rng.choice(len(markers), round(len(markers)*.70), replace=False)) for _ in range(100)]
    votes = np.zeros((len(expression), len(labels)), dtype=np.int16)
    grid = np.arange(len(expression))
    for sub in draws:
        best = compare_centroids(expression, centroids, sub).argmax(axis=1)
        votes[grid, best] += 1
    ranked = np.argsort(-votes, axis=1)
    best, runner = ranked[:, 0], ranked[:, 1]
    values = votes[grid, best] / len(draws)
    other = votes[grid, runner] / len(draws)
    score = compare_centroids(expression, centroids, np.arange(len(markers)))[grid, best]
    print('mapped', len(expression), 'nuclei with', len(markers), 'markers', flush=True)
    return np.asarray(labels)[best], values, np.asarray(labels)[runner], other, score


def main():
    x, meta, samples, ids, _ = load_counts()
    refs = np.load(str(RESULT/'allen_reference_subset.npz'))
    labels, support, runner, second_support, cor = map_nuclei(x, ids, refs)
    sample = np.array([r['sample_id'] for r in meta])
    cluster = np.array([int(r['cluster_20221202']) for r in meta])
    with gzip.open(str(RESULT/'allen_atlas_assignments.tsv.gz'), 'wt', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(('barcode','sample','original_cluster','subclass','bootstrap_support','runner_up','runner_up_support','correlation'))
        w.writerows((r['barcode'], s, c, label, p, alt, q, corr) for r,s,c,label,p,alt,q,corr in
                    zip(meta, sample, cluster, labels, support, runner, second_support, cor))
    rows, pbmeta, pseudobulk = [], [], []
    for threshold in (.70, .80, .90):
        accepted = support >= threshold
        for lineage, clusters in LINEAGES.items():
            group = np.isin(cluster, clusters)
            for s in samples:
                idx = group & (sample == s['sample_id'])
                by_label = Counter(labels[idx & accepted])
                rows.extend((threshold, lineage, s['sample_id'], int(idx.sum()), label, n)
                            for label,n in by_label.most_common())
                rows.append((threshold,lineage,s['sample_id'],int(idx.sum()),'below_cutoff',int((idx & ~accepted).sum())))
        for label in sorted(set(labels)):
            idx = accepted & (labels == label)
            grouped = [idx & (sample == s['sample_id']) for s in samples]
            if min(mask.sum() for mask in grouped) < 50:
                continue
            for s, mask in zip(samples, grouped):
                name = 'PB{}'.format(len(pbmeta))
                pbmeta.append((name,threshold,label,s['sample_id'],s['condition'],s['batch'],int(mask.sum())))
                pseudobulk.append(np.asarray(x[mask].sum(axis=0)).ravel())
    save_rows('allen_mapping_by_sample.tsv', ('threshold','original_lineage','sample','total','subclass','nuclei'), rows)
    save_rows('allen_pseudobulk_libraries.tsv', ('library','threshold','subclass','sample','condition','batch','nuclei'), pbmeta)
    with gzip.open(str(RESULT/'allen_pseudobulk_counts.tsv.gz'), 'wt', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['gene_id']+[r[0] for r in pbmeta])
        w.writerows(zip(ids, *pseudobulk))


if __name__ == '__main__':
    main()
