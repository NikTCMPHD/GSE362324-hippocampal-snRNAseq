"""Consensus NMF on equal-sized samples within each reviewed lineage."""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist
from sklearn.decomposition import non_negative_factorization
from sklearn.metrics import silhouette_score

from input_data import LINEAGES, RESULT, ROOT, load_counts, save_rows, table


def scale_counts(counts, genes):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    return counts[:, genes].multiply((10000.0 / totals)[:, None]).tocsr().astype(np.float32)


def detect_and_variance(x):
    mean = np.asarray(x.mean(axis=0)).ravel()
    variance = np.asarray(x.power(2).mean(axis=0)).ravel() - mean ** 2
    return mean, np.maximum(variance, 0)


def program_fit(counts, train, k_values, repeats, seed):
    x = scale_counts(counts, slice(None))
    mean, variance = detect_and_variance(x[train])
    detection = np.asarray((x[train] > 0).sum(axis=0)).ravel()
    viable = np.flatnonzero((detection >= 10) & (variance > 0))
    order = np.argsort((variance / np.maximum(mean, 0.01))[viable], kind='mergesort')
    hv = viable[order[-2000:]]
    norm = x[:, hv].multiply(1 / np.sqrt(variance[hv])).tocsr()
    selected = norm[train]
    results = []
    for k in k_values:
        spectra = []
        for i in range(repeats):
            _, h, _ = non_negative_factorization(selected, n_components=k, init='random',
                                                random_state=seed + 7919*k + i, max_iter=150, tol=0.001)
            norms = np.linalg.norm(h, axis=1)
            spectra.extend(h[norms > 0] / norms[norms > 0, None])
        spectra = np.asarray(spectra)
        d = pdist(spectra, metric='euclidean')
        clusters = fcluster(linkage(d, method='average'), k, criterion='maxclust')
        if np.unique(clusters).size != k:
            continue
        stability = silhouette_score(spectra, clusters)
        basis = np.stack([np.median(spectra[clusters == c], axis=0) for c in range(1, k+1)])
        basis /= np.maximum(basis.sum(axis=1, keepdims=True), 1e-8)
        usage, _, _ = non_negative_factorization(norm.astype(np.float64), H=basis.astype(np.float64), n_components=k,
                                                 init='custom', update_H=False, max_iter=200, tol=0.0001)
        fitted = usage[train]
        gram = basis.dot(basis.T)
        rss = selected.power(2).sum() - 2*np.sum(fitted * selected.dot(basis.T)) + np.sum(fitted.dot(gram) * fitted)
        error = rss / max(selected.power(2).sum(), 1e-8)
        usage = usage / np.maximum(usage.sum(axis=1, keepdims=True), 1e-8)
        fitted = usage[train].astype(np.float64)
        expression = x[train].T.dot(fitted).T
        weights = np.linalg.pinv(fitted.T.dot(fitted)).dot(expression)
        weights /= np.maximum(np.sqrt(variance), 0.01)
        sizes = np.bincount(clusters)[1:]
        results.append((k, stability, error, sizes, usage, weights, viable))
    return results


def analyze_lineage(args):
    lineage, repeats, scenarios, primary_only = args
    x, meta, samples, ids, _ = load_counts()
    keep = [i for i, r in enumerate(meta) if int(r['cluster_20221202']) in LINEAGES[lineage]]
    groups = np.array([meta[i]['sample_id'] for i in keep])
    names = [r['sample_id'] for r in samples]
    buckets = [np.flatnonzero(groups == name) for name in names]
    n_balanced = min(map(len, buckets))
    counts = x[keep]
    k_values = (4, 6, 8, 10)
    if primary_only:
        fits = [np.load(str(RESULT / ('nmf_{}_balanced_{}.npz'.format(lineage, k)))) for k in k_values]
        best = select_primary(fits)
        k_values = (best['weights'].shape[0],)
    for scenario in scenarios:
        seed = 5743 if scenario == 'balanced' else 41269
        omitted = scenario[5:] if scenario.startswith('omit_') else None
        rng = np.random.RandomState(seed)
        train = np.sort(np.concatenate([idx if scenario == 'all' else rng.choice(idx, n_balanced, replace=False)
                                       for name, idx in zip(names, buckets) if name != omitted]))
        for k, stability, error, sizes, usage, weights, viable in program_fit(counts, train, k_values, repeats, seed):
            profiles = np.stack([usage[idx].mean(axis=0) for idx in buckets])
            np.savez_compressed(str(RESULT / ('nmf_{}_{}_{}.npz'.format(lineage, scenario, k))),
                                ids=ids, samples=names, profiles=profiles, weights=weights, viable=viable,
                                stability=stability, error=error, cluster_sizes=sizes,
                                nuclei_used=len(train), repeats=repeats)
            print(lineage, scenario, k, round(stability, 3), round(error, 4), flush=True)


def select_primary(fits):
    eligible = [z for z in fits if min(z['cluster_sizes']) >= int(z['repeats'])/2] or fits
    best = max(float(z['stability']) for z in eligible)
    return min([z for z in eligible if float(z['stability']) >= best-0.025], key=lambda z: float(z['error']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--repeats', type=int, default=100)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--scenarios', nargs='+', default=['balanced'])
    parser.add_argument('--primary-only', action='store_true')
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(analyze_lineage, [(label, args.repeats, args.scenarios, args.primary_only) for label in LINEAGES]))
