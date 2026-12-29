"""Summarize program stability, fixed-set enrichment, and library-level effects."""
import numpy as np
from scipy.stats import rankdata, t
from statsmodels.stats.multitest import multipletests

from input_data import LINEAGES, RESULT, ROOT, load_counts, save_rows, table
from run_programs import scale_counts, detect_and_variance, select_primary


def fit_effect(response, samples, leave=None):
    keep = np.array([r['sample_id'] != leave for r in samples])
    design = np.array([[1, int(r['batch'] == '2'), int(r['condition'] == 'CUMS')] for r in samples])[keep]
    y = response[keep]
    inverse = np.linalg.pinv(design)
    coef = inverse.dot(y)
    df = len(y) - np.linalg.matrix_rank(design)
    se = np.sqrt(np.sum((y - design.dot(coef))**2) / df * inverse.dot(inverse.T)[-1, -1])
    delta = t.ppf(.975, df) * se
    p = t.sf(abs(coef[-1]) / se, df) * 2 if se > 0 else 1.0
    return coef[-1], coef[-1]-delta, coef[-1]+delta, p


def matching(universe, members, feature, seed):
    gene = np.array(sorted(set(universe) & members), dtype=int)
    if len(gene) < 5:
        return gene, None
    # Match on expression and detection using rank-space nearest neighbors.
    controls = np.array(sorted(set(universe) - members), dtype=int)
    x = feature[controls]
    pools = [controls[np.argpartition(np.sum((x-feature[g])**2, axis=1), 59)[:60]] for g in gene]
    rng = np.random.RandomState(seed)
    return gene, np.stack([rng.choice(pool, 2000, replace=True) for pool in pools])


def enrich(scores, match):
    gene, draws = match
    if draws is None:
        return len(gene), np.nan, np.nan
    null = scores[draws].mean(axis=0)
    observed = scores[gene].mean()
    return len(gene), observed - null.mean(), (1 + (null >= observed).sum()) / (1 + len(null))


def main():
    x, meta, samples, ids, names = load_counts()
    ref = table(ROOT / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv')
    lookup = {g: i for i, g in enumerate(ids)}
    fixed = {lookup[r['feature_id']] for r in ref}
    core = {lookup[r['feature_id']] for r in ref if r['n_stable_positive'] == r['n_leading_edge'] == '4'}
    fkbp5 = lookup['ENSMUSG00000024222']
    assert len(fixed) == 155 and len(core) == 15
    fit_rows, models, per_sample, fixed_scores = [], [], [], []
    for lineage, clusters in LINEAGES.items():
        keep = [i for i, row in enumerate(meta) if int(row['cluster_20221202']) in clusters]
        counts = x[keep]
        labels = np.array([meta[i]['sample_id'] for i in keep])
        bulk = np.stack([np.asarray(counts[labels == r['sample_id']].sum(axis=0)).ravel() for r in samples])
        log_bulk = np.log1p(bulk * (1e6 / bulk.sum(axis=1, keepdims=True)))
        scale = log_bulk.std(axis=0)
        bulk_z = (log_bulk - log_bulk.mean(axis=0)) / np.where(scale > 0, scale, 1)
        normalized = scale_counts(counts, slice(None))
        abundance, _ = detect_and_variance(normalized)
        detection = np.asarray((normalized > 0).sum(axis=0)).ravel()
        feature = np.stack([rankdata(abundance), rankdata(detection)], axis=1) / len(ids)
        primary = [np.load(str(f)) for f in sorted(RESULT.glob('nmf_{}_balanced_*.npz'.format(lineage)))]
        if not primary:
            continue
        main = select_primary(primary)
        main_k = main['weights'].shape[0]
        for f in sorted(RESULT.glob('nmf_{}_*.npz'.format(lineage))):
            scenario, k = f.stem[len('nmf_'+lineage+'_'):].rsplit('_', 1)
            result = np.load(str(f))
            assert np.array_equal(ids, result['ids'])
            assert list(result['samples']) == [r['sample_id'] for r in samples]
            selected = scenario == 'balanced' and int(k) == main_k
            fit_rows.append((lineage, scenario, k, int(result['repeats']), int(result['nuclei_used']),
                             float(result['stability']), float(result['error']), min(result['cluster_sizes']), selected))
            universe = result['viable']
            fixed_match = matching(universe, fixed, feature, 3326)
            core_match = matching(universe, core, feature, 7294)
            no_fkbp5_match = matching(universe, fixed - {fkbp5}, feature, 3326)
            for index, weights in enumerate(result['weights']):
                top = universe[np.argsort(-weights[universe])[:100]]
                ranks = np.full(len(weights), np.nan)
                ranks[universe] = rankdata(weights[universe]) / len(universe)
                profile = result['profiles'][:, index]
                beta, ci_low, ci_high, p = fit_effect(profile, samples)
                loo = sum(np.sign(fit_effect(profile, samples, r['sample_id'])[0]) == np.sign(beta) for r in samples)
                a = enrich(ranks, fixed_match)
                b = enrich(ranks, core_match)
                no_fkbp5 = enrich(ranks, no_fkbp5_match)
                models.append((lineage, scenario, k, index+1, selected, *a, *b, no_fkbp5[2], beta,
                               ci_low, ci_high, p, loo, len(set(top)&fixed), len(set(top)&core),
                               ','.join(names[top[:12]])))
                for r, value in zip(samples, profile):
                    per_sample.append((lineage, scenario, k, index+1, r['sample_id'], r['condition'], r['batch'], value))
                if selected:
                    used = top[scale[top] > 0]
                    score = bulk_z[:, used].mean(axis=1)
                    b0, low0, high0, p0 = fit_effect(score, samples)
                    held = sum(np.sign(fit_effect(score, samples, r['sample_id'])[0]) == np.sign(b0) for r in samples)
                    fixed_scores.append((lineage, k, index+1, len(used), b0, low0, high0, p0, held))
    indices = [i for i, row in enumerate(models) if row[4]]
    adj = {}
    if indices:
        a = multipletests([models[i][7] for i in indices], method='fdr_bh')[1]
        b = multipletests([models[i][15] for i in indices], method='fdr_bh')[1]
        adj = dict(zip(indices, zip(a, b)))
    save_rows('program_fit_quality.tsv', ('lineage', 'scenario', 'k', 'repeats', 'training_nuclei', 'stability',
                                           'relative_rss', 'min_consensus_cluster_size', 'selected'), fit_rows)
    save_rows('program_effects.tsv', ('lineage','scenario','k','program','selected','fixed_covered','fixed_rank_delta',
              'fixed_p','core_covered','core_rank_delta','core_p','fixed_minus_Fkbp5_p','beta','ci_low','ci_high',
              'p','loo_same_direction','fixed_in_top100','core_in_top100','leading_genes','fixed_q','effect_q'),
              (row+adj.get(i, ('NA','NA')) for i, row in enumerate(models)))
    save_rows('program_library_usage.tsv', ('lineage','scenario','k','program','sample','condition','batch','usage'), per_sample)
    save_rows('program_fixed_top100_effects.tsv', ('lineage','k','program','genes_used','beta','ci_low','ci_high','p',
                                                  'loo_same_direction'), fixed_scores)


if __name__ == '__main__':
    main()
