"""Track program similarity across fits independently of condition effects."""
import numpy as np

from input_data import LINEAGES, RESULT, save_rows, table


def similarity(a, b, genes):
    # Score correlation over the union of leading genes in the two programs.
    l = genes[np.argsort(-a[genes])[:200]]
    r = genes[np.argsort(-b[genes])[:200]]
    top = np.union1d(l, r)
    return float(np.corrcoef(a[top], b[top])[0, 1]), len(np.intersect1d(l, r))


def main():
    effects = table(RESULT/'program_effects.tsv')
    lookup = {(r['lineage'], r['scenario'], int(r['k']), int(r['program'])): r for r in effects}
    primary = {r['lineage']: int(r['k']) for r in effects if r['selected'] == 'True'}
    selected = [r for r in effects if r['selected'] == 'True' and float(r['fixed_q']) < .10]
    fits = {g: [(f, np.load(str(f))) for f in sorted(RESULT.glob('nmf_'+g+'_*.npz'))] for g in LINEAGES}
    records = []
    for probe in selected:
        g, k, p = probe['lineage'], int(probe['k']), int(probe['program'])
        fitted = next(z for f,z in fits[g] if f.stem.endswith('balanced_'+str(k)))
        anchor = fitted['weights'][p-1]
        for other, runs in fits.items():
            for f, z in runs:
                scenario, rank = f.stem[len('nmf_'+other+'_'):].rsplit('_', 1)
                rank = int(rank)
                if (other == g and scenario == 'balanced' and rank == k) or (
                        other != g and (scenario != 'balanced' or rank != primary[other])):
                    continue
                genes = np.intersect1d(fitted['viable'], z['viable'])
                best = max(((*similarity(anchor, w, genes), i+1) for i,w in enumerate(z['weights'])),
                           key=lambda res: res[0])
                corr, overlap, j = best
                effect = lookup[other, scenario, rank, j]
                records.append((g,k,p,other,scenario,rank,j,corr,overlap,effect['fixed_p'],effect['beta'],
                                effect['ci_low'],effect['ci_high'],effect['p']))
    save_rows('program_similarity.tsv', ('anchor_lineage','anchor_k','anchor_program','lineage','scenario','k',
              'closest_program','top_gene_r','top200_overlap','matched_fixed_p','matched_beta','matched_ci_low',
              'matched_ci_high','matched_p'), records)


if __name__ == '__main__':
    main()
