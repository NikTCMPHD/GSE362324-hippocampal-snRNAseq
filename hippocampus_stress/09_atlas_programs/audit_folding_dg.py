"""Audit the protein-folding gene sets and reaggregate the original DG candidate cluster."""
import csv
import gzip

import numpy as np

from input_data import RESULT, ROOT, load_counts, save_rows, table


def audit_gene_sets():
    prior = ROOT / '04_external_validation/data/shared_glial_pathway_membership.tsv'
    later = ROOT / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv'
    annotated = [r for r in table(prior) if r['set'] == 'protein_folding' and r['scale'] == 'common_gene_z_score']
    fixed = {r['feature_id'] for r in annotated if r['used'] == 'TRUE'}
    evidence = {r['feature_id']: r for r in table(later)}
    assert len(annotated) == len({r['feature_id'] for r in annotated}) == 182
    assert len(fixed) == 155 and fixed == set(evidence)
    records = []
    for row in annotated:
        gene = row['feature_id']
        result = evidence.get(gene, {})
        leading = result.get('n_leading_edge', '')
        stable = result.get('n_stable_positive', '')
        records.append((gene, result.get('gene_symbol', ''), gene in fixed, leading, stable,
                        leading == '4' and stable == '4'))
    assert sum(r[-1] for r in records) == 15
    save_rows('protein_folding_selection_audit.tsv', ('gene_id', 'symbol_in_fixed_set', 'fixed_155',
              'n_lineages_leading_edge', 'n_lineages_consistently_positive', 'shared_15'), records)


def aggregate_dg_comparison():
    x, meta, samples, ids, _ = load_counts()
    mapped = table(RESULT / 'allen_atlas_assignments.tsv.gz')
    assert [r['barcode'] for r in mapped] == [r['barcode'] for r in meta]
    assert [r['sample'] for r in mapped] == [r['sample_id'] for r in meta]
    original = np.array([r['cluster_20221202'] == '1' for r in meta])
    allen = np.array([r['subclass'] == '037 DG Glut' and float(r['bootstrap_support']) >= .80 for r in mapped])
    assert (original.sum(), allen.sum(), (original & allen).sum()) == (11425, 13653, 11414)
    sample_id = np.array([r['sample_id'] for r in meta])
    previous_meta = table(RESULT / 'allen_pseudobulk_libraries.tsv')
    previous_counts = table(RESULT / 'allen_pseudobulk_counts.tsv.gz')
    previous_dg = {r['sample']: r for r in previous_meta if r['threshold'] == '0.8' and r['subclass'] == '037 DG Glut'}
    assert len(previous_dg) == 6 and list(ids) == [r['gene_id'] for r in previous_counts]
    counts, libraries = [], []
    for label, group in [('original_cluster_1', original), ('allen_dg_glut_0.80', allen)]:
        for sample in samples:
            sid = sample['sample_id']
            keep = group & (sample_id == sid)
            values = np.asarray(x[keep].sum(axis=0, dtype=np.int64)).ravel()
            if label == 'allen_dg_glut_0.80':
                prior = previous_dg[sid]
                assert keep.sum() == int(prior['nuclei'])
                assert np.array_equal(values, [int(r[prior['library']]) for r in previous_counts])
            counts.append(values)
            libraries.append(('{}_{}'.format(label, sid), label, sid, sample['condition'], sample['batch'],
                              int(keep.sum()), int(values.sum())))
    save_rows('dg_annotation_comparison_libraries.tsv', ('library', 'annotation', 'sample', 'condition', 'batch',
              'nuclei', 'total_umi'), libraries)
    with gzip.open(str(RESULT / 'dg_annotation_comparison_counts.tsv.gz'), 'wt', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['gene_id'] + [r[0] for r in libraries])
        writer.writerows(zip(ids, *counts))


if __name__ == '__main__':
    audit_gene_sets()
    aggregate_dg_comparison()
