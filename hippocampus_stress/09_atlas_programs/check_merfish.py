"""Check fixed gene sets against the directly measured Allen probe panel."""
import csv
from collections import Counter

from input_data import HERE, ROOT, save_rows, table


with (HERE / 'reference/merfish_gene.csv').open(encoding='utf-8', newline='') as stream:
    probes = {r['gene_identifier']: r for r in csv.DictReader(stream) if r['gene_identifier'].startswith('ENSMUSG')}
assert len(probes) == 500
fixed = table(ROOT / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv')
assert len(fixed) == 155
rows = []
for gene in fixed:
    identifier = gene['feature_id']
    shared = gene['n_leading_edge'] == gene['n_stable_positive'] == '4'
    rows.append((identifier, gene['gene_symbol'], shared, identifier in probes,
                 probes.get(identifier, {}).get('transcript_identifier', '')))
save_rows('allen_merfish_module_coverage.tsv', ('gene_id', 'symbol', 'shared_15', 'in_measured_panel', 'probe_transcript'), rows)
print(Counter((r[2], r[3]) for r in rows))
print([(r[1], r[2]) for r in rows if r[3]])
