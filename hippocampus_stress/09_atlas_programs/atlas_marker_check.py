"""Record familiar marker prevalence for the primary reference subclass calls."""
import numpy as np

from input_data import RESULT, load_counts, save_rows, table


MARKERS = {
    '037 DG Glut': ('Prox1','Calb1','Slc17a7','Gad1'),
    '016 CA1-ProS Glut': ('Wfs1','Pcp4','Slc17a7','Gad1'),
    '017 CA3 Glut': ('Grik4','Bok','Slc17a7','Gad1'),
    '319 Astro-TE NN': ('Slc1a3','Aqp4','Gfap','Snap25'),
    '327 Oligo NN': ('Plp1','Mbp','Mog','Snap25'),
}


x, meta, samples, _, names = load_counts()
assignments = table(RESULT/'allen_atlas_assignments.tsv.gz')
assert [r['barcode'] for r in assignments] == [r['barcode'] for r in meta]
records = []
for subclass, genes in MARKERS.items():
    keep = np.array([r['subclass'] == subclass and float(r['bootstrap_support']) >= .8 for r in assignments])
    for batch in ['all'] + [s['sample_id'] for s in samples]:
        selected = keep if batch == 'all' else keep & np.array([r['sample'] == batch for r in assignments])
        n = int(selected.sum())
        if not n:
            continue
        for symbol in genes:
            marker = names == symbol
            assert sum(marker) == 1
            positive = (x[selected][:, marker] > 0).nnz
            records.append((subclass, batch, symbol, n, positive, positive/n))
save_rows('allen_marker_checks.tsv', ('subclass','library','marker','nuclei','detected','fraction_detected'), records)
