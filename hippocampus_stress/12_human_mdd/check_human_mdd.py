"""Compare locked mouse folding sets with public human MDD summaries."""
import argparse
import csv
import gzip
import math
import re
from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean, median

import numpy as np
from openpyxl import load_workbook


HERE = Path(__file__).resolve().parent
REFERENCE = HERE / 'reference'
DATA = HERE / 'data'
GLIAL_CLUSTERS = ('Astro1', 'Astro2', 'Oligo1', 'Oligo2', 'OPC')
FOLDING_PATHWAYS = {'R-HSA-391251', 'R-HSA-390466', 'R-HSA-389977',
                    'R-HSA-381119', 'R-HSA-9613829', 'hsa04141'}
PROTEOSTASIS = re.compile(
    r'\b(?:protein folding|unfolded protein response|heat.shock|HSF1|proteostasis|'
    r'chaperon\w*|proteasom\w*|protein processing in endoplasmic reticulum|ATF4)\b', re.I
)


def save(name, rows, fields=None):
    with (DATA / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def hgnc_symbols(use_aliases):
    canonical = {}
    by_hgnc = {}
    transcripts = defaultdict(set)
    aliases = defaultdict(set)
    if use_aliases:
        with (REFERENCE / 'hgnc_complete_set.tsv').open(encoding='utf-8', newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                if row['status'] != 'Approved':
                    continue
                symbol = row['symbol']
                canonical[symbol] = row['ensembl_gene_id']
                by_hgnc[row['hgnc_id']] = symbol
                for refseq in row['refseq_accession'].split('|'):
                    if refseq:
                        transcripts[refseq.split('.')[0]].add(symbol)
                for key in row['alias_symbol'].split('|') + row['prev_symbol'].split('|'):
                    if key:
                        aliases[key].add(symbol)
        assert len(canonical) > 40_000
        with (REFERENCE / 'mgi_human_mouse.rpt').open(encoding='utf-8', newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                symbol = by_hgnc.get(row['HGNC ID'])
                if row['NCBI Taxon ID'] == '9606' and symbol:
                    for refseq in row['Nucleotide RefSeq IDs'].split(','):
                        if refseq:
                            transcripts[refseq.split('.')[0]].add(symbol)
    ids = Counter(value for value in canonical.values() if value)
    by_id = {value: name for name, value in canonical.items() if ids[value] == 1}
    unambiguous = {key: next(iter(value)) for key, value in aliases.items()
                   if len(value) == 1 and key not in canonical}
    refseq_to_symbol = {key: next(iter(value)) for key, value in transcripts.items() if len(value) == 1}
    return by_id, unambiguous, refseq_to_symbol


def get_orthologs(hgnc_by_id):
    with (REFERENCE / 'ensembl_archive.tsv').open(encoding='utf-8', newline='') as stream:
        rows = list(csv.reader(stream, delimiter='\t'))
    assert rows[-1] == ['[success]']
    records = {(*row[:3], hgnc_by_id.get(row[2], row[3])) for row in rows[1:-1]
               if row[4:] == ['ortholog_one2one', '1'] and all(row[:3])
               and (row[3] or row[2] in hgnc_by_id)}
    counts = [Counter(row[i] for row in records) for i in (0, 2, 3)]
    return {row[0]: row for row in records if all(count[row[i]] == 1
                                                 for i, count in zip((0, 2, 3), counts))}


def canonical_symbol(symbol, aliases):
    return aliases.get(symbol, symbol)


def audit_peng(lock, sets, mapped, human_symbols, aliases):
    wb = load_workbook(REFERENCE / 'Peng_Fig4.xlsx', read_only=True, data_only=True)
    deg = wb['Source Data for Fig. 4a,b '].iter_rows(max_col=10, values_only=True)
    assert next(deg)[:7] == ('snMultiome Cell Cluster', 'Cell Cluster Annotation', 'Gene Symbol',
                            'Gene Name', 'logFC MDD vs. CTRL', 'adj.P.Val', 'P.Value')
    cluster_rows = defaultdict(dict)
    for _, cluster, original, _, effect, fdr, *_ in deg:
        if cluster not in GLIAL_CLUSTERS or not original or not isinstance(effect, (int, float)):
            continue
        assert isinstance(fdr, (int, float)) and 0 <= fdr < .05
        symbol = canonical_symbol(original, aliases)
        assert symbol not in cluster_rows[cluster]
        cluster_rows[cluster][symbol] = (original, effect, fdr)

    summary, hits = [], []
    for cluster in GLIAL_CLUSTERS:
        members = cluster_rows[cluster]
        for name, genes in sets.items():
            mapped_symbols = {mapped[key][3] for key in genes & mapped.keys()}
            kept = sorted(members.keys() & mapped_symbols)
            summary.append(dict(cluster=cluster, set=name, genes=len(genes), orthologs=len(mapped_symbols),
                                reported_de=len(members), matched_reported_de=len(kept),
                                up=sum(members[g][1] > 0 for g in kept),
                                down=sum(members[g][1] < 0 for g in kept)))
            for symbol in kept:
                original, effect, fdr = members[symbol]
                mouse_id = human_symbols[symbol]
                hits.append(dict(cluster=cluster, set=name, human_symbol=symbol, source_symbol=original,
                                 mouse_symbol=lock[mouse_id]['gene_symbol'], log2fc=effect, fdr=fdr))
    save('peng_glial_overlap.tsv', summary)
    save('peng_glial_hits.tsv', hits, ['cluster', 'set', 'human_symbol', 'source_symbol',
                                      'mouse_symbol', 'log2fc', 'fdr'])

    pathways = wb['Source Data for Fig. 4d (snRNA)'].values
    assert next(pathways)[:8] == ('Cell Cluster', 'ID', 'Pathway Description', 'setSize',
                                 'enrichmentScore', 'NES', 'pvalue', 'p.adjust')
    related = []
    for cluster, pid, name, size, _, nes, p, adjusted, _, _, _, leading, pathway_type in pathways:
        if cluster not in (*GLIAL_CLUSTERS, 'Oligo3') or not isinstance(name, str):
            continue
        if pid not in FOLDING_PATHWAYS and not PROTEOSTASIS.search(name):
            continue
        genes = {canonical_symbol(g, aliases) for g in (leading or '').split('/') if g}
        paired = {human_symbols[g] for g in genes if g in human_symbols}
        overlap = {name: ','.join(sorted(mapped[i][3] for i in gene_set & paired))
                   for name, gene_set in sets.items()}
        related.append(dict(cluster=cluster, pathway_id=pid, pathway=name, source=pathway_type,
                            set_size=size, nes=nes, p=p, fdr=adjusted, leading_edge_size=len(genes),
                            leading_edge_fixed_155=overlap['fixed_155'],
                            leading_edge_shared_15=overlap['shared_15']))
    save('peng_related_pathways.tsv', related)
    wb.close()


def score_tissue(sets, human_symbols, aliases, refseq_to_symbol):
    summaries, gene_rows = [], []
    for region in ('DG', 'CA1'):
        file = REFERENCE / f'GSE24095_{region}_normalized_data_AVG.txt.gz'
        probes = defaultdict(list)
        with gzip.open(file, 'rt', encoding='latin-1', newline='') as stream:
            reader = csv.reader(stream, delimiter='\t')
            header = next(row for row in reader if row and row[0] == 'ID_REF')
            symbol_col = next(i for i, label in enumerate(header) if label.strip() in ('Symbol', 'Gene Symbol'))
            log_col = next(i for i, label in enumerate(header) if label.strip() == 'log2 ratio')
            for row in reader:
                if len(row) <= log_col or not row[0].isdigit():
                    continue
                symbol = canonical_symbol(re.sub(r'\.\d+$', '', row[symbol_col]), aliases)
                accession = row[1].partition(':')[2].split('.')[0]
                ref_symbol = refseq_to_symbol.get(accession)
                if ref_symbol:
                    if symbol in human_symbols and symbol != ref_symbol:
                        continue
                    symbol = ref_symbol
                if symbol in human_symbols and row[log_col] not in ('', 'NA', 'NaN'):
                    value = float(row[log_col])
                    if math.isfinite(value):
                        probes[human_symbols[symbol]].append(value)
        effects = {gene: median(values) for gene, values in probes.items()}
        assert len(effects) > 5000
        for name, genes in sets.items():
            kept = sorted(effects.keys() & genes)
            module = [effects[g] for g in kept]
            background = np.sort([v for gene, v in effects.items() if gene not in genes])
            ranks = (background.searchsorted(module, 'left') + background.searchsorted(module, 'right')) / 2
            summaries.append(dict(region=region, set=name, genes=len(genes), covered=len(kept),
                                  background=len(background), mean_log2fc=mean(module),
                                  median_log2fc=median(module), up=sum(v > 0 for v in module),
                                  down=sum(v < 0 for v in module),
                                  rank_auc=ranks.mean()/len(background)))
        gene_rows.extend(dict(region=region, mouse_id=g, effect_log2fc=effects[g], probes=len(probes[g]))
                         for g in sorted(effects.keys() & sets['fixed_155']))
    save('gse24095_regional_summary.tsv', summaries)
    save('gse24095_regional_effects.tsv', gene_rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--hgnc', action='store_true', help='reconcile unambiguous legacy HGNC names')
    parser.add_argument('--with-tissue', action='store_true', help='audit the public GSE24095 regional summaries')
    args = parser.parse_args()
    with (HERE.parent / '07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv'
          ).open(encoding='utf-8', newline='') as stream:
        lock = {r['feature_id']: r for r in csv.DictReader(stream, delimiter='\t')}
    sets = {'fixed_155': set(lock),
            'shared_15': {key for key, r in lock.items() if r['n_leading_edge'] == r['n_stable_positive'] == '4'}}
    assert [len(g) for g in sets.values()] == [155, 15]
    by_id, aliases, refseq_to_symbol = hgnc_symbols(args.hgnc)
    mapped = get_orthologs(by_id)
    human_symbols = {row[3]: key for key, row in mapped.items()}
    export = []
    for key, gene in lock.items():
        data = mapped.get(key, ('', '', '', ''))
        export.append(dict(mouse_id=key, mouse_symbol=gene['gene_symbol'],
                           hgnc_symbol=data[3], human_ensembl=data[2],
                           shared_15=key in sets['shared_15']))
    save('locked_human_orthologs.tsv', export)
    audit_peng(lock, sets, mapped, human_symbols, aliases)
    if args.with_tissue:
        score_tissue(sets, human_symbols, aliases, refseq_to_symbol)


if __name__ == '__main__':
    main()
