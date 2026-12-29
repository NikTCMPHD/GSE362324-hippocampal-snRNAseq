"""Profile nucleus QC and lineage markers in the existing 30 hippocampal clusters."""

import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix


PANELS = {
    "Astrocyte": "Slc1a3 Aqp4 Aldoc Aldh1l1 Slc1a2 Gja1 Fgfr3 Atp1b2 Atp13a4 Sox9 Gfap",
    "Mature_oligodendrocyte": "Mbp Plp1 Mog Mobp Mag Cnp Aspa Fa2h Opalin Hapln2",
    "Oligodendrocyte_lineage": "Olig1 Olig2 Sox10",
    "OPC": "Pdgfra Cspg4 Vcan Lhfpl3 Tnr Cacng4",
    "Oligodendrocyte_transition": "Enpp6 Bcas1 Gpr17 Tcf7l2 Itpr2 Myrf",
    "Neuron": "Snap25 Syt1 Rbfox3 Elavl3 Nefl Tubb3",
    "Excitatory": "Slc17a7 Camk2a Slc17a6 Neurod6",
    "Inhibitory": "Gad1 Gad2 Slc32a1 Dlx1 Dlx2",
    "Hippocampal_neurons": "Prox1 Mpped1 Mndal Grik4 Sv2b Cpne7 Ptpn5 Wfs1 Reln Pvalb Sst Vip",
    "Microglia": "Cx3cr1 P2ry12 Tmem119 Csf1r C1qa C1qb Hexb Siglech",
    "Other_myeloid": "Ptprc Lst1 Tyrobp Fcer1g Lyz2 Mrc1 Lyve1 Pf4 Ms4a7",
    "Lymphocyte": "Cd3e Cd3d Trac Cd247 Nkg7 Cd79a Ms4a1 Cd19 Cd74 Ighm",
    "Endothelial": "Cldn5 Pecam1 Kdr Flt1 Tie1 Slco1a4 Esam Egfl7",
    "Mural": "Pdgfrb Rgs5 Kcnj8 Abcc9 Vtn Des Acta2",
    "Fibroblast": "Col1a1 Col1a2 Dcn Lum Col3a1 Bnc2",
    "Ependymal": "Foxj1 Pifo Ccdc153 Cfap43 Tmem212 Dnah12 Dnah11 Spag16",
    "Choroid_plexus": "Ttr Kl Folr1 Aqp1 Enpp2 Otx2",
    "Schwann_associated": "Mpz Prx Pmp22 Egr2 Ncmap Scn7a Cdh19 Ngfr",
    "Neural_progenitor": "Nes Sox2 Hopx Ascl1 Eomes Mki67 Dcx Neurod1",
    "Additional_review": "Alb Erbb4 Dpp10 Sgcz Mndal Ccdc180 B2m Il1b Apoe Ccr2 S100a8 S100a9",
}
CORE = {
    "astro": "Slc1a3 Aqp4 Aldoc Aldh1l1 Slc1a2 Gja1",
    "oligo": "Mbp Plp1 Mog Mobp Aspa Opalin",
    "opc": "Pdgfra Cspg4 Vcan Lhfpl3 Tnr Cacng4",
    "pan_neuron": "Snap25 Syt1 Rbfox3 Elavl3 Nefl Tubb3",
    "excitatory": "Slc17a7 Camk2a Slc17a6 Neurod6",
    "inhibitory": "Gad1 Gad2 Slc32a1 Dlx1 Dlx2",
    "ependymal": "Foxj1 Pifo Ccdc153 Cfap43 Tmem212 Dnah12",
    "microglia": PANELS["Microglia"],
    "endothelial": PANELS["Endothelial"],
    "mural": PANELS["Mural"],
}
PAIRS = [("astro", "pan_neuron"), ("astro", "oligo"), ("oligo", "opc"),
         ("pan_neuron", "oligo"), ("excitatory", "inhibitory"), ("astro", "opc"),
         ("pan_neuron", "opc"), ("pan_neuron", "microglia"), ("oligo", "microglia"),
         ("astro", "endothelial"), ("endothelial", "mural")]
SAMPLES = ["M1", "M2", "M3", "C1", "C2", "C3"]


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def percentile(values, q):
    return float(np.percentile(values, q))


def qc_summary(idx, arrays):
    umi, features, mito, hb = [a[idx] for a in arrays]
    return {"nuclei": len(idx), "umi_median": round(percentile(umi, 50), 2),
            "umi_q05": round(percentile(umi, 5), 2), "umi_q95": round(percentile(umi, 95), 2),
            "genes_median": round(percentile(features, 50), 2),
            "genes_q05": round(percentile(features, 5), 2), "genes_q95": round(percentile(features, 95), 2),
            "mito_pct_median": round(percentile(mito, 50), 3), "mito_pct_q95": round(percentile(mito, 95), 3),
            "hb_pct_median": round(percentile(hb, 50), 3), "hb_pct_q95": round(percentile(hb, 95), 3),
            "umi_below_1000": int(sum(umi < 1000)), "genes_below_200": int(sum(features < 200)),
            "mito_above_5pct": int(sum(mito > 5)), "hb_above_5pct": int(sum(hb > 5))}


def main(input_dir, output_dir):
    metadata = read_table(input_dir / "nuclei.tsv.gz")
    samples = np.array([r["sample_id"] for r in metadata])
    clusters = np.array([int(r["cluster_20221202"]) for r in metadata])
    annotated = np.array([r["cell_type_vendor_20230203"] for r in metadata])
    markers = sorted(set(g for panel in PANELS.values() for g in panel.split()))
    lookup = {g: i for i, g in enumerate(markers)}
    umi = np.array([int(r["umi_count_original"]) for r in metadata])
    features = np.array([int(r["detected_features_original"]) for r in metadata])
    qc_percent = np.zeros((2, len(metadata)))
    raw_markers = np.zeros((len(markers), len(metadata)), dtype=np.int32)
    with h5py.File(str(input_dir / "counts.h5"), "r") as handle:
        matrix = handle["matrix"]
        if [r["barcode"] for r in metadata] != [v.decode() for v in matrix["barcodes"][:]]:
            raise ValueError("Metadata and HDF5 barcode order differ.")
        symbols = [v.decode() for v in matrix["features/name"][:]]
        hits = defaultdict(list)
        for i, symbol in enumerate(symbols):
            hits[symbol].append(i)
        resolved = [(lookup[g], hits[g][0]) for g in markers if len(hits[g]) == 1]
        unmeasurable = [g for g in markers if len(hits[g]) != 1]
        marker_dest, marker_rows = zip(*resolved)
        mitochondrial = [i for i, g in enumerate(symbols) if g.lower().startswith("mt-")]
        hemoglobin = [i for i, g in enumerate(symbols) if g.startswith(("Hba-", "Hbb-"))]
        if not mitochondrial or not hemoglobin:
            raise ValueError("QC feature panel is empty.")
        p = matrix["indptr"][:]
        for start in range(0, len(metadata), 2048):
            stop = min(start + 2048, len(metadata))
            left, right = p[start], p[stop]
            block = csc_matrix((matrix["data"][left:right], matrix["indices"][left:right],
                                p[start:stop+1] - left), shape=(len(symbols), stop-start))
            if not np.array_equal(np.asarray(block.sum(axis=0)).ravel(), umi[start:stop]):
                raise ValueError("Nucleus UMI differs from stage 1 metadata.")
            if not np.array_equal(np.diff(block.indptr), features[start:stop]):
                raise ValueError("Nucleus feature count differs from stage 1 metadata.")
            for i, rows in enumerate((mitochondrial, hemoglobin)):
                qc_percent[i, start:stop] = np.asarray(block[rows, :].sum(axis=0)).ravel() / umi[start:stop] * 100
            raw_markers[list(marker_dest), start:stop] = block[list(marker_rows), :].toarray()
    supported_by_panel = {pname: [g for g in genes.split() if g not in unmeasurable]
                          for pname, genes in PANELS.items()}
    markers_expr = np.log1p(raw_markers * (10000.0 / umi))
    seen = raw_markers > 0
    core_signals = {pname: seen[[lookup[g] for g in genes.split()]].sum(axis=0) >= 2
                    for pname, genes in CORE.items()}
    stats_by_sample, stats_by_cluster, marker_rows, signatures, co_detection = [], [], [], [], []
    arrays = (umi, features, qc_percent[0], qc_percent[1])
    for sample in SAMPLES:
        idx = np.flatnonzero(samples == sample)
        summary = dict(sample_id=sample, condition=metadata[idx[0]]["condition"], batch=metadata[idx[0]]["batch"])
        stats_by_sample.append(dict(summary, **qc_summary(idx, arrays)))
        for cluster in sorted(set(clusters[idx])):
            idx_cl = idx[clusters[idx] == cluster]
            stats_by_cluster.append(dict(summary, cluster=int(cluster), pct_of_sample=round(100*len(idx_cl)/len(idx), 4),
                                         **qc_summary(idx_cl, arrays)))

    for cluster in sorted(set(clusters)):
        whole = np.flatnonzero(clusters == cluster)
        vendor = sorted(set(annotated[whole]))
        if len(vendor) != 1:
            raise ValueError("Mixed 2023 labels inside cluster {}.".format(cluster))
        for sample in ["all"] + SAMPLES:
            idx = whole if sample == "all" else whole[samples[whole] == sample]
            if len(idx) == 0:
                continue
            expr_mean = markers_expr[:, idx].mean(axis=1)
            det = 100 * seen[:, idx].mean(axis=1)
            key = dict(cluster=int(cluster), sample_id=sample, nuclei=len(idx), vendor_celltype=vendor[0])
            for gene, i in lookup.items():
                if gene not in unmeasurable:
                    marker_rows.append(dict(key, gene=gene, pct_detected=round(float(det[i]), 5),
                                            mean_log1p_per_10k=round(float(expr_mean[i]), 6)))
            for panel, genes in supported_by_panel.items():
                ii = [lookup[g] for g in genes]
                signatures.append(dict(key, panel=panel, n_genes=len(ii),
                                       mean_pct_detected=round(float(det[ii].mean()), 5),
                                       mean_log1p_per_10k=round(float(expr_mean[ii].mean()), 6)))
            row = dict(key, **{"pct_"+k: round(float(core_signals[k][idx].mean()*100), 4) for k in CORE})
            for a, b in PAIRS:
                row["pct_"+a+"_and_"+b] = round(float((core_signals[a][idx] & core_signals[b][idx]).mean()*100), 4)
            co_detection.append(row)

    output_dir.mkdir(parents=True, exist_ok=True)
    write_table(output_dir / "sample_qc.tsv", stats_by_sample)
    write_table(output_dir / "sample_cluster_qc.tsv", stats_by_cluster)
    write_table(output_dir / "marker_expression.tsv.gz", marker_rows)
    write_table(output_dir / "marker_panels.tsv", [{"panel": key, "markers": val,
                "in_matrix": " ".join(supported_by_panel[key])} for key, val in PANELS.items()])
    write_table(output_dir / "marker_panels_by_cluster_sample.tsv", signatures)
    write_table(output_dir / "marker_codetection.tsv", co_detection)
    write_table(output_dir / "nucleus_qc.tsv.gz", [dict(barcode=r["barcode"],
                mito_pct_original=round(float(qc_percent[0, i]), 5),
                hb_pct_original=round(float(qc_percent[1, i]), 5))
                for i, r in enumerate(metadata)])
    print("QC profiled {} nuclei and {} clusters. Marker symbol exceptions: {}.".format(
          len(metadata), len(set(clusters)), ", ".join(unmeasurable) or "none"), flush=True)
    print("Mitochondrial:", [symbols[i] for i in mitochondrial], "hemoglobin:", [symbols[i] for i in hemoglobin])


if __name__ == "__main__":
    directory = Path(__file__).resolve().parent
    main(directory.parent / "01_data_prep" / "data", directory / "data")
