# Hippocampal protein-folding module in mouse snRNA-seq

R and Python analysis scripts for the study *Hippocampal glia and neurons share a 15-gene protein-folding module highly responsive to endoplasmic reticulum stress and electroconvulsive stimulation*.

**Discovery cohort** — Six mouse hippocampal libraries, 50,127 retained nuclei, GEO accession [GSE362324](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE362324). Each mouse is the unit of replication. Uncorrected counts were used for the primary analysis. The SoupX analysis evaluates sensitivity to ambient RNA using the same nuclei and annotations.

## Scope

This is a source-code distribution. It includes 26 R and 44 Python scripts, version inventories, the reviewed cluster definitions, run configurations and frozen gene lists. See [script_index.tsv](script_index.tsv) for paths, scope, dependencies and file hashes. Historical and exploratory analyses are marked separately. They include a miRNA qPCR audit that was not used to validate the 15-gene mRNA module.

The project requires additional inputs. This repository excludes raw and processed expression matrices, vendor reports, sample-level tables, intermediate networks, third-party illustration assets, software libraries and manuscript files. The GEO record is an accession reference. The original vendor directory structure and external inputs must be restored separately. The Python figure scripts check the 44 inputs recorded in the historical source_sha256.tsv before drawing. These inputs are not all distributed here.

## Environment and execution

Use the repository root as the working directory. See [R_packages.tsv](R_packages.tsv), [Python_packages.tsv](Python_packages.tsv) and [SoupX/sessionInfo.txt](SoupX/sessionInfo.txt). Version inventories describe the analysis environments and do not constitute package lockfiles. Some ancillary scripts used different environments. Configure paths to local software and input files and create output directories as needed. Use separate working copies when regenerating frozen results.

- For discovery data, pass the vendor parent folder to prepare_counts.py using --source. The script checks the project reports, reviewed metadata and source matrices. The numbered directories group work by topic. The manuscript map below identifies dependencies across stages.
- For full SoupX processing, set DOE_ROOT to the original report root containing 1.CellRanger and 3.Clustering. Supply raw and filtered feature-barcode matrices for all six samples, the original cluster and UMAP CSV files, and reference results from stages 07, 16 and 17. Run the following commands only after restoring these inputs.

~~~text
Rscript --vanilla SoupX/run_soupx_sensitivity.R all
Rscript --vanilla SoupX/export_auto_markers.R SoupX "<full DOE report directory>" SoupX
~~~

The second command uses the channel and count caches from the first. The analysis seed is 20224083 with sample-specific offsets. The frozen 155-gene pathway and 15-gene module are specified in [gene_sets.tsv](hippocampus_stress/15_manuscript/gene_sets.tsv).

External analyses draw on GSE200742, GSE123027, GSE151807, GSE125441, GSE281404, GSE292239, GSE84183, Allen mouse brain reference inputs and the Nelson acute ECS object. Refer to the relevant scripts for required file names and formats.

## Manuscript map

| Evidence | Code under hippocampus_stress unless otherwise indicated |
|---|---|
| Fig. 1, Tables S1–S2 | 01_data_prep/prepare_counts.py → 02_celltype_qc/profile_markers.py → apply_review.py. Cluster decisions are in cluster_annotations.tsv. |
| Fig. 2, Table S3 and gene selection | 03_pseudobulk/aggregate_counts.py and fit_pseudobulk.R. The rank exports feed 04_external_validation/freeze_module.R and compare_glial_responses.R. Use 07_protein_folding_scope/aggregate_lineages.py, score_lineages.R and compare_folding_genes.R for the protein-folding analyses. The final 155 and 15 lists are in 15_manuscript/gene_sets.tsv. |
| Fig. 3, Figs. S1–S2, Tables S4 and S8 | 09_atlas_programs/allen_reference_subset.py, map_allen_subset.py, audit_folding_dg.py and score_allen.R. 16_module_deepening/analyze.R handles gene omissions and matched sets. 17_composition_sensitivity/aggregate_partitions.py and score.R handle observed and fixed mixtures. |
| Fig. 4, Tables S5 and S9 | 11_external_perturbation/read_counts.py and score_perturbation.R for GSE200742, then 16_module_deepening/analyze.R. |
| Fig. 5, Figs. S3–S4, Tables S6–S9 | 07_protein_folding_scope/score_external.R, 08_public_replication/score_gse151807.R and score_gse292239.R, 14_in_vivo_interventions/extract_input.py and score_in_vivo.R, 16_module_deepening/analyze.R and 18_acute_ecs/score_nelson.R. |
| Fig. S5, Table S9c | 05_virtual_knockout/protein_folding/prepare.py → run_network.R in the parent directory → shared15_pilot/screen.R. The five main runs per lineage use the same mice. |
| Figs. 1–5 and S1–S5 | 15_manuscript/manuscript_theme_a.py and its local plotting modules. The separate S5 revision is figures/manuscript_A_2026-12-17/rebuild_s5_2026-12-17.py inside that directory. The drawing code requires original source tables, illustration assets and appropriate fonts. |
| Fig. S6, Table S10 | SoupX/run_soupx_sensitivity.R and SoupX/export_auto_markers.R at archive level. The automatic marker exporter uses sample-specific SoupX fits. Table S10e–f uses the fixed diagnostic markers and per-gene ambient fractions. The R table export covers S10a–d. |
| Ancillary work | Historical analyses in 06, 10, 12 and 13 and exploratory branches in other stages are retained for provenance. Directory numbering is not an execution order. |
