# Epithelial-subset definition for the final R2 pseudotime analysis

This note documents the cluster-level decision used by:

- `scRNA-Seq/revision/10_pseudotime_epithelial_subset.R`
- `scRNA-Seq/revision/11_pseudotime_epithelial_reintegrated.R`
- `scRNA-Seq/revision/12_cdh1_dynamics.R`
- `scRNA-Seq/revision/13_deg_supplementary_table.R`

## Why this step exists

A reviewer asked whether the inferred trajectory could be an artifact of mixing distinct cell types. The final manuscript therefore includes a stricter pseudotime analysis after excluding off-trajectory clusters and re-integrating the retained epithelial-derived subset.

The important distinction is:

- The whole USC dataset is epithelial-derived and broadly KRT8/KRT18/KRT19 positive.
- Chondrogenic endpoint clusters can become mesenchymal or matrix-rich as part of differentiation.
- Therefore, "non-epithelial" in this analysis means off-trajectory foreign identities, not every mesenchymal/chondrogenic endpoint.

## Data used for the decision

The classification was based on generated pipeline outputs:

- `scRNA-Seq/revision/revision_outputs/marker_checks/integrated_cluster_markers_all.csv`
- `scRNA-Seq/revision/revision_outputs/marker_checks/integrated_cluster_markers_top10_with_pseudotime.csv`
- `scRNA-Seq/revision/revision_outputs/state_scores/integrated_cluster_state_scores.csv`
- `scRNA-Seq/revision/revision_outputs/integrated/mapping_summary_by_integrated_cluster.csv`

## Clusters removed

| Original integrated cluster | Rationale | Decision |
|---:|---|---|
| 5 | Contractile smooth-muscle-like programme; markers include CNN1, LMOD1, TAGLN, ACTA2. | Remove |
| 10 | Myofibroblast / mesenchymal-stromal programme; markers include ACTA2, TAGLN, CNN1, COL1A1, COL1A2, LUM, CDH2. | Remove |
| 12 | Small neuronal-like off-axis population; markers include SNAP25, CNTN6, GALNT13. | Remove |

## Clusters retained

| Original integrated clusters | Rationale |
|---|---|
| 0, 8, 11 | Chondrogenic/fibrochondrocytic endpoint clusters. These are on-axis and should not be removed simply because they are matrix-rich or mesenchymal-like. |
| 7 | CDH1-positive epithelial/aggregation-associated candidate intermediate state. This is central to the final manuscript hypothesis. |
| 1, 2, 3, 4, 6, 9, 13, 14 | uUSC or epithelial-derived baseline/proliferative/uncertain clusters retained for trajectory context. |

## Interpretation

The re-integrated epithelial-subset analysis supports a coarse direction from uUSC-dominant states toward differentiated, cartilage-reference-aligned states. However, the fine-grained pseudotime ordering remains sensitive to analysis choices. The final manuscript therefore treats pseudotime qualitatively and hypothesis-generatingly.
