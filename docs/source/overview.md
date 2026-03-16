# Overview

This is the documentation for federated TB phylogenetic analysis. The [central node TB phylogenetic pipeline](https://github.com/oucru-id/global-model-federated-tb) aggregates SNP distance matrices and phylogenetic trees from multiple participating labs to reconstruct a global phylogeny without requiring raw sequencing data to leave local sites. Each local site/node runs its own [local TB phylogenetic pipeline](https://github.com/oucru-id/tb-phylo-analysis-local) independently, producing a local distance matrix and Newick tree from FHIR genomic bundles. Only these pooled cofficients (distance matrices and trees) are shared with the central node, preserving data privacy.

```{image} _static/federated_overview.png
:alt: Federated concept
:width: 1200px
:align: center
```

## Key Features
* **Privacy-Preserving Federation**: Only aggregated distance matrices and tree files are exchanged.
* **Anchor-Guided Imputation**: Shared reference anchor samples enable cross-site distance estimation.
* **Visualization**: Generates transmission network graphs, phylogenetic tree layouts (rectangular, circular, unrooted), and statistical plots (heatmaps, histograms, violin plots).

## Key Outputs
* Global SNP distance matrix (TSV format)
* Global phylogenetic tree (Newick format)
* Transmission network (HTML)
* Phylogenetic tree visualizations (PNG)
* Statistical distribution plots (PNG)
* Correction and merge statistics reports (JSON)