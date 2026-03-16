# Local Phylogenetic Analysis

## Overview
The [local phylogenetic analysis pipeline](https://github.com/oucru-id/tb-phylo-analysis-local) processes FHIR JSON bundle files containing variant observations at each site. It does not handle raw sequencing reads (FASTQ). The core logic transforms variant observations into comparative genomic distances. Each local pipeline produces a SNP distance matrix and a Neighbor Joining (NJ) tree, which are then shared with the [central node pipeline](https://github.com/oucru-id/global-model-federated-tb) for federated global phylogenetic reconstruction.

```{image} _static/local_site.png
:alt: Local site concept
:width: 800px
:align: center
```

## Data Processing

### 1. FHIR Data Ingestion & Parsing
For each file, it extracts:
*   **Metadata:**
    *   **Patient ID:** Extracted from `Patient` resources.
    *   **Geolocation:** Latitude and Longitude extracted from `Patient` address extensions.
    *   **Conclusion:** Extracted from `DiagnosticReport` resources.
*   **Genomic Variants:**
    *   The script scans `Observation` resources for LOINC code `69548-6` (Genetic variant).
    *   It parses specific components gHGVS strings to identify the alternative allele.

### 2. Pseudo-Sequence Mapping
Rather than using consensus genomes, it builds **pseudo-sequences** from all variants found across the FHIR JSON bundles.
1.  **Variant Union:** The script identifies every genomic position (gHGVS) where *at least one* sample in the dataset has a variant.
2.  **Sequence Generation:** For every sample, a sequence string is generated corresponding to these sorted positions:
    *   If the sample has a variant at position $P$, the **Alternative** allele is used.
    *   If the sample has no record for position $P$, the **Reference** allele (from the H37Rv reference FASTA) is used.
    *   If the position exceeds the reference length, `N` is used.

The output is a Multiple Sequence Alignment (MSA) of variable sites (SNPs) relative to the TB H37Rv reference genome (NC_000962.3).

### 3. Anchor Sample Inclusion
Each local site must include the shared **anchor samples** in its analysis. The anchor samples already available in the pipeline.
Anchors are processed identically to patient samples at each local site, providing common reference points that the central node uses for cross-lab calibration and imputation.

## Algorithms

### Distance Matrix
*   **Metric:** Hamming Distance (SNP Distance) calculated from the pseudo-sequence alignment.
*   **Output:** Symmetric matrix in `snp-dists` TSV format.

### Phylogenetic Tree
*   **Method:** Neighbor Joining (NJ) using `Bio.Phylo` on the distance matrix.
*   **Output:** Newick (`.nwk`) format.

## Tools & Libraries
| Library | Purpose |
| :--- | :--- |
| **Biopython** (`Bio`) | Parsing reference genome, alignment (`MultipleSeqAlignment`), Neighbor Joining (`Phylo`), sequence I/O (`SeqIO`). |
| **Python Std Lib** | `json` for FHIR parsing, `re` for HGVS regex, `csv` for matrix output. |

## Outputs
| File | Description |
| :--- | :--- |
| `phylo/distance_matrix.tsv` | Pairwise SNP distance matrix (includes anchors). |
| `phylo/phylo_tree.nwk` | Neighbor Joining tree in Newick format. |
| `visualization/` | Static tree plots (Circular, Rectangular, Unrooted) and statistical graphs (Heatmap, Histograms). |

These outputs (`distance_matrix.tsv` and `phylo_tree.nwk`) are the inputs sent to the central node for federated merging.