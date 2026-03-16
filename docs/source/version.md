# Version

## Pipeline Version
* **Pipeline**: TB Federated Phylogeny
* **Version**: 1.3.0
* **Developed by**: SPHERES OUCRU-ID Team

## Software Dependencies

### Core Runtime
| Tool | Version |
| :--- | :--- |
| Python | 3.9.23 |
| Nextflow | 25.10.2 |

### Python Packages
| Package | Version | Purpose |
| :--- | :--- | :--- |
| pandas | 2.3.1 | Data manipulation, matrix I/O |
| numpy | 1.26.4 | Numerical computation, SVD |
| scipy | — | Distance matrix utilities |
| dendropy | 5.0.8 | Neighbor Joining, tree rooting |
| biopython | 1.85 | Tree parsing and visualization |
| networkx | 3.2.1 | Transmission network construction |
| pyvis | — | HTML network rendering |
| matplotlib | — | Static plot generation |
| seaborn | — | Statistical visualizations |

## Reference Data

### TB Reference Genome
*   **Strain**: *Mycobacterium tuberculosis* H37Rv
*   **Accession**: [NC_000962.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000962.3)
*   **Description**: Used as the pseudo-sequence reference at local sites for SNP position mapping.

### Anchor Samples
Seven shared reference samples spanning TB Lineages 1–7 are used across all local sites for cross-site calibration:

| Accession | Role |
| :--- | :--- |
| `H37Rv` | Primary anchor |
| `ERR221538` | Anchor |
| `ERR550756` | Anchor |
| `ERR3800960` | Anchor |
| `ERR4830668` | Anchor |
| `ERR4872250` | Anchor / Outgroup |
| `ERR12328205` | Anchor |