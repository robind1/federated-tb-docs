# Installation

## Prerequisites

*   [Nextflow](https://www.nextflow.io/)
*   [Python](https://www.python.org/)

## Setup
1.  Clone the repository for local installation:
    ```bash
    git clone https://github.com/oucru-id/tb-phylo-analysis-local.git
    cd tb-phylo-analysis-local
    ```
2.  Install Nextflow:
    ```bash
    curl -s https://get.nextflow.io | bash
    ```
3.  Testing the Nextflow install:
    ```bash
    nextflow -v
    ```
4. Install Python dependencies:
    ```bash
    pip install pandas numpy scipy biopython dendropy networkx pyvis matplotlib seaborn
    ```