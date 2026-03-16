# Global Federated Phylogenetic Analysis

## Overview

[This pipeline](https://github.com/oucru-id/global-model-federated-tb) serves as the **central aggregation node** for the TB federated phylogenetic analysis. It integrates SNP distance matrices and phylogenetic trees from multiple local sites to reconstruct a single global phylogenetic tree.

```{image} _static/central_node.png
:alt: Central node concept
:width: 600px
:align: center
```

The pipeline executes three main processes in sequence:

1. **`MERGE_MATRICES`** — Combines per-site distance matrices into one global matrix (`scripts/merge_matrices.py`).
2. **`MERGE_TREES`** — Builds a global phylogenetic tree from the completed matrix (`scripts/merge_trees.py`).
3. **`VISUALIZATION`** — Generates transmission networks, tree plots, and statistical figures (`scripts/visualize_results.py`).

## Phase 1: Merging Distance Matrices

### Step 1: Loading and Symmetrizing

Each input matrix $M_\ell$ from lab $\ell$ is loaded and forced to be symmetric:

$$M_\ell = \frac{M_\ell + M_\ell^\top}{2}, \quad \text{diagonal}(M_\ell) = 0$$

### Step 2: Correction Factor Calibration

Different sites may produce different distance scales due to sequencing variations. The algorithm calibrates using anchor-to-anchor distances:

1. Find common anchors present in all matrices.
2. Use the first matrix as the reference ($\text{correction\_factor}[0] = 1.0$).
3. For each subsequent matrix $\ell$:
   - For each anchor pair $(a_i, a_j)$, compute $\text{ratio} = M_{\text{ref}}[a_i, a_j]\; / \; M_\ell[a_i, a_j]$.
   - $\text{correction\_factor}[\ell] = \text{median}(\text{ratios})$.
4. Apply: $M_\ell = M_\ell \times \text{correction\_factor}[\ell]$.

### Step 3: Incomplete Matrix Assembly

The corrected matrices are combined into a single incomplete global matrix:

1. Collect all unique samples: $S = S_1 \cup S_2 \cup \ldots \cup S_L$.
2. Create an $|S| \times |S|$ matrix $G$ initialized to `NaN`.
3. Set $G[i,i] = 0$ for all $i$.
4. For every pair $(s_1, s_2)$:
   - Collect all measured distances from labs where both samples are present.
   - If measurements exist: $G[s_1, s_2] = \text{mean}(\text{measurements})$.
   - Otherwise: $G[s_1, s_2]$ remains `NaN` (to be imputed).
5. Track $\text{known\_mask}[s_1, s_2] = \text{True}$ for all directly measured pairs.

### Step 4: Imputation (Anchor-Guided)

The primary imputation method estimates missing cross-site distances.

#### 4.1 Anchor Profiles

For each sample $s$, compute its **anchor profile**: the vector of distances from $s$ to each anchor:

$$\text{profile}(s) = [d(s, a_1),\; d(s, a_2),\; \ldots,\; d(s, a_k)]$$

Samples with similar profiles are phylogenetically close while samples with divergent profiles are distant.

#### 4.2 Weight Factor Calibration

Using known anchor-to-anchor distances, the algorithm calibrates the relationship between triangle inequality bounds and actual distances:

- For each anchor pair $(a_i, a_j)$ with known distance $d_{\text{actual}}$ and each sample $s$ with known distances to both anchors:
  - $\text{upper} = d(s, a_i) + d(s, a_j)$, $\quad \text{lower} = |d(s, a_i) - d(s, a_j)|$
  - $\text{ratio} = (d_{\text{actual}} - \text{lower}) \;/\; (\text{upper} - \text{lower})$
- Categorize by distance range:
  - **Close**: $d_{\text{actual}} < 500$
  - **Medium**: $500 \leq d_{\text{actual}} < 1500$
  - **Far**: $d_{\text{actual}} \geq 1500$
- $\text{weight\_factor}[\text{category}] = \text{median}(\text{ratios})$ per category.

#### 4.3 Anchor-Based Cross-Site Calibration (Very Close Multiplier)

Anchor pairwise distances calibrate the relationship between profile differences and actual distances:

1. For each anchor pair $(a_i, a_j)$: compute profile `max_diff` using other anchors as reference points and $\text{ratio} = \text{actual\_dist} \;/\; \text{max\_diff}$.
2. Filter to close anchor pairs (`max_diff < 50`, `actual_dist < 200`).
3. $\text{very\_close\_multiplier} = \text{median}(\text{ratios})$ ; defaults to 6.0 if no close pairs are found.

#### 4.4 Lineage Group Detection

Samples with known close distances are grouped via Union-Find:

$$\text{For each pair } (s_1, s_2) \text{ with known distance} < 150: \quad \text{union}(s_1, s_2)$$

Known cross-lab distances within lineage groups are recorded as `lineage_cross_lab_distances` for calibration.

#### 4.5 Anchor-Constrained Insertion

Prevents false-close detection for samples far from the anchor backbone. A sample is **isolated** if all conditions hold:
- $\min_a d(s, a) > 500$
- No known neighbor within 200 SNPs
- No sample with a similar anchor profile (`max_diff < 30`)

Isolated samples use parallel-branch estimates instead of close-detection estimates.

#### 4.6 Per-Sample Bias Correction (PSBC)

Detects systematic overestimation for individual samples by comparing anchor triangulation estimates against known Far-range distances ($> 500$ SNPs). If $\text{median}(\text{biases}) > 100$ across $\geq 3$ far neighbors, a correction factor is recorded and applied as subtractive adjustments during imputation.

#### 4.7 Multi-Pass Close Pair Detection

The algorithm runs up to **3 passes** over missing cross-lab pairs. For each pair $(s_1, s_2)$:

1. **Compute profile statistics**: `min_diff`, `median_diff`, `mean_diff`, `max_diff`, `std_diff` from the anchor profile differences (requires $\geq 3$ valid anchors).

2. **Compute triangle inequality bounds**:
   - **Known-only consistency lower**: $\max_k |d(s_1,k) - d(s_2,k)|$ using only original known distances.
   - **Anchor bounds**: $\text{anchor\_lower} = \text{max\_diff}$, $\quad \text{anchor\_upper} = \min_a (d(s_1,a) + d(s_2,a))$.
   - Effective bounds: $\text{effective\_lower} = \max(\text{consistency\_lower}, \text{anchor\_lower})$, $\quad \text{effective\_upper} = \min(\text{consistency\_upper}, \text{anchor\_upper})$.

3. **Classify and estimate** using a priority cascade:

   | Classification | Conditions | Estimation Strategy |
   | :--- | :--- | :--- |
   | **Deep Same Lineage** | `mean_profile > 1200`, `max_diff < 50`, `std_diff < 25`, `consistency_lower < 200` | Lineage proxy, profile-priority (bypasses `effective_lower` for `max_diff ≤ 10`), or `6×` multiplier |
   | **Potentially Close** | `max_diff < 20`, `consistency_lower < 200`, not `both_deep` | Calibration neighbors or `4×` multiplier |
   | **Moderately Close** | `max_diff < 50`, `mean_profile > 1500` | Parallel branch, calibration, or `4×–6×` multiplier |
   | **Fallback** (pass 2) | `effective_lower < 100` | `2×–4×` multiplier based on `max_diff` |

   **Profile-Priority Bypass**: For very tight profiles (`max_diff ≤ 10`, `std_diff < 2`), the algorithm trusts the profile signal over `effective_lower`, which can be inflated by triangle inequality propagation through imputed values. Disabled for `both_deep` pairs.

4. All detected close pairs are marked in `close_detected_mask` for protection during metric enforcement.

#### 4.8 Post-Lineage-Proxy Correction

After all passes, moderate-distance lineage proxy pairs (`15 < max_diff ≤ 30`) are adjusted upward with an adaptive multiplier ($\geq 12$) to correct underestimates from the `6×` default.

#### 4.9 Cross-Lab Very Close Detection

A dedicated phase for detecting very close cross-lab pairs using strict **known-only** bounds:
- Filter: `max_diff ≤ 10`, `std_diff < 2.9`, `small_diff_ratio ≥ 0.85`.
- If `known_consistency_lower < 50` and not `both_deep`: estimate using `very_close_multiplier`.

#### 4.10 Neighbor-Bridge Estimation

For cross-lab pairs with similar profiles (`max_diff ≤ 25`) not yet resolved:
1. Find close same-lab neighbors ($d < 150$) of each sample.
2. If the neighbor has a known or close-detected distance to the other sample, compute a bridge estimate.
3. Require $\geq 2$ bridges with $\text{std} < 100$. Final estimate = median of selected bridges.

#### 4.11 Remaining Pairs (Anchor Triangulation)

Pairs not classified by prior phases are imputed via weighted anchor triangulation:
- Weight factor selected by distance category (close/medium/far).
- Per-sample bias correction applied at 10% weight.
- Anchor estimates weighted by balance: $w = 0.5 + 0.5 \times (1 - |d_1 - d_2| / (d_1 + d_2))$.
- **Very Close override**: If `max_diff < 12` and bounds are tight but weighted average exceeds 100, override with $\text{max\_diff} \times 2 + 10$.
- **Deep parallel floor**: Both samples $> 800$ SNPs from all anchors get a minimum floor.
- **Lineage capping**: Prevents overestimation within known lineage groups.
- **Fallback**: median of all known distances, or 1500.

#### 4.12 Preservation of Known Values

After all imputation, original known values are restored:

$$\forall (s_1, s_2) \text{ where } \text{known\_mask}[s_1, s_2]: \quad G[s_1, s_2] = \text{original}[s_1, s_2]$$

### Step 5: Metric Property Enforcement

Iterative correction (up to 3 iterations) to enforce triangle inequality on unprotected pairs:

1. Build protection mask: $\text{protected} = \text{known\_mask} \cup \text{close\_detected\_mask}$.
2. For each unprotected pair $(i, j)$:
   - $\text{upper} = \min_k (G[i,k] + G[k,j])$, $\quad \text{lower} = \max_k |G[i,k] - G[k,j]|$
   - If $G[i,j] > \text{upper}$: $G[i,j] = 0.3 \times G[i,j] + 0.7 \times \text{upper}$
   - If $G[i,j] < \text{lower}$: $G[i,j] = 0.3 \times G[i,j] + 0.7 \times \text{lower}$
3. Restore all protected values after enforcement.

### Step 6: PCA (SVD) Denoising

Singular Value Decomposition removes noise while preserving local structure:

1. **SVD decomposition**: $G = U \Sigma V^\top$.
2. **Dynamic rank selection**: $\text{rank} = \max(2, \min(10, \lfloor \min\_dim \times 0.5 \rfloor))$.
3. **Truncated reconstruction**: Zero out singular values beyond selected rank.
4. **Hybrid Protection** (threshold = 500 SNPs):
   - Entries where $G_{\text{baseline}} < 500$: keep pre-SVD value (protects close/same-lineage signals).
   - Entries where $G_{\text{baseline}} \geq 500$: use SVD-denoised value.
5. **Reset known values** from original input matrices.
6. **Final cleanup**: force symmetry, zero diagonal, clamp negatives.

---

## Phase 2: Tree Merging

### Algorithm: Constrained Neighbor Joining

The global phylogenetic tree is built from the completed distance matrix:

1. **Distance Normalization**: The global matrix is normalized before tree construction. Options:
   - `max`: Divide by maximum distance (0–1 scale).
   - `genome`: Divide by TB genome size (~4.4M bp).
   - `none`: Raw SNP counts.
2. **Topological Constraints** (if DendroPy is available): Local trees are loaded and used as soft constraints, preserving high-confidence local clusters.
3. **Tree Building**:
   - **Primary**: DendroPy NJ .
   - **Fallback**: BioPython.
4. **Rooting**:
   - **Primary**: Outgroup rooting (Lineage 5).
   - **Fallback**: Midpoint rooting if the outgroup is absent.

---

## Phase 3: Metadata Generation

The `GENERATE_GLOBAL_METADATA` process creates a TSV file mapping each sample to:
*   **Source lab**: Identified from the sample mapping JSON.
*   **Anchor status**: Whether the sample is an anchor reference.
*   **Patient ID**: `Reference` for anchors, `NA` for federated samples.

---

## Phase 4: Visualization & Analytics

Code implementation: `scripts/visualize_results.py`. Generates:

*   **Transmission Networks**: HTML graph showing clusters defined by the SNP threshold (default: 12 SNPs).
*   **Phylogenetic Trees**: Three static layouts:
    *   Rectangular
    *   Circular
    *   Unrooted
*   **Statistical Plots**:
    *   SNP distance histogram
    *   Pairwise distance heatmap
    *   Violin plot

---

## Outputs

| Directory | File | Description |
| :--- | :--- | :--- |
| `federated/` | `global_distance_matrix.tsv` | Global SNP distance matrix. |
| `federated/` | `global_tree.nwk` | Merged Newick phylogenetic tree format. |
| `federated/` | `global_metadata.tsv` | Sample metadata (source lab, anchor status). |
| `federated/` | `correction_report.json` | Correction factors, imputation method, statistics. |
| `federated/` | `merge_stats.json` | Tree merge statistics (sizes, rooting, normalization). |
| `federated/` | `samples_mapping.json` | Lab-to-sample mapping and anchor list. |
| `visualization/` | `transmission_network.html` | Interactive network graph of outbreak clusters. |
| `visualization/` | `phylo_tree_rectangular.png` | Rectangular tree layout. |
| `visualization/` | `phylo_tree_circular.png` | Circular tree layout. |
| `visualization/` | `phylo_tree_unrooted.png` | Unrooted tree layout. |
| `visualization/` | `stats_histogram.png` | SNP distance distribution histogram. |
| `visualization/` | `stats_heatmap.png` | Pairwise distance heatmap. |
| `visualization/` | `stats_violin.png` | Distance distribution violin plot. |
| `runningstat/` | `execution.html`, `timeline.html`, `dag.html` | Nextflow execution reports. |

## Tools & Libraries

| Library | Purpose |
| :--- | :--- |
| **pandas** | Data manipulation, matrix I/O |
| **NumPy** | Numerical computation, SVD |
| **SciPy** | Distance matrix utilities, optimization |
| **DendroPy** | Neighbor Joining, tree manipulation, outgroup/midpoint rooting |
| **Biopython** (`Bio.Phylo`) | Tree parsing, visualization (rectangular, circular, unrooted) |
| **NetworkX** / **pyvis** | Transmission network construction and HTML rendering |
| **matplotlib** / **seaborn** | Statistical plots (histograms, heatmaps, violin plots) |

```{image} _static/federatedapproach.png
:alt: Rectangular phylogenetic tree TB local vs federated
:width: 1400px
:align: center
```
Data used: [Afro-TB](https://bioinformatics.um6p.ma/AfroTB/), [Gómez-González et al. 2022](https://doi.org/10.1093/bib/bbac256), [Thorpe et al. 2024](https://doi.org/10.1038/s41598-024-55865-1), [Ghodousi et al. 2025](https://doi.org/10.1038/s41597-025-04966-1)