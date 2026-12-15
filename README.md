# *Acacia confusa* RAPD Parentage Analysis

A standalone, browser-based tool for dominant-marker (RAPD) parentage analysis in self-incompatible plant species such as *Acacia confusa*. Designed for small offspring sample sizes and classroom/laboratory use—no installation, server, or Hardy–Weinberg Equilibrium (HWE) assumptions required.

**Live Tool:** `https://yhsun40227.github.io/RAPD-parentage-analysis/`

---

## Key Features

* **HWE-Free Exact Model:** Uses an exact Mendelian transmission probability lookup table assuming a flat 50/50 prior between heterozygote ($Aa$) and homozygote dominant ($AA$) states for band-present (`1`) parents.
* **Self-Incompatibility:** Automatically excludes self-pollination and evaluates all distinct unordered parent pairs (e.g., `P1 x P2`, `P1 x P3`, `P2 x P3`) when the maternal tree is unknown.
* **Dual Scoring Metrics:** Computes both **Standard LOD** (higher is better) and **Negative Log-Likelihood (NLL)** (lower is better), with selectable $\log_{10}$ or natural log ($\ln$).
* **Ambiguous Band Handling:** Skips blank or `NaN` cells without triggering false exclusions, and reports exact `(0, 0, 1)` mismatch marker IDs so users can re-inspect gel bands.
* **Zero Setup:** Runs entirely offline in any modern web browser and exports results directly to CSV.

---

## How to Use

### Option 1: Run Online (GitHub Pages)
Open the live link above in any browser.

### Option 2: Run Offline
1. Download `index.html` from this repository.
2. Double-click `index.html` to open it in Chrome, Edge, Safari, or Firefox.

### Running an Analysis
1. Set the **Parent Columns** count (default: `3` for `P1`, `P2`, `P3`) and choose your **Log Base** (`log10` or `ln`).
2. Paste your genotype table directly from Excel (tab-separated) or CSV, or click **Upload CSV**.
3. Click **Calculate LOD & NLL**.
4. Click **Download Summary CSV** to export the results for your report.

---

## Input Data Format

* **Rows:** RAPD marker IDs (`M1`, `M2`, ...).
* **Columns:** First column = Marker ID; next columns = Potential Parents (`P1`, `P2`, `P3`, ...); remaining columns = Offspring (`O1`, `O2`, `O3`, ...).
* **Genotype Codes:** `1` = band present, `0` = band absent, blank / `NaN` / `NA` / `-` / `?` = missing or ambiguous band.

Example table:

| Marker | P1 | P2 | P3 | O1 | O2 | O3 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| M1 | 0 | 1 | 0 | 1 | 0 | 1 |
| M2 | 1 | 0 | 1 | 1 | 1 | 0 |
| M3 | 0 | 1 | 0 | 1 | 0 | 0 |
| M4 | 1 | 1 | 0 | 1 | 1 | 1 |
| M5 | 0 | 0 | 1 | 0 | 1 | 1 |
| M6 | 1 | 0 | 1 | 1 | 1 | 1 |

---

## Statistical Method

### 1. Per-Marker Transmission Probabilities
For each marker, the probability $P(O \mid P_A, P_B)$ of observing offspring phenotype $O$ from parents $P_A$ and $P_B$ is:

| Parent A | Parent B | Offspring | Genotype States (`e` = het, `o` = hom) | Probability ($p$) |
| :---: | :---: | :---: | :--- | :---: |
| 0 | 0 | 0 | — | 1.0000 |
| 0 | 0 | 1 | — (Mendelian exclusion) | 0.0000 |
| 0 | 1 | 0 | `e`: 2/4, `o`: 0/4 | 0.2500 |
| 0 | 1 | 1 | `e`: 2/4, `o`: 4/4 | 0.7500 |
| 1 | 0 | 0 | `e`: 2/4, `o`: 0/4 | 0.2500 |
| 1 | 0 | 1 | `e`: 2/4, `o`: 4/4 | 0.7500 |
| 1 | 1 | 0 | `e/e`: 1/4, `e/o`: 0/4, `o/e`: 0/4, `o/o`: 0/4 | 0.0625 |
| 1 | 1 | 1 | `e/e`: 3/4, `e/o`: 4/4, `o/e`: 4/4, `o/o`: 4/4 | 0.9375 |

### 2. Standard LOD Score (Higher = Better)
Compares the likelihood of a candidate parent pair against two random parents using the empirical band frequency $f_l$ among all potential parents:

$$P_{\text{random}}(O_l) = f_l^2 P(O_l \mid 1, 1) + 2 f_l (1 - f_l) P(O_l \mid 1, 0) + (1 - f_l)^2 P(O_l \mid 0, 0)$$

$$\text{LOD} = \sum_{l=1}^{L} \log \left( \frac{P(O_l \mid P_A, P_B)}{P_{\text{random}}(O_l)} \right)$$

* $\text{LOD} > 0$: Candidate pair is more likely than two random parents.
* $\text{LOD} = -\infty$: At least one `(0, 0, 1)` exclusion occurred.

### 3. Negative Log-Likelihood (Lower = Better)
Measures the direct joint probability of the offspring's banding pattern given the candidate pair:

$$\text{NLL} = -\sum_{l=1}^{L} \log \big( P(O_l \mid P_A, P_B) \big)$$

* Closer to `0` indicates a higher likelihood.
* $\text{NLL} = \infty$: At least one `(0, 0, 1)` exclusion occurred.

### 4. Relative Paternity Probability
For each offspring, LOD scores across all candidate pairs are converted into normalized relative probabilities summing to `1.0` (assuming the true parent pair is among the sampled candidates).

---

## Outputs

1. **Summary Table:** Lists every Offspring × Parent Pair combination with valid marker counts, `(0, 0, 1)` exclusions, Total LOD, NLL, normalized Probability, and any mismatch marker IDs. The top candidate pair per offspring is highlighted in green.
2. **Total Standard LOD Matrix:** Offspring × Parent Pair wide table.
3. **Negative Log-Likelihood Matrix:** Offspring × Parent Pair wide table.
