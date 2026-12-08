<div align="center">

# scDARI

### A Discrete Dynamical Model for Activating Gene Regulatory Network Inference from scRNA-seq Data

**An R package for inferring activation-based gene regulatory networks from single-cell transcriptomes with a discrete dynamical model**

[![Version](https://img.shields.io/badge/version-1.0-success)](https://github.com/hth-buaa/scDARI)
[![R](https://img.shields.io/badge/R-4.x-276DC3?logo=R)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue)](https://github.com/hth-buaa/scDARI/blob/main/LICENSE.md)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](#platform-and-parallel-notes)
[![Journal](https://img.shields.io/badge/Briefings%20in%20Bioinformatics-accepted-orange)](#17-citation)

<p>
<b>Single-Cell-resolution Discrete dynamical model for Activating gene Regulatory network Inference</b>
</p>

---

</div>

> [!IMPORTANT]
> This README is written for first-time users of scDARI. The goal is to help you **understand the method, set up the environment, run the full pipeline, and interpret the results without reading the paper first**. Every function name, argument, and default value matches the current package source verbatim, and every methodological statement is consistent with the paper. The repository root also contains a fully annotated tutorial script, [`scDARI_guide_line.R`](./scDARI_guide_line.R). This document is its step-by-step, beginner-friendly companion.

---

## Table of Contents

1. [scDARI in One Sentence](#1-scdari-in-one-sentence)
2. [What Problem It Solves](#2-what-problem-it-solves)
3. [Key Features at a Glance](#3-key-features-at-a-glance)
4. [Scope and Limitations (Read the Boundaries First)](#4-scope-and-limitations-read-the-boundaries-first)
5. [Key Terms First (No Background Required)](#5-key-terms-first-no-background-required)
6. [How the Method Works: A Plain-Language Guide](#6-how-the-method-works-a-plain-language-guide)
7. [Installation Guide (Step by Step, with Dependencies and Troubleshooting)](#7-installation-guide-step-by-step-with-dependencies-and-troubleshooting)
8. [Workflow Overview (Six Parts)](#8-workflow-overview-six-parts)
9. [Quick Start: End-to-End Code with Explanations](#9-quick-start-end-to-end-code-with-explanations)
10. [Function Reference (29 Exported Functions)](#10-function-reference-29-exported-functions)
11. [Input Requirements and Output Structure](#11-input-requirements-and-output-structure)
12. [Folders Generated at Runtime](#12-folders-generated-at-runtime)
13. [How to Interpret the Final Results (loose and strict)](#13-how-to-interpret-the-final-results-loose-and-strict)
14. [Reproducing the Paper: Benchmark and the LUAD Application](#14-reproducing-the-paper-benchmark-and-the-luad-application)
15. [Computational Resources, Complexity, and Runtime](#15-computational-resources-complexity-and-runtime)
16. [Frequently Asked Questions and Troubleshooting](#16-frequently-asked-questions-and-troubleshooting)
17. [Citation](#17-citation)
18. [Contact and License](#18-contact-and-license)

---

## 1. scDARI in One Sentence

**From a single single-cell RNA sequencing (scRNA-seq) dataset, scDARI infers a directed, weighted, and interpretable gene regulatory network (GRN), namely which transcription factors (TFs) regulate which target genes (TGs).**

The main difference from methods that simply search for correlation is that scDARI does not stop at "two genes vary together." Instead, it builds a **computable dynamical model** that simulates the full time-varying process of how a TF drives a TG and how the system returns to its demand level through homeostatic feedback. **A regulatory relationship is retained only when the model can faithfully reproduce the observed expression.**

---

## 2. What Problem It Solves

Cell identity and function are determined by gene regulatory networks. In these networks, transcription factors act as switches or controllers: they bind DNA to control the expression of target genes, which in turn decide whether a cell develops, differentiates, or becomes diseased.

scRNA-seq measures gene expression at single-cell resolution, but it has two inherent limitations:

- It produces **sparse, high-dimensional static snapshots**. Each cell is measured only once, so no real time course is visible.
- The data itself **reveals neither regulatory direction nor dynamics**. When two genes change together, one may regulate the other, or both may simply be driven by a common upstream factor.

scDARI addresses both limitations:

1. It uses **pseudotime** to order the static snapshots along a developmental or disease trajectory, constructing a time axis.
2. It first narrows down candidate relationships using **mutual information plus ChIP-Atlas binding evidence**, producing an initial network.
3. It uses a **discrete dynamical model** to describe the nonlinear regulation of each candidate relationship and tests through training whether it can reproduce the real expression.
4. It conservatively retains well-supported edges using **multi-gate filtering** that combines nine features.

The final product is not a table of correlation coefficients. It is a **directed, weighted regulatory network in which every edge has a traceable evidence source**.

---

## 3. Key Features at a Glance

| Feature | Description |
|---|---|
| **Mechanistic, not purely associative** | Explicitly models a two-component control loop of forward activation plus homeostatic feedback, giving edges with direction and mechanistic meaning |
| **Pseudotime driven** | Orders cells and assigns branches with Monocle2 (DDRTree), converting sparse snapshots into pseudotime sequences |
| **Information-theoretic initial network** | Kraskov k-nearest-neighbor mutual information, with CLR background correction and rank normalization within each TF |
| **External prior constraints** | Built-in ChIP-Atlas TF lists; downloads and integrates ChIP-seq binding evidence; supports ten genome assemblies |
| **Nonlinear dose response** | Uses the Hill function to describe smooth, saturating, and potentially cooperative regulation |
| **Verifiable stability** | The system converges to a unique equilibrium in the positive orthant under an explicit step-size bound, with mathematically proven stability rather than empirical observation |
| **Hybrid optimization** | Genetic algorithm (GA) global search plus gradient ascent local refinement, balancing escape from local optima with fast convergence |
| **Train-then-transfer design** | Full training is applied only to high-confidence relationships; parameters are transferred to all candidates, and strength is re-estimated separately to control compute |
| **Weights decoupled from priors** | Final edge weights are re-estimated from expression fitting rather than copied directly from prior scores |
| **Multi-gate terminal filtering** | Combines nine features across four groups into an importance score (IS), with TF rescue |
| **Two network outputs** | Returns both loose (exploratory) and strict (high-confidence) networks |
| **Deterministic and exactly reproducible** | With fixed random seeds, results are fully reproducible; chunked writes keep memory usage controlled |
| **Parallel acceleration** | Multi-core parallelism based on `parallel::mclapply` (set `ncores = 1` on Windows) |

---

## 4. Scope and Limitations (Read the Boundaries First)

> [!NOTE]
> The paper explicitly states the design boundaries of scDARI. **Understanding the boundaries first is essential for correct use and interpretation.**

**Suitable use cases**

- You have scRNA-seq data with cell type annotations and care about regulatory relationships during development, differentiation, or disease progression.
- You want a **directed, weighted, mechanistically interpretable** TF-to-TG network rather than undirected correlation.
- You study **activating regulation**, in which a TF acts as an activator that promotes target gene expression.
- You need to connect single-cell findings to an independent large cohort (for example, survival analysis) to form testable hypotheses.

**Not suitable or outside the model scope**

- scDARI **models only activating regulation. It does not model repression or other regulatory modes**.
- The model is **pairwise and phenomenological**. It does not include multi-regulator combinatorial control.
- It assumes a single, fixed demand set point and **does not model bistability, moving set points, or persistent non-steady-state behavior**.
- The inferred edges are **testable hypotheses, not confirmed interactions**. 
---

## 5. Key Terms First (No Background Required)

| Term | Plain explanation |
|---|---|
| **GRN** (gene regulatory network) | A directed relationship graph in which nodes are genes and edges are TF-to-TG regulatory relationships |
| **TF** (transcription factor) | The regulator, a gene that binds DNA and controls the expression of other genes; acts as a switch or controller |
| **TG** (target gene) | The regulated gene, the executor |
| **scRNA-seq** (single-cell RNA sequencing) | Single-cell RNA sequencing, which measures gene expression at single-cell resolution |
| **Pseudotime** | The ordering of static cells along a developmental or disease trajectory; a relative time coordinate, not physical time |
| **Branch** | A fork in the trajectory, for example stem cells differentiating into different cell types |
| **Metacell** | A group of neighboring cells along pseudotime, averaged over nonzero expression to form a more robust, compact time point |
| **iGRN** (initial GRN) | The initial weighted network obtained from mutual information plus ChIP-Atlas priors; it decides which relationships enter dynamical modeling and provides initial strength |
| **MI** (mutual information) | A statistic measuring the nonlinear dependence of two variables, without assuming linearity |
| **CLR** (context likelihood of relatedness) | Corrects each mutual information edge against its row and column backgrounds, removing broad background associations |
| **ChIP-Atlas** | A public database of ChIP-seq binding evidence, providing the external prior of which targets a TF may bind |
| **Hill function** | A smooth, saturating, S-shaped dose-response curve describing regulator concentration to saturated activity |
| **R (effect efficiency)** | A smooth gate that is strongly closed below the threshold tau and open above it |
| **S (feedback strength)** | A signed homeostatic feedback term: positive below demand, negative above demand, and exactly zero at the demand point |
| **tau** | The binarization threshold that converts continuous strength into present or absent edges |
| **GA (genetic algorithm)** | A global optimization method that first samples broadly across the parameter space to avoid local optima |
| **IS (importance score)** | The terminal weighted score combining nine features, which decides whether an edge is retained |
| **loose / strict network** | The loose network (retained if any branch supports it, for exploration) and the strict network (only complete, conserved edges across branches) |

---

## 6. How the Method Works: A Plain-Language Guide

### 6.1 Overall intuition: narrow down suspects first, then verify by simulation

Think of scDARI as a rigorous investigator reconstructing who commands whom from a collection of cell snapshots:

- **Step 1, build the time axis.** Single-cell data is a set of static photos without time labels. scDARI first orders the photos along the developmental trajectory with pseudotime and assigns branches at forks. It then aggregates neighboring cells into metacells, turning sparse, noisy individual photos into a small number of clear, robust time points.
- **Step 2, narrow down candidate relationships (iGRN).** It uses mutual information to find TFs and TGs with nonlinear expression dependence, then overlays the external ChIP-Atlas record that the TF can indeed bind the target gene, producing a candidate network with initial strength. This step narrows the investigation rather than drawing conclusions.
- **Step 3, build and train the dynamical model.** For each candidate relationship, mathematical equations describe how the TF drives the TG and how feedback returns the system to its demand level. A genetic algorithm plus gradient ascent repeatedly adjusts parameters to test whether the mechanism can reproduce the real observed expression.
- **Step 4, re-estimate strength and apply multi-gate filtering.** The trained model parameters are transferred to all candidate relationships, and each edge's strength is re-estimated separately so that its weight comes from fitting quality rather than the prior. Finally, nine features are scored, well-supported edges are conservatively retained, and loose and strict networks are returned.

### 6.2 Three core mathematical components

**1. The Hill function: translating expression into saturated activity**

Real regulation is not a simple linear relationship. There is almost no effect when the regulator is scarce, the effect rises rapidly once the regulator increases, and it saturates when there is even more. The Hill function describes exactly this smooth, saturating, potentially cooperative S-shaped response:

\[
H_{K,n}(z)=\frac{z^{n}}{K+z^{n}},\qquad z>0
\]

Here \(K>0\) is the apparent dissociation constant (the expression level at half saturation), and \(n>0\) is the Hill coefficient (\(n>1\) means positive cooperativity, \(n=1\) no cooperativity, and \(0<n<1\) negative cooperativity). The function takes values in \([0,1)\) and is strictly increasing. The TF and TG each pass through a Hill function to obtain saturated activities \(v_i\) and \(v_j\).

**2. Effect efficiency R: a smooth gate that automatically closes weak relationships**

The initial network gives each edge a strength \(\theta_{ij}\in[0,1]\). The effect efficiency \(R\) is a smooth gating function of this strength. When strength is below the threshold tau, \(R\) is strongly suppressed (the gate is closed, so the relationship barely participates in the dynamics). When strength is above tau, \(R\) increases monotonically and is normalized to 1 at strength 1. It multiplies both update equations and only adjusts the time scale.

**3. Feedback strength S: an automatic thermostat**

The model uses a steady-state demand set point rather than an arbitrary expression level for control. Let the demand saturated activity be \(\tilde v\in(0,1)\). When target activity \(v_j\) is below demand, \(S>0\), promoting TF upregulation. When it is above demand, \(S<0\), promoting TF downregulation. When it equals demand, \(S=0\). Like a thermostat, this automatically pulls the system back to the demand level.

### 6.3 The two-component control loop: two equations describe the whole mechanism

Treating pseudotime as a continuous time variable, scDARI describes the regulation between a TF and a TG with a coupled pair of equations:

\[
\frac{dy}{dt}=\alpha_1 R\,(v_i-v_j),\qquad
\frac{dx}{dt}=\alpha_2 \rho R\,S
\]

- **The first equation (target gene equation):** TG change follows the difference between the TF saturated activity and the TG saturated activity. \(R\) decides how open this transmission path is, and \(\alpha_1\) is the time-scale conversion factor. \(R\) suppresses weak relationship templates below tau, while strong relationships retain their dynamics almost without attenuation.
- **The second equation (transcription factor equation):** The TF self-regulates according to feedback \(S\), upregulating below demand and downregulating above demand. The bounded factor \(\rho(x)=\frac{x}{x+0.01}\in[0,1)\) removes the driving force at \(x=0\) and **ensures TF expression never becomes negative**.

These two equations form a minimal two-component control loop: **forward activation transmits the regulator's activity, while self-correcting feedback maintains the system at the demand set point.**

### 6.4 Discretization, training, and strength re-estimation

The model is fitted in discrete form on metacells. It advances from metacell \(k-1\) to metacell \(k\), with correction terms \(\beta_1,\beta_2\) that absorb systematic bias:

\[
y_k=y_{k-1}+\alpha_1 R\,(v_i-v_j)\,\Delta T_k+\beta_1,
\]
\[
x_k=x_{k-1}+\alpha_2 \rho R\,S\,\Delta T_k+\beta_2
\]

The objective maximized during training is:

\[
L=-100\big(\mathrm{MSE}+\beta_1^2+\beta_2^2+P_{\mathrm{stab}}\big)
\]

Here MSE is the mean squared residual of both equations, the squared \(\beta\) terms constrain the correction terms toward zero, and \(P_{\mathrm{stab}}\ge 0\) is a discrete stability penalty that guarantees Euler-step stability. Each selected high-confidence relationship is trained independently: the genetic algorithm first performs global search, then gradient ascent refines locally from the GA optimum, and the refined point becomes the seed for the next GA round.

After training, **the model parameters are fixed, and only the regulatory strength of each candidate relationship is re-optimized within \([0.01,0.99]\)**, recording its strength and fitting loss. By default, the fit with the smallest loss is retained as the prediction for that relationship, decoupling the final edge weight from the prior.

### 6.5 Branch integration and terminal filtering

- For relationships appearing in multiple branches: binary edge calls take the **union**, while continuous strength and loss are **weighted-averaged** by the number of cells in each branch.
- At the terminal stage, quantile gating is applied to nine features across four groups, and the results are rescaled and weighted into the importance score IS.
- Connectivity rescue (TF rescue) ensures each TF retains at least a certain number of targets, preventing valuable TFs from being dropped entirely.
- The final output consists of two networks: loose (retained if detected in at least one branch, for exploration) and strict (only complete, conserved edges across branches, for high-confidence analysis).

### 6.6 Why the stability is verifiable

The paper rigorously analyzes the continuous system with classical planar dynamical systems tools: positive-orthant invariance, a unique interior equilibrium, local stability determined by Jacobian eigenvalues, exclusion of internal periodic orbits with the Bendixson-Dulac criterion, and global convergence proved with a trapping region and the Poincare-Bendixson theorem. The discrete forward Euler update maps the continuous eigenvalues inside the unit circle under an **explicit step-size bound**, and the stability penalty in the training objective enforces this bound. The fitted parameters therefore describe a nonnegative, unique, demand-driven, and stably converging steady-state process, rather than merely looking stable by empirical observation.

---

## 7. Installation Guide (Step by Step, with Dependencies and Troubleshooting)

### 7.1 System and R version

- We recommend **R 4.x**. Development and full testing were based on **R 4.4** (the `DESCRIPTION` does not hard-code a minimum R version, so any recent 4.x release works).
- **Linux or macOS** is recommended for multi-core parallelism. Windows also works, but all parallel steps require `ncores = 1`.
- Some dependencies compile from source. On Linux, a basic compilation toolchain (`gcc`, `g++`, `make`) is recommended.

### 7.2 Install the underlying CRAN and Bioconductor dependencies

The package `Imports` are installed automatically when the main package is installed, but the tutorial script also uses some helper packages. We recommend preparing the environment in the following order.

**Step 1: Install the version-locked `igraph` and `dplyr` (for Monocle compatibility)**

`order_pseudotime_and_divide_branches` internally warns that Monocle is incompatible with newer `igraph` versions and recommends `igraph 2.0.3`.

```r
# igraph 2.0.3 (source installation from the CRAN Archive)
if (!requireNamespace("igraph", quietly = TRUE) ||
    packageVersion("igraph") != "2.0.3") {
  install.packages(
    "https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.0.3.tar.gz",
    repos = NULL, type = "source"
  )
}

# dplyr 1.1.4
if (!requireNamespace("dplyr", quietly = TRUE) ||
    packageVersion("dplyr") != "1.1.4") {
  install.packages(
    "https://cran.r-project.org/src/contrib/Archive/dplyr/dplyr_1.1.4.tar.gz",
    repos = NULL, type = "source"
  )
}
```

**Step 2: Install CRAN helper packages**

```r
CRAN_packages = c(
  "Seurat", "Matrix", "utils", "SeuratObject", "parallel",
  "minpack.lm", "stats", "ggplot2", "ggrepel", "methods",
  "VGAM", "parmigene", "data.table", "GA", "DDRTree",
  "BiocManager", "devtools", "peakRAM", "qs2"
)
for (pac in CRAN_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of CRAN package [", pac, "] is ", packageVersion(pac))
}
```

**Step 3: Install Bioconductor packages**

```r
Bioconductor_packages = c("Biobase", "BiocGenerics", "monocle", "S4Vectors")
for (pac in Bioconductor_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    BiocManager::install(pac)
  }
  message("The version of Bioconductor package [", pac, "] is ", packageVersion(pac))
}
```

### 7.3 Install scDARI from GitHub

```r
# Option 1: install directly from GitHub (recommended)
if (!requireNamespace("scDARI", quietly = TRUE)) {
  devtools::install_github("hth-buaa/scDARI")
}

# Option 2: clone or download the repository first, then install locally
# devtools::install("/path/to/scDARI")
```

### 7.4 Load and verify

```r
library(scDARI)
library(DDRTree)   # required for the trajectory and branching step
packageVersion("scDARI")   # expected output: 1.0
```

> [!TIP]
> Parallel steps may not release memory immediately. Restart the R session if needed. Because every function writes results to disk, you can continue after a restart directly from the saved intermediate files instead of rerunning from the beginning.

### Platform and parallel notes

- **Linux / macOS:** supports `parallel::mclapply` multi-core parallelism; you can set `ncores = parallel::detectCores() - 1`.
- **Windows:** `mclapply` does not support multi-core execution on Windows. **Every `ncores` argument must be set to 1**, otherwise an error occurs or execution falls back to serial mode.
- For working directories, the tutorial uses WSL2 paths by default (such as `/mnt/i/scDARI`) and also supports native Linux paths. Running heavy computation under a Windows drive-letter path is not recommended.

---

## 8. Workflow Overview (Six Parts)

The entire pipeline is organized into six parts. **Every scDARI function is self-contained: it creates and enters its own working folder, saves results to disk, and restores the original working directory on exit.** Each part can therefore be rerun independently after loading the required intermediate files.

```mermaid
flowchart TD
    A["Part 0 Load data<br/>Seurat object: counts layer plus seurat_annotations"] --> B["Part 1 Data preprocessing<br/>Define TF sets, TG sets, and count matrices"]
    B --> C["Part 2 Pseudotime, branches, grouping<br/>Ordering, forks, aggregation into metacells"]
    C --> D["Part 3 Build the initial network iGRN<br/>Mutual information plus CLR plus ChIP-Atlas priors plus tau"]
    D --> E["Part 4 Dynamical modeling<br/>Select training set, initialize parameters, GA plus gradient ascent"]
    E --> F["Part 5 Predict the final GRN<br/>Chunked inference, best selection, IS filtering"]
    F --> G["loose GRN (exploratory)<br/>strict GRN (high confidence)"]
```

| Part | Goal | Core functions |
|---|---|---|
| **Part 0** | Prepare a Seurat object with a counts layer and cell type labels | (data preparation, no scDARI function) |
| **Part 1** | Define TF and TG sets and build the downstream count matrices | `get_TFs_from_priors`, `filter_TGs`, `get_expression_matrix` |
| **Part 2** | Pseudotime ordering, branch assignment, metacell grouping | `get_interest_cell_type_data`, `order_pseudotime_and_divide_branches`, `get_genes_pseudotime_info`, `cell_grouping` |
| **Part 3** | Build and refine the initial network iGRN, compute tau, obtain branch iGRN | `calculate_iGRN`, `filter_iGRN_by_ChIP_Atlas_priors`, `get_cell_type_tau`, `get_branch_iGRN` |
| **Part 4** | Train a dynamical regression model for each branch | `select_training_set`, `initialize_params`, `model_train` |
| **Part 5** | Infer, select, and filter the final GRN | `get_data_for_inferring_GRN`, `infer_GRN`, `select_best_prediction`, `filter_GRN` |

---

## 9. Quick Start: End-to-End Code with Explanations

> The following shows the **core calls and key arguments** for each part, helping you build a complete code skeleton. The line-by-line version with every argument fully explained is in [`scDARI_guide_line.R`](./scDARI_guide_line.R) at the repository root.

### Part 0: Load and prepare data

The tutorial example uses the PBMC data from SeuratData. The key is to obtain a Seurat object with a counts layer and cell type labels.

```r
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

Working_directory = "/mnt/i/scDARI"   # WSL2 path; change as needed
setwd(Working_directory)

# Example data (PBMC)
scRNAseq = pbmcMultiome.SeuratData::pbmc.rna

# If this is a legacy Seurat v4 Assay, first upgrade to the v5 Assay5
if (class(scRNAseq[["RNA"]]) == "Assay") {
  scRNAseq[["RNA"]] = SeuratObject::CreateAssay5Object(
    counts = scRNAseq[["RNA"]]@counts
  )
}

# Cell type labels are in the metadata column seurat_annotations.
# If the column is absent, add it manually:
# scRNAseq@meta.data$seurat_annotations = your_cell_type_labels

# Keep only the cell types relevant to the target trajectory, then unify labels
scRNAseq = S4Vectors::subset(
  scRNAseq,
  subset = seurat_annotations %in% c("CD14 Mono", "CD16 Mono")
)
scRNAseq@meta.data$original_seurat_annotations =
  scRNAseq@meta.data$seurat_annotations
scRNAseq@meta.data$seurat_annotations = "Mono"

qs2::qs_save(scRNAseq, file = "./scRNAseq.qs2")
```

### Part 1: Data preprocessing (TFs, TGs, count matrices)

**1.1 Identify TFs (`get_TFs_from_priors`, a five-stage pipeline)**

```r
scRNAseq = qs2::qs_read("./scRNAseq.qs2")

genome_assembly = "hg38"   # supports hg38/hg19/mm10/mm9/rn6/dm6/dm3/ce11/ce10/sacCer3
excluded_cell_types_in_priors = "NotExclude"   # disable cell type keyword filtering

# Expression quality thresholds (three absolute plus three quantile thresholds, all must hold)
TFs = get_TFs_from_priors(
  scRNAseq = scRNAseq,
  genome_assembly = genome_assembly,
  min_TF_nonzero_freq = 0.05,
  min_TF_nonzero_mean = 0.10,
  min_TF_overall_mean = 0.05,
  min_TF_nonzero_freq_quantile = 0.01,
  min_TF_nonzero_mean_quantile = 0.01,
  min_TF_overall_mean_quantile = 0.00,
  timeout = 60,
  distance_from_TSS = 10,          # kb from TSS; options are 1, 5, or 10
  delay_time = 0.1,
  excluded_cell_types_in_priors = excluded_cell_types_in_priors,
  prior_min_TG_number = 100,       # a TF must have at least this many nonzero targets
  prior_top_n_keep = 18900,
  prior_top_q_keep = 1.00
)
```

Internally, the function takes candidates from the built-in ChIP-Atlas list and keeps TFs present in the data, filters by expression quality, downloads (and caches) the target table for each qualified TF, cleans and rejects TFs with too few targets, and finally simplifies to retain TF names. **If slow network access causes individual downloads to fail, add the files manually and rerun. Cached files are reused.**

**1.2 Filter target genes (`filter_TGs`)**

```r
TGs = filter_TGs(
  scRNAseq = scRNAseq,
  forced_feature_calculation = TRUE,
  min_TG_nonzero_freq = 0.01,
  min_TG_nonzero_mean = 0,
  min_TG_overall_mean = 0,
  min_TG_nonzero_freq_quantile = 0,
  min_TG_nonzero_mean_quantile = 0,
  min_TG_overall_mean_quantile = 0
)
```

**1.3 Build the TF/TG count matrices (`get_expression_matrix`)**

```r
Basic_Info = get_expression_matrix(
  TFs = TFs,
  TGs = TGs,
  scRNAseq = scRNAseq
)
# Returns four elements: scRNAseq_for_GRN, gene_for_GRN, TFs, TGs
qs2::qs_save(Basic_Info, file =
  "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
```

### Part 2: Pseudotime, branches, and metacells

**2.1.1 Prepare data for the cell type of interest**

```r
Basic_Info = qs2::qs_read(
  "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
interest_cell_type = unique(
  Basic_Info[["scRNAseq_for_GRN"]]@meta.data[["seurat_annotations"]])
ncores = parallel::detectCores() - 1   # set to 1 on Windows

interest_cell_type_data = get_interest_cell_type_data(
  Basic_Info = Basic_Info,
  interest_cell_type = interest_cell_type,
  ncores = ncores
)
```

**2.1.2 Pseudotime ordering and interactive branch assignment (run in the console)**

```r
library(DDRTree)
interest_cell_type_Branches = order_pseudotime_and_divide_branches(
  interest_cell_type_data = interest_cell_type_data,
  auto_param_selection = TRUE
)
```

> [!WARNING]
> This is an **interactive function** based on `readline` and cannot be run inside a non-interactive Rscript task. It saves trajectory plots (`interest_Pseudotime_in_trajectory.png`, `interest_AllCellState_in_trajectory.png`, and others), then asks in the console for the number of branches and the state IDs from root to tip for each branch (space separated). For the example Mono data, the inputs are: branch count `3`, with branch states `1 2`, `1 3 4`, and `1 3 5`.

**2.2.1 Extract pseudotime expression vectors for each gene**

```r
interest_cell_type_genes_pseudotime_info = get_genes_pseudotime_info(
  interest_cell_type_Branches = interest_cell_type_Branches,
  interest_cell_type_data = interest_cell_type_data,
  alpha_TF = 0.28, alpha_TG = 0.36, alpha_cell = 1,
  w_TFNER = 0, w_TFNERR = 1, w_TFNEA = 0, w_TFNEAR = 0,
  w_TGNER = 0, w_TGNERR = 1, w_TGNEA = 0, w_TGNEAR = 0,
  ncores = ncores,
  sparsity_cut = NULL
)
```

Each gene receives an importance score from four expression features (nonzero expression ratio NER and its rank NERR, nonzero-cell mean NEA and its rank NEAR). A gene is retained only when its score is strictly above `quantile(score, alpha)`.

**2.2.2 Adaptive cell grouping**

```r
# First construct three strictly increasing x calibration points from mean branch cell count
n_cell = round(mean(unlist(
  interest_cell_type_genes_pseudotime_info[[1]][["Branches_n_cell"]])))
fit_scale_factor = 1.05
points_x = c(
  round(n_cell * 0.5 * fit_scale_factor),
  round(n_cell * 1.05),
  round(n_cell * 1.5 * fit_scale_factor)
)

# The three y points correspond to the value before, at, and after the target minimum cell count
n_min_expected = 2
points_y = c(n_min_expected - 1, n_min_expected, n_min_expected + 1)  # c(1, 2, 3)

interest_cell_type_group = cell_grouping(
  interest_cell_type_genes_pseudotime_info =
    interest_cell_type_genes_pseudotime_info,
  points_x_for_fitting_nc_and_nmin = points_x,
  points_y_for_fitting_nc_and_nmin = points_y,
  ncores = ncores
)
```

`cell_grouping` fits \(y=c\ln(ax+b)\) with three \((x,y)\) calibration points to determine the minimum cells per group, `n_min`, then groups cells adaptively along pseudotime and averages nonzero expression for each gene in each group. **A target of 8 to 15 groups per branch is recommended. For very sparse data, keep at least 5 groups.**Set the parameters points_x_for_fitting-nc_and_nmin and points_y_for_fitting-nc_and_nmin based on your own data situation, research needs, and computer performance to control the number of cell groups.

### Part 3: Build the initial network iGRN

**3.1.1 Mutual information plus CLR**

```r
set.seed(123)
interest_cell_type_iGRN_all = calculate_iGRN(
  interest_cell_type_data = interest_cell_type_data,
  interest_cell_type_genes_pseudotime_info =
    interest_cell_type_genes_pseudotime_info,
  replicate_time = 1,
  k = 2,
  noise = 0,
  seed = 123,
  keep_all_edges = TRUE
)
```

`calculate_iGRN` estimates the nonlinear dependence of TGs and TFs with Kraskov k-nearest-neighbor mutual information (`parmigene::knnmi.cross`), applies CLR background correction (z-scores computed separately for rows and columns and combined as the square root of the sum of squares), and then performs rank normalization within each TF column to \((0,1]\).

**3.1.2 Refine with ChIP-Atlas priors**

```r
interest_cell_type_iGRN = filter_iGRN_by_ChIP_Atlas_priors(
  interest_cell_type_iGRN = interest_cell_type_iGRN_all,
  min_scale = 0.99,
  theta_i_top_quantile = 1.00,
  theta_i_top_n = 3000,
  theta_i_absolute_min = 0,
  TG_rescue_number = 0,
  ncores = ncores
)
```

After refinement, nonzero edges fall roughly in \((0.1,0.92]\), zero edges remain zero, and all-zero rows and columns are removed.

**3.2 Compute the binarization threshold tau, and 3.3 obtain branch iGRN**

```r
interest_cell_type_tau = get_cell_type_tau(interest_cell_type_iGRN)
# tau = max(min(theta > 0) - 0.005, 0.005)

interest_cell_type_branch_iGRN = get_branch_iGRN(
  interest_cell_type_iGRN = interest_cell_type_iGRN,
  interest_cell_type_group = interest_cell_type_group,
  ncores = ncores
)
```

`get_branch_iGRN` only performs subset mapping, copying the full-network strengths to each branch. **It does not recompute any strength.**

### Part 4: Train the dynamical model

**4.1 Partition the training set**

```r
interest_cell_type_branch_training_set = select_training_set(
  interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
  interest_cell_type_tau = interest_cell_type_tau,
  interest_cell_type_group = interest_cell_type_group,
  top_n_for_max_theta_in_each_regulon = 1,
  max_theta_retention_rate_in_tops = 1,
  max_theta_retention_rate_in_all = 1,
  retention_number_of_tops = 9999999,
  refine = TRUE,
  keep_all_TF = TRUE,
  top_ratio_in_refine = 1,
  ncores = ncores
)
```

It takes the top N separately for each TF (strongest target) and each TG (strongest regulator), and uses their union as the initial training set. With `refine = TRUE`, it further keeps only reciprocal top relationships, while `keep_all_TF` ensures each TF retains at least one candidate. A training set of roughly 50 to 2000 pairs is recommended.

**4.2 Initialize parameters, and 4.3 train**

```r
initial_params = initialize_params()   # no input; returns initial values and bounds for 11 parameters

interest_cell_type_branch_model_train_all = model_train(
  interest_cell_type_branch_training_set =
    interest_cell_type_branch_training_set,
  initial_params = initial_params,
  interest_cell_type_group = interest_cell_type_group,
  interest_cell_type_tau = interest_cell_type_tau,
  interest_cell_type_genes_pseudotime_info =
    interest_cell_type_genes_pseudotime_info,
  max_epochs = 500, early_stop = 10,
  eps_theta = 1e-3, eps_loss = 1e-5,
  popSize_ga = 50, maxiter_ga = 150,
  pcrossover_ga = 0.5, pmutation_ga = 0.5,
  parallel_ga = FALSE, seed_ga = 123,
  iterations_grad = 30, ncores_grad = 1,
  ncores = ncores
)
```

Stopping conditions are evaluated by priority: reaching the maximum number of epochs, no improvement for `early_stop` consecutive epochs, predicted strength converging to \(\theta_i\), or loss improvement below `eps_loss`. After training, low-quality fits (for example, relationships whose integrated strength is below tau) can be removed according to the stated rules.

### Part 5: Infer and filter the final network

**5.1 Prepare inference data, and 5.2 infer in chunks**

```r
interest_cell_type_branch_data_for_GRN_infer = get_data_for_inferring_GRN(
  interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
  interest_cell_type_group = interest_cell_type_group,
  n_part = ncores, ncores = ncores
)

interest_cell_type_pGRN = infer_GRN(
  interest_cell_type_branch_data_for_GRN_infer =
    interest_cell_type_branch_data_for_GRN_infer,
  interest_cell_type_tau = interest_cell_type_tau,
  interest_cell_type_branch_model_train =
    interest_cell_type_branch_model_train,
  interest_cell_type_group = interest_cell_type_group,
  select_cell_type = NULL, select_branch = NULL,
  each = 100000,      # maximum candidate pairs per chunk; directly controls peak memory
  ncores = ncores
)
```

`infer_GRN` applies the trained model of each branch to all candidate TF-TG pairs and re-optimizes strength. Candidate pairs are chunked at a fixed size, and **each chunk is written to disk by default (qs2 when available, otherwise RDS), keeping only lightweight file references**. This prevents a large relationship-by-model matrix from accumulating in memory. For small data, set `keep_in_memory = TRUE` to reproduce the all-in-memory behavior.

**5.3 Select the best prediction for each relationship**

```r
interest_cell_type_pGRN = select_best_prediction(
  interest_cell_type_pGRN = interest_cell_type_pGRN,
  interest_cell_type_genes_pseudotime_info =
    interest_cell_type_genes_pseudotime_info,
  interest_cell_type_iGRN = interest_cell_type_iGRN,
  Basic_Info = Basic_Info,
  interest_cell_type_tau = interest_cell_type_tau,
  topn_max = 1, topn_min = 1, topn_ratio = 0.2,
  fix_factor = 1, min_scale = 0,
  each = each, ncores = ncores
)
```

This function combines multiple trained models into a single strength and loss per relationship by loss weighting, integrates across branches by cell count, normalizes within each TF, and produces the key table `pred_summary`.

**5.4 Terminal filtering to obtain the final network**

```r
# Simplest: use the built-in gating, rescaling, and weight defaults (see the table in 11.3)
interest_cell_type_pGRN = filter_GRN(
  interest_cell_type_pGRN = interest_cell_type_pGRN,
  IS_quan_cut_off = 0.02,
  rescue_TF = TRUE,
  min_TG_per_TF = 1,
  TF_rescue_quantile_threshold = 0
)

# To customize, pass the three named lists using the names in section 11.3:
# interest_cell_type_pGRN = filter_GRN(
#   interest_cell_type_pGRN = interest_cell_type_pGRN,
#   feat_cut_off_threshold = feat_cut_off_threshold,
#   feat_scale_min = feat_scale_min,
#   feat_weights = feat_weights
# )
```

The returned object finally contains `pred_summary_loose` and `pred_summary_strict`. You can export columns such as `TF`, `TG`, and `IS` to build downstream network tables or visualizations.

---

## 10. Function Reference (29 Exported Functions)

> The NAMESPACE exports **29 functions**. The table below groups them by pipeline. The first 18 are workflow functions, followed by directly callable core math components, internal training functions, and a utility function.

### 10.1 Workflow functions (18)

| Function | Part | Purpose |
|---|---|---|
| `get_TFs_from_priors` | Part 1 | Selects TFs from the built-in ChIP-Atlas list and expression quality, and downloads and processes priors |
| `filter_TGs` | Part 1 | Filters target genes by expression quality thresholds |
| `get_expression_matrix` | Part 1 | Merges TF/TG sets and extracts count matrices for GRN construction |
| `get_interest_cell_type_data` | Part 2 | Prepares per-cell-type GRN data (removes all-zero genes and cells, and more) |
| `order_pseudotime_and_divide_branches` | Part 2 | Orders cells and assigns branches interactively with Monocle2/DDRTree |
| `get_genes_pseudotime_info` | Part 2 | Extracts pseudotime expression profiles and applies gene-score filtering |
| `cell_grouping` | Part 2 | Groups cells adaptively along pseudotime and computes within-group nonzero expression |
| `calculate_iGRN` | Part 3 | Builds the initial association matrix with kNN mutual information and CLR |
| `filter_iGRN_by_ChIP_Atlas_priors` | Part 3 | Refines iGRN with dual-threshold QC using ChIP-Atlas priors |
| `get_cell_type_tau` | Part 3 | Computes the binarization threshold tau for each cell type |
| `get_branch_iGRN` | Part 3 | Extracts branch iGRN (subset only, no recomputation) |
| `select_training_set` | Part 4 | Selects high-confidence training relationships and attaches group-level features |
| `initialize_params` | Part 4 | Builds the shared template of 11 initial parameters and bounds |
| `model_train` | Part 4 | Trains the model for each branch with GA plus gradient ascent |
| `get_data_for_inferring_GRN` | Part 5 | Expands candidate relationships and attaches group-level TFE/TGE features |
| `infer_GRN` | Part 5 | Applies models in chunks and re-optimizes strength for each pair |
| `select_best_prediction` | Part 5 | Combines models by loss, integrates branches, and normalizes |
| `filter_GRN` | Part 5 | Feature gating plus importance scoring plus TF rescue; outputs the final network |

### 10.2 Core math components (5)

| Function | Purpose |
|---|---|
| `Hill_cal(x, Dissociation_Constant, Hill_Coefficient)` | Computes the Hill saturation function \(H_{K,n}(x)=x^n/(K+x^n)\), returning fractional saturated activity in \([0,1)\) |
| `R_cal(theta_TF_TG, tau, r1, r2, r3, r4, r5)` | Computes effect efficiency (smooth gating); strongly attenuated below tau, with \(R(1)=1\) |
| `S_cal(s, v, v_tilde)` | Computes feedback strength (signed): positive below demand and negative above demand |
| `loss_cal(data, params, params_names, tau, Tslot_K)` | Computes the pure prediction loss for a single TF-TG pair |
| `theta_p_cal(data, best_params, params_names, tau, Tslot_K)` | With model parameters fixed, re-estimates the optimal strength of a single pair using Brent search (bounded to \([0.01,0.99]\)) |

### 10.3 Internal training functions (5, advanced use)

| Function | Purpose |
|---|---|
| `gradient_ascent_train(...)` | Gradient ascent for local parameter refinement (with adaptive step size and line search) |
| `f_train_cal(...)` | Computes the training objective value for a single TF-TG pair |
| `f_train_cal_gr(...)` | Numerically computes the gradient of the training objective |
| `f_train_context(...)` | Builds a fixed training context for a single regulon |
| `f_train_core(...)` | Evaluates the training objective based on a prebuilt context |

### 10.4 Utility function (1)

| Function | Purpose |
|---|---|
| `print_run_stats(monitor)` | Formats runtime and peak memory output (used with `peakRAM`) |

> Besides this document, the full arguments of each function are available in R with `?function_name`, with the corresponding documentation under `man/`.

---

## 11. Input Requirements and Output Structure

### 11.1 Input: a valid Seurat object

**Requirements:**

1. **Seurat v5 Assay5 format** with a **counts layer** (raw counts recommended). Legacy v4 Assay objects must first be converted with `SeuratObject::CreateAssay5Object`.
2. Cell type labels must be present in the metadata column **`seurat_annotations`**.
3. If only an expression matrix is available without raw counts, store it as the counts layer; the downstream workflow still works.
4. We recommend keeping only the relevant cell types for the research question first, then unifying the labels.

### 11.2 Key intermediate objects and final output

**`Basic_Info` (returned by `get_expression_matrix`)** contains four elements:

- `scRNAseq_for_GRN`: the Seurat object restricted to the union of TFs and TGs.
- `gene_for_GRN`: the deduplicated, sorted union of genes.
- `TFs`, `TGs`: the coordinated input gene lists.

**`interest_cell_type_group` (returned by `cell_grouping`)** contains for each cell type:

- `Branches_n_group`: the number of valid groups in each branch (0 on failure).
- `Branches_n_k`: the number of cells in each group; `n_min`: the fitted minimum cell threshold.
- `Branches_T_k`, `Branches_Tslot_k`: group endpoint pseudotime and interval lengths.
- `Branches_TFE_T`, `Branches_TGE_T`: within-group nonzero expression means for TFs and TGs (NA when the whole group is zero).

**`pred_summary` (the core integrated table produced by `select_best_prediction`)**, with key column groups:

| Column prefix or name | Meaning |
|---|---|
| `theta_p_branchN`, `loss_branchN` | Strength and loss for each branch |
| `FG.theta_p`, `FG.Loss` | Strength and loss integrated by cell count weighting |
| `FG.theta_p_norm.R`, `FG.Loss_norm.R` | Within-TF normalized strength and loss, and their ranks |
| `FG.theta_i`, `FG.theta_i.R` | The observed iGRN prior strength and its rank (rank 0 when \(\theta_i=0\)) |
| `F.*`, `G.*` | TF and TG expression features (nonzero ratio NZER, nonzero mean NEA, overall mean EA) and normalized ranks |

**Final return of `filter_GRN`**: the input object is augmented with

- `pred_summary`: each feature gains a `.C` prepared column, plus the importance score `IS` and logical columns `filter_keep`, `rescue_keep`, and `keep`.
- **`pred_summary_loose`**: rows with `keep = TRUE`.
- **`pred_summary_strict`**: complete cases within the loose set (obtained with `stats::na.omit`).

### 11.3 The nine terminal filtering features and default parameters

`filter_GRN` applies quantile gating to nine features across four groups (`feat_cut_off_threshold`), min-max rescales the surviving positive values (`feat_scale_min`), and combines them by weight (`feat_weights`) into IS. The table below shows the built-in defaults, matching the source exactly:

| Group | Feature | Meaning | Gating quantile | Rescale minimum | Weight |
|---|---|---|---:|---:|---:|
| Dynamic fit | `FG.theta_p_norm.R` | Within-TF rank of re-estimated strength | 0.48 | 0.22 | 0.25 |
| Dynamic fit | `FG.Loss_norm.R` | Within-TF rank of fitting loss (lower is better; transformed to 1 minus the value) | 0.63 | 0.55 | 0.00 |
| Initial network | `FG.theta_i.R` | Within-TF rank of iGRN prior strength | 0.67 | 0.26 | 0.26 |
| TF expression | `F.NZER.R` | Rank of TF nonzero expression ratio | 0.24 | 0.64 | 0.15 |
| TF expression | `F.NZEA.R` | Rank of TF nonzero-cell expression mean | 0.32 | 0.75 | 0.11 |
| TF expression | `F.EA.R` | Rank of TF overall expression mean | 0.77 | 0.39 | 0.09 |
| TG expression | `G.NZER.R` | Rank of TG nonzero expression ratio | 0.23 | 0.56 | 0.03 |
| TG expression | `G.NZEA.R` | Rank of TG nonzero-cell expression mean | 0.33 | 0.43 | 0.07 |
| TG expression | `G.EA.R` | Rank of TG overall expression mean | 0.21 | 0.31 | 0.04 |

- The nine weights sum to **1.00**.
- The global IS quantile gate, `IS_quan_cut_off`, defaults to **0.02**. Larger values retain fewer edges.
- TF rescue is enabled by default: `rescue_TF = TRUE`, `min_TG_per_TF = 1`, and `TF_rescue_quantile_threshold = 0`.

---

## 12. Folders Generated at Runtime

The functions create and enter the following folders under the current working directory (and restore the original directory on exit). We recommend dedicating the working directory to a single analysis project:

| Folder | Used by |
|---|---|
| `1.1 Data Preprocessing - Get TFs From Database` | `get_TFs_from_priors` (including the `ChIP_Atlas_Priors` subdirectory) |
| `1.2 Data Preprocessing - Filter TGs` | `filter_TGs` |
| `1.3 Data Preprocessing - Filter Expression Matrix` | `get_expression_matrix` |
| `2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment` | `get_interest_cell_type_data`, `order_pseudotime_and_divide_branches` |
| `2.2 Data Processing - Cell Grouping` | `get_genes_pseudotime_info`, `cell_grouping` |
| `3 get iGRN` | `calculate_iGRN`, `filter_iGRN_by_ChIP_Atlas_priors`, `get_cell_type_tau`, `get_branch_iGRN` |
| `4 Build Prediction Model` | `initialize_params`, `select_training_set`, `model_train` |
| `5 Infer GRN` | `get_data_for_inferring_GRN`, `infer_GRN`, `select_best_prediction`, `filter_GRN` |
| `5 Infer GRN/pGRN_chunks` | Chunked write directory for `infer_GRN` (customizable with `chunk_dir`) |

---

## 13. How to Interpret the Final Results (loose and strict)

**An edge is retained in one of two ways:** the importance score reaches the high-score quantile gate (`filter_keep`), or TF rescue adds a TF that would otherwise have too few targets (`rescue_keep`). The two logical columns are combined into `keep`.

- **`pred_summary_loose` (loose network):** retained if any branch supports it, including edges missing in some branches. **Suitable for exploratory analysis and hypothesis generation.**
- **`pred_summary_strict` (strict network):** only complete cases within the loose set without missing values across branches, namely core, conserved relationships. **Suitable for high-confidence analysis.**
- **A higher `IS` (importance score) means stronger evidence.** It is the weighted sum of the nine features after gating and rescaling, and ranking is more commonly used than the absolute value.
- Each row is a directed **TF-to-TG** edge carrying integrated strength, loss, and supporting features. You can export the `TF`, `TG`, and `IS` columns to build network tables or visualizations.

> A further reminder: these edges are **testable predictions, not confirmed interactions**. The paper also outlines downstream validation routes, such as testing binding with ChIP-qPCR or CUT&RUN, confirming direct regulation with reporter assays, and establishing causality with CRISPR perturbation combined with expression and phenotype experiments.

---

## 14. Computational Resources, Complexity, and Runtime

Let \(n_c\) be the number of cells, \(n_g\) the number of retained genes, \(n_p\) the number of prior-gated candidate relationships, and \(n_m\) the number of branch metacells.

| Stage | Time complexity |
|---|---|
| Information-theoretic stage (one kNN search per relationship) | \(O(n_p n_c\log n_c)\) |
| Single-pair dynamical fitting (E epochs, GA plus gradient) | \(O\big(E(P I+S_g n_{\mathrm{par}})\,n_m\big)\) |
| Total (with w workers) | Approximately the single-pair cost multiplied by \(n_p\) and divided by w |
| Terminal gating and rescue | \(O(n_p)\) |

**Memory usage is \(O(n_g n_c+n_p)\)**: the algorithm never forms or inverts a dense \(n_g\times n_g\) matrix. The largest working objects are the expression matrix and the per-relationship feature table. The chunked writes of `infer_GRN` further reduce the peak memory of the large relationship-by-model matrix to a single chunk.

> Dynamical optimization is the dominant term because every GA individual and finite-difference evaluation re-integrates over all metacells. In practice, lowering `each` reduces memory, processing in batches with `select_cell_type` and `select_branch` helps, and increasing `ncores` shortens wall-clock time (except on Windows).

---

## 15. Frequently Asked Questions and Troubleshooting

**Q1: Parallel execution errors or hangs on Windows?**
Windows does not support multi-core `mclapply`. Set every `ncores` and `n_part` to 1. Heavy computation is better run on Linux, WSL2, or macOS.

**Q2: What if a TF download fails in `get_TFs_from_priors` (URL not found or download error)?**
Slow networks or timeouts can cause individual files to fail. Read `download_information.rds` to inspect the failures, manually download using the `url` to the `destination`, rename a file such as `ETS1.10.tsv` to `ETS1.tsv`, and then rerun the function. Successful files are cached and reused directly.

**Q3: A branch returns 0 groups (grouping failure)?**
This means the branch cannot satisfy the nonzero observation constraint. Lower `n_min_expected` to reduce `n_min`, or upstream raise `alpha_TF` and `alpha_TG` to retain fewer genes, increase nonzero-ratio weights, or set a detection-frequency gate in `sparsity_cut` to reduce gene sparsity. If there are too many groups, do the reverse.

**Q4: Why does the trajectory branch step ask me to enter numbers?**
`order_pseudotime_and_divide_branches` is an interactive function and must run in the console. Based on the saved trajectory plots, enter the branch count and the state IDs for each branch. It cannot be called with a non-interactive Rscript. If the branch count is not ideal, set `auto_param_selection = FALSE` and adjust arguments such as `ncenter`.

**Q5: Out of memory or OOM errors?**
Lower `ncores` in `infer_GRN`, run in batches with `select_cell_type` and `select_branch`, and keep the default disk-write mode (`keep_in_memory = FALSE`).

**Q6: Can the results be reproduced exactly?**
Yes. Set `set.seed(123)` before steps with random processes such as `calculate_iGRN`, and use seed arguments such as `seed` and `seed_ga`. The method itself is deterministic and bitwise reproducible.

**Q7: Why does the package not include example data?**
This package does not contain a `data/` example dataset. The tutorial uses the PBMC dataset from SeuratData (`pbmcMultiome.SeuratData`). You can also use your own Seurat object directly, as long as it meets the [input requirements](#11-input-requirements-and-output-structure).

**Q8: Why is `igraph` locked to 2.0.3?**
Because Monocle is incompatible with newer `igraph` versions. This is an environment compatibility requirement for the trajectory step, and scDARI itself does not call igraph directly.

---

## 16. Citation

scDARI has been accepted by **...**. The final volume, pages, and DOI are subject to the published version. Before the official information is available, you may temporarily use the following entry and complete the corresponding fields after publication:

```bibtex
@article{scdari2026,
  title   = {scDARI: A Discrete Dynamical Model for Activation-Based Gene
             Regulatory Network Inference from scRNA-seq Data},
  author  = {Huang, Taihang},
  journal = {...},
  year    = {2026},
  note    = {Accepted; replace with final volume, pages, and DOI upon publication}
}
```

> The full derivations and proofs of the methodological statements (mutual information, CLR, the Hill function, two-component dynamics, hybrid optimization, and nine-feature filtering) are in the main paper and supplementary materials.

---

## 17. Contact and License

- **Author / maintainer:** Taihang Huang
- **Email:** huangtaihang@buaa.edu.cn
- **Repository:** [github.com/hth-buaa/scDARI](https://github.com/hth-buaa/scDARI)
- **License:** [MIT License](./LICENSE.md), Copyright (c) 2026 scDARI authors

This package builds on a range of excellent open-source tools, including Seurat, Monocle2, parmigene, ChIP-Atlas, GA, and ggplot2. We gratefully acknowledge them.

<div align="center">

**If scDARI helps your research, please star the repository on GitHub and cite the paper.**

</div>

> （注：部分内容由豆包 AI 生成）
