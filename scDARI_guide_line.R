################################################################################
################################################################################
################################################################################
#####                                                                      #####
#####     A Guide to Constructing GRNs with scDARI from scRNA-seq Data     #####
#####                                                                      #####
################################################################################
################################################################################
################################################################################


### Use R v4.4


### The pipeline is organized into six parts:
# Part 0 - Loading data: prepare a Seurat object with a counts layer and cell type labels.
# Part 1 - Data preprocessing: define the TF set, the target-gene (TG) set and the counts matrices used downstream.
# Part 2 - Pseudotime, branching and grouping: order cells along pseudotime, split them into branches, and aggregate cells into metacell groups.
# Part 3 - Initial GRNs: build the information-based initial GRN (iGRN), set the regulatory threshold tau, and derive branch iGRNs.
# Part 4 - Model building: train one DARI regression model per branch.
# Part 5 - GRN prediction: infer, select and filter the final GRN.

# Every scDARI function is self-contained and saves its result to disk,
# so each part can be re-run independently after loading the required intermediate files.


### Environment and path setup
Sys.setenv(LANGUAGE = "en") # Use English for system messages.
options(stringsAsFactors = FALSE) # Do not auto-convert strings to factors.
rm(list = ls()) # Clear the global environment.
gc() # Release unused memory.

# Working directory for all subsequent steps.
Working_directory = "/mnt/i/scDARI" # WSL2 path (recommended).
# Working_directory = "I:/scDARI" # Windows path (not recommended).
# Working_directory = "/home/scDARI" # Native Linux path (available).
setwd(Working_directory)





##############################################################################
##############################################################################
###                                                                        ###
###   Preparations: Installing R Packages and Setting Up the Environment   ###
###                                                                        ###
##############################################################################
##############################################################################

# Most dependencies work with 2024-2026 releases; pinned versions below are for reference only.

# Install igraph 2.0.3 and dplyr 1.1.4 from the CRAN archive.
if (!requireNamespace("igraph", quietly = TRUE) || packageVersion("igraph") != "2.0.3") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.0.3.tar.gz", repos = NULL, type = "source")
}
if (!requireNamespace("dplyr", quietly = TRUE) || packageVersion("dplyr") != "1.1.4") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/dplyr/dplyr_1.1.4.tar.gz", repos = NULL, type = "source")
}

# Install CRAN packages.
CRAN_packages = c("Seurat", "Matrix", "utils", "SeuratObject", "parallel", 
                  "minpack.lm", "stats", "ggplot2", "ggrepel", "methods", 
                  "VGAM", "parmigene", "data.table", "GA", "DDRTree", 
                  "BiocManager", "devtools", "peakRAM", "qs2")
for (pac in CRAN_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of CRAN package [", pac, "] is ", packageVersion(pac))
}
# ↓↓↓ Expected output ↓↓↓ #
# The version of CRAN package [Seurat] is 5.5.1
# The version of CRAN package [Matrix] is 1.7.6
# The version of CRAN package [utils] is 4.4.1
# The version of CRAN package [SeuratObject] is 5.4.0
# The version of CRAN package [parallel] is 4.4.1
# The version of CRAN package [minpack.lm] is 1.2.4
# The version of CRAN package [stats] is 4.4.1
# The version of CRAN package [ggplot2] is 4.0.3
# The version of CRAN package [ggrepel] is 0.9.8
# The version of CRAN package [methods] is 4.4.1
# The version of CRAN package [VGAM] is 1.1.14
# The version of CRAN package [parmigene] is 1.1.1
# The version of CRAN package [data.table] is 1.18.6.1
# The version of CRAN package [GA] is 3.2.5
# The version of CRAN package [DDRTree] is 0.1.6
# The version of CRAN package [BiocManager] is 1.30.27
# The version of CRAN package [devtools] is 2.5.2
# The version of CRAN package [peakRAM] is 1.0.2
# The version of CRAN package [qs2] is 0.5.0
# ↑↑↑ Expected output ↑↑↑ #

# Install Bioconductor packages.
Bioconductor_packages = c("Biobase", "BiocGenerics", "monocle", "S4Vectors")
for (pac in Bioconductor_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    BiocManager::install(pac)
  }
  message("The version of Bioconductor package [", pac, "] is ", packageVersion(pac))
}
# ↓↓↓ Expected output ↓↓↓ #
# The version of Bioconductor package [Biobase] is 2.66.0
# The version of Bioconductor package [BiocGenerics] is 0.52.0
# The version of Bioconductor package [monocle] is 2.34.0
# The version of Bioconductor package [S4Vectors] is 0.44.0
# ↑↑↑ Expected output ↑↑↑ #

# Install scDARI package from GitHub repository.
if (!requireNamespace("scDARI", quietly = TRUE)) {
  devtools::install_github("hth-buaa/scDARI")
}
message("The version of CRAN package [scDARI] is ", packageVersion("scDARI"))
# ↓↓↓ Expected output ↓↓↓ #
# The version of CRAN package [scDARI] is 1.0
# ↑↑↑ Expected output ↑↑↑ #

# Load required packages.
library(scDARI)
library(DDRTree)

# Memory note: parallel steps may not release memory immediately.
# Restart the R session if needed; the modular design lets you resume from saved files.





################################
################################
###                          ###
###   Part 0: Loading Data   ###
###                          ###
################################
################################

# The example is the PBMC scRNA-seq dataset from SeuratData, held in a Seurat object.
# A raw count matrix (genes x cells) is recommended;
# if only an expression matrix is available, store it as the counts layer and the rest of the workflow remains valid.




############################################################
#                                                          #
# 0.1 Loading the Raw Seurat Object of the Example Dataset #
#                                                          #
############################################################
setwd(Working_directory)

# Download pbmcMultiome.SeuratData_0.1.4.tar.gz (about 267.5 MB) first:
# http://seurat.nygenome.org/src/contrib/pbmcMultiome.SeuratData_0.1.4.tar.gz
if (!requireNamespace("pbmcMultiome.SeuratData", quietly = TRUE) || 
    packageVersion("pbmcMultiome.SeuratData") != "0.1.4") {
  install.packages("./pbmcMultiome.SeuratData_0.1.4.tar.gz", repos = NULL, type = "source")
}

scRNAseq = pbmcMultiome.SeuratData::pbmc.rna

# Inspect scRNA-seq Seurat object.
base::print(scRNAseq)
# ↓↓↓ Expected output ↓↓↓ #
# An object of class Seurat 
# 36601 features across 11909 samples within 1 assay 
# Active assay: RNA (36601 features, 0 variable features)
#  2 layers present: counts, data
# ↑↑↑ Expected output ↑↑↑ #




############################################################
#                                                          #
# 0.2 Upgrading the Seurat v4 Object to a Seurat v5 Object #
#                                                          #
############################################################
setwd(Working_directory)

# scDARI expects the Seurat v5 Assay5 format; convert a legacy v4 Assay if present.
if (base::class(scRNAseq[["RNA"]]) == "Assay") {
  scRNAseq[["RNA"]] = SeuratObject::CreateAssay5Object(counts = scRNAseq[["RNA"]]@counts)
}
base::print(base::class(scRNAseq[["RNA"]])) # Expected output: Assay5 (SeuratObject)
# ↓↓↓ Expected output ↓↓↓ #
# [1] "Assay5"
# attr(,"package")
# [1] "SeuratObject"
# ↑↑↑ Expected output ↑↑↑ #




##########################
#                        #
# 0.3 Adding Cell Labels #
#                        #
##########################
setwd(Working_directory)

# Cell type labels are read from the seurat_annotations metadata column.
base::print(base::as.data.frame(base::table(scRNAseq@meta.data$seurat_annotations)))
# ↓↓↓ Expected output ↓↓↓ #
#              Var1 Freq
# 1       CD14 Mono 2812
# 2       CD16 Mono  514
# 3       CD4 Naive 1419
# 4         CD4 TCM 1149
# 5         CD4 TEM  298
# 6       CD8 Naive 1410
# 7       CD8 TEM_1  325
# 8       CD8 TEM_2  358
# 9            HSPC   26
# 10 Intermediate B  353
# 11           MAIT  137
# 12       Memory B  371
# 13             NK  468
# 14        Naive B  142
# 15         Plasma   18
# 16           Treg  162
# 17            cDC  198
# 18       filtered 1497
# 19            gdT  146
# 20            pDC  106
# ↑↑↑ Expected output ↑↑↑ #

# If the column is missing, add cell labels manually as a character vector:
# scRNAseq@meta.data$seurat_annotations = your_cell_type_labels.




##########################
#                        #
# 0.4 Sampling the Cells #
#                        #
##########################
setwd(Working_directory)

# Keep only the cell types relevant to the trajectory under study.
# In this monocyte example we retain CD14 Mono and CD16 Mono.
scRNAseq = S4Vectors::subset(scRNAseq, subset = seurat_annotations %in% c("CD14 Mono", "CD16 Mono"))
message(base::ncol(scRNAseq), " cells.") # Expected output: 3326 cells.

# Preserve the original labels, then assign a unified group name to the cells.
scRNAseq@meta.data$original_seurat_annotations = scRNAseq@meta.data$seurat_annotations
scRNAseq@meta.data$seurat_annotations = "Mono"




####################################
#                                  #
# 0.5 Downsampling (Optional Step) #
#                                  #
####################################
setwd(Working_directory)

# Downsampling speeds up the demo but can weaken biological signal.


### Cell downsampling.
# scDARI does not recommend aggressive cell downsampling,
# because cells are later aggregated into metacells (Section 2.2.2) and too few cells harm that step.

# Here we keep 3000 cells for demonstration.
n_cell = 3000

# Rank cells by the fraction of detected genes and keep the top n_cell.
rna_counts = SeuratObject::GetAssayData(scRNAseq, assay = "RNA", layer = "counts")
rna_nonzero_freq = Matrix::colSums(rna_counts > 0) / base::nrow(rna_counts)
top_cells = base::names(rna_nonzero_freq)[base::order(rna_nonzero_freq, decreasing = TRUE)][base::seq_len(n_cell)]
scRNAseq = S4Vectors::subset(scRNAseq, cells = top_cells)
base::print(base::table(scRNAseq@meta.data[["original_seurat_annotations"]]))
# ↓↓↓ Expected output ↓↓↓ #
# CD14 Mono CD16 Mono 
#      2493       507 
# ↑↑↑ Expected output ↑↑↑ #


### Gene downsampling.
# Strategy: drop non-coding RNAs and mitochondrial genes, then keep the most variable genes.

# Fewer genes means faster runs; use about 10000 genes for a full analysis, while this demo keeps 200 for speed.
n_gene = 200

genes = base::setdiff(
  base::rownames(scRNAseq),
  base::grep("(^AC|^AL|^LINC)[0-9]+", base::rownames(scRNAseq), value = TRUE)
)
genes = base::grep("MT-", genes, invert = TRUE, value = TRUE)
scRNAseq = S4Vectors::subset(scRNAseq, features = genes)

scRNAseq = Seurat::NormalizeData(scRNAseq, verbose = FALSE)
scRNAseq = Seurat::FindVariableFeatures(scRNAseq, selection.method = "vst", nfeatures = base::nrow(scRNAseq), verbose = FALSE)

RNA_var_meta = scRNAseq@assays[["RNA"]]@meta.data
base::rownames(RNA_var_meta) = base::rownames(scRNAseq)
RNA_var_meta = RNA_var_meta[base::order(RNA_var_meta$vf_vst_counts_variance.standardized, decreasing = TRUE), ]
genes = base::rownames(RNA_var_meta)[base::seq_len(n_gene)]
scRNAseq = S4Vectors::subset(scRNAseq, features = genes)
base::rm(RNA_var_meta, genes)

base::print(scRNAseq)
# ↓↓↓ Expected output ↓↓↓ #
# An object of class Seurat 
# 200 features across 3000 samples within 1 assay 
# Active assay: RNA (200 features, 200 variable features)
#  2 layers present: counts, data
# ↑↑↑ Expected output ↑↑↑ #




##################################
#                                #
# 0.6 Saving the Example Dataset #
#                                #
##################################
setwd(Working_directory)

# Save the prepared object. qs is faster than saveRDS for large objects.
# base::saveRDS(scRNAseq, file = "./scRNAseq.rds")
qs2::qs_save(scRNAseq, file = "./scRNAseq.qs2")





######################################
######################################
###                                ###
###   Part 1: Data Preprocessing   ###
###                                ###
######################################
######################################

# This part takes the prepared Seurat object from Part 0 (counts layer and cell labels) and defines the gene universe for GRN inference:
# - TFs (regulators): must be expressed in the data and supported by ChIP-seq evidence downloaded from ChIP-Atlas.
# - TGs (targets): only need to pass scRNA-seq expression-quality thresholds.
# The two sets are merged into the counts matrices stored in Basic_Info, which is the input to Part 2.




#######################
#                     #
# 1.1 Identifying TFs #
#                     #
#######################

# [get_TFs_from_priors] runs five stages in order:
#  1) start from the built-in ChIP-Atlas TF list for the chosen assembly and keep TFs present in the scRNA-seq data;
#  2) filter those candidates by expression quality;
#  3) download one ChIP-seq target-gene table per qualified TF (cached);
#  4) clean the tables and reject TFs with too few valid targets;
#  5) simplify the retained tables and return the TF names.
?get_TFs_from_priors


### Load inputs.
setwd(Working_directory)
scRNAseq = qs2::qs_read("./scRNAseq.qs2") # Must contain a counts layer.

# Genome assembly: selects the built-in TF list and builds the download URLs.
# Supported: hg38, hg19, mm10, mm9, rn6, dm6, dm3, ce11, ce10, sacCer3.
genome_assembly = "hg38"

# Keywords used to drop irrelevant ChIP-Atlas sample columns by cell type.
excluded_cell_types_in_priors = "NotExclude" # "NotExclude" disables keyword filtering.
# excluded_cell_types_in_priors = base::c("pbmc", "Peripheral", "blood", "mononuclear")


### Expression-quality thresholds.
# Three metrics are computed per gene from raw counts:
#   nonzero_freq  : fraction of cells with count > 0;
#   nonzero_mean  : mean expression within cells with count > 0 only;
#   overall_mean  : mean expression over all cells, zeros included.
# Each metric also has a genome-wide percentile rank (0 = lowest, 1 = highest).
# A candidate TF is kept only when ALL six conditions below hold at once.
# Set any threshold to 0 to disable that condition.
min_TF_nonzero_freq = 0.05 # Absolute minimum detected-cell fraction.
min_TF_nonzero_mean = 0.10 # Absolute minimum conditional mean.
min_TF_overall_mean = 0.05 # Absolute minimum overall mean.
min_TF_nonzero_freq_quantile = 0.01 # Minimum percentile rank of nonzero_freq.
min_TF_nonzero_mean_quantile = 0.01 # Minimum percentile rank of nonzero_mean.
min_TF_overall_mean_quantile = 0.00 # Minimum percentile rank of overall_mean.


### Download and prior-size settings.
timeout = 60 # Seconds allowed for one file before the download is marked failed.
distance_from_TSS = 10 # Target genes within this distance (kb) of the TSS; 1/5/10.
prior_min_TG_number = 100 # A TF needs at least this many non-zero targets to be kept.
prior_top_n_keep = 18900 # Absolute cap on targets retained per TF.
prior_top_q_keep = 1.00 # Proportional cap; the smaller of the two caps applies.


### Run (first pass): some downloads may fail on a slow network.
monitor = peakRAM::peakRAM({
  TFs = get_TFs_from_priors(
    scRNAseq = scRNAseq,
    genome_assembly = genome_assembly,
    min_TF_nonzero_freq = min_TF_nonzero_freq,
    min_TF_nonzero_mean = min_TF_nonzero_mean,
    min_TF_overall_mean = min_TF_overall_mean,
    min_TF_nonzero_freq_quantile = min_TF_nonzero_freq_quantile,
    min_TF_nonzero_mean_quantile = min_TF_nonzero_mean_quantile,
    min_TF_overall_mean_quantile = min_TF_overall_mean_quantile,
    timeout = timeout,
    distance_from_TSS = distance_from_TSS,
    delay_time = 0.1,
    excluded_cell_types_in_priors = excluded_cell_types_in_priors,
    prior_min_TG_number = prior_min_TG_number,
    prior_top_n_keep = prior_top_n_keep,
    prior_top_q_keep = prior_top_q_keep
  )
})
# ↓↓↓ Running Logs ↓↓↓ #
# Folder created: 1.1 Data Preprocessing - Get TFs From Database.
# The current working directory has been switched to: /mnt/i/scDARI/1.1 Data Preprocessing - Get TFs From Database.
# Run: Retrieve TFs from prior database. Time: 2026-11-10 11:32:25.659882.
# Get TFs from ChIP-Atlas.
# Select ChIP-Atlas TFs present in scRNA-seq data.
# Extract raw gene-by-cell count matrix for expression quantification.
# Compute per-gene expression statistics (non-zero frequency, mean in non-zero cells, overall mean).
# Add percentile ranks for each feature (0 = lowest, 1 = highest).
# Apply expression quality filters.
# Extract TFs passing all quality thresholds.
# Initialize download status tracker.
# Set up ChIP-Atlas prior download directory.
# Download ChIP-Atlas target gene data for each TF.
# [1/21] [ok] AUTS2 - successful - 0.9004562 secs
# [2/21] [ok] BACH2 - successful - 3.138019 secs
# [3/21] [ok] BCL11B - successful - 16.17771 secs
# [4/21] [ok] DACH1 - successful - 18.39009 secs
# [5/21] [fail] ETS1 - URL not found or download error - 1.310264 mins
# [6/21] [ok] HES1 - successful - 1.34583 mins
# [7/21] [ok] ID2 - successful - 1.360779 mins
# [8/21] [ok] KLF12 - successful - 1.471289 mins
# [9/21] [ok] LEF1 - successful - 1.677684 mins
# [10/21] [fail] LMNA - URL not found or download error - 2.68161 mins
# [11/21] [ok] MLLT3 - successful - 2.753972 mins
# [12/21] [ok] NR3C2 - successful - 2.774808 mins
# [13/21] [ok] PRKCQ - successful - 2.864579 mins
# [14/21] [ok] RORA - successful - 2.892468 mins
# [15/21] [ok] S100A9 - successful - 2.906917 mins
# [16/21] [ok] SCML4 - successful - 2.927948 mins
# [17/21] [ok] SMYD3 - successful - 2.944449 mins
# [18/21] [ok] STAT4 - successful - 2.975972 mins
# [19/21] [ok] TCF7 - successful - 3.291532 mins
# [20/21] [ok] TCF7L2 - successful - 3.9346 mins
# [21/21] [ok] ZEB1 - successful - 4.463102 mins
# Save download information.
# Process raw priors: remove STRING column, filter cell types, compute mean intensity, normalize & transform, filter low-quality data.
# Save processed priors.
# Simplify priors into TF-TG intensity.
# Save simplified processed priors.
# Extract final TFs for downstream analysis.
# The current working directory has been switched to: /mnt/i/scDARI.
# Finish: Retrieve TFs from prior database. Time: 2026-11-10 11:36:56.3236.
# Running time: 4.511062 mins
# ↑↑↑ Running Logs ↑↑↑ #

message("Get ", base::length(TFs), " TFs, ", print_run_stats(monitor))
# Expected output: Get 14 TFs, running: 0 hours 4 mins 31 secs, peak RAM: 0 GB 149 MB


### Check failed downloads.
download_information = readRDS("./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/download_information.rds")
base::print(download_information[download_information$status == "URL not found or download error", ])
# ↓↓↓ Expected output ↓↓↓ #
#                                                           url                                                                             destination                          status          time
# ETS1 https://chip-atlas.dbcls.jp/data/hg38/target/ETS1.10.tsv /mnt/i/scDARI/1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/ETS1.tsv URL not found or download error  1.00205 mins
# LMNA https://chip-atlas.dbcls.jp/data/hg38/target/LMNA.10.tsv /mnt/i/scDARI/1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/LMNA.tsv URL not found or download error 1.002222 mins
# ↑↑↑ Expected output ↑↑↑ #

# For each failed TF, manually download the file listed in $url to the path in $destination (e.g. ETS1, LMNA fail on the first pass).
# Note: The downloaded files ETS1.10.tsv and LMNA.10.tsv must be renamed to ETS1.tsv and LMNA.tsv; otherwise, they are meaningless.


### Re-run: cached files are reused, so failed TFs are recovered.
setwd(Working_directory)
monitor = peakRAM::peakRAM({
  TFs = get_TFs_from_priors(
    scRNAseq = scRNAseq,
    genome_assembly = genome_assembly,
    min_TF_nonzero_freq = min_TF_nonzero_freq,
    min_TF_nonzero_mean = min_TF_nonzero_mean,
    min_TF_overall_mean = min_TF_overall_mean,
    min_TF_nonzero_freq_quantile = min_TF_nonzero_freq_quantile,
    min_TF_nonzero_mean_quantile = min_TF_nonzero_mean_quantile,
    min_TF_overall_mean_quantile = min_TF_overall_mean_quantile,
    timeout = timeout,
    distance_from_TSS = distance_from_TSS,
    delay_time = 0.1,
    excluded_cell_types_in_priors = excluded_cell_types_in_priors,
    prior_min_TG_number = prior_min_TG_number,
    prior_top_n_keep = prior_top_n_keep,
    prior_top_q_keep = prior_top_q_keep
  )
})
message("Get ", base::length(TFs), " TFs, ", print_run_stats(monitor))
# Expected output: Get 16 TFs, running: 0 hours 0 mins 8 secs, peak RAM: 0 GB 300 MB

### Inspect and save.
base::print(utils::head(TFs))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "BACH2"  "BCL11B" "DACH1"  "ETS1"   "HES1"   "KLF12" 
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(TFs, file = "./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")




#####################
#                   #
# 1.2 Filtering TGs #
#                   #
#####################

# [filter_TGs] computes the same three metrics and percentile ranks as 1.1 over all genes,
# keeps genes passing all thresholds, and caches the feature table.
?filter_TGs


### Load inputs and set thresholds.
setwd(Working_directory)
scRNAseq = qs2::qs_read("./scRNAseq.qs2") # Must contain a counts layer.

# Same metric definitions as in 1.1; all six conditions must hold, 
# and 0 disables a condition.
min_TG_nonzero_freq = 0.01
min_TG_nonzero_mean = 0
min_TG_overall_mean = 0
min_TG_nonzero_freq_quantile = 0
min_TG_nonzero_mean_quantile = 0
min_TG_overall_mean_quantile = 0

# [forced_feature_calculation]:
#   TRUE  -> recompute the metrics and overwrite the cached table;
#   FALSE -> load the cached TG_features_all.rds when it exists.
forced_feature_calculation = TRUE


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  TGs = filter_TGs(
    scRNAseq = scRNAseq,
    forced_feature_calculation = forced_feature_calculation,
    min_TG_nonzero_freq = min_TG_nonzero_freq,
    min_TG_nonzero_mean = min_TG_nonzero_mean,
    min_TG_overall_mean = min_TG_overall_mean,
    min_TG_nonzero_freq_quantile = min_TG_nonzero_freq_quantile,
    min_TG_nonzero_mean_quantile = min_TG_nonzero_mean_quantile,
    min_TG_overall_mean_quantile = min_TG_overall_mean_quantile
  )
})
message("Get ", base::length(TGs), " TGs, ", print_run_stats(monitor))
# Expected output: Get 177 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 3 MB

base::print(utils::head(TGs)) 
# ↓↓↓ Expected output ↓↓↓ #
# [1] "A2M"    "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AGAP1" 
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(TGs, file = "./1.2 Data Preprocessing - Filter TGs/TGs.qs2")





#########################################################
#                                                       #
# 1.3 Generating Counts Matrices for TFs/TGs Expression #
#                                                       #
#########################################################

# [get_expression_matrix] merges the TF and TG sets,
# subsets the Seurat object to that union,
# and returns the harmonized inputs for GRN construction.
?get_expression_matrix


### Load inputs.
setwd(Working_directory)
TFs = qs2::qs_read("./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
TGs = qs2::qs_read("./1.2 Data Preprocessing - Filter TGs/TGs.qs2")
scRNAseq = qs2::qs_read("./scRNAseq.qs2")


### Run.
monitor = peakRAM::peakRAM({
  Basic_Info = get_expression_matrix(
    TFs = TFs,
    TGs = TGs,
    scRNAseq = scRNAseq
  )
})
message(base::length(Basic_Info[["TFs"]]), " TFs, ",
        base::length(Basic_Info[["TGs"]]), " TGs, ",
        base::ncol(Basic_Info[["scRNAseq_for_GRN"]]), " cells, ",
        print_run_stats(monitor))
# Expected output: 16 TFs, 177 TGs, 3000 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 10 MB


### Inspect the four returned elements.
# scRNAseq_for_GRN: Seurat object restricted to the union of TFs and TGs.
base::print(Basic_Info[["scRNAseq_for_GRN"]])
# ↓↓↓ Expected output ↓↓↓ #
# An object of class Seurat 
# 177 features across 3000 samples within 1 assay 
# Active assay: RNA (177 features, 177 variable features)
#  2 layers present: counts, data
# ↑↑↑ Expected output ↑↑↑ #

# gene_for_GRN: sorted de-duplicated union of TFs and TGs.
base::print(utils::head(Basic_Info[["gene_for_GRN"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "A2M"    "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AGAP1" 
# ↑↑↑ Expected output ↑↑↑ #

# TFs / TGs: the harmonized input gene lists (sorted, de-duplicated).
base::print(utils::head(Basic_Info[["TFs"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "BACH2"  "BCL11B" "DACH1"  "ETS1"   "HES1"   "KLF12" 
# ↑↑↑ Expected output ↑↑↑ #

base::print(utils::head(Basic_Info[["TGs"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "A2M"    "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AGAP1" 
# ↑↑↑ Expected output ↑↑↑ #

# Note: gene_for_GRN, TFs and TGs are derived from the inputs only and are not intersected with the object's features,
# whereas scRNAseq_for_GRN silently keeps only features available in the object.


### Save.
qs2::qs_save(Basic_Info, file = "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")





#######################################################################
#######################################################################
###                                                                 ###
###   Part 2: Inferring Pseudotime, Branching, and Grouping Cells   ###
###                                                                 ###
#######################################################################
#######################################################################

# Part 2 adds the time axis and turns it into compact pseudotime-series inputs for modeling:
#   2.1  For each cell type, infer a trajectory with Monocle2 (DDRTree), assign pseudotime,
#        and divide the cells into branches from the trajectory plot.
#   2.2  On every branch, order cells by pseudotime, extract TF expression (TFE) and TG expression (TGE),
#        then group consecutive cells adaptively and average their non-zero expression.




########################################################
#                                                      #
# 2.1 Pseudotime Analysis and Cell Branch Partitioning #
#                                                      #
########################################################



###########################################################
# 2.1.1 Obtaining Relevant Data of Cell Types of Interest #
###########################################################

# [get_interest_cell_type_data] processes each cell type independently:
# it subsets the GRN-ready object, removes all-zero genes/cells,
# optionally filters by zero-expression rate, and rebuilds the TF/TG sets for that cell type.
?get_interest_cell_type_data


### Load inputs.
setwd(Working_directory)
Basic_Info = qs2::qs_read("./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")

# Cell types to analyze; values must exist in seurat_annotations.
interest_cell_type = base::unique(
  Basic_Info[["scRNAseq_for_GRN"]]@meta.data[["seurat_annotations"]]
)
base::print(interest_cell_type) # Example output: Mono.

# Parallel cores for mclapply (Unix/macOS only); use 1 on Windows.
ncores = parallel::detectCores() - 1 # 78 in development
# ncores = 1 # Windows.


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_data = get_interest_cell_type_data(
    Basic_Info = Basic_Info,
    interest_cell_type = interest_cell_type,
    ncores = ncores
  )
})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 42 MB

# Each cell type returns 4 elements:
# interest_scRNAseq_for_GRN, interest_gene_for_GRN, interest_TFs, interest_TGs.
base::print(interest_cell_type_data[[1]][["interest_scRNAseq_for_GRN"]])
# ↓↓↓ Expected output ↓↓↓ #
# An object of class Seurat 
# 177 features across 3000 samples within 1 assay 
# Active assay: RNA (177 features, 177 variable features)
#  2 layers present: counts, data
# ↑↑↑ Expected output ↑↑↑ #

base::print(utils::head(interest_cell_type_data[[1]][["interest_gene_for_GRN"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "A2M"    "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AGAP1" 
# ↑↑↑ Expected output ↑↑↑ #

base::print(utils::head(interest_cell_type_data[[1]][["interest_TFs"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "BACH2"  "BCL11B" "DACH1"  "ETS1"   "HES1"   "KLF12" 
# ↑↑↑ Expected output ↑↑↑ #

base::print(utils::head(interest_cell_type_data[[1]][["interest_TGs"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "A2M"    "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AGAP1" 
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_data, file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")




##################################################################################
# 2.1.2 Pseudotemporal Ordering and Branching Analysis of Cell Types of Interest #
##################################################################################

# [order_pseudotime_and_divide_branches] builds a Monocle2 DDRTree trajectory per cell type,
# saves the CellDataSet (CDS) and trajectory plots, then asks the user to read the branch structure from those plots.
# This is an interactive function: run it in the console, not in a non-interactive Rscript job.
?order_pseudotime_and_divide_branches


### Load inputs.
setwd(Working_directory)
interest_cell_type_data = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")


### Choose DDRTree parameters.
# TRUE  -> use DDRTree defaults (demonstrated here);
# FALSE -> forward the manual arguments ([maxIter], [sigma], [lambda], [ncenter], [param.gamma], [tol]) to monocle::reduceDimension.
auto_param_selection = TRUE
# Tip: tune ncenter in manual mode to change the number of branches
# (e.g. ncenter = 4 often yields a single branch on small datasets).


### Run and answer the prompts using the saved plots.
library(DDRTree)
monitor = peakRAM::peakRAM({
  interest_cell_type_Branches = order_pseudotime_and_divide_branches(
    interest_cell_type_data = interest_cell_type_data,
    auto_param_selection = auto_param_selection
  )
  # Manual alternative:
  # interest_cell_type_Branches = order_pseudotime_and_divide_branches(
  #   interest_cell_type_data = interest_cell_type_data,
  #   auto_param_selection = FALSE, ncenter = 4
  # )
})

# Plots are saved in ".../2.1 .../<CellType>/":
#   interest_Pseudotime_in_trajectory.png   -> darkest color marks the trajectory start (lowest pseudotime);
#   interest_AllCellState_in_trajectory.png -> numbers identify every cell state.

# One console interaction per cell type:
#   1) enter the number of branches;
#   2) for each branch, enter the space-separated state IDs along that branch, from root to tip.

# A root state can be shared by several branches. For Mono enter:
#   Please enter the number of branches ... : 3
#   Please enter the state IDs for branch 1 : 1 2
#   Please enter the state IDs for branch 2 : 1 3 4
#   Please enter the state IDs for branch 3 : 1 3 5

# State 1 is the shared root; states 2, 4 and 5 are the terminal branches.

# ↓↓↓ Running Logs ↓↓↓ #
# ...
# Interactively input the number of branches (based on visualization results in: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/cell_type/).
# Please enter the number of branches based on the pseudotime 2D visualization (e.g., 3) (e.g., 5): 3
# Interactively input the integer vector of cell state order for each branch (based on visualization results in: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/cell_type/).
# Please enter the integer vector of cell state order for branch 1 (space-separated) (e.g. 1 2 3 4) (e.g. 1 2 5):
#   1 2
# Please enter the integer vector of cell state order for branch 2 (space-separated) (e.g. 1 2 3 4) (e.g. 1 2 5):
#   1 3 4
# Please enter the integer vector of cell state order for branch 3 (space-separated) (e.g. 1 2 3 4) (e.g. 1 2 5):
#   1 3 5
# Extracting pseudotime and cell states for each branch.
# ...
# ↑↑↑ Running Logs ↑↑↑ #

message(print_run_stats(monitor))
# Expected output: running: 0 hours 1 mins 1 secs, peak RAM: 1 GB 90 MB


### Inspect: a named list per cell type; each branch is a data frame of cells sorted by ascending pseudotime, with columns Pseudotime and State.
base::print(utils::head(interest_cell_type_Branches[[1]][[1]], n = 3)) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
#                    Pseudotime State
# GCCTTGCGTTTATTCG-1 0.00000000     1
# GCCTCGACAGTCTAAT-1 0.04192661     1
# AATCATGTCCAATAGC-1 0.05205994     1
# ↑↑↑ Expected output ↑↑↑ #


### Save.
qs2::qs_save(interest_cell_type_Branches, file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2")




##############################################################
#                                                            #
# 2.2 Cell Grouping and Group-Wise Information Specification #
#                                                            #
##############################################################



####################################################################
# 2.2.1 Retrieving Pseudotemporal Expression Vectors for Each Gene #
####################################################################

# [get_genes_pseudotime_info] scores genes on each branch from four expression features, filters genes/cells, orders cells by pseudotime,
# and returns the log-normalized TFE and TGE matrices (genes x cells, columns ordered by time).
?get_genes_pseudotime_info


### Load inputs.
setwd(Working_directory)
interest_cell_type_Branches = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2")
interest_cell_type_data = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Gene-score quantile cutoffs.
# Each gene receives an importance score from four features:
# non-zero expression ratio (NER), its rank (NERR), mean in non-zero cells (NEA), and its rank (NEAR).
# A gene is kept with a STRICT comparison score > quantile(score, alpha).
# Consequences worth noting:
#   alpha = 0 keeps all but the single lowest-scoring gene (effectively no cut);
#   alpha = 1 keeps no gene.
alpha_TF = 0.28 # Keep a TF only when its TFIS is strictly above the 0.28 quantile.
alpha_TG = 0.36 # Keep a TG only when its TGIS is strictly above the 0.36 quantile.
# These documented defaults are the recommended cutoffs; raising either value retains fewer genes.

# Feature weights (defaults recommended):
w_TFNER = 0.00 # Weight of the max-normalized TF non-zero expression ratio (NER) 
w_TFNERR = 1.00 # Weight of the rank-normalized TF non-zero expression ratio (NERR) 
w_TFNEA = 0.00 # Weight of the max-normalized TF mean expression in non-zero cells (NEA)
w_TFNEAR = 0.00 # Weight of the rank-normalized TF non-zero expression average (NEAR) 
w_TGNER = 0.00 # Weight of the max-normalized TG non-zero expression ratio (NER)
w_TGNERR = 1.00 # Weight of the rank-normalized TG non-zero expression ratio (NERR) 
w_TGNEA = 0.00 # Weight of the max-normalized TG mean expression in non-zero cells (NEA)
w_TGNEAR = 0.00 # Weight of the rank-normalized TG non-zero expression average (NEAR)


### Cell cutoff: drop cells whose zero fraction across retained genes exceeds alpha_cell. 1 disables cell filtering.
alpha_cell = 1


### Optional detection-frequency filter: [sparsity_cut].
# A nested list named by cell type.
# Each element is a data frame whose rows are TFE and TGE and whose columns are branch1, branch2, ....
# A value is the MINIMUM required non-zero-cell fraction for a gene on that branch;
# genes below it are removed after the TFE/TGE matrices are built.
sparsity_cut = base::list()
sparsity_cut[["Mono"]] = base::as.data.frame(base::matrix(
  0.00, nrow = 2,
  ncol = base::length(interest_cell_type_Branches[["Mono"]]),
  dimnames = base::list(
    base::c("TFE", "TGE"),
    base::paste0("branch", base::seq_along(interest_cell_type_Branches[["Mono"]]))
  )
))
# Here, setting all values in sparsity_cut to 0 disables filtering entirely, producing the same effect as sparsity_cut = NULL.
# In a real analysis, please choose the cutoffs from the research question (0 disables it).

base::print(sparsity_cut[[1]])
# ↓↓↓ Expected output ↓↓↓ #
#     branch1 branch2 branch3
# TFE       0       0       0
# TGE       0       0       0
# ↑↑↑ Expected output ↑↑↑ #


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_genes_pseudotime_info = get_genes_pseudotime_info(
    interest_cell_type_Branches = interest_cell_type_Branches,
    interest_cell_type_data = interest_cell_type_data,
    alpha_TF = alpha_TF, alpha_TG = alpha_TG, alpha_cell = alpha_cell,
    w_TFNER = w_TFNER, w_TFNERR = w_TFNERR, w_TFNEA = w_TFNEA, w_TFNEAR = w_TFNEAR,
    w_TGNER = w_TGNER, w_TGNERR = w_TGNERR, w_TGNEA = w_TGNEA, w_TGNEAR = w_TGNEAR,
    ncores = ncores,
    sparsity_cut = sparsity_cut
  )
})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 0 mins 4 secs, peak RAM: 0 GB 137 MB

# Cells retained per branch after filtering.
base::print(base::unlist(interest_cell_type_genes_pseudotime_info[[1]][["Branches_n_cell"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] 1979 2666 2265
# ↑↑↑ Expected output ↑↑↑ #

# TFE / TGE previews: rows are genes, integer columns are pseudotime positions.
base::print(interest_cell_type_genes_pseudotime_info[[1]][["Branches_TFE"]][[1]][1:3, 1:6]) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
#        1 2      3 4        5 6
# BACH2  0 0 0.0000 0 0.000000 0
# BCL11B 0 0 0.0000 0 0.000000 0
# DACH1  0 0 4.0462 0 4.676402 0
# ↑↑↑ Expected output ↑↑↑ #

base::print(interest_cell_type_genes_pseudotime_info[[1]][["Branches_TGE"]][[1]][1:3, 1:6]) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
#               1 2        3        4        5        6
# ABLIM1 0.000000 0 0.000000 0.000000 0.000000 0.000000
# ACTB   4.605269 0 6.227757 4.913648 6.055687 5.316662
# ADGRB3 0.000000 0 0.000000 0.000000 0.000000 0.000000
# ↑↑↑ Expected output ↑↑↑ #

# Full branch annotation with cell-pseudotime index mapping.
base::print(utils::head(interest_cell_type_genes_pseudotime_info[[1]][["Branches"]][[1]], n = 3)) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
#                    Pseudotime State               cell k~
# GCCTTGCGTTTATTCG-1 0.00000000     1 GCCTTGCGTTTATTCG-1  1
# GCCTCGACAGTCTAAT-1 0.04192661     1 GCCTCGACAGTCTAAT-1  2
# AATCATGTCCAATAGC-1 0.05205994     1 AATCATGTCCAATAGC-1  3
# ↑↑↑ Expected output ↑↑↑ #

# Retained TF names per branch.
base::print(utils::head(interest_cell_type_genes_pseudotime_info[[1]][["Branches_TFs"]][[1]])) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
# [1] "BACH2"  "BCL11B" "DACH1"  "ETS1"   "KLF12"  "LEF1"  
# ↑↑↑ Expected output ↑↑↑ #

# Retained TG names per branch.
base::print(utils::head(utils::head(interest_cell_type_genes_pseudotime_info[[1]][["Branches_TGs"]][[1]]))) # Branch 1
# ↓↓↓ Expected output ↓↓↓ #
# [1] "ABLIM1" "ACTB"   "ADGRB3" "AFF3"   "AIF1"   "ALCAM" 
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_genes_pseudotime_info, file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")



#####################################################################################
# 2.2.2 Grouping Cells and Calculating Valid (Non-Zero) Expression Values per Group #
#####################################################################################

# [cell_grouping] divides pseudotime-ordered cells of each branch into groups and averages non-zero expression per group,
# producing compact time series for the dynamical model.
?cell_grouping


### Load inputs.
setwd(Working_directory)
interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")

# Number of cores for parallel computation. Defaults to 1.
# Parallel processing only works on Unix-like systems; set to 1 on Windows.
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Calibrate the minimum group size.
# Three (x, y) points fit y = c*ln(a*x+b), where x is a branch's total cell count and y is the minimum cells per group;
# the rounded-up prediction is n_min. Both point vectors must be strictly increasing.
n_cell = base::round(base::mean(base::unlist(
  interest_cell_type_genes_pseudotime_info[[1]][["Branches_n_cell"]]
)))
fit_scale_factor = 1.05 # generally >0.8, <1.2
points_x_for_fitting_nc_and_nmin = base::c(
  base::round(n_cell * 0.5 * fit_scale_factor),
  base::round(n_cell * 1.05),
  base::round(n_cell * 1.5 * fit_scale_factor)
)
base::print(points_x_for_fitting_nc_and_nmin)
# ↓↓↓ Expected output ↓↓↓ #
# [1] 1209 2418 3627
# ↑↑↑ Expected output ↑↑↑ #

n_min_expected = 2 # Target minimum cells per group.
points_y_for_fitting_nc_and_nmin = base::c(
  n_min_expected - 1, n_min_expected, n_min_expected + 1
)
base::print(points_y_for_fitting_nc_and_nmin)
# ↓↓↓ Expected output ↓↓↓ #
# [1] 1 2 3
# ↑↑↑ Expected output ↑↑↑ #

# To force a desired n_min at the current cell count, place an (x, y) anchor at
# x = n_cell (times 1 to 1.1) and y = that n_min.


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_group = cell_grouping(
    interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
    points_x_for_fitting_nc_and_nmin = points_x_for_fitting_nc_and_nmin,
    points_y_for_fitting_nc_and_nmin = points_y_for_fitting_nc_and_nmin,
    ncores = ncores
  )
})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 0 mins 37 secs, peak RAM: 0 GB 130 MB

# Number of groups per branch (0 means the branch failed the non-zero constraint).
base::print(base::unlist(interest_cell_type_group[[1]][["Branches_n_group"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] 10  5  7
# ↑↑↑ Expected output ↑↑↑ #

# Cells in each group; groups sum to the branch cell count.
base::print(interest_cell_type_group[[1]][["Branches_n_k"]])
# ↓↓↓ Expected output ↓↓↓ #
# [[1]]
# [1] 547 452 430 293  29  42  24  49  57  56
# [[2]]
# [1] 957 330 258 506 615
# [[3]]
# [1] 302 372 470 361 185 135 440
# ↑↑↑ Expected output ↑↑↑ #

# Fitted n_min per branch.
base::print(interest_cell_type_group[[1]][["n_min"]])
# ↓↓↓ Expected output ↓↓↓ #
# [1] 2 3 2
# ↑↑↑ Expected output ↑↑↑ #

# Group endpoints in pseudotime (T_k) and interval lengths (Tslot_k).
base::print(interest_cell_type_group[[1]][["Branches_Tslot_k"]])
# ↓↓↓ Expected output ↓↓↓ #
# [[1]]
# [1] 0.36442025 1.11872066 1.05410680 4.48644098 0.34331641 0.19494356 0.05397464 0.11726448 0.19725699 0.52377108
# [[2]]
# [1] 1.3629789 0.7969859 0.9071034 3.4683704 2.2109179
# [[3]]
# [1] 0.2363542 0.4946634 1.1331447 1.0734248 1.0115470 1.7945618 2.9508058
# ↑↑↑ Expected output ↑↑↑ #

# Aggregated non-zero mean expression per group (TFE_T / TGE_T); NA means the gene is zero throughout that group.
base::print(utils::head(interest_cell_type_group[[1]][["Branches_TGE_T"]][[1]], n = 3)) # Group 1
# ↓↓↓ Expected output ↓↓↓ #
#               1        2        3        4        5        6        7        8        9       10
# ABLIM1 4.093491 4.596807 4.665964 4.630706 3.913072 4.072048 4.219039 4.110484 4.186833 4.374563
# ACTB   6.293757 6.506137 6.693494 6.674695 6.756950 6.543328 6.412617 6.458522 6.297436 5.968361
# ADGRB3 5.206400 5.044170 5.037645 4.853993 3.580978 4.822147 5.614033 4.617742 4.100611 4.311932
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_group, file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")


### How to read and adjust the grouping.
# Aim for roughly 8-15 groups per branch: fewer groups lose temporal resolution,
# while groups with very few cells weaken the per-group averages.
# Too few groups, or a branch returning 0 groups:
#   - lower the n_min_expected to reduce n_min;
#   - upstream, raise alpha_TF/alpha_TG to keep fewer genes;
#   - upstream, increase the non-zero-ratio weights or the sparsity cut-off in sparsity_cut to reduce gene sparsity.
# Too many groups: apply the opposite adjustments.


### Note:
# For very sparse single-cell data, datasets with few cells, or analyses with a large number of genes,
# obtaining 8 groups may not be possible, but this is common in practical analyses.
# In such cases, ensuring at least 5 groups is still feasible.





#############################################
#############################################
###                                       ###
###   Part 3: Constructing Initial GRNs   ###
###                                       ###
#############################################
#############################################

# Part 3 builds the initial GRN (iGRN):
# a statistical edge-strength network used BOTH to decide which TG-TF pairs enter dynamical modeling and to supply their initial strengths.
# The steps are:
#   3.1.1 estimate TG-TF association by mutual information, correct the background with CLR, and rank-normalize scores per TF;
#   3.1.2 weight the edges with ChIP-Atlas ChIP-seq priors and apply dual-threshold quality control with target-gene rescue;
#   3.2   derive the binarization threshold tau for each cell type;
#   3.3   extract one iGRN per branch (subsetting only, no recomputation).




#################################################################
#                                                               #
# 3.1 Constructing an Initial GRN for Comprehensive TG-TF Pairs #
#                                                               #
#################################################################



##############################################################
# 3.1.1  Constructing an Initial GRN for Comprehensive Pairs #
##############################################################

# calculate_iGRN for each cell type,
# estimates the pairwise dependence between target genes (rows) and TFs (columns) from log-normalized expression.
?calculate_iGRN


### Load inputs.
setwd(Working_directory)
interest_cell_type_data = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")
interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")


### Estimator settings.
# Mutual information (MI) measures nonlinear dependence;
# the Kraskov k-nearest-neighbor estimator computes it directly from cells.
k = 2 # Nearest neighbors; must be greater than 1 and smaller than the number of cells.

# Tiny random perturbation added to break ties in distances.
# 0 gives fixed results; otherwise a small value such as 1e-12 is suggested.
noise = 0

# The estimator is run on several noise-perturbed copies and averaged,
# because random tie-breaking makes a single run noisy.
# Reduce [replicate_time] on very large datasets.
replicate_time = if (noise == 0) 1 else 10

# Integer seed for reproducibility, or NULL for an unseeded run.
seed = 123 

# Logical. Defaults to TRUE: replace zero values with half of the non-zero minimum.
keep_all_edges = TRUE

### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_iGRN_all = calculate_iGRN(
    interest_cell_type_data = interest_cell_type_data,
    interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
    replicate_time = replicate_time,
    k = k,
    noise = noise,
    seed = seed,
    keep_all_edges = keep_all_edges
  )
})
message(base::ncol(interest_cell_type_iGRN_all[[1]]), " TFs, ",
        base::nrow(interest_cell_type_iGRN_all[[1]]), " TGs, ",
        base::sum(interest_cell_type_iGRN_all[[1]] > 0), " pairs, ",
        print_run_stats(monitor))
# Expected output: 13 TFs, 131 TGs, 1703 pairs, running: 0 hours 0 mins 3 secs, peak RAM: 0 GB 22 MB

# CLR first z-scores every edge against its row and column background and combines the two non-negative sides in quadrature,
# which removes broad MI background.
# Scores are then rank-normalized WITHIN each TF column to (0, 1],
# so every TF's strongest target is near 1 and 0 marks an unsupported pair.
base::print(interest_cell_type_iGRN_all[[1]][1:3, 1:3])
# ↓↓↓ Expected output ↓↓↓ #
#              BACH2      BCL11B       DACH1
# ABLIM1 0.003816794 0.003816794 0.003816794
# ACTB   1.000000000 1.000000000 1.000000000
# ADGRB3 0.003816794 0.003816794 0.003816794
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_iGRN_all, file = "./3 get iGRN/interest_cell_type_iGRN_all.qs2")



########################################################
# 3.1.2 Filtering the Initial GRN by ChIP-Atlas Priors #
########################################################

# filter_iGRN_by_ChIP_Atlas_priors multiplies the association scores by ChIP-seq prior intensity,
# sparsifies the network with a global and a per-TF threshold,
# and rescues target genes that would otherwise lose all regulators.
?filter_iGRN_by_ChIP_Atlas_priors


### Load inputs.
setwd(Working_directory)
interest_cell_type_iGRN_all = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN_all.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Threshold settings.
# Global cutoff:
# keep edges whose corrected score is in the top [theta_i_top_quantile] of all edges
# (e.g., 0.15 = global top 15%; 1.00 = retain all).
theta_i_top_quantile = 1.00

# Per-TF cutoff:
# the top [theta_i_top_n] targets of every TF are kept even if they miss the global cutoff,
# guaranteeing each TF a minimal target set.
theta_i_top_n = 3000

# After a square-root transform,
# corrected values below [theta_i_absolute_min] are set to zero before re-normalization
# (set 0 to disable).
theta_i_absolute_min = 0.00

# Every target gene is guaranteed this many non-zero TF regulators after QC;
# TGs below it have their strongest pre-QC edges restored. Set 0 to disable.
TG_rescue_number = 0

# Choose the quantile/top-N from the expected final network size by yourself;
# smaller values give a sparser network.


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_iGRN = filter_iGRN_by_ChIP_Atlas_priors(
    interest_cell_type_iGRN = interest_cell_type_iGRN_all,
    theta_i_top_quantile = theta_i_top_quantile,
    theta_i_top_n = theta_i_top_n,
    theta_i_absolute_min = theta_i_absolute_min,
    TG_rescue_number = TG_rescue_number,
    ncores = ncores
  )
})
message("top_q=", base::round(theta_i_top_quantile, 4),
        ", top_n=", theta_i_top_n, ", ",
        base::ncol(interest_cell_type_iGRN[[1]]), " TFs, ",
        base::nrow(interest_cell_type_iGRN[[1]]), " TGs, ",
        base::sum(interest_cell_type_iGRN[[1]] > 0), " pairs, ",
        print_run_stats(monitor))
# Expected output: top_q=1, top_n=3000, 13 TFs, 125 TGs, 772 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 5 MB

# Non-zero edges lie approximately in (0.1, 0.92]; zero edges stay exactly zero.
# All-zero rows and columns are removed.
base::print(interest_cell_type_iGRN[[1]][1:3, 1:3])
# ↓↓↓ Expected output ↓↓↓ #
#            BACH2    BCL11B     DACH1
# ABLIM1 0.1001192 0.1020762 0.0000000
# ACTB   0.0000000 0.9179287 0.0000000
# ADGRB3 0.0000000 0.0000000 0.1008924
# ↑↑↑ Expected output ↑↑↑ #

# Target counts per TF (how many non-zero targets each TF keeps).
res = base::t(base::apply(interest_cell_type_iGRN[[1]], 2, function(x) {
  nz = x[x != 0]
  base::c(nonzero_count = base::length(nz),
          nonzero_min = if (base::length(nz)) base::min(nz) else NA)
}))
base::summary(res[, "nonzero_count"])
# ↓↓↓ Expected output ↓↓↓ #
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 5.00   18.00   42.00   59.38  105.00  121.00 
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_iGRN, file = "./3 get iGRN/interest_cell_type_iGRN.qs2")




############################################
#                                          #
# 3.2 Setting the Regulatory Threshold tau #
#                                          #
############################################

# get_cell_type_tau derives one binarization threshold per cell type from the weakest non-zero edge in the refined iGRN.
?get_cell_type_tau


### Load inputs, run and save.
setwd(Working_directory)
interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")

### Run and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_tau = get_cell_type_tau(
    interest_cell_type_iGRN = interest_cell_type_iGRN
  )
})
message("tau is ", base::round(interest_cell_type_tau[1], 4), ", ",
        print_run_stats(monitor))
# Expected output: tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB

qs2::qs_save(interest_cell_type_tau, file = "./3 get iGRN/interest_cell_type_tau.qs2")




####################################
#                                  #
# 3.3 Constructing the Branch iGRN #
#                                  #
####################################

# get_branch_iGRN maps the cell-type iGRN onto each branch.
# It only subsets the existing matrix to the genes present in that branch;
# it never recomputes any regulatory strength.
?get_branch_iGRN


### Load inputs.
setwd(Working_directory)
interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")
interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_branch_iGRN = get_branch_iGRN(
    interest_cell_type_iGRN = interest_cell_type_iGRN,
    interest_cell_type_group = interest_cell_type_group,
    ncores = ncores
  )
})
message(
  base::paste(base::unlist(base::lapply(interest_cell_type_branch_iGRN[[1]], base::ncol)), collapse = "/"),
  " TFs, ",
  base::paste(base::unlist(base::lapply(interest_cell_type_branch_iGRN[[1]], base::nrow)), collapse = "/"),
  " TGs, ",
  base::paste(base::sapply(
    interest_cell_type_branch_iGRN[[1]],
    function(df) base::sum(df > 0, na.rm = TRUE)
  ), collapse = "/"),
  " pairs, ", print_run_stats(monitor)
)
# Expected output: 11/11/10 TFs, 109/107/107 TGs, 671/511/559 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 1 MB

# Structure: cell type -> list of branch iGRNs in branch order.
# Each branch matrix keeps the strengths inherited from the full network for matched pairs;
# pairs absent from the branch stay zero, and all-zero rows/columns are removed.
base::print(interest_cell_type_branch_iGRN[[1]][[1]][1:3, 1:3]) # Branch 1.
# ↓↓↓ Expected output ↓↓↓ #
#            BACH2    BCL11B     DACH1
# ABLIM1 0.1001192 0.1020762 0.0000000
# ACTB   0.0000000 0.9179287 0.0000000
# ADGRB3 0.0000000 0.0000000 0.1008924
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_branch_iGRN, file = "./3 get iGRN/interest_cell_type_branch_iGRN.qs2")





##########################################################################################
##########################################################################################
###                                                                                    ###
###   Part 4: Developing DARI-Based GRN Regression Predictive Models for Each Branch   ###
###                                                                                    ###
##########################################################################################
##########################################################################################

# Part 4 turns the discrete dynamical model into fitted prediction models,
# one per high-confidence TF-TG pair:
#   4.1 select the training pairs and attach per-group TFE/TGE features;
#   4.2 build the shared parameter template (initial values and bounds);
#   4.3 train every pair with a genetic algorithm (global search) followed by gradient ascent (local refinement),
#       remove low-quality fits, and summarize training behavior.




##################################
#                                #
# 4.1 Partitioning Training Sets #
#                                #
##################################

# select_training_set picks high-confidence pairs from the branch iGRNs,
# and, for each branch, appends the group-level TFE/TG expression features needed for fitting.
?select_training_set


### Load inputs.
setwd(Working_directory)
interest_cell_type_branch_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_branch_iGRN.qs2")
interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Build the initial candidate set.
# Separately for each TF (its strongest targets) and each TG (its strongest regulators),
# keep the top N interactions; the union of the two selections is the initial training set.
# Use 1 in most cases to limit computation.
top_n_for_max_theta_in_each_regulon = 1


### Optional strength filters (defaults keep everything).
# Within the initial set, keep this fraction by strength (1 - rate quantile).
max_theta_retention_rate_in_tops = 1

# Over the global candidate set, keep this fraction by strength.
max_theta_retention_rate_in_all = 1

# Absolute cap: keep at most this many strongest interactions.
retention_number_of_tops = 9999999 # Effectively no cap.


### Optional mutual-top refinement.
# [refine] keeps only pairs that are mutually top-ranked
# (the TF is among the TG's strongest regulators AND the TG is among the TF's strongest targets).
refine = TRUE

# [keep_all_TF] adds back the strongest edge of any TF lost in refinement so each TF keeps at least one candidate.
keep_all_TF = TRUE

# Fraction retained by strength after refinement.
top_ratio_in_refine = 1


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_branch_training_set = select_training_set(
    interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_group = interest_cell_type_group,
    top_n_for_max_theta_in_each_regulon = top_n_for_max_theta_in_each_regulon,
    max_theta_retention_rate_in_tops = max_theta_retention_rate_in_tops,
    max_theta_retention_rate_in_all = max_theta_retention_rate_in_all,
    retention_number_of_tops = retention_number_of_tops,
    refine = refine, keep_all_TF = keep_all_TF,
    top_ratio_in_refine = top_ratio_in_refine,
    ncores = ncores
  )
})
message(
  base::paste(base::lapply(
    interest_cell_type_branch_training_set[[1]], base::nrow
  ), collapse = ","),
  " training pairs, ", print_run_stats(monitor)
)
# Expected output: 11,11,10,13 training pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 8 MB

# Recommended training-set size: at least ~50 pairs to ensure a meaningful scale,
# and at most ~2000 pairs to limit runtime.
# The demo set is small only because earlier steps filtered aggressively for speed.
# You can also add or remove training pairs manually before training.

# Each branch table has columns TF, TG, theta_i,
# followed by interleaved group features TFE_1, TGE_1, ..., TFE_K, TGE_K (K = number of groups in the branch;
# NA when a gene has no non-zero value in that group).
base::print(interest_cell_type_branch_training_set[[1]][["branch1"]][1:3, 1:8])
# ↓↓↓ Expected output ↓↓↓ #
#                    TF    TG   theta_i    TFE_1    TGE_1    TFE_2    TGE_2    TFE_3
# BACH2_to_FTL    BACH2   FTL 0.9178719 4.226819 5.192918 4.414923 5.291905 4.742652
# BCL11B_to_ACTB BCL11B  ACTB 0.9179287 4.469837 6.293757 4.660422 6.506137 4.468982
# ETS1_to_RPS19    ETS1 RPS19 0.9179351 4.554646 5.163872 4.315512 5.145571 4.677157
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_branch_training_set, file = "./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2")




################################
#                              #
# 4.2 Initializing Parameters #
#                              #
################################

# [initialize_params] builds the constant parameter template shared by every pair.
# It takes no input; each trainable scalar gets an initial value and bounds.
?initialize_params


### Run, inspect and save.
setwd(Working_directory)
monitor = peakRAM::peakRAM({initial_params = initialize_params()})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB

options(scipen = 999)
base::print(initial_params)
#         initialization         upper     lower
# r2                1.00      1.113383  0.370506
# alpha1            1.00     50.000000  0.100000
# alpha2            1.00     50.000000  0.100000
# beta1             0.00      5.000000 -5.000000
# beta2             0.00      5.000000 -5.000000
# s                 1.01      4.900000  1.000010
# u1i               1.00 777600.000000  0.100000
# u1j               1.00 777600.000000  0.100000
# u2i               1.00      4.900000  0.100000
# u2j               1.00      4.900000  0.100000
# v_tilde           0.50      0.900000  0.100000

# Meaning of the 11 rows:
#   r2            : steepness of the effect-efficiency rise above tau;
#   alpha1/alpha2 : conversion factors of the net-growth and feedback terms;
#   beta1/beta2   : linear correction terms of the two update equations;
#   s             : shape parameter of the feedback effect magnitude;
#   u1i/u1j       : apparent dissociation constants of the TF (i) and target (j) Hill functions (half-saturation expression levels);
#   u2i/u2j       : Hill coefficients of the TF (i) and target (j);
#   v_tilde       : environmental demand saturation.
# Bounds are preset from biological interpretability and numerical stability
# and normally do not need adjustment.

qs2::qs_save(initial_params, file = "./4 Build Prediction Model/initial_params.qs2")




#######################################
#                                     #
# 4.3 Training Models for Each Branch #
#                                     #
#######################################

# [model_train] trains every pair independently.
# Within each epoch it runs two stages: a genetic algorithm for global exploration,
# then gradient ascent for local refinement from the GA's best point;
# the refined point seeds the next epoch's GA population.
?model_train


### Load inputs.
setwd(Working_directory)
interest_cell_type_branch_training_set = qs2::qs_read("./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2")
initial_params = qs2::qs_read("./4 Build Prediction Model/initial_params.qs2")
interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Epoch and early-stopping settings.
max_epochs = 500 # Hard epoch cap; early stopping usually ends training earlier.
early_stop = 10 # Stop after this many epochs without improvement (use 5 to speed up).
eps_theta = 1e-3 # Predicted strength is considered converged within this of theta_i.
eps_loss = 1e-5 # Smaller loss improvement than this is negligible.


### Genetic algorithm settings.
popSize_ga = 50 # Population size; larger helps escape local optima at higher cost.
maxiter_ga = 150 # Generations per GA run.
pcrossover_ga = 0.5 # Crossover probability.
pmutation_ga = 0.5 # Mutation probability.
parallel_ga = FALSE # Whether the GA itself runs in parallel.
seed_ga = 123 # GA seed for reproducibility.


### Gradient ascent settings.
iterations_grad = 30 # Gradient steps per epoch.
ncores_grad = 1 # Cores for parallel gradient evaluation.


### Run training.
monitor = peakRAM::peakRAM({
  interest_cell_type_branch_model_train_all = model_train(
    interest_cell_type_branch_training_set = interest_cell_type_branch_training_set,
    initial_params = initial_params,
    interest_cell_type_group = interest_cell_type_group,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
    max_epochs = max_epochs, early_stop = early_stop,
    eps_theta = eps_theta, eps_loss = eps_loss,
    popSize_ga = popSize_ga, maxiter_ga = maxiter_ga,
    pcrossover_ga = pcrossover_ga, pmutation_ga = pmutation_ga,
    parallel_ga = parallel_ga, seed_ga = seed_ga,
    iterations_grad = iterations_grad, ncores_grad = ncores_grad,
    ncores = ncores
  )
})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 1 mins 6 secs, peak RAM: 0 GB 4 MB

# Stopping conditions are checked in priority order:
# max epochs reached,
# no improvement for early_stop epochs,
# predicted strength converged to theta_i,
# and negligible loss improvement.

# Branch integration: binary edge calls use union logic,
# while continuous strengths and losses are averaged across branches weighted by branch cell counts.

qs2::qs_save(interest_cell_type_branch_model_train_all, file = "./4 Build Prediction Model/interest_cell_type_branch_model_train_all.qs2")


### Remove low-quality fits.
interest_cell_type_branch_model_train = interest_cell_type_branch_model_train_all
for (cell_type in base::names(interest_cell_type_branch_model_train)) {
  df = interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]]
  
  # Demo rule: drop pairs whose integrated strength is below tau.
  bad_flag = base::with(df, theta_p < interest_cell_type_tau[cell_type])
  
  # Alternative, stricter rule (uncomment and choose thresholds as needed):
  # bad_flag = base::with(df, theta_p < interest_cell_type_tau[cell_type] | theta_difference >= 0.1 | fit_loss >= 0.2)
  
  rownames_filtered = base::rownames(df)[bad_flag]
  interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]] = df[!bad_flag, ]
  for (n in base::seq_len(base::length(interest_cell_type_branch_model_train[[cell_type]]) - 1)) {
    lst = interest_cell_type_branch_model_train[[cell_type]][[base::paste0("branch", n)]]
    interest_cell_type_branch_model_train[[cell_type]][[base::paste0("branch", n)]] =
      lst[!base::names(lst) %in% rownames_filtered]
  }
}

qs2::qs_save(interest_cell_type_branch_model_train, file = "./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2")


### Training diagnostics (optional but recommended before Part 5).
# Helper: print min/quartiles/median/max, mean and variance of a numeric vector.
print_stats = function(name, x, digits = 6) {
  q = base::round(stats::quantile(x, na.rm = TRUE), digits)
  message(base::sprintf(
    "[%s] Min: %s, Q1: %s, Median: %s, Q3: %s, Max: %s, Mean: %s, Var: %s",
    name, q[1], q[2], q[3], q[4], q[5],
    base::round(base::mean(x, na.rm = TRUE), digits),
    base::round(stats::var(x, na.rm = TRUE), digits)))
}

# 1) Distribution of each fitted parameter across regulons and branches.
pa_init = base::round(initial_params, digits = 3)
res_list = base::list()
for (pa in base::names(interest_cell_type_branch_model_train[[1]][["branch1"]][[1]][["best_params"]])) {
  for (n in base::seq_len(base::length(interest_cell_type_branch_model_train[[1]]) - 1)) {
    pa_values = base::round(base::as.numeric(base::sapply(
      interest_cell_type_branch_model_train[[1]][[base::paste0("branch", n)]],
      function(x) x[["best_params"]][[pa]]
    )), digits = 3)
    pa_quants = base::round(stats::quantile(pa_values), digits = 3)
    res_list[[base::paste0(pa, "-Branch", n)]] = base::c(
      `Lower` = pa_init[pa, "lower"],
      Min = pa_quants["0%"], Median = pa_quants["50%"], Max = pa_quants["100%"],
      `Upper` = pa_init[pa, "upper"],
      Var = base::round(stats::var(pa_values), digits = 3)
    )
  }
}
options(scipen = 999)
base::print(base::as.data.frame(base::do.call(base::rbind, res_list)))
# ↓↓↓ Expected output ↓↓↓ #
#                  Lower     Min.0% Median.50%   Max.100%      Upper             Var
# r2-Branch1       0.371      0.552      0.724      0.974      1.113           0.017
# r2-Branch2       0.371      0.394      0.557      0.861      1.113           0.023
# r2-Branch3       0.371      0.643      0.871      1.051      1.113           0.018
# alpha1-Branch1   0.100      9.256     37.930     49.888     50.000         184.403
# alpha1-Branch2   0.100     17.030     46.580     49.888     50.000         144.231
# alpha1-Branch3   0.100      0.280     49.288     49.888     50.000         235.769
# alpha2-Branch1   0.100      1.277      5.973     29.080     50.000         125.614
# alpha2-Branch2   0.100      1.190      2.900     21.140     50.000          52.947
# alpha2-Branch3   0.100      1.419      8.222     22.279     50.000          39.602
# beta1-Branch1   -5.000     -0.032     -0.010      0.050      5.000           0.001
# beta1-Branch2   -5.000     -0.005      0.043      0.148      5.000           0.002
# beta1-Branch3   -5.000     -0.010      0.026      0.054      5.000           0.000
# beta2-Branch1   -5.000     -0.052     -0.005      0.057      5.000           0.001
# beta2-Branch2   -5.000     -0.117     -0.076      0.035      5.000           0.002
# beta2-Branch3   -5.000     -0.075     -0.029      0.023      5.000           0.001
# s-Branch1        1.000      2.445      3.619      4.375      4.900           0.523
# s-Branch2        1.000      1.612      3.512      4.275      4.900           0.728
# s-Branch3        1.000      2.182      2.729      3.491      4.900           0.195
# u1i-Branch1      0.100   9775.499 115183.199 390341.662 777600.000 20704104891.895
# u1i-Branch2      0.100  12209.905  43402.435 359945.808 777600.000 12396447371.402
# u1i-Branch3      0.100  22984.964 102534.472 343275.671 777600.000 14003901351.149
# u1j-Branch1      0.100 126142.333 334175.482 714250.422 777600.000 34628260160.657
# u1j-Branch2      0.100 101622.819 445286.504 776861.459 777600.000 66964551386.426
# u1j-Branch3      0.100 296154.182 676515.598 776861.459 777600.000 21898878246.264
# u2i-Branch1      0.100      0.381      2.470      4.027      4.900           0.834
# u2i-Branch2      0.100      1.001      2.164      2.750      4.900           0.265
# u2i-Branch3      0.100      1.864      2.440      3.234      4.900           0.199
# u2j-Branch1      0.100      0.158      3.090      4.731      4.900           2.386
# u2j-Branch2      0.100      0.158      2.774      4.661      4.900           2.900
# u2j-Branch3      0.100      0.158      0.758      4.593      4.900           2.220
# v_tilde-Branch1  0.100      0.420      0.609      0.803      0.900           0.016
# v_tilde-Branch2  0.100      0.390      0.693      0.849      0.900           0.021
# v_tilde-Branch3  0.100      0.176      0.593      0.752      0.900           0.027
# ↑↑↑ Expected output ↑↑↑ #

# 2) Integrated prediction error and fit loss.
best_result = interest_cell_type_branch_model_train[[1]][["best_pred_result"]]
print_stats("theta_difference", best_result[["theta_difference"]])
# ↓↓↓ Expected output ↓↓↓ #
# [theta_difference] Min: 0.000858, Q1: 0.013921, Median: 0.02482, Q3: 0.04624, Max: 0.060599, Mean: 0.030226, Var: 0.000485
# ↑↑↑ Expected output ↑↑↑ #

print_stats("fit_loss", best_result[["fit_loss"]])
# ↓↓↓ Expected output ↓↓↓ #
# [fit_loss] Min: 0.038743, Q1: 0.06069, Median: 0.089842, Q3: 0.114742, Max: 0.31561, Mean: 0.11028, Var: 0.005837
# ↑↑↑ Expected output ↑↑↑ #

# 3) Epochs actually used per branch (and overall).
# 4) Training time per branch (minutes); parse "secs/minutes/hours" strings.
parse_time_to_mins = function(time_str) {
  num_val = base::as.numeric(base::sub("^([0-9.]+).*", "\\1", base::trimws(time_str)))
  unit = base::sub("^[0-9.]+\\s*(.*)$", "\\1", base::trimws(time_str))
  num_val[unit == "secs"] = num_val[unit == "secs"] / 60
  num_val[unit == "hours"] = num_val[unit == "hours"] * 60
  return(num_val)
}

# Build per-branch summaries of best_epoch and training time.
epoch_rows = base::list(); time_rows = base::list()
for (n in base::seq_len(base::length(interest_cell_type_branch_model_train[[1]]) - 1)) {
  epoch_v = best_result[[base::paste0("best_epoch_branch", n)]]
  epoch_v = epoch_v[epoch_v > 0]
  epoch_rows[[base::paste0("Branch", n)]] = base::c(
    Median = stats::median(epoch_v), Max = base::max(epoch_v),
    Mean = base::mean(epoch_v)
  )
  time_v = parse_time_to_mins(best_result[[base::paste0("train_time_branch", n)]])
  time_v = time_v[time_v > 0]
  time_rows[[base::paste0("Branch", n)]] = base::c(
    Median = stats::median(time_v), Max = base::max(time_v),
    Mean = base::mean(time_v)
  )
}
base::print(base::do.call(base::rbind, epoch_rows))
# ↓↓↓ Expected output ↓↓↓ #
#         Median Max     Mean
# Branch1    7.0  21 7.545455
# Branch2    3.0  33 8.636364
# Branch3    3.5  29 6.600000
# ↑↑↑ Expected output ↑↑↑ #

base::print(base::do.call(base::rbind, time_rows))
# ↓↓↓ Expected output ↓↓↓ #
#            Median       Max      Mean
# Branch1 0.1801667 0.2940000 0.1970606
# Branch2 0.1651667 0.3993333 0.1978636
# Branch3 0.1572500 0.3928333 0.1903333
# ↑↑↑ Expected output ↑↑↑ #

# 5) Why training stopped (counts and frequencies per branch).
cause_order = base::c(
  "loss improvement is below the threshold",
  "no loss improvement for consecutive early_stop epochs",
  "predicted theta_p converges to observed theta_i"
)
for (n in base::seq_len(base::length(interest_cell_type_branch_model_train[[1]]) - 1)) {
  cause_v = best_result[[base::paste0("stop_cause_branch", n)]]
  base::print(base::round(base::prop.table(base::table(
    factor(cause_v, levels = cause_order))), 3))
}
# ↓↓↓ Expected output ↓↓↓ #
# loss improvement is below the threshold no loss improvement for consecutive early_stop epochs       predicted theta_p converges to observed theta_i 
#                                   0.091                                                 0.545                                                 0.364 
# 
# loss improvement is below the threshold no loss improvement for consecutive early_stop epochs       predicted theta_p converges to observed theta_i 
#                                   0.273                                                 0.545                                                 0.182 
# 
# loss improvement is below the threshold no loss improvement for consecutive early_stop epochs       predicted theta_p converges to observed theta_i 
#                                     0.2                                                   0.6                                                   0.2 
# ↑↑↑ Expected output ↑↑↑ #





##################################
##################################
###                            ###
###   Part 5: Predicting GRN   ###
###                            ###
##################################
##################################

# Part 5 applies those trained models to EVERY candidate TG-TF pair and turns the predictions into the final network:
#   5.1 assemble per-branch candidate pairs with TFE/TGE features;
#   5.2 predict each pair under every trained model (strength and loss);
#   5.3 combine the lowest-loss models per pair and normalize within each TF;
#   5.4 threshold the prepared features, combine them into an importance score and apply TF rescue to obtain the final loose and strict GRNs.




######################################
#                                    #
# 5.1 Getting Data for Inferring GRN #
#                                    #
######################################

# [get_data_for_inferring_GRN] expands every TG-TF pair of the branch iGRNs,
# and attaches the same group-level TFE/TGE features used in training.
?get_data_for_inferring_GRN


### Load inputs.
setwd(Working_directory)
interest_cell_type_branch_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_branch_iGRN.qs2")
interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.

# Partitions used for parallel feature binding; set to 1 to run serially.
n_part = ncores


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_branch_data_for_GRN_infer = get_data_for_inferring_GRN(
    interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
    interest_cell_type_group = interest_cell_type_group,
    n_part = n_part, ncores = ncores
  )
})
message(print_run_stats(monitor))
# Expected output: running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 1 MB

# Branch tables: one row per pair, columns TG, TF, theta_i and TFE_K, TGE_K for each group.
# Pairs with theta_i = 0 (no iGRN support) are removed.
base::print(interest_cell_type_branch_data_for_GRN_infer[[1]][["branch1"]][1:3, 1:8])
# ↓↓↓ Expected output ↓↓↓ #
#                     TG    TF   theta_i    TFE_1    TGE_1    TFE_2    TGE_2    TFE_3
# BACH2_to_ABLIM1 ABLIM1 BACH2 0.1001192 4.226819 4.093491 4.414923 4.596807 4.742652
# BACH2_to_AFF3     AFF3 BACH2 0.1011746 4.226819 4.938642 4.414923 4.947978 4.742652
# BACH2_to_ANK3     ANK3 BACH2 0.1005207 4.226819 4.708631 4.414923 4.413597 4.742652
# ↑↑↑ Expected output ↑↑↑ #

# The GRN element is the global, de-duplicated pair set across branches, with only TG, TF and theta_i (no group features).
base::print(utils::head(interest_cell_type_branch_data_for_GRN_infer[[1]][["GRN"]], n = 3))
# ↓↓↓ Expected output ↓↓↓ #
#                     TG    TF   theta_i
# BACH2_to_ABLIM1 ABLIM1 BACH2 0.1001192
# BACH2_to_AFF3     AFF3 BACH2 0.1011746
# BACH2_to_ANK3     ANK3 BACH2 0.1005207
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_branch_data_for_GRN_infer, file = "./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")




################################
#                              #
# 5.2 Inferring the Branch GRN #
#                              #
################################

# [infer_GRN] applies every trained model of a branch to each candidate pair and re-optimizes the regulatory strength for that pair,
# returning the strength and loss under each model.
?infer_GRN


### Load inputs.
setwd(Working_directory)
interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read("./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")
interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
interest_cell_type_branch_model_train = qs2::qs_read("./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2")
interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.


### Way 1: one-step inference (simplest; use when memory is sufficient).
# Chunk size: candidate pairs are split into chunks of at most `each`,
# which controls peak memory. Size chunks to spread work evenly across cores.
each = base::ceiling(base::max(base::sapply(
  interest_cell_type_branch_data_for_GRN_infer[[1]][
    -base::length(interest_cell_type_branch_data_for_GRN_infer[[1]])],
  base::nrow
)) / ncores)
base::print(each) # Expected output: 9.

monitor = peakRAM::peakRAM({
  interest_cell_type_pGRN = infer_GRN(
    interest_cell_type_branch_data_for_GRN_infer = interest_cell_type_branch_data_for_GRN_infer,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_branch_model_train = interest_cell_type_branch_model_train,
    interest_cell_type_group = interest_cell_type_group,
    select_cell_type = NULL, select_branch = NULL,
    each = each, ncores = ncores
  )
})
message(print_run_stats(monitor))
# Expected output: running: running: 0 hours 0 mins 9 secs, peak RAM: 0 GB 5 MB

# For large datasets with many branches this can exhaust memory; Way 2 is safer.


### Way 2: branch-by-branch inference (stable; more steps).
# Process one branch at a time to avoid memory accumulating across branches.
interest_cell_type_pGRN = base::list()
cell_type = base::names(interest_cell_type_branch_data_for_GRN_infer)[1] # Mono
interest_cell_type_pGRN[[cell_type]] = base::list()
for (n in base::seq_len(base::length(interest_cell_type_branch_data_for_GRN_infer[[cell_type]]) - 1)) {
  message("Infer cell type ", cell_type, " branch ", n, ".")
  each = base::ceiling(base::nrow(
    interest_cell_type_branch_data_for_GRN_infer[[cell_type]][[base::paste0("branch", n)]]
  ) / ncores)
  base::gc()
  monitor = peakRAM::peakRAM({
    interest_cell_type_pGRN[[cell_type]][[base::paste0("branch", n)]] = infer_GRN(
      interest_cell_type_branch_data_for_GRN_infer = interest_cell_type_branch_data_for_GRN_infer,
      interest_cell_type_tau = interest_cell_type_tau,
      interest_cell_type_branch_model_train = interest_cell_type_branch_model_train,
      interest_cell_type_group = interest_cell_type_group,
      select_cell_type = cell_type, select_branch = n,
      each = each, ncores = ncores
    )[[cell_type]][[base::paste0("branch", n)]]
  })
  message("Cell type ", cell_type, " - Branch ", n, ": ", print_run_stats(monitor))
  # Expected output: Cell type Mono - Branch 1: running: 0 hours 0 mins 4 secs, peak RAM: 0 GB 2 MB
  # Expected output: Cell type Mono - Branch 2: running: 0 hours 0 mins 3 secs, peak RAM: 0 GB 2 MB
  # Expected output: Cell type Mono - Branch 3: running: 0 hours 0 mins 3 secs, peak RAM: 0 GB 2 MB
  
  # base::save.image(base::paste0("./5 Infer GRN/5_Infer_GRN_branch", n, "middle.RData")) # Checkpoint.
  base::gc()
}

# Chunk results are written to disk automatically (qs format when qs is available, RDS otherwise).

base::print(interest_cell_type_pGRN[["Mono"]][["branch1"]][[".storage"]])
# Expected output: disk

base::print(utils::head(interest_cell_type_pGRN[["Mono"]][["branch1"]][["chunk_files"]], n = 3))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "/mnt/i/scDARI/5 Infer GRN/pGRN_chunks/pGRN.Mono.branch1.chunk1"
# [2] "/mnt/i/scDARI/5 Infer GRN/pGRN_chunks/pGRN.Mono.branch1.chunk2"
# [3] "/mnt/i/scDARI/5 Infer GRN/pGRN_chunks/pGRN.Mono.branch1.chunk3"
# ↑↑↑ Expected output ↑↑↑ #

base::print(base::table(interest_cell_type_pGRN[["Mono"]][["branch1"]][["chunk_nrow"]]))
# ↓↓↓ Expected output ↓↓↓ #
# 5  9 
# 1 74 
# ↑↑↑ Expected output ↑↑↑ #

base::print(utils::head(interest_cell_type_pGRN[["Mono"]][["branch1"]][["model_cols"]]))
# ↓↓↓ Expected output ↓↓↓ #
# [1] "BACH2_to_FTL"    "BCL11B_to_ACTB"  "DACH1_to_EEF1A1" "ETS1_to_RPS19"   "KLF12_to_S100A4" "LEF1_to_RPS19"  
# ↑↑↑ Expected output ↑↑↑ #

base::print(interest_cell_type_pGRN[["Mono"]][["branch1"]][["n_model"]])
# Expected output: 11

base::print(interest_cell_type_pGRN[["Mono"]][["branch1"]][["n_pair"]])
# Expected output: 671

qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")




################################################
#                                              #
# 5.3 Selecting Best Prediction for Each TF-TG #
#                                              #
################################################

# [select_best_prediction] collapses the many trained models into one strength and loss per pair,
# integrates branches, normalizes within each TF, and attaches the observed strength and gene expression features.
?select_best_prediction


### Load inputs.
setwd(Working_directory)
interest_cell_type_pGRN = qs2::qs_read("./5 Infer GRN/interest_cell_type_pGRN.qs2")
interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")
Basic_Info = qs2::qs_read("./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read("./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")
ncores = parallel::detectCores() - 1
# ncores = 1 # Windows.

each = base::ceiling(base::max(base::sapply(
  interest_cell_type_branch_data_for_GRN_infer[[1]][
    -base::length(interest_cell_type_branch_data_for_GRN_infer[[1]])],
  base::nrow
)) / ncores)


### Number of models averaged per pair.
# The count is round(n_train * topn_ratio), clamped to [topn_min, topn_max].
topn_ratio = 0.2
topn_min = 1
topn_max = 1
# This is the default setting, the most time-efficient, and the recommended choice.


### Weight settings.
# [fix_factor] multiplies the weight of boundary strengths (below 0.0101 or above 0.9899, which reflect the optimization bounds);
# 1 applies no down-weighting (default and recommended).
fix_factor = 1.00 

# [min_scale] multiplies the smallest positive value when setting the min-max lower bound;
# the default and recommended value is 0.00.
min_scale = 0.00


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_pGRN = select_best_prediction(
    interest_cell_type_pGRN = interest_cell_type_pGRN,
    interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
    interest_cell_type_iGRN = interest_cell_type_iGRN,
    Basic_Info = Basic_Info,
    interest_cell_type_tau = interest_cell_type_tau,
    topn_max = topn_max, topn_min = topn_min, topn_ratio = topn_ratio,
    fix_factor = fix_factor, min_scale = min_scale,
    each = each, ncores = ncores
  )
})
message(base::nrow(interest_cell_type_pGRN[[1]][["pred_summary"]]),
        " pairs remaining, ", print_run_stats(monitor))
# Expected output: 752 pairs remaining, running: 0 hours 0 mins 36 secs, peak RAM: 0 GB 6 MB

# Per pair, the selected models receive weights from loss
# (1 for the smallest loss, 0 for the largest; equal weights if all losses tie),
# and their strengths and losses are weighted means.
# Branch strength/loss are then integrated by branch cell counts, and normalized within each TF:
# positive strengths are shifted to [tau, 1) while absent pairs reset to 0;
# losses use the same min-max scaling without the shift.
base::print(utils::head(interest_cell_type_pGRN[[1]][["branch1"]][["best_result"]], n = 3))
# ↓↓↓ Expected output ↓↓↓ #
#                 theta_p_branch1 loss_branch1
# BACH2_to_ABLIM1            0.99    0.1622939
# BACH2_to_AFF3              0.99    0.2034424
# BACH2_to_ANK3              0.99    0.1835545
# ↑↑↑ Expected output ↑↑↑ #

# [pred_summary] is the integrated cell-type table. Key column groups:
#   theta_p_branchN / loss_branchN : per-branch values;
#   FG.theta_p / FG.Loss : cell-count weighted integration;
#   FG.theta_p_norm(.R) / FG.Loss_norm(.R) : within-TF normalized values/ranks;
#   FG.theta_i(.R) : observed iGRN strength and its rank (rank 0 when theta_i = 0);
#   F.* / G.* : TF/TG expression features (non-zero ratio NZER, non-zero average NZEA, overall average EA) and normalized ranks.
base::print(utils::head(interest_cell_type_pGRN[[1]][["pred_summary"]][, base::c(
  "TF", "TG", "FG.theta_p", "FG.theta_p_norm.R", "FG.Loss_norm.R", "FG.theta_i", "FG.theta_i.R"
)], n = 3))
# ↓↓↓ Expected output ↓↓↓ #
#                    TF     TG FG.theta_p FG.theta_p_norm.R FG.Loss_norm.R FG.theta_i FG.theta_i.R
# BACH2_to_ABLIM1 BACH2 ABLIM1  0.9900000         0.7207447      0.9640957  0.1001192   0.02720207
# BACH2_to_AFF3   BACH2   AFF3  0.6314503         0.1515957      0.8497340  0.1011746   0.18523316
# BACH2_to_ANK3   BACH2   ANK3  0.9900000         0.7207447      0.9747340  0.1005207   0.07642487
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")




#####################
#                   #
# 5.4 Filtering GRN #
#                   #
#####################

# [filter_GRN] converts the continuous predictions into a final edge set by feature
# thresholding and an importance-score quantile, without fitting a threshold curve.
?filter_GRN


### Load inputs.
setwd(Working_directory)
interest_cell_type_pGRN = qs2::qs_read("./5 Infer GRN/interest_cell_type_pGRN.qs2")

### Feature and importance-score settings.
# Named list of nine numeric values in [0, 1]; names are the features used throughout.
# Each value is a quantile probability: pairs below that feature's quantile are set to zero,
# so larger values remove more low-ranked pairs. The names must match those of feat_scale_min
# and feat_weights.
feat_cut_off_threshold = base::list(
  FG.theta_p_norm.R = 0.48, FG.Loss_norm.R = 0.63,
  FG.theta_i.R = 0.67, 
  F.NZER.R = 0.24, F.NZEA.R = 0.32, F.EA.R = 0.77, 
  G.NZER.R = 0.23, G.NZEA.R = 0.33, G.EA.R = 0.21
)

# Named list of nine numeric values in [0, 1]. After truncation, the positive values of each
# feature are min-max rescaled onto [feat_scale_min, 1], so this is the smallest score retained
# by a positive feature. A value of 0 keeps the natural minimum at zero, whereas 1 collapses all
# positive values to one. It acts on the values that survive feat_cut_off_threshold.
feat_scale_min = base::list(
  FG.theta_p_norm.R = 0.22, FG.Loss_norm.R = 0.55,
  FG.theta_i.R = 0.26, 
  F.NZER.R = 0.64, F.NZEA.R = 0.75, F.EA.R = 0.39, 
  G.NZER.R = 0.56, G.NZEA.R = 0.43, G.EA.R = 0.31
)

# Named list of nine numeric values in [0, 1], ideally summing to one. Each value is the weight
# of its feature in the weighted sum that forms the importance score. The function does not enforce
# a unit sum; a non-unit sum only rescales the score without changing its ranking. The names must
# match those of feat_cut_off_threshold.
feat_weights = base::list(
  FG.theta_p_norm.R = 0.25, FG.Loss_norm.R = 0.00, 
  FG.theta_i.R = 0.26, 
  F.NZER.R = 0.15, F.NZEA.R = 0.11, F.EA.R = 0.09, 
  G.NZER.R = 0.03, G.NZEA.R = 0.07, G.EA.R = 0.04
)

# Numeric in [0, 1], default 0.02. Pairs whose importance score is below this quantile are
# rejected, so larger values retain fewer edges. It drives filter_keep and interacts with the
# TF rescue step.
IS_quan_cut_off = 0.02


### TF rescue.
# Ensure every TF keeps at least [min_TG_per_TF] target(s);
# rescue candidates must still pass the pooled low-quantile quality cut of [FG.theta_p_norm.R].
rescue_TF = TRUE
min_TG_per_TF = 1
TF_rescue_quantile_threshold = 0


### Run, inspect and save.
monitor = peakRAM::peakRAM({
  interest_cell_type_pGRN = filter_GRN(
    interest_cell_type_pGRN = interest_cell_type_pGRN,
    feat_cut_off_threshold = feat_cut_off_threshold,
    feat_scale_min = feat_scale_min,
    feat_weights = feat_weights,
    IS_quan_cut_off = IS_quan_cut_off,
    rescue_TF = rescue_TF,
    min_TG_per_TF = min_TG_per_TF,
    TF_rescue_quantile_threshold = TF_rescue_quantile_threshold
  )
})
message(base::nrow(interest_cell_type_pGRN[[1]][["pred_summary_loose"]]),
        " loose pairs, ",
        base::nrow(interest_cell_type_pGRN[[1]][["pred_summary_strict"]]),
        " strict pairs, ", print_run_stats(monitor))
# Expected output: 736 loose pairs, 321 strict pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 2 MB

# A pair is kept when its importance score reaches the high-score quantile (filter_keep),
# or when TF rescue fills a TF that would otherwise have too few targets (rescue_keep).
#   [pred_summary_loose] : edges kept by the cutoff or rescue (includes edges supported by any branch; suitable for exploration);
#   [pred_summary_strict]: complete cases of the loose set,
#                          i.e. edges with no missing branch value (core, cross-branch-conserved relationships;
#                          suitable for high-confidence analysis).
base::print(utils::head(interest_cell_type_pGRN[[1]][["pred_summary_loose"]][, base::c(
  "TF", "TG", "IS", "keep"
)], n = 3))
# ↓↓↓ Expected output ↓↓↓ #
#                    TF     TG        IS keep
# BACH2_to_ABLIM1 BACH2 ABLIM1 0.3494037 TRUE
# BACH2_to_AFF3   BACH2   AFF3 0.1878737 TRUE
# BACH2_to_ANK3   BACH2   ANK3 0.3494037 TRUE
# ↑↑↑ Expected output ↑↑↑ #

qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")

# The final deliverables are [pred_summary_loose] and [pred_summary_strict].
# Each row is one directed TF -> TG edge with its integrated strength, loss and supporting features;
# export the TF/TG/IS columns to build downstream network tables or visualizations.
