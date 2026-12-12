## OmicScan

OmicScan is an R package designed for biomarker discovery from RNA-seq data. The pipeline processes gene count data, performs a multi-step process for gene filtering, and finally performs biomarker discovery using a suite of machine learning algorithms.

### Installation

OmicScan uses Bioconductor packages and `vip` 0.5.0 from the maintainer’s R-universe.
In R, install the dependencies and package with

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("SATVILab/OmicScan",
                     site_repository = "https://bgreenwell.r-universe.dev")
library(OmicScan)
```

Version 1.1.1 measures permutation importance by the increase in log loss for
the non-control class. Earlier versions passed a class argument that `vip`
now ignores. Rankings may change, especially when the control level comes
first or the nearest-neighbour model predicts a control. Record the package
version and the control label with your results.

### Running

To run the software, at least two inputs are required: a gene expression data in raw count (non-normalized) form, and a metadata containing the groups (e.g. case/control) for the samples.
```r
help(OmicScan)
```

```r
res <- OmicScan(expMat = gene_counts, metaData = metaData, sampleID = 'PID',phenotype = 'Phenotype',cohort = NULL, 
     contr = 'Control', trainingSize=0.7, batchCorrect = FALSE,
     covariate = NULL, normalizeData  = TRUE, 
     normalizeMethod = 'log2-cpm', filterExprMat = FALSE, 
     trainModel = 'SVM', shapley.ratio = 0.5, permut.import.ratio = 0.5)

print(res$final.signature)
print(res$performance.metric)
```
