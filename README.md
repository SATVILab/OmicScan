# OmicScan

OmicScan is an R package designed for biomarker discovery from RNA-seq data. The pipeline processes gene count data, performs a multi-step process for gene filtering, and finally performs biomarker discovery using single and multiple sets of machine learning algorithms.

## Installation

To install the package from GitHub, use:

```r
# Install devtools if not already installed
install.packages("devtools")

# Install mypackage from GitHub
devtools::install_github("AwanyDenis/OmicScan")

# Once installed, load it via
library(OmicScan)

# See how to run it
help(OmicScan)
