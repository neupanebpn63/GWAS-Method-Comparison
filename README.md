# Systematic Comparison of GWAS Methods in Wheat

[![R](https://img.shields.io/badge/R-4.3.1-blue.svg)](https://www.r-project.org/)

This repository contains the R script and processed genotype files used in the preprint:

**Systematic Comparison of GWAS Methods in Wheat: Balancing Statistical Power, False Positive Control, and Computational Efficiency**

**Preprint:** *https://doi.org/10.20944/preprints202503.2256.v1*

## Overview

This study systematically compares eight genome-wide association study (GWAS) methods in wheat using simulated phenotypes to evaluate statistical power, false discovery rate (FDR), Type I error control, computational efficiency, and overall performance. The repository provides the complete R script required to reproduce all analyses, figures, and summary statistics presented in the preprint.

The evaluated GWAS methods are:

- GLM
- MLM
- CMLM
- ECMLM
- SUPER
- MLMM
- FarmCPU
- BLINK

---

## Requirements

- R (≥ 4.3.1)

Required R packages:

```r
zoo
tidyr
ggplot2
dplyr
agricolae
gridExtra
pracma
writexl
data.table
```

External GAPIT functions:

```r
source("http://zzlab.net/GAPIT/gapit_functions.txt")
source("http://zzlab.net/StaGen/2020/R/G2P.R")
```

---

## Data

The original wheat genotype dataset was obtained from the **T3 Wheat Database (HapMap2019 panel)**.

This repository includes the processed genotype (`myGD.txt`) and marker map (`myGM.txt`) files used for the analyses. The raw VCF file can be downloaded from the T3 Wheat Database if users wish to reproduce the preprocessing steps.

---

## Reproducing the analysis

Clone the repository:

```bash
git clone https://github.com/neupanebpn63/GWAS-Method-Comparison.git
```

Open the R script, update the input file paths if necessary, and run the script to reproduce all analyses, figures, and summary tables reported in the manuscript.

---

## Citation

If you use this repository, please cite the associated preprint:

> Neupane B. *Systematic Comparison of GWAS Methods in Wheat: Balancing Statistical Power, False Positive Control, and Computational Efficiency.* Preprint, 2026.https://doi.org/10.20944/preprints202503.2256.v1

---

## License

The source code in this repository is released under the MIT License.

The processed genotype files (`myGD.txt` and `myGM.txt`) were derived from genotypic data obtained from the T3 Wheat Database. Users should consult the original data source for any applicable terms or conditions governing use and redistribution of the underlying data.

---
## Contact

**Bipin Neupane**  
Department of Plant Pathology  
Washington State University  
Email: bipin.neupane@wsu.edu
Website: https://neupanebpn63.wixsite.com/bpn1
