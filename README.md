# Quantitative 16S rRNA gene profiling with PMA and spike-in calibration

This repository contains analysis code for the study *Quantitative profiling of membrane-intact bacterial communities using PMA treatment and spike-in-calibrated 16S rRNA gene sequencing*.

The study asks how two steps affect estimates of bacterial community composition and abundance. Propidium monoazide (PMA) treatment reduces amplification of accessible DNA, including DNA from cells with compromised membranes. An external spike-in provides a reference for estimating absolute abundance. Membrane integrity is a proxy for viability and does not establish culturability or metabolic activity.

## Study design

| Workflow | PMA treatment | Spike-in calibration |
| --- | --- | --- |
| RAW | No | No |
| PMA | Yes | No |
| SPIKE | No | Yes |
| PMA+SPIKE | Yes | Yes |

The analyses cover synthetic bacterial communities, saliva, fecal samples and bronchoalveolar lavage (BAL) samples. They evaluate PMA treatment, spike-in recovery, agreement with quantitative PCR (qPCR), and differences between paired untreated and PMA-treated samples. Clinical analyses include receiver operating characteristic (ROC) curves for healthy controls (HC) and patients with lower respiratory tract infection (LRTI).

## Analysis modules

| Module | Scope |
| --- | --- |
| Sequencing data processing | Processing of 16S rRNA gene sequencing reads |
| Microeco | Microbial community analysis in R with `microeco` |
| R_code_ggplot | Statistical comparisons and figure generation with `ggplot2` |

## R dependencies

```r
install.packages(c("microeco", "tidyverse", "readxl", "scales", "ggrepel", "pROC", "systemfonts"))
```



## Data availability

The 16S rRNA gene sequencing data are registered with the China National Center for Bioinformation (CNCB) under BioProject [PRJCA081872](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA081872). 
