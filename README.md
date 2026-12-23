# Maxwell.et.al.2026

Code supporting the manuscript: Proteogenomic profiling defines progression-associated biology in high-risk endometrial cancer, Maxwell et al, 2026.
```
Maxwell, G.L., Bateman, N.W., Darcy, K.M. et al. Proteogenomic profiling defines progression-associated biology in high-risk endometrial cancer. npj Precis. Onc. 10, 494 (2026). https://doi.org/10.1038/s41698-026-01683-9
```
Code has been organized into folders by language supporting clinical data analysis (SAS) and variant/expression based proteogenomic analysis (R)

## SAS

Find code supporting analysis of clinical data for the n274 cohort and development of the Proteomic Risk Score signature for disease progression.

## R

### 00- Functions

Functions to support the ConsensusClusterPlus analyses and generation of the volcano plots. Note that outputs for ConsensusClusterPlus will write to the working directory by default.

### 01- Figure 1A

Stacked features of the TCGA Molecular Subtypes of Endometrial Carcinoma by mutations per log transformed megabase (Mb), substitution frequency, mutations in common genes, i.e. DNA Polymerase Epsilon (POLE) Exonuclease Domain Mutations (EDM), Phosphatase and TENsin homolog detected on chromosome 10 (PTEN), tumor protein p53 (TP53), and histology.

### 02- Figure 2B

Stacked cluster of the CART groups in panel A by mutations per log transformed megabase (Mb), substitution frequency, mutations in common genes or hallmark copy number (CN), homologous recombination deficiency summary (HRD-sum) signature, and histology.

### 03- Figure 3A

Copy number signatures by chromosome in 274 patients with stage I-III high-risk endometrial cancer.

### 04- Figure 4A

Hierarchical cluster analysis of the global tumor proteome using 1,312 proteins representing the top 25% by median absolute deviation (MAD) quantified across the 274 patients with high-risk endometrial cancer (EC) by histologic subtype with ConsensusClusterPlus clusters.

### 05- Figure 4D & Figure 4G

Semi-supervised hierarchical ConsensusClusterPlus analysis of proteins correlating with altered disease progression in n108 patients with high-grade endometrioid endometrial carcinoma (G3-EEC, 5A) or n117 patients with uterine serous carcinoma (USC, 5D) by progression-free survival (PFS) status and consensus cluster.

### 06- Figure S4A, S4B, & Figure S4C

Volcano plots displaying the log-transformed adjusted p-values and log2 fold change for differential analyses comparing high-grade endometrioid endometrial patients (n108, G3-EEC, red circles, S4A) and uterine serous carcinoma patients (n117, USC, green circles, S4B), to normal endometrium tissue from CPTAC (n18, E.Normal, blue circles). Significance thresholds are as follows: adjusted p-value < 0.05 and fold-change +/- 1.5.

S4C: Differential analysis of differentially expressed proteins in 108 patients with high grade encometrioid endometrial carcinoma (G3-EEC) compared with 117 patients with uterine serous carcinoma (USC). Data reflects fold-change +/- 1.5 and an adjusted p-value < 0.05.
