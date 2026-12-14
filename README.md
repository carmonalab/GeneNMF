# GeneNMF: fast, sensitive and accurate discovery of recurrent gene programs in multi-sample single-cell omics data

[![](https://cranlogs.r-pkg.org/badges/GeneNMF)](https://cran.r-project.org/package=GeneNMF)
[![](https://cranlogs.r-pkg.org/badges/grand-total/GeneNMF)](https://cran.r-project.org/package=GeneNMF)


<p align="center">
  <img height="80" src="inst/RSticker_GeneNMF.png">
</p>

Non-negative matrix factorization is a method for the analysis of high dimensional data that allows extracting sparse and meaningful features from a set of non-negative data vectors. It is well suited for decomposing scRNA-seq data, effectively reducing large complex matrices ($10^4$ of genes times $10^5$ of cells) into a few interpretable gene programs. It has been especially used to extract recurrent gene programs in cancer cells (see e.g. [Barkely et al. (2022)](https://www.nature.com/articles/s41588-022-01141-9) and [Gavish et al. (2023)](https://www.nature.com/articles/s41586-023-06130-4)), which are otherwise difficult to integrate and analyse jointly.

**GeneNMF** is a package that implements methods for matrix factorization and gene program discovery for single-cell omics data. It can be applied directly on Seurat objects to reduce the dimensionality of the data and to detect robust gene programs across multiple samples. For fast NMF calculation, GeneNMF relies on [RcppML](https://github.com/zdebruine/RcppML) (see [DeBruine et al. 2024](https://www.biorxiv.org/content/10.1101/2021.09.01.458620v2.full)).

## Installation
Install release version from [CRAN](https://CRAN.R-project.org/package=GeneNMF):
```{r}
install.packages("GeneNMF")
```
Or for the latest version, install from GitHub:
```{r}
library(remotes)
remotes::install_github("carmonalab/GeneNMF")
```

## Test your installation
```{r}
library(GeneNMF)
data(sampleObj)
sampleObj <- runNMF(sampleObj, k=5)
```

## Meta programs discovery using default parameters

Perform NMF over a list of Seurat objects and for multiple values of k (number of NMF factors) to extract gene programs
```{r}
sampleObj.list <- Seurat::SplitObject(sampleObj, split.by = "donor")
geneNMF.programs <- multiNMF(sampleObj.list, k=4:9)
```
Cluster gene programs from multiple samples and k's into meta-programs (MPs), i.e. consensus programs that are robustly identified across NMF runs. Compute MP metrics and most influencial MP genes.
```{r}
geneNMF.metaprograms <- getMetaPrograms(geneNMF.programs, nMP=5)
```

## GeneNMF demos
Find demos of the functionalities of GeneNMF and more explanations in the following tutorials:

* [Decomposing human PBMC data](https://carmonalab.github.io/GeneNMF.demo/NMF_demo_PBMC.html)
* [Gene programs in cancer cells](https://carmonalab.github.io/GeneNMF.demo/NMF_demo_cancercells.html)

For the source code of the demos, see the [GeneNMF.demo repository](https://github.com/carmonalab/GeneNMF.demo).

## News

See release notes and updates at [NEWS.Rd](https://github.com/carmonalab/GeneNMF/blob/master/inst/NEWS.Rd)


## Citation

If you used GeneNMF in your work, please cite:

Andreatta, M., Yerly, L., Garnica, J. et al. **Mapping the transcriptional programs of invasion in human basal cell carcinoma.** *Communications Medicine* (2026). https://doi.org/10.1038/s43856-026-02049-9

