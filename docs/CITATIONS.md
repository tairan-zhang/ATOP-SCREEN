# Citing ATOP-SCREEN and its analysis tools

Cite the ATOP-SCREEN release or source commit and record the version, directional aggregation rule, NCS cutoff, permutation budget and seed used for a screen. For a pathway analysis, also record the GMT collection and release, ranking direction, package versions and seed.

| Tool or resource | Version used in the manuscript | Use | Source |
|---|---|---|---|
| ATOP-SCREEN | 0.1.6 study build | Directional ranks, replicate concordance and guide-label permutation tests | [ATOP-SCREEN](https://github.com/tairan-zhang/ATOP-SCREEN) |
| MAGeCK-RRA | 0.5.9.5 | Comparator and optional desktop RRA analysis | [Li et al. (2014)](https://doi.org/10.1186/s13059-014-0554-4) |
| MAGeCK-MLE | 0.5.9.5 | External maximum-likelihood comparator and two-sided Wald test | [Li et al. (2015)](https://doi.org/10.1186/s13059-015-0843-6) |
| Chronos | 2.3.14 | External cell-population fitness comparator | [Dempster et al. (2021)](https://doi.org/10.1186/s13059-021-02540-7) |
| drugZ | eb15d34e4dd172965e618d5bb662c053066da799 | External chemogenetic interaction comparator | [Colic et al. (2019)](https://doi.org/10.1186/s13073-019-0665-3) |
| CRISPhieRmix | 0.1.0 | External mixture-model comparator | [Daley et al. (2018)](https://doi.org/10.1186/s13059-018-1538-6) |
| R | 4.6.1 | Desktop worker runtime | [R Core Team (2026)](https://www.R-project.org/) |
| Rcpp | 1.1.2 | Interface between R and the C++17 statistical engine | [Eddelbuettel and François (2011)](https://doi.org/10.18637/jss.v040.i08) |
| clusterProfiler | 4.20.0 | Preranked gene set enrichment analysis | [Wu et al. (2021)](https://doi.org/10.1016/j.xinn.2021.100141) |
| clusterProfiler | 4.20.0 | Current protocol for pathway analysis | [Xu et al. (2024)](https://doi.org/10.1038/s41596-024-01020-z) |
| enrichit | 0.2.1 | Multilevel probability estimation used in this analysis | [Yu (2026)](https://doi.org/10.32614/CRAN.package.enrichit) |
| MSigDB Hallmark | 2026.1.Hs | Human gene-set collection | [Liberzon et al. (2015)](https://doi.org/10.1016/j.cels.2015.12.004) |
| GSEA | preranked | Enrichment statistic for a ranked list | [Subramanian et al. (2005)](https://doi.org/10.1073/pnas.0506580102) |
| ggplot2 | 4.0.3 | Native plot rendering | [Wickham (2016)](https://doi.org/10.1007/978-3-319-24277-4) |
| GseaVis | 0.1.1 | Native running enrichment score and ranked positions | [Zhang (2026)](https://github.com/junjunlab/GseaVis) |

The desktop application offers MAGeCK-RRA through its analysis interface. The manuscript ran MAGeCK-MLE, Chronos, drugZ and CRISPhieRmix as external comparators.
