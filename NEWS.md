# grnland 0.1.0

First version.

* Genotype-phenotype maps built from gene regulatory networks of any size and
  structure (`grn()`, `paper_motif()`, `grn_custom()`), and linear maps
  (`gp_linear()`).
* Development to the steady state, started with a guarded Newton solve;
  `sensitivity()` and `m_matrix()` for the variation mutation produces.
* Adaptive landscapes, with `find_peaks()` and `lande_separatrices()`.
* `simulate_population()` records the means, covariances and third central
  moments of the genotypes.
* De-duplicated development as an opt-in (`dedupe = "none"` by default).
* A getting-started vignette and an article with the figures of the paper.
