# Changelog

## grnland 0.1.0

First version.

- Genotype-phenotype maps built from gene regulatory networks of any
  size and structure
  ([`grn()`](https://diogro.github.io/grnland/reference/grn.md),
  [`paper_motif()`](https://diogro.github.io/grnland/reference/paper_motif.md),
  [`grn_custom()`](https://diogro.github.io/grnland/reference/grn_custom.md)),
  and linear maps
  ([`gp_linear()`](https://diogro.github.io/grnland/reference/gp_linear.md)).
- Development to the steady state, started with a guarded Newton solve;
  [`sensitivity()`](https://diogro.github.io/grnland/reference/sensitivity.md)
  and
  [`m_matrix()`](https://diogro.github.io/grnland/reference/m_matrix.md)
  for the variation mutation produces.
- Adaptive landscapes, with
  [`find_peaks()`](https://diogro.github.io/grnland/reference/find_peaks.md)
  and
  [`lande_separatrices()`](https://diogro.github.io/grnland/reference/lande_separatrices.md).
- [`simulate_population()`](https://diogro.github.io/grnland/reference/simulate_population.md)
  records the means, covariances and third central moments of the
  genotypes.
- De-duplicated development as an opt-in (`dedupe = "none"` by default).
- A getting-started vignette and an article with the figures of the
  paper.
