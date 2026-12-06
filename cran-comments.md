## Submission

This is a new release.

## Test environments

* Windows 11 x64, R 4.6.0 (local): 0 errors | 0 warnings | 0 notes
* win-builder, R-devel: 0 errors | 0 warnings | 1 note
* mac-builder, macOS arm64, R 4.6.1: 0 errors | 0 warnings | 0 notes
* Ubuntu 24.04, R 4.3.3: 0 errors | 0 warnings | 1 note

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Subir Hait <haitsubi@msu.edu>'
  New submission

## Notes for the reviewer

* The data set `luad_gene_audit` holds derived, gene-level summary
  statistics (no participant-level data) from publicly available TCGA
  lung adenocarcinoma methylation data.
* Functions with a `seed` argument restore the user's random number
  state on exit.
* Tests that run longer Monte Carlo checks use `skip_on_cran()`.

## Reverse dependencies

None (new package).
