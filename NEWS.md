# UnMetImp 1.5.0 (development)

* The imputation workflow is now an installable R package. Previously it was a
  script loaded with `source("UnMetImp.r")`.
* Fixed `imp_type = "knn"`, which failed with
  `unused argument (maxN_input)` because `maxN_input` was not passed to the
  helper that selects auxiliary metabolites.

# UnMetImp 1.4

* Last release as a standalone script (Zenodo
  doi:10.5281/zenodo.6347808).
