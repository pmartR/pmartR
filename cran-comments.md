# Version 2.5.0 April, 2025

Fixed NOTE's about updating R-version to > 4.1.0 to accommodate base pipe operator and new lambda function syntax.

# Version 2.5.1 October, 2025

Fixed package deprecations that arose from an update to RcppArmadillo. Includes a new package flag during installation (-DARMA_USE_CURRENT) in addition to replacing functions arma::conv_to::from and arma::is_finite to arma::as_scalar and std::isfinite respectively.

# Version 2.5.2 December, 2026

Fixed errors pertaining to unused arguments when working with S4Vectors and deprecations that arose from changes with the function structure and from external vectors in selections for tidyselect in protein_quant. Includes changes to testing file test_normalize_spans.R where function messages/warnings were the cause of warnings with devtools::test().
Local R CMD Checks did lead to two NOTEs:
The first NOTE: checking for future file timestamps ... NOTE unable to verify current time. This NOTE is due to the check environment being unable to connect to the external time verification server.
The second NOTE: Examples with CPU (user + system) or elapsed time > 5s user system elapsed for imd_anova. This NOTE is due to system environment not being set to NOT_CRAN.