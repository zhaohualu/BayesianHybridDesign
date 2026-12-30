# Resubmission of BayesianHybridDesign 1.0.0

Version 0.1.0 was archived on 2026-03-30. The additional donttest check
failed in runCalibratedSAM() with "'x' must be atomic" when quantile()
sorted the simulated distances.

RBesT 1.9-0 returns a named list for a one-sided decision distance.
runSAM() now extracts the numeric value for each trial and also accepts
the earlier numeric format. The original runCalibratedSAM() example
completed with RBesT 1.9-0 and produced finite calibration thresholds.
The regression test covers both tails and all three prior choices.

R CMD check --as-cran on Windows x64 with R 4.2.0 and RBesT 1.9-0
completed with 0 errors, 0 warnings and 2 notes. Examples including
--run-donttest, tests and the PDF manual passed. The timestamp check
could not verify the current time.

The local incoming check flagged the archived status and received HTTP
403 for DOI 10.1111/biom.13927. PubMed confirms the DOI for Yang et al.
(2023) at https://pubmed.ncbi.nlm.nih.gov/37721513/.
