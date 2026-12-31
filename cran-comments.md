# Resubmission of BayesianHybridDesign 1.0.0

BayesianHybridDesign 0.1.0 was archived on 2026-03-30. The additional
donttest check failed in runCalibratedSAM() when quantile() received
a list of decision distances from RBesT 1.9-0.

Version 1.0.0 extracts one numeric distance per trial and accepts the
earlier numeric format. The original example passed locally with RBesT
1.9-0. The regression test covers both tails and all three prior choices.

Win-builder R-release 4.6.2 and R-devel r91164 each reported 0 errors,
0 warnings and 1 incoming NOTE for the archived submission and the
surnames Zhao and Nie. Both names match the published paper
(https://pubmed.ncbi.nlm.nih.gov/37721513/).

Local Windows checks on R 4.2.0 had 0 errors and 0 warnings. The two
standard notes concerned incoming checks (archival and HTTP 403 at the
publisher after DOI redirection) and clock verification. The extended
--run-donttest check added a timing note for runCalibratedSAM (17.5 s).
