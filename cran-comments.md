## Update: proxymix 0.18.0

This version adds an interval for an expectation under the target from a
fitted mixture and the Rosenblatt transform of a mixture with its inverse. It
raises the default iteration limits of the EM fits, which ended some fits
early, makes the moment regime return a mixture with exactly the target's mean
and covariance, replaces the stopping rule of the adaptive importance sampler,
and corrects three defects (see NEWS.md).

## Test environments

* local: macOS 26.7 (Apple silicon), R 4.6.1
* win-builder: Windows, R-devel (2026-12-12 r91071 ucrt)
* R-hub: Ubuntu 26.04.1 LTS, R-devel (2026-12-12 r91071)
* R-hub: Ubuntu 26.04.1 LTS (ubuntu-next), R 4.6.2 Patched (2026-12-02 r91071)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Comments

* Examples run in about 4 s in total on a local machine. The slowest single
  example takes about 0.7 s.
* The thirteen vignettes build in about 40 s on a local machine. Longer
  versions that compare the package with other methods are published only on
  the package website and are excluded from the build.
* The tests, the characteristic-function examples and their vignette use
  one BLAS thread (through RhpcBLASctl), and the tests run on at most two
  workers.
* No package on CRAN depends on, imports or suggests proxymix.
