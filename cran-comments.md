<!-- TO CONFIRM before submission: the check results and the test environments below are those expected for
3.0.0, not yet measured on the final tarball (they are those of the bench run on the development version, where
valgrind gave no verdict). Replace them by the verdicts and environments of the final bench, then delete this
comment. -->

## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

* Local Windows 11: R 4.6.1 and R 4.6.2 with the reference BLAS and LAPACK; R-devel with the reference BLAS and
  LAPACK, without suggested packages, with OpenBLAS 0.3.29, and with Intel oneMKL 2023.2 and 2026.2.
* R-hub: gcc-asan, clang-asan, clang-ubsan, nold, macos-arm64, clang23, gcc16, lto.

## Reverse dependencies

There are no reverse dependencies.

## Changes in this version

This is a major release. It fixes the defects found in 2.0.0 (listed in NEWS.md), makes extrapolation by
`predict()` numerically accurate however far it goes, in 1D and 2D, refuses numerically singular systems with an
explicit error instead of returning inaccurate fits, and speeds up the computation of variances on large 2D tables.
The interface of `WH()` is unchanged.

No test compares floating-point results for exact equality: every comparison uses a tolerance, so that the tests
pass with the reference BLAS and LAPACK as well as with OpenBLAS and Intel MKL, under which earlier versions
had failed on CRAN.
