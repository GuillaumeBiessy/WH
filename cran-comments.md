## R CMD check results

0 errors | 0 warnings | 0 notes

On the R-hub lto container only, one NOTE reported a CPU time of the tests 2.7 times their elapsed time, which
comes from the multithreaded OpenBLAS of that container.

## Test environments

* Local Windows 11: R 4.6.1 and R 4.6.2 with the reference BLAS and LAPACK; R-devel (r90926) with the reference
  BLAS and LAPACK, without suggested packages, with OpenBLAS 0.3.29, and with Intel oneMKL 2023.2 and 2026.2
  (sequential, AVX, AVX2 and AVX-512 code paths).
* R-hub: gcc-asan, clang-asan, clang-ubsan (no sanitizer report), nold, macos-arm64, clang23, gcc16, lto. The
  valgrind run was still in progress at submission time.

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
