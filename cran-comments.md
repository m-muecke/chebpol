## Resubmission

This is a resubmission. The pretest on Debian reported a NOTE for `interpolant.Rd`, which had `\arguments` without `\usage`. The page documents the functions returned by `ipol()`, not a function of the package, so it now has a `\usage` section written with `\special{}`.

The words flagged as possibly misspelled in `DESCRIPTION` are spelled correctly: they are technical terms (Chebyshev, DCT, barycentric, interpolants, multilinear, polyharmonic) and author names (Hangelbroek, Hormann, Levesley).

## New submission of an archived package

chebpol was archived on 2022-05-07 for "DOUBLE_* and 'USE_FC_LENT_T' installation failures". Both are fixed: the C code uses `DBL_EPSILON` instead of `DOUBLE_EPS`, and the BLAS and LAPACK calls pass the character lengths with `USE_FC_LEN_T` and `FCONE`.

## Change of maintainer

The maintainer has changed from Simen Gaure <Simen.Gaure@frisch.uio.no> to Maximilian Mücke <muecke.maximilian@gmail.com>. Simen Gaure has not confirmed the change: I wrote to him in November 2026 and have not received a reply. He remains listed as author and copyright holder, and the license is unchanged (Artistic-2.0).

## R CMD check results

0 errors | 0 warnings | 1 note

The note is for a new submission of a package that was archived on CRAN.

Checked locally on macOS with R 4.6.2, and on GitHub Actions on macOS and Windows with R release and on Ubuntu with R devel, release and oldrel-1.

## Reverse dependencies

None.
