/* Portable calls to dlange_ and dgecon_ across LAPACK header versions.
 *
 * Reference LAPACK 3.9.1 and later (and OpenBLAS) ship a lapack.h that
 * defines LAPACK_FORTRAN_STRLEN_END and declares every routine taking a
 * character argument with trailing hidden Fortran string-length arguments.
 * Older headers do not. cost.cc calls dlange_ and dgecon_ in the old form,
 * so on a newer header it fails with "too few arguments to function".
 *
 * Both call sites pass a 1-character norm ('1'), so the hidden length is 1.
 * When the header uses the hidden-length form, these macros append it; when
 * it does not, nothing is defined and the calls compile exactly as written.
 *
 * lapack.h must be included before the macros exist: defined earlier, the
 * function-like macros would fire on the header's own declarations.
 */
#ifndef LAPACK_COMPAT_H
#define LAPACK_COMPAT_H

#include <lapack.h>

#ifdef LAPACK_FORTRAN_STRLEN_END
#define dlange_(norm, m, n, a, lda, work) \
        dlange_(norm, m, n, a, lda, work, 1)
#define dgecon_(norm, n, a, lda, anorm, rcond, work, iwork, info) \
        dgecon_(norm, n, a, lda, anorm, rcond, work, iwork, info, 1)
#endif

#endif /* LAPACK_COMPAT_H */
