/* Force-included (-include) before every source in the local macOS build.
 *
 * Homebrew's lapack.h defines LAPACK_FORTRAN_STRLEN_END unconditionally, so it
 * declares dlange_ and dgecon_ with the trailing hidden Fortran string-length
 * arguments.  The cluster's LAPACK header does not, and cost.cc calls both
 * without them -- so the same source that compiles on the cluster fails here
 * with "no matching function for call to 'dgecon_'".
 *
 * Only two call sites are affected (cost.cc, the rcond stiffness penalty), and
 * both pass a 1-character norm ('1'), so the hidden length is 1.  Fixing it
 * here rather than in cost.cc keeps the cluster build untouched.
 *
 * Order matters: lapack.h must be pulled in FIRST, setting its include guard,
 * before the macros exist.  Defined earlier, the function-like macros would
 * fire on the header's own declarations (`void LAPACK_dgecon_base(` expands
 * through the same token followed by a paren) and mangle them.
 *
 * Do not reach for -D__EMSCRIPTEN__, the only other way to suppress the
 * define: Eigen reads that macro too.
 */
#include <lapack.h>

#define dlange_(norm, m, n, a, lda, work) \
        dlange_(norm, m, n, a, lda, work, 1)
#define dgecon_(norm, n, a, lda, anorm, rcond, work, iwork, info) \
        dgecon_(norm, n, a, lda, anorm, rcond, work, iwork, info, 1)
