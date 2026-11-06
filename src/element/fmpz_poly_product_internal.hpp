#pragma once

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>

namespace silex::detail {

// Integer polynomial products that do not trust an out-of-range coefficient.
//
// FLINT 3.6.0 can return a wrong coefficient from fmpz_poly_mul and
// fmpz_poly_sqr on its Schoenhage-Strassen route: _fmpz_vec_set_fft
// (src/fmpz_vec/set_fft.c) tests the sign of an FFT ring value with
// `top limb > halflimb`, so a negative coefficient whose ring value has top
// limb exactly halflimb and nonzero lower limbs is returned as a positive
// integer of exactly N = 64 * limbs bits.  The fix is upstream FLINT commit
// 7ad753d51 ("Fix fft conversion bug causing rare incorrect results in
// fmpz_poly_mul_SS"), not in a release yet.  _fmpz_poly_mulmid_SS
// (src/fmpz_poly/mulmid_SS.c) chooses N >= b1 + b2 + clog2(len2) + 1, with
// b1, b2 the input coefficient bit sizes and len2 the shorter length.
//
// Every true coefficient satisfies
//     |c_k| <= len2 (2^b1 - 1)(2^b2 - 1) < 2^(b1 + b2 + clog2(len2)),
// so it has at most b1 + b2 + clog2(len2) bits, and a misread one has more.
// These routines run the FLINT product, check each coefficient's bit count
// against that bound, and recompute with FLINT's classical product, which
// does not use the FFT conversion, if any coefficient exceeds it.  A correct
// product never fails the check, so results are the FLINT products whenever
// those are correct.

// Bit bound b1 + b2 + clog2(len2) for a product of coefficient vectors with
// max_bits b1 and b2 (absolute values of _fmpz_vec_max_bits) and shorter
// length len2 >= 1.
flint_bitcnt_t fmpz_poly_product_bit_bound(slong bits1,
                                           slong bits2,
                                           slong len2) noexcept;

// True when every coefficient of res[0, length) has at most `bound` bits.
bool fmpz_poly_product_within_bound(const fmpz* res,
                                    slong length,
                                    flint_bitcnt_t bound) noexcept;

// res[0, len1 + len2 - 1) = poly1 * poly2, as _fmpz_poly_mul, with
// len1 >= len2 >= 1 and res not overlapping either input. Precondition: poly1
// and poly2 are not the same pointer with len1 != len2 (FLINT 3.6.0 mulmid_SS
// double-frees on that call); use checked_fmpz_poly_sqr_raw for a square.
void checked_fmpz_poly_mul_raw(fmpz* res,
                               const fmpz* poly1,
                               slong len1,
                               const fmpz* poly2,
                               slong len2) noexcept;

// res[0, 2 len - 1) = poly^2, as _fmpz_poly_sqr, with len >= 1 and res not
// overlapping poly.
void checked_fmpz_poly_sqr_raw(fmpz* res, const fmpz* poly, slong len) noexcept;

// res = poly1 * poly2, as fmpz_poly_mul; res may alias either input.
void checked_fmpz_poly_mul(fmpz_poly_t res,
                           const fmpz_poly_t poly1,
                           const fmpz_poly_t poly2) noexcept;

// res = poly^2, as fmpz_poly_sqr; res may alias poly.
void checked_fmpz_poly_sqr(fmpz_poly_t res, const fmpz_poly_t poly) noexcept;

}  // namespace silex::detail
