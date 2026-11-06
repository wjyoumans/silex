#include "fmpz_poly_product_internal.hpp"

#include <flint/fmpz_vec.h>

#include <silex/flint/fmpz_poly.hpp>

namespace silex::detail {

flint_bitcnt_t fmpz_poly_product_bit_bound(slong bits1,
                                           slong bits2,
                                           slong len2) noexcept {
    // clog2(len2): the least e with 2^e >= len2.
    flint_bitcnt_t log_length = 0;
    while ((ulong{1} << log_length) < static_cast<ulong>(len2)) {
        ++log_length;
    }
    return static_cast<flint_bitcnt_t>(FLINT_ABS(bits1)) +
           static_cast<flint_bitcnt_t>(FLINT_ABS(bits2)) + log_length;
}

bool fmpz_poly_product_within_bound(const fmpz* res,
                                    slong length,
                                    flint_bitcnt_t bound) noexcept {
    for (slong k = 0; k < length; ++k) {
        if (fmpz_bits(res + k) > bound) {
            return false;
        }
    }
    return true;
}

void checked_fmpz_poly_mul_raw(fmpz* res,
                               const fmpz* poly1,
                               slong len1,
                               const fmpz* poly2,
                               slong len2) noexcept {
    const slong bits1 = _fmpz_vec_max_bits(poly1, len1);
    const slong bits2 = _fmpz_vec_max_bits(poly2, len2);
    _fmpz_poly_mul(res, poly1, len1, poly2, len2);
    if (!fmpz_poly_product_within_bound(
                res, len1 + len2 - 1,
                fmpz_poly_product_bit_bound(bits1, bits2, len2))) {
        _fmpz_poly_mul_classical(res, poly1, len1, poly2, len2);
    }
}

void checked_fmpz_poly_sqr_raw(fmpz* res, const fmpz* poly, slong len) noexcept {
    const slong bits = _fmpz_vec_max_bits(poly, len);
    _fmpz_poly_sqr(res, poly, len);
    if (!fmpz_poly_product_within_bound(
                res, 2 * len - 1, fmpz_poly_product_bit_bound(bits, bits, len))) {
        _fmpz_poly_sqr_classical(res, poly, len);
    }
}

// Same structure as FLINT 3.6.0 fmpz_poly_mul (src/fmpz_poly/mul.c) and
// fmpz_poly_sqr (src/fmpz_poly/sqr.c), with the checked raw products.
void checked_fmpz_poly_mul(fmpz_poly_t res,
                           const fmpz_poly_t poly1,
                           const fmpz_poly_t poly2) noexcept {
    const slong len1 = poly1->length;
    const slong len2 = poly2->length;
    if (len1 == 0 || len2 == 0) {
        fmpz_poly_zero(res);
        return;
    }
    const slong rlen = len1 + len2 - 1;
    const auto multiply = [&](fmpz* out) noexcept {
        if (len1 >= len2) {
            checked_fmpz_poly_mul_raw(out, poly1->coeffs, len1, poly2->coeffs,
                                      len2);
        } else {
            checked_fmpz_poly_mul_raw(out, poly2->coeffs, len2, poly1->coeffs,
                                      len1);
        }
    };
    if (res == poly1 || res == poly2) {
        flint::FmpzPoly product;
        fmpz_poly_fit_length(product.raw(), rlen);
        multiply(product.raw()->coeffs);
        _fmpz_poly_set_length(product.raw(), rlen);
        fmpz_poly_swap(res, product.raw());
        return;
    }
    fmpz_poly_fit_length(res, rlen);
    multiply(res->coeffs);
    _fmpz_poly_set_length(res, rlen);
}

void checked_fmpz_poly_sqr(fmpz_poly_t res, const fmpz_poly_t poly) noexcept {
    const slong len = poly->length;
    if (len == 0) {
        fmpz_poly_zero(res);
        return;
    }
    const slong rlen = 2 * len - 1;
    if (res == poly) {
        flint::FmpzPoly product;
        fmpz_poly_fit_length(product.raw(), rlen);
        checked_fmpz_poly_sqr_raw(product.raw()->coeffs, poly->coeffs, len);
        _fmpz_poly_set_length(product.raw(), rlen);
        fmpz_poly_swap(res, product.raw());
        return;
    }
    fmpz_poly_fit_length(res, rlen);
    checked_fmpz_poly_sqr_raw(res->coeffs, poly->coeffs, len);
    _fmpz_poly_set_length(res, rlen);
}

}  // namespace silex::detail
