// Checked integer polynomial products (src/element/fmpz_poly_product.cpp).
//
// The witness is the FLINT 3.6.0 Schoenhage-Strassen sign misread fixed by
// upstream FLINT commit 7ad753d51: two length-8 polynomials with
// coefficients -(2^286 - 1) and +(2^286 - 1).  FLINT 3.6.0 fmpz_poly_mul
// returns coefficient 7 as a positive 576-bit integer; the true coefficient
// is negative with 575 bits.  The checked products must agree with FLINT's
// classical product on every FLINT; the test also prints whether the linked
// FLINT misreads the witness.

#include <silex/element.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/number_field.hpp>

#include "test_support.hpp"
#include "../src/element/fmpz_poly_product_internal.hpp"

#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <flint/nf_elem.h>

#include <cstdint>
#include <cstdio>

namespace sflint = silex::flint;

namespace {

int failures = 0;

void check(bool condition, const char* what) noexcept {
    if (!condition) {
        std::fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

// Coefficient k of `out` is sign_k (2^bits - 1), with sign_k = -1 for
// k < negative_prefix and +1 otherwise.
void extremal(sflint::FmpzPoly& out, slong length, slong bits,
              slong negative_prefix) noexcept {
    sflint::Fmpz value;
    fmpz_poly_zero(out.raw());
    for (slong k = 0; k < length; ++k) {
        fmpz_one(value.raw());
        fmpz_mul_2exp(value.raw(), value.raw(), static_cast<ulong>(bits));
        fmpz_sub_ui(value.raw(), value.raw(), 1);
        if (k < negative_prefix) {
            fmpz_neg(value.raw(), value.raw());
        }
        fmpz_poly_set_coeff_fmpz(out.raw(), k, value.raw());
    }
}

std::uint64_t next_random(std::uint64_t& state) noexcept {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 11;
}

void random_poly(sflint::FmpzPoly& out, slong length, slong bits,
                 std::uint64_t& state) noexcept {
    sflint::Fmpz value;
    fmpz_poly_zero(out.raw());
    for (slong k = 0; k < length; ++k) {
        fmpz_zero(value.raw());
        for (slong b = 0; b < bits; b += 52) {
            fmpz_mul_2exp(value.raw(), value.raw(), 52);
            fmpz_add_ui(value.raw(), value.raw(),
                        static_cast<ulong>(next_random(state)));
        }
        fmpz_fdiv_r_2exp(value.raw(), value.raw(), static_cast<ulong>(bits));
        if ((next_random(state) & 1U) != 0) {
            fmpz_neg(value.raw(), value.raw());
        }
        fmpz_poly_set_coeff_fmpz(out.raw(), k, value.raw());
    }
}

// Every checked route for poly1 * poly2 against fmpz_poly_mul_classical.
void check_mul(const sflint::FmpzPoly& poly1, const sflint::FmpzPoly& poly2,
               const char* what) noexcept {
    sflint::FmpzPoly expected;
    sflint::FmpzPoly product;
    fmpz_poly_mul_classical(expected.raw(), poly1.raw(), poly2.raw());

    silex::detail::checked_fmpz_poly_mul(product.raw(), poly1.raw(),
                                         poly2.raw());
    check(fmpz_poly_equal(product.raw(), expected.raw()) != 0, what);

    fmpz_poly_set(product.raw(), poly1.raw());
    silex::detail::checked_fmpz_poly_mul(product.raw(), product.raw(),
                                         poly2.raw());
    check(fmpz_poly_equal(product.raw(), expected.raw()) != 0, what);

    fmpz_poly_set(product.raw(), poly2.raw());
    silex::detail::checked_fmpz_poly_mul(product.raw(), poly1.raw(),
                                         product.raw());
    check(fmpz_poly_equal(product.raw(), expected.raw()) != 0, what);

    const slong len1 = poly1.raw()->length;
    const slong len2 = poly2.raw()->length;
    if (len1 >= len2 && len2 > 0) {
        const slong rlen = len1 + len2 - 1;
        fmpz* raw = _fmpz_vec_init(rlen);
        silex::detail::checked_fmpz_poly_mul_raw(raw, poly1.raw()->coeffs, len1,
                                                 poly2.raw()->coeffs, len2);
        check(_fmpz_vec_equal(raw, expected.raw()->coeffs, rlen) != 0, what);
        _fmpz_vec_clear(raw, rlen);
    }
}

void check_sqr(const sflint::FmpzPoly& poly, const char* what) noexcept {
    sflint::FmpzPoly expected;
    sflint::FmpzPoly product;
    fmpz_poly_sqr_classical(expected.raw(), poly.raw());

    silex::detail::checked_fmpz_poly_sqr(product.raw(), poly.raw());
    check(fmpz_poly_equal(product.raw(), expected.raw()) != 0, what);

    fmpz_poly_set(product.raw(), poly.raw());
    silex::detail::checked_fmpz_poly_sqr(product.raw(), product.raw());
    check(fmpz_poly_equal(product.raw(), expected.raw()) != 0, what);

    const slong len = poly.raw()->length;
    if (len > 0) {
        fmpz* raw = _fmpz_vec_init(2 * len - 1);
        silex::detail::checked_fmpz_poly_sqr_raw(raw, poly.raw()->coeffs, len);
        check(_fmpz_vec_equal(raw, expected.raw()->coeffs, 2 * len - 1) != 0,
              what);
        _fmpz_vec_clear(raw, 2 * len - 1);
    }
}

// The bound accepts every classical product: a correct product never takes
// the fallback.
void check_bound_accepts(const sflint::FmpzPoly& poly1,
                         const sflint::FmpzPoly& poly2) noexcept {
    sflint::FmpzPoly expected;
    fmpz_poly_mul_classical(expected.raw(), poly1.raw(), poly2.raw());
    const slong len1 = poly1.raw()->length;
    const slong len2 = poly2.raw()->length;
    const flint_bitcnt_t bound = silex::detail::fmpz_poly_product_bit_bound(
            _fmpz_vec_max_bits(poly1.raw()->coeffs, len1),
            _fmpz_vec_max_bits(poly2.raw()->coeffs, len2),
            len1 < len2 ? len1 : len2);
    check(silex::detail::fmpz_poly_product_within_bound(
                  expected.raw()->coeffs, expected.raw()->length, bound),
          "bit bound accepts the classical product");
}

void test_witness() noexcept {
    sflint::FmpzPoly negative;
    sflint::FmpzPoly positive;
    extremal(negative, 8, 286, 8);
    extremal(positive, 8, 286, 0);

    sflint::FmpzPoly raw;
    sflint::FmpzPoly expected;
    fmpz_poly_mul(raw.raw(), negative.raw(), positive.raw());
    fmpz_poly_mul_classical(expected.raw(), negative.raw(), positive.raw());
    const bool misread = fmpz_poly_equal(raw.raw(), expected.raw()) == 0;
    std::printf("FLINT %s: fmpz_poly_mul misreads the 8x8 286-bit witness: %s\n",
                FLINT_VERSION, misread ? "yes" : "no");
    if (misread) {
        // The misread coefficient is out of the bit bound.
        check(!silex::detail::fmpz_poly_product_within_bound(
                      raw.raw()->coeffs, raw.raw()->length,
                      silex::detail::fmpz_poly_product_bit_bound(286, 286, 8)),
              "bit bound rejects the misread product");
    }
    check_bound_accepts(negative, positive);
    check_mul(negative, positive, "checked mul, 8x8 286-bit witness");
    check_mul(positive, negative, "checked mul, 8x8 286-bit witness swapped");

    // Squaring witness: half negative, half positive.
    sflint::FmpzPoly mixed;
    extremal(mixed, 8, 286, 4);
    fmpz_poly_sqr(raw.raw(), mixed.raw());
    fmpz_poly_sqr_classical(expected.raw(), mixed.raw());
    std::printf("FLINT %s: fmpz_poly_sqr misreads the 8-term 286-bit witness: "
                "%s\n",
                FLINT_VERSION,
                fmpz_poly_equal(raw.raw(), expected.raw()) == 0 ? "yes" : "no");
    check_sqr(mixed, "checked sqr, 8-term 286-bit witness");
    check_bound_accepts(mixed, mixed);

    // Controls next to the witness, and other extremal sizes.
    sflint::FmpzPoly control;
    extremal(control, 8, 285, 8);
    check_mul(control, positive, "checked mul, 285 x 286 bits");
    extremal(control, 7, 286, 7);
    sflint::FmpzPoly control_positive;
    extremal(control_positive, 7, 286, 0);
    check_mul(control, control_positive, "checked mul, length 7");
    for (slong bits = 318; bits <= 638; bits += 32) {
        extremal(control, 8, bits, 8);
        extremal(control_positive, 8, bits, 0);
        check_mul(control, control_positive, "checked mul, extremal length 8");
        extremal(control, 8, bits, 4);
        check_sqr(control, "checked sqr, extremal length 8");
    }
}

void test_random_and_degenerate() noexcept {
    sflint::FmpzPoly zero;
    sflint::FmpzPoly one;
    fmpz_poly_one(one.raw());
    check_mul(zero, one, "checked mul by zero");
    check_mul(one, zero, "checked mul of zero");
    check_sqr(zero, "checked sqr of zero");
    check_sqr(one, "checked sqr of one");

    std::uint64_t state = 0x1290U;
    sflint::FmpzPoly poly1;
    sflint::FmpzPoly poly2;
    const slong sizes[] = {1, 2, 3, 7, 8, 16, 33};
    const slong bit_sizes[] = {1, 30, 64, 200, 600};
    for (const slong len1 : sizes) {
        for (const slong len2 : sizes) {
            for (const slong bits : bit_sizes) {
                random_poly(poly1, len1, bits, state);
                random_poly(poly2, len2, bits + 7, state);
                check_mul(poly1, poly2, "checked mul, random");
                check_bound_accepts(poly1, poly2);
            }
        }
        for (const slong bits : bit_sizes) {
            random_poly(poly1, len1, bits, state);
            check_sqr(poly1, "checked sqr, random");
        }
    }
}

// Element::norm in Q(alpha), alpha^16 = -3, squares the even and odd parts
// of the numerator (src/element/element.cpp, even_binomial_norm).  For
// Z = E(alpha^2) the first step squares E, here the 8-term 286-bit squaring
// witness, and N(Z) = Res(y^8 + 3, E)^2.
void test_binomial_norm_witness() noexcept {
    sflint::FmpqPoly field_polynomial;
    fmpq_poly_set_coeff_si(field_polynomial.raw(), 16, 1);
    fmpq_poly_set_coeff_si(field_polynomial.raw(), 0, 3);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(field_polynomial));

    sflint::FmpzPoly even;
    extremal(even, 8, 286, 4);
    sflint::FmpqPoly numerator;
    for (slong k = 0; k < 8; ++k) {
        fmpq_poly_set_coeff_fmpz(numerator.raw(), 2 * k,
                                 even.raw()->coeffs + k);
    }
    silex::Element element(field);
    check(element.set_fmpq_poly(sflint::FmpqPolyConstRef(numerator)),
          "binomial witness element");

    sflint::FmpzPoly half_field;
    fmpz_poly_set_coeff_si(half_field.raw(), 8, 1);
    fmpz_poly_set_coeff_si(half_field.raw(), 0, 3);
    sflint::Fmpz resultant;
    fmpz_poly_resultant(resultant.raw(), half_field.raw(), even.raw());
    sflint::Fmpq expected;
    fmpz_mul(resultant.raw(), resultant.raw(), resultant.raw());
    fmpz_set(fmpq_numref(expected.raw()), resultant.raw());
    fmpz_one(fmpq_denref(expected.raw()));

    sflint::Fmpq norm;
    check(element.norm(sflint::FmpqRef(norm)), "binomial witness norm");
    check(fmpq_equal(norm.raw(), expected.raw()) != 0,
          "binomial witness norm equals Res(y^8 + 3, E)^2");
    sflint::Fmpq flint_norm;
    nf_elem_norm(flint_norm.raw(), element.raw_flint_element(),
                 field.raw_flint_field());
    check(fmpq_equal(flint_norm.raw(), expected.raw()) != 0,
          "nf_elem_norm equals Res(y^8 + 3, E)^2");
}

}  // namespace

int main() {
    test_witness();
    test_random_and_degenerate();
    test_binomial_norm_witness();
    if (failures != 0) {
        std::fprintf(stderr, "%d checks failed\n", failures);
        return 1;
    }
    return 0;
}
