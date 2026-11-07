#include <silex/diagnostics.hpp>
#include <silex/element.hpp>
#include <silex/factored.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/number_field.hpp>

#include "test_support.hpp"
#include "../src/element/element_internal.hpp"

#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/nf_elem.h>

#include <cassert>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace sflint = silex::flint;

namespace {

bool qcoeff_equal_si(
        const sflint::FmpqPoly& polynomial, slong i, slong expected) noexcept {
    sflint::Fmpq coeff;
    sflint::fmpq_poly_get_coeff_fmpq(
            sflint::FmpqRef(coeff), polynomial, i);
    return sflint::fmpq_equal_si(coeff, expected);
}

silex::NumberField quadratic_field() noexcept {
    return silex::test::quadratic_field(5);
}

silex::NumberField degree_one_field() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField cubic_field() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -2);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField full_residue_degree_cubic_field() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField imaginary_quadratic_field() noexcept {
    return silex::test::quadratic_field(-1);
}

silex::NumberField sqrt_two_field() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -2);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

// Regression: the Hensel and residue-disproof prime loops must skip primes
// p with p | n.  They previously skipped only p with n | p, so exponents
// such as 10, 15 and 20 selected p = 5 and fell back to unsupported.
void test_power_skips_primes_dividing_exponent() noexcept {
    silex::NumberField field = sqrt_two_field();
    silex::Element theta(field);
    silex::Element base(field);
    assert(theta.gen());
    assert(base.add_si(theta, 1));

    for (slong n : {2, 3, 5, 6, 7, 10, 14, 15, 20, 21}) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        silex::Element power(field);
        silex::Element root(field);
        silex::Element check(field);
        assert(power.pow_fmpz(base, sflint::FmpzConstRef(exponent)));

        bool is_power = false;
        assert(power.is_power(is_power, root,
                              sflint::FmpzConstRef(exponent)));
        assert(is_power);
        assert(check.pow_fmpz(root, sflint::FmpzConstRef(exponent)));
        assert(check.equal(power));
    }
}

// Regression: a huge exponent must not build the dense residue polynomial
// y^n - a.  For these inputs the lifted candidates have norm other than +-1,
// so the norm pre-check also rejects them without forming candidate^n in K.
// Candidates of norm +-1 (units) are bounded by the height pre-check; see
// test_power_huge_exponent_unit_candidates.  1 + 5*theta has norm -49, so it
// is not a 2^40-th power.  Unsupported is acceptable; a definite answer must
// be false.
void test_power_huge_exponent_is_bounded() noexcept {
    silex::NumberField field = sqrt_two_field();
    silex::Element value(field);
    silex::Element root(field);
    sflint::FmpqPoly one_plus_five_theta;
    sflint::fmpq_poly_set_coeff_si(one_plus_five_theta, 0, 1);
    sflint::fmpq_poly_set_coeff_si(one_plus_five_theta, 1, 5);
    assert(value.set_fmpq_poly(
            sflint::FmpqPolyConstRef(one_plus_five_theta)));
    assert(root.set_si(7));

    sflint::Fmpz exponent;
    sflint::fmpz_one(sflint::FmpzRef(exponent));
    sflint::fmpz_mul_2exp(sflint::FmpzRef(exponent),
                          sflint::FmpzConstRef(exponent), 40);
    bool is_power = true;
    if (value.is_power(is_power, root, sflint::FmpzConstRef(exponent))) {
        assert(!is_power);
    }
    assert(root.equal_si(7));

    // The fundamental unit 1 + theta is not a 2^40-th power either.
    sflint::FmpqPoly one_plus_theta;
    sflint::fmpq_poly_set_coeff_si(one_plus_theta, 0, 1);
    sflint::fmpq_poly_set_coeff_si(one_plus_theta, 1, 1);
    assert(value.set_fmpq_poly(sflint::FmpqPolyConstRef(one_plus_theta)));
    is_power = true;
    if (value.is_power(is_power, root, sflint::FmpzConstRef(exponent))) {
        assert(!is_power);
    }
    assert(root.equal_si(7));
}

// Regression: the residue-field membership disproof is valid at primes
// p | n.  In Q(sqrt 2), -theta is not a 10th power: at p = 5 (inert),
// (-theta)^((25 - 1)/gcd(10, 24)) = theta^12 = 2^6 = 4 != 1 in F_25.  Skipping
// p = 5 would reach p = 7 first, where no disproof exists.
void test_power_disproof_at_prime_dividing_exponent() noexcept {
    silex::NumberField field = sqrt_two_field();
    sflint::Fmpz exponent;
    sflint::fmpz_set_si(sflint::FmpzRef(exponent), 10);

    for (slong constant : {0, -3}) {
        silex::Element value(field);
        silex::Element root(field);
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_set_coeff_si(polynomial, 0, constant);
        sflint::fmpq_poly_set_coeff_si(polynomial, 1, -1);
        assert(value.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        assert(root.set_si(7));
        bool is_power = true;
        assert(value.is_power(is_power, root,
                              sflint::FmpzConstRef(exponent)));
        assert(!is_power);
        assert(root.equal_si(7));
    }
}

silex::NumberField field_from_coefficients(
        std::initializer_list<slong> coefficients) noexcept {
    sflint::FmpqPoly polynomial;
    slong i = 0;
    for (slong c : coefficients) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i++, c);
    }
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
}

silex::Element element_from_coefficients(
        const silex::NumberField& field,
        std::initializer_list<slong> coefficients) noexcept {
    sflint::FmpqPoly polynomial;
    slong i = 0;
    for (slong c : coefficients) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i++, c);
    }
    silex::Element element(field);
    assert(element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    return element;
}

// Any definite answer must be correct; a failed query leaves root unchanged.
void assert_power_answer_consistent(const silex::Element& value,
                                    const sflint::Fmpz& exponent,
                                    bool expected_power) noexcept {
    const silex::NumberField& field = *value.parent();
    silex::Element root(field);
    assert(root.set_si(7));
    bool is_power = !expected_power;
    if (value.is_power(is_power, root, sflint::FmpzConstRef(exponent))) {
        assert(is_power == expected_power);
        if (is_power) {
            silex::Element check(field);
            assert(check.pow_fmpz(root, sflint::FmpzConstRef(exponent)));
            assert(check.equal(value));
        } else {
            assert(root.equal_si(7));
        }
    } else {
        assert(root.equal_si(7));
    }
}

// Regression: a lifted candidate of norm +-1 passes the norm
// pre-check, and verifying it formed candidate^n for n near 2^40 or 2^60,
// which did not finish.  The height pre-check (n log M(P_c) <= log M(P_a) + 1)
// now rejects such candidates before powering.  None of these units is an
// n-th power; the calls must return promptly, unsupported or false.
void test_power_huge_exponent_unit_candidates() noexcept {
    sflint::Fmpz two_40;
    sflint::fmpz_one(sflint::FmpzRef(two_40));
    sflint::fmpz_mul_2exp(sflint::FmpzRef(two_40),
                          sflint::FmpzConstRef(two_40), 40);
    sflint::Fmpz three_25;
    sflint::fmpz_set_si(sflint::FmpzRef(three_25), 847288609443);
    // 1 + 24 * 5^24
    sflint::Fmpz one_plus_24_five_24;
    sflint::fmpz_set_si(sflint::FmpzRef(one_plus_24_five_24),
                        1430511474609375001);

    silex::NumberField sqrt_two = sqrt_two_field();
    assert_power_answer_consistent(
            element_from_coefficients(sqrt_two, {1, 1}),
            one_plus_24_five_24, false);
    assert_power_answer_consistent(
            element_from_coefficients(sqrt_two, {-3, -2}), two_40, false);
    assert_power_answer_consistent(
            element_from_coefficients(sqrt_two, {-3, 2}), two_40, false);

    silex::NumberField sqrt_three = field_from_coefficients({-3, 0, 1});
    assert_power_answer_consistent(
            element_from_coefficients(sqrt_three, {2, 1}), two_40, false);
    assert_power_answer_consistent(
            element_from_coefficients(sqrt_three, {2, -1}), two_40, false);

    silex::NumberField golden = field_from_coefficients({-1, -1, 1});
    for (auto coefficients : {std::pair<slong, slong>{-3, 2},
                              std::pair<slong, slong>{-1, -2},
                              std::pair<slong, slong>{1, 2},
                              std::pair<slong, slong>{3, -2}}) {
        assert_power_answer_consistent(
                element_from_coefficients(
                        golden, {coefficients.first, coefficients.second}),
                three_25, false);
    }
}

// The height pre-check must keep genuine roots: units and roots of unity
// (Mahler measure 1, where binary powering stays cheap for huge n) must be
// found with a verified root, and a non-power of norm 1 must not be reported
// as a power.
void assert_is_power_with_root(const silex::Element& value,
                               const sflint::Fmpz& exponent) noexcept {
    const silex::NumberField& field = *value.parent();
    silex::Element root(field);
    bool is_power = false;
    assert(value.is_power(is_power, root, sflint::FmpzConstRef(exponent)));
    assert(is_power);
    silex::Element check(field);
    assert(check.pow_fmpz(root, sflint::FmpzConstRef(exponent)));
    assert(check.equal(value));
}

void test_power_height_check_keeps_roots() noexcept {
    silex::NumberField golden = field_from_coefficients({-1, -1, 1});
    silex::Element phi = element_from_coefficients(golden, {0, 1});
    for (slong n : {3, 27, 243, 729}) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        silex::Element power(golden);
        assert(power.pow_fmpz(phi, sflint::FmpzConstRef(exponent)));
        assert_is_power_with_root(power, exponent);
    }

    // In Q(i): i = i^n for n = 1 (mod 4), including n = 1 + 4 * 5^25.
    silex::NumberField gaussian = imaginary_quadratic_field();
    silex::Element i_unit = element_from_coefficients(gaussian, {0, 1});
    for (slong n : {slong{5}, slong{13}, slong{1192092895507812501}}) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        assert_is_power_with_root(i_unit, exponent);
    }
    // -1 is not a 2^40-th power in Q(i).
    sflint::Fmpz two_40;
    sflint::fmpz_one(sflint::FmpzRef(two_40));
    sflint::fmpz_mul_2exp(sflint::FmpzRef(two_40),
                          sflint::FmpzConstRef(two_40), 40);
    {
        silex::Element minus_one = element_from_coefficients(gaussian, {-1});
        silex::Element root(gaussian);
        assert(root.set_si(7));
        bool is_power = true;
        assert(minus_one.is_power(is_power, root,
                                  sflint::FmpzConstRef(two_40)));
        assert(!is_power);
        assert(root.equal_si(7));
    }

    // Non-integral coverage: ((1 + i)/2)^3 is found as a cube.
    sflint::Fmpz three;
    sflint::fmpz_set_si(sflint::FmpzRef(three), 3);
    {
        silex::Element half(gaussian);
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
        sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
        ::fmpq_poly_scalar_div_si(polynomial.raw(), polynomial.raw(), 2);
        assert(half.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        silex::Element cube(gaussian);
        assert(cube.pow_fmpz(half, sflint::FmpzConstRef(three)));
        assert_is_power_with_root(cube, three);
    }

    // (3 + 4i)/5 has norm 1 but is not integral, and it is not a
    // (2^40 + 1)-th power.  The leading coefficient 5 of its primitive
    // characteristic polynomial is not a (2^40 + 1)-th power, so the Hensel
    // path rejects it before rescaling and the call is unsupported today.
    // Only consistency is checked: it must not report a power.
    silex::Element fraction(gaussian);
    {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_set_coeff_si(polynomial, 0, 3);
        sflint::fmpq_poly_set_coeff_si(polynomial, 1, 4);
        ::fmpq_poly_scalar_div_si(polynomial.raw(), polynomial.raw(), 5);
        assert(fraction.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    }
    sflint::Fmpz two_40_plus_one;
    sflint::fmpz_add_ui(sflint::FmpzRef(two_40_plus_one),
                        sflint::FmpzConstRef(two_40), 1);
    assert_power_answer_consistent(fraction, two_40_plus_one, false);
}

silex::Element element_from_fraction(
        const silex::NumberField& field,
        std::initializer_list<slong> numerator,
        slong denominator) noexcept {
    silex::Element element = element_from_coefficients(field, numerator);
    assert(element.scalar_div_si(element, denominator));
    return element;
}

// Regression: non-integral powers whose roots have norm +-1 were
// never found.  The Hensel reconstruction recovers f'(theta) c in Z[theta],
// which needs an integral root c.  The reference is_power
// (src/NumField/NfAbs/Elem.jl) solves y^n = a d^n for the denominator d of a
// and returns y/d; Silex now does the same for non-integral a.  The found
// roots have norm +-1, so they also pass the height pre-check with a nonzero
// leading-coefficient term on both sides.  For (3 + 4i)/5 that term, log 5,
// is the whole of log M(P), since both conjugates have absolute value 1.
void assert_power_of_root_found(const silex::Element& base,
                                slong n) noexcept {
    const silex::NumberField& field = *base.parent();
    sflint::Fmpz exponent;
    sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
    silex::Element power(field);
    assert(power.pow_fmpz(base, sflint::FmpzConstRef(exponent)));
    assert_is_power_with_root(power, exponent);
}

void test_power_non_integral_unit_norm_roots() noexcept {
    silex::NumberField gaussian = imaginary_quadratic_field();
    const silex::Element three_four =
            element_from_fraction(gaussian, {3, 4}, 5);
    for (slong n : {3, 4, 5, 6, 7}) {
        assert_power_of_root_found(three_four, n);
    }
    assert_power_of_root_found(element_from_fraction(gaussian, {5, 12}, 13),
                               3);
    assert_power_of_root_found(element_from_fraction(gaussian, {7, 24}, 25),
                               3);

    silex::NumberField sqrt_two = sqrt_two_field();
    for (slong n : {3, 5}) {
        assert_power_of_root_found(
                element_from_fraction(sqrt_two, {11, 6}, 7), n);
    }

    silex::NumberField sqrt_seven = field_from_coefficients({-7, 0, 1});
    assert_power_of_root_found(element_from_fraction(sqrt_seven, {4, 1}, 3),
                               3);

    // Q(zeta_8) = Q[x]/(x^4 + 1), with zeta_8^2 = i.  Squares here go
    // through the Hensel square path, not the quadratic formula.
    silex::NumberField zeta_eight = field_from_coefficients({1, 0, 0, 0, 1});
    for (slong n : {2, 3}) {
        assert_power_of_root_found(
                element_from_fraction(zeta_eight, {3, 0, 4}, 5), n);
    }
    assert_power_of_root_found(
            element_from_fraction(zeta_eight, {5, 0, 12}, 13), 2);

    // Denominator in Z[theta] but integral: ((1 + sqrt 5)/2)^7 needs no
    // rescaling and stays found.
    silex::NumberField sqrt_five = field_from_coefficients({-5, 0, 1});
    assert_power_of_root_found(element_from_fraction(sqrt_five, {1, 1}, 2),
                               7);

    // A rational radicand whose root is not rational, so the rational
    // shortcut in is_power_rational_constant cannot decide it and the query
    // falls through to the leading-coefficient code.  -1/4 is rational, but
    // a rational 4th power is nonnegative, so is_power_rational_constant
    // finds no rational 4th root and does not settle the query; the true
    // root, (1 + i)/2, is irrational.  Its primitive characteristic
    // polynomial over Q(i) is (4x + 1)^2 = 16x^2 + 8x + 1 (content 1),
    // giving lc = 16 = 2^4 and bits = 5 > 4, so the pre-filter passes and
    // primitive_characteristic_leading_coefficient runs.
    assert_power_of_root_found(element_from_fraction(gaussian, {1, 1}, 2), 4);

    // A non-integral root of non-unit norm: N((1 + 2i)/3) = 5/9, not +-1.
    // This exercises the norm-based verification in verify_power_root after
    // rescaling, not only the height check that guards unit-norm candidates.
    assert_power_of_root_found(element_from_fraction(gaussian, {1, 2}, 3), 3);

    // The power-basis denominator can exceed the denominator over the
    // maximal order O_K.  In Q(sqrt 5), O_K = Z[(1 + sqrt 5)/2], and
    // (1 + sqrt 5)/6 = ((1 + sqrt 5)/2)/3 has O_K-denominator 3, but its
    // power-basis (Z[sqrt 5]) denominator is 6.  Silex rescales by the
    // (possibly larger) power-basis denominator, per the documented
    // deviation from the reference's maximal-order choice; the exact check
    // in assert_power_of_root_found still requires the result to be exactly
    // correct.
    assert_power_of_root_found(
            element_from_fraction(sqrt_five, {1, 1}, 6), 3);

    // Non-powers stay non-powers: (3 + 4i)/5 is not a square or a cube, and
    // ((3 + 4i)/5)^2 is not a cube.  A definite answer must be false.
    sflint::Fmpz exponent;
    for (slong n : {2, 3}) {
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        assert_power_answer_consistent(three_four, exponent, false);
    }
    silex::Element square(gaussian);
    assert(square.multiply(three_four, three_four));
    sflint::fmpz_set_si(sflint::FmpzRef(exponent), 3);
    assert_power_answer_consistent(square, exponent, false);

    // A non-power that passes the leading-coefficient pre-filter at n = 3,
    // exercising the rescaled residue disproof (pure_power_hensel_prime_
    // search's definite-false return) rather than an early unsupported
    // return from the filter, or (at n = 2, in a quadratic-backend field)
    // the quadratic formula in is_square_quadratic, which never reaches the
    // Hensel path at all.  (-9 + 13i)/125 = (1 + i) * ((2 + i)/5)^3.  Its
    // primitive characteristic polynomial is 125x^2 + 18x + 2 (content 1),
    // so lc = 125 = 5^3 and bits = 7 > 3: the filter cannot reject it before
    // rescaling.  It is not a cube in Q(i): N(1 + i) = 2 is not a cube, so
    // 1 + i is not a cube, and a cube is a cube of a cube only if its
    // factor is; ((2 + i)/5)^3 is manifestly a cube, so a itself is a cube
    // only if 1 + i is.  The answer must be a definite false.
    {
        silex::Element non_power =
                element_from_fraction(gaussian, {-9, 13}, 125);
        silex::Element root(gaussian);
        assert(root.set_si(7));
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), 3);
        bool is_power = true;
        assert(non_power.is_power(is_power, root,
                                  sflint::FmpzConstRef(exponent)));
        assert(!is_power);
        assert(root.equal_si(7));
    }
}

// x^8 - 4x^7 + 4x^6 + 2x^5 + 69x^4 - 146x^3 - 524x^2 + 598x + 1201, a
// defining polynomial of Q(sqrt(-3), sqrt(-5), sqrt(-7)) (the grh benchmark
// row multiquadratic_m3_m5_m7).  Its rational squares are the products of
// -3, -5 and -7 times rational squares.
silex::NumberField multiquadratic_m3_m5_m7_field() noexcept {
    return field_from_coefficients({1201, 598, -524, -146, 69, 2, 4, -4, 1});
}

void assert_definitely_not_power(const silex::Element& value,
                                 slong exponent) noexcept {
    sflint::Fmpz n;
    sflint::fmpz_set_si(sflint::FmpzRef(n), exponent);
    silex::Element root(*value.parent());
    assert(root.set_si(7));
    bool is_power = true;
    assert(value.is_power(is_power, root, sflint::FmpzConstRef(n)));
    assert(!is_power);
    assert(root.equal_si(7));
}

// Leading-coefficient pre-filter of the Hensel power path on elements
// whose coefficients are much larger than their denominator.
void test_power_leading_coefficient_large_coefficients() noexcept {
    // Small denominator, huge coefficients: the leading coefficient of the
    // primitive characteristic polynomial is computed from the integral
    // multiplication matrix reduced modulo L^d (L its common denominator),
    // so the reduction changes every entry here.  c = 2^200 + (1 + i)/2 has
    // primitive characteristic polynomial 2x^2 - 2(2^201 + 1)x + ... with
    // lc 2, so lc(P_{c^3}) must come out as exactly 8 = 2^3 (any other
    // value fails the exact-cube pre-filter and the root is not found).
    // The same holds in degree 8 for c = 2^120 + theta / 3 in
    // Q(sqrt(-3), sqrt(-5), sqrt(-7)), where N(theta) = 1201 is prime to 3.
    silex::NumberField gaussian = imaginary_quadratic_field();
    {
        silex::Element big_shift(gaussian);
        sflint::Fmpz two_power;
        sflint::fmpz_set_si(sflint::FmpzRef(two_power), 1);
        sflint::fmpz_mul_2exp(sflint::FmpzRef(two_power),
                              sflint::FmpzConstRef(two_power), 200);
        assert(big_shift.set_fmpz(sflint::FmpzConstRef(two_power)));
        silex::Element shifted(gaussian);
        assert(shifted.add(big_shift,
                           element_from_fraction(gaussian, {1, 1}, 2)));
        assert_power_of_root_found(shifted, 3);

        silex::NumberField octic = multiquadratic_m3_m5_m7_field();
        silex::Element octic_shift(octic);
        sflint::fmpz_set_si(sflint::FmpzRef(two_power), 1);
        sflint::fmpz_mul_2exp(sflint::FmpzRef(two_power),
                              sflint::FmpzConstRef(two_power), 120);
        assert(octic_shift.set_fmpz(sflint::FmpzConstRef(two_power)));
        silex::Element octic_shifted(octic);
        assert(octic_shifted.add(octic_shift,
                                 element_from_fraction(octic, {0, 1}, 3)));
        assert_power_of_root_found(octic_shifted, 3);
    }

    // The inputs above do not depend on the precision of the reduction
    // (they also pass with entries reduced modulo L).  Here it matters:
    // a = ((-3 + sqrt(5)) / 6)^4 = (47 - 21 sqrt(5)) / 162 has L = 162 and
    // integral matrix Z = [[47, -105], [-21, 47]], so chi_Z = x^2 - 94 x + 4
    // and lc(P_a) = lcm(162 / gcd(94, 162), 162^2 / gcd(4, 162^2)) = 6561
    // = 9^4.  Reducing Z only modulo L^{d-1} = 162 gives x^2 - 94 x + 3406
    // and the value 13122 = 2 * 9^4, which is no fourth power, so the root
    // would not be found.
    silex::NumberField sqrt_five = field_from_coefficients({-5, 0, 1});
    assert_power_of_root_found(element_from_fraction(sqrt_five, {-3, 1}, 6),
                               4);
}

// Elements whose residue is an n-th power at the first factor of the first
// good prime, so the Hensel lift runs and verifies no candidate.  Before the
// pre-lift residue disproof these queries failed (unknown); a non-power
// residue at a further prime now proves "not a power".  Each value is
// checked to be no n-th power by hand: -1, 6 are not squares in the real
// field Q(2^(1/3)) of odd degree (a rational square of K has square norm,
// N(-1) = -1, N(6) = 216 = 6^3; and 6 = b^2 forces sqrt(6) in K, impossible
// in a cubic field); 1 + theta has norm 3 and 3 + theta norm 29, neither a
// rational square or cube.  2, 3, -1, 6 are not squares in
// Q(sqrt(-3), sqrt(-5), sqrt(-7)), whose rational square classes are those
// of -3, -5, -7 and their products, and 2 (1 + theta)^2 is a square there
// only if 2 is.
void test_power_prelift_residue_disproof() noexcept {
    silex::NumberField cubic = cubic_field();
    for (std::initializer_list<slong> c :
         {std::initializer_list<slong>{-1}, {6}, {1, 1}, {3, 1}}) {
        assert_definitely_not_power(element_from_coefficients(cubic, c), 2);
    }
    for (std::initializer_list<slong> c :
         {std::initializer_list<slong>{3}, {1, 1}, {3, 1}}) {
        assert_definitely_not_power(element_from_coefficients(cubic, c), 3);
    }

    silex::NumberField field = multiquadratic_m3_m5_m7_field();
    for (slong c : {2, 3, -1, 6}) {
        silex::Element value(field);
        assert(value.set_si(c));
        bool is_square = true;
        silex::Element root(field);
        assert(root.set_si(7));
        assert(value.is_square(is_square, root));
        assert(!is_square);
        assert(root.equal_si(7));
    }
    silex::Element one_plus_theta = element_from_coefficients(field, {1, 1});
    silex::Element structured(field);
    silex::Element two(field);
    assert(two.set_si(2));
    assert(structured.multiply(one_plus_theta, one_plus_theta));
    assert(structured.multiply(structured, two));
    assert_definitely_not_power(structured, 2);

    // Genuine squares still answer yes with a verified root.
    for (slong c : {-3, 15, -105}) {
        silex::Element value(field);
        assert(value.set_si(c));
        assert(structured.multiply(one_plus_theta, one_plus_theta));
        assert(value.multiply(value, structured));
        sflint::Fmpz two;
        sflint::fmpz_set_si(sflint::FmpzRef(two), 2);
        assert_is_power_with_root(value, two);
    }
}

// The exact answers of the lift-only path (pre-lift disproof disabled) and
// of the production path, each followed by the residue disproof that
// Element::is_power runs after a failed lift.
struct PowerAnswer {
    bool known = false;
    bool is_power = false;
};

PowerAnswer hensel_power_answer(const silex::Element& value,
                                slong exponent,
                                silex::detail::PreLiftResidueDisproof mode,
                                silex::Element& root) noexcept {
    PowerAnswer answer;
    bool flag = false;
    if (silex::detail::pure_power_hensel_root(flag, root, value, exponent,
                                              nullptr, mode)) {
        answer.known = true;
        answer.is_power = flag;
        return answer;
    }
    flag = true;
    if (silex::detail::pure_power_residue_disproves(flag, value, exponent,
                                                    nullptr)) {
        assert(!flag);
        answer.known = true;
        answer.is_power = false;
    }
    return answer;
}

ulong next_test_random(ulong& state) noexcept {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    return state >> 33;
}

// Randomised differential test of the pre-lift residue disproof against the
// lift-only answers: it may only turn an unknown into "not a power".  Every
// definite answer stays, a found root is the same verified root, and no
// unknown or "no" becomes "yes".
void test_power_prelift_disproof_differential() noexcept {
    struct Case {
        silex::NumberField field;
        slong exponent;
        int samples;
    };
    Case cases[] = {
            {cubic_field(), 2, 60},
            {cubic_field(), 3, 60},
            {field_from_coefficients({1, 0, -10, 0, 1}), 2, 60},
            {field_from_coefficients({-3, 1, 0, 0, 0, 1}), 5, 30},
            {multiquadratic_m3_m5_m7_field(), 2, 16},
    };
    ulong state = 237;
    int unknown_to_no = 0;
    for (Case& test_case : cases) {
        const silex::NumberField& field = test_case.field;
        const slong degree = field.degree();
        sflint::Fmpz n;
        sflint::fmpz_set_si(sflint::FmpzRef(n), test_case.exponent);
        for (int sample = 0; sample < test_case.samples; ++sample) {
            sflint::FmpqPoly coefficients;
            for (slong i = 0; i < degree; ++i) {
                sflint::fmpq_poly_set_coeff_si(
                        coefficients, i,
                        static_cast<slong>(next_test_random(state) % 15) - 7);
            }
            silex::Element base(field);
            assert(base.set_fmpq_poly(
                    sflint::FmpqPolyConstRef(coefficients)));
            if (base.equal_si(0)) {
                continue;
            }
            // Kinds: b, b^n, c b^n with c in {2, 3, -1, 6}, and the
            // non-integral (b/3)^n and c (b/3)^n.
            const ulong kind = next_test_random(state) % 5;
            const slong scalars[] = {2, 3, -1, 6};
            const slong scalar =
                    scalars[next_test_random(state) % 4];
            silex::Element value(field);
            if (kind == 0) {
                assert(value.set(base));
            } else {
                if (kind >= 3) {
                    assert(base.scalar_div_si(base, 3));
                }
                assert(value.pow_fmpz(base, sflint::FmpzConstRef(n)));
                if (kind == 2 || kind == 4) {
                    silex::Element factor(field);
                    assert(factor.set_si(scalar));
                    assert(value.multiply(value, factor));
                }
            }

            silex::Element old_root(field);
            silex::Element new_root(field);
            const PowerAnswer old_answer = hensel_power_answer(
                    value, test_case.exponent,
                    silex::detail::PreLiftResidueDisproof::disabled,
                    old_root);
            const PowerAnswer new_answer = hensel_power_answer(
                    value, test_case.exponent,
                    silex::detail::PreLiftResidueDisproof::enabled, new_root);
            if (old_answer.known) {
                assert(new_answer.known);
                assert(new_answer.is_power == old_answer.is_power);
                if (old_answer.is_power) {
                    assert(new_root.equal(old_root));
                }
            } else if (new_answer.known) {
                assert(!new_answer.is_power);
                ++unknown_to_no;
            }
            if (new_answer.known && new_answer.is_power) {
                silex::Element check(field);
                assert(check.pow_fmpz(new_root, sflint::FmpzConstRef(n)));
                assert(check.equal(value));
            }
            if (kind == 1 || kind == 3 ||
                ((kind == 2 || kind == 4) && scalar == -1 &&
                 test_case.exponent % 2 == 1)) {
                // A genuine power is never disproved; for odd n,
                // -1 = (-1)^n makes c b^n a genuine power when c = -1.
                assert(!new_answer.known || new_answer.is_power);
            }
        }
    }
    assert(unknown_to_no > 0);
}

// The named cases of test_power_prelift_residue_disproof are unknown on the
// lift-only path, so it is the pre-lift disproof that decides them; on the
// production path they are a definite "no" and the root is untouched.
void assert_prelift_decides(const silex::Element& value,
                            slong exponent) noexcept {
    silex::Element root(*value.parent());
    assert(root.set_si(7));
    const PowerAnswer lift_only = hensel_power_answer(
            value, exponent, silex::detail::PreLiftResidueDisproof::disabled,
            root);
    assert(!lift_only.known);
    const PowerAnswer production = hensel_power_answer(
            value, exponent, silex::detail::PreLiftResidueDisproof::enabled,
            root);
    assert(production.known && !production.is_power);
    assert(root.equal_si(7));
}

void test_power_prelift_named_cases_unknown_without_disproof() noexcept {
    silex::NumberField cubic = cubic_field();
    for (std::initializer_list<slong> c :
         {std::initializer_list<slong>{-1}, {6}, {1, 1}, {3, 1}}) {
        assert_prelift_decides(element_from_coefficients(cubic, c), 2);
    }
    for (std::initializer_list<slong> c :
         {std::initializer_list<slong>{3}, {1, 1}, {3, 1}}) {
        assert_prelift_decides(element_from_coefficients(cubic, c), 3);
    }
    silex::NumberField field = multiquadratic_m3_m5_m7_field();
    for (slong c : {2, 3, -1, 6}) {
        silex::Element value(field);
        assert(value.set_si(c));
        assert_prelift_decides(value, 2);
    }
    silex::Element one_plus_theta = element_from_coefficients(field, {1, 1});
    silex::Element structured(field);
    silex::Element two(field);
    assert(two.set_si(2));
    assert(structured.multiply(one_plus_theta, one_plus_theta));
    assert(structured.multiply(structured, two));
    assert_prelift_decides(structured, 2);
}

// The radicand-independent Hensel data (norm-change constants and the
// reconstruction lattice) is memoized per thread in src/element/hensel.cpp.
// Roots of radicands of different heights need different lift exponents and
// so different lattices; every root must still verify, and a second pass over
// the same radicands must be served from the memo without recomputation.
void test_power_hensel_data_cache_reuse() noexcept {
    // Q(sqrt 2, sqrt 3): every prime has residue degree at most 2, so square
    // roots also take the lifting path instead of the full-degree one.
    silex::NumberField field = field_from_coefficients({1, 0, -10, 0, 1});
    const silex::Element bases[] = {
            element_from_coefficients(field, {1, 1}),
            element_from_coefficients(field, {123456, -98765, 4321, 77}),
            element_from_coefficients(field, {3, -2, 1}),
            element_from_coefficients(field, {-55555555, 1, 0, 7777777}),
            element_from_coefficients(field, {0, 5, 0, -1}),
    };
    std::vector<silex::Element> saved_roots;
    const auto run_pass =
            [&field, &bases, &saved_roots](bool first_pass) noexcept {
        std::size_t index = 0;
        for (slong n : {2, 3}) {
            sflint::Fmpz exponent;
            sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
            for (const silex::Element& base : bases) {
                silex::Element value(field);
                assert(value.pow_fmpz(base, sflint::FmpzConstRef(exponent)));
                silex::Element root(field);
                bool is_power = false;
                assert(silex::detail::pure_power_hensel_root(
                        is_power, root, value, n, nullptr));
                assert(is_power);
                silex::Element check(field);
                assert(check.pow_fmpz(root, sflint::FmpzConstRef(exponent)));
                assert(check.equal(value));
                if (first_pass) {
                    saved_roots.emplace_back(field);
                    assert(saved_roots.back().set(root));
                } else {
                    assert(root.equal(saved_roots[index]));
                }
                ++index;
            }
        }
    };

    const silex::detail::HenselDataCacheCounters before =
            silex::detail::hensel_data_cache_counters();
    run_pass(true);
    const silex::detail::HenselDataCacheCounters first =
            silex::detail::hensel_data_cache_counters();
    assert(first.reconstruction_data_hits + first.reconstruction_data_misses >
           before.reconstruction_data_hits + before.reconstruction_data_misses);
    assert(first.norm_change_constants_hits +
                   first.norm_change_constants_misses >
           before.norm_change_constants_hits +
                   before.norm_change_constants_misses);
    // Radicands new to a known field miss the lifting-exponent memo and are
    // then served by the norm-change constants.
    assert(first.norm_change_constants_hits >
           before.norm_change_constants_hits);

    // The whole-answer memo would serve the repeated radicands before any
    // memo checked here is reached.
    silex::detail::clear_power_root_answer_cache();
    run_pass(false);
    const silex::detail::HenselDataCacheCounters second =
            silex::detail::hensel_data_cache_counters();
    assert(second.reconstruction_data_misses ==
           first.reconstruction_data_misses);
    assert(second.reconstruction_data_hits > first.reconstruction_data_hits);
    // The second pass reads the lifting exponents of its radicands from the
    // per-radicand memo, which sits above the norm-change constants, so
    // those constants are neither recomputed nor consulted again.
    assert(second.norm_change_constants_misses ==
           first.norm_change_constants_misses);
    assert(second.lifting_exponent_misses == first.lifting_exponent_misses);
    assert(second.lifting_exponent_hits > first.lifting_exponent_hits);
}

// The field embedding data of the conjugate bounds, the per-radicand
// lifting exponents, the f mod p setups of the prime search and 1 / f'(theta)
// are memoized per thread in src/element/hensel.cpp.  A memoized call must
// return the same answer and root as a cold one (every memo emptied first),
// a field with a different defining polynomial must never be served another
// field's entries, and a second field object with the same polynomial may
// share them but must still get the same answers.
struct HenselPowerAnswer {
    bool supported = false;
    bool is_power = false;
    std::string root_coordinates;
};

// `shift` is added to the constant coordinate of every base.
std::vector<HenselPowerAnswer> hensel_power_answers(const silex::NumberField& field,
                                       bool cold,
                                       slong shift = 0) noexcept {
    const std::initializer_list<slong> bases[] = {
            {1, 1},
            {123456, -98765, 4321, 77},
            {3, -2, 1},
            {0, 5, 0, -1},
    };
    // Radicands b^n (a root exists) and 3 b^n (3 is no cube in either
    // field below and no square in the second; in the first, Q(sqrt 2,
    // sqrt 3), it is a square, so those answers are not fixed), for n = 2, 3.
    std::vector<HenselPowerAnswer> answers;
    for (slong n : {2, 3}) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        for (const std::initializer_list<slong>& coefficients : bases) {
            for (slong cofactor : {1, 3}) {
                silex::Element base =
                        element_from_coefficients(field, coefficients);
                silex::Element offset(field);
                assert(offset.set_si(shift));
                assert(base.add(base, offset));
                silex::Element value(field);
                assert(value.pow_fmpz(base, sflint::FmpzConstRef(exponent)));
                silex::Element scale(field);
                assert(scale.set_si(cofactor));
                assert(value.multiply(value, scale));
                if (cold) {
                    silex::detail::clear_hensel_data_caches();
                }
                HenselPowerAnswer answer;
                silex::Element root(field);
                answer.supported = silex::detail::pure_power_hensel_root(
                        answer.is_power, root, value, n, nullptr);
                if (answer.supported && answer.is_power) {
                    silex::Element check(field);
                    assert(check.pow_fmpz(root,
                                          sflint::FmpzConstRef(exponent)));
                    assert(check.equal(value));
                    sflint::FmpqPoly coordinates;
                    assert(root.get_fmpq_poly(
                            sflint::FmpqPolyRef(coordinates)));
                    char* text = fmpq_poly_get_str(coordinates.raw());
                    answer.root_coordinates = text;
                    flint_free(text);
                }
                answers.push_back(std::move(answer));
            }
        }
    }
    return answers;
}

bool same_hensel_power_answers(const std::vector<HenselPowerAnswer>& left,
                        const std::vector<HenselPowerAnswer>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (left[i].supported != right[i].supported ||
            left[i].is_power != right[i].is_power ||
            left[i].root_coordinates != right[i].root_coordinates) {
            return false;
        }
    }
    return true;
}

void test_power_hensel_field_caches_match_cold() noexcept {
    // Q(sqrt 2, sqrt 3) and Q(sqrt 2, sqrt 5): residue degrees are at most 2,
    // so square roots take the lifting path too.
    const silex::NumberField field = field_from_coefficients({1, 0, -10, 0, 1});
    const silex::NumberField other = field_from_coefficients({9, 0, -14, 0, 1});

    const std::vector<HenselPowerAnswer> cold = hensel_power_answers(field, true);
    const std::vector<HenselPowerAnswer> other_cold = hensel_power_answers(other, true);
    std::size_t lifted_roots = 0;
    for (const HenselPowerAnswer& answer : cold) {
        lifted_roots += answer.supported && answer.is_power ? 1 : 0;
    }
    assert(lifted_roots >= 8);

    silex::detail::clear_hensel_data_caches();
    const std::vector<HenselPowerAnswer> warm_first = hensel_power_answers(field, false);
    const silex::detail::HenselDataCacheCounters filled =
            silex::detail::hensel_data_cache_counters();
    // Repeated radicands would be answered by the whole-answer memo (tested
    // in test_power_hensel_answer_memo) before the memos checked here.
    silex::detail::clear_power_root_answer_cache();
    const std::vector<HenselPowerAnswer> warm_second = hensel_power_answers(field, false);
    const silex::detail::HenselDataCacheCounters reused =
            silex::detail::hensel_data_cache_counters();
    assert(same_hensel_power_answers(cold, warm_first));
    assert(same_hensel_power_answers(cold, warm_second));
    // The second pass over the same radicands recomputes nothing.
    assert(reused.conjugate_bounds_field_misses ==
           filled.conjugate_bounds_field_misses);
    assert(reused.lifting_exponent_misses == filled.lifting_exponent_misses);
    assert(reused.lifting_exponent_hits > filled.lifting_exponent_hits);
    assert(reused.prime_setup_misses == filled.prime_setup_misses);
    assert(reused.prime_setup_hits > filled.prime_setup_hits);
    assert(reused.inverse_derivative_misses ==
           filled.inverse_derivative_misses);
    assert(reused.inverse_derivative_hits > filled.inverse_derivative_hits);

    // Another field with the memo full of the first field's entries: every
    // field-keyed memo misses first, and the answers are the cold ones.
    const std::vector<HenselPowerAnswer> other_warm = hensel_power_answers(other, false);
    const silex::detail::HenselDataCacheCounters switched =
            silex::detail::hensel_data_cache_counters();
    assert(same_hensel_power_answers(other_cold, other_warm));
    assert(!same_hensel_power_answers(cold, other_cold));
    assert(switched.conjugate_bounds_field_misses >
           reused.conjugate_bounds_field_misses);
    assert(switched.lifting_exponent_misses > reused.lifting_exponent_misses);
    assert(switched.prime_setup_misses > reused.prime_setup_misses);
    assert(switched.inverse_derivative_misses >
           reused.inverse_derivative_misses);

    // A second field object with the first polynomial, after the memo was
    // filled through the original object: the per-field data is shared (new
    // radicands of the other object are evaluated through their
    // coordinates) and the answers are the cold ones.
    const std::vector<HenselPowerAnswer> shifted_cold = hensel_power_answers(field, true, 1);
    silex::detail::clear_hensel_data_caches();
    const std::vector<HenselPowerAnswer> refilled = hensel_power_answers(field, false);
    const silex::detail::HenselDataCacheCounters before_copy =
            silex::detail::hensel_data_cache_counters();
    const silex::NumberField same_polynomial =
            field_from_coefficients({1, 0, -10, 0, 1});
    assert(!same_polynomial.has_same_data(field));
    const std::vector<HenselPowerAnswer> shared =
            hensel_power_answers(same_polynomial, false, 1);
    const silex::detail::HenselDataCacheCounters after_copy =
            silex::detail::hensel_data_cache_counters();
    assert(same_hensel_power_answers(cold, refilled));
    assert(same_hensel_power_answers(shifted_cold, shared));
    assert(!same_hensel_power_answers(cold, shifted_cold));
    assert(after_copy.lifting_exponent_misses >
           before_copy.lifting_exponent_misses);
    assert(after_copy.conjugate_bounds_field_misses ==
           before_copy.conjugate_bounds_field_misses);
    assert(after_copy.conjugate_bounds_field_hits >
           before_copy.conjugate_bounds_field_hits);
    assert(after_copy.prime_setup_misses == before_copy.prime_setup_misses);
}

// A PowerInputNormSource that supplies a fixed norm (or declines when it has
// none) and counts its calls.
struct FixedInputNorm {
    const sflint::Fmpq* value = nullptr;
    slong* calls = nullptr;
};

bool fixed_input_norm(sflint::Fmpq& norm, const void* context) noexcept {
    const auto* data = static_cast<const FixedInputNorm*>(context);
    ++*data->calls;
    if (data->value == nullptr) {
        return false;
    }
    ::fmpq_set(norm.raw(), data->value->raw());
    return true;
}

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
void count_debug_failure(void* user,
                         silex::DiagnosticsModule,
                         silex::DebugLevel,
                         const char*,
                         const char*,
                         int,
                         const char*,
                         const char*) noexcept {
    ++*static_cast<slong*>(user);
}
#endif

// detail::element_is_power from a cold whole-answer memo, so the lift and
// its verification run on every call.
PowerAnswer element_power_answer(
        const silex::Element& value,
        slong n,
        const silex::detail::PowerInputNormSource* source,
        silex::Element& root,
        const silex::DiagnosticsContext* diagnostics) noexcept {
    silex::detail::clear_power_root_answer_cache();
    sflint::Fmpz exponent;
    sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
    PowerAnswer answer;
    bool flag = false;
    answer.known = silex::detail::element_is_power(
            flag, root, value, sflint::FmpzConstRef(exponent), source,
            diagnostics);
    answer.is_power = answer.known && flag;
    return answer;
}

// A caller-supplied N(input) (detail::PowerInputNormSource) replaces only
// input.norm() in the verification's norm check.  The exact norm gives the
// answer of the plain query, and so does a source that declines.  The source
// runs at most once per query, and exactly once when a lifted root is
// verified.  A wrong-signed norm is the failure the factored callers could
// make; it must never give a wrong definite answer.  Every root below is
// found by the lift, so a wrong-signed norm turns each of them into an
// undecided result, which shows that the verification reads the supplied
// norm; debug checks report the mismatch.
void test_power_input_norm_source() noexcept {
    struct Case {
        silex::Element input;
        slong n = 0;
        bool power = false;
    };
    const silex::NumberField gaussian = imaginary_quadratic_field();
    const silex::NumberField cubic = field_from_coefficients({-1, -1, 0, 1});
    const silex::NumberField pure_cubic =
            field_from_coefficients({-2, 0, 0, 1});
    const silex::NumberField zeta_eight =
            field_from_coefficients({1, 0, 0, 0, 1});
    const silex::NumberField quintic =
            field_from_coefficients({-1, -1, 0, 0, 0, 1});

    const auto power_of = [](const silex::Element& base, slong n) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        silex::Element power(*base.parent());
        assert(power.pow_fmpz(base, sflint::FmpzConstRef(exponent)));
        return power;
    };
    const auto times = [](const silex::Element& left,
                          const silex::Element& right) {
        silex::Element product(*left.parent());
        assert(product.multiply(left, right));
        return product;
    };

    std::vector<Case> cases;
    // Non-integral root of norm 5/9 (rescaled branch) and of norm 1.
    cases.push_back({power_of(element_from_fraction(gaussian, {1, 2}, 3), 3),
                     3, true});
    cases.push_back({power_of(element_from_fraction(gaussian, {3, 4}, 5), 5),
                     5, true});
    // Odd degree: c and -c have norms of opposite sign.
    for (slong sign : {1, -1}) {
        const silex::Element base =
                element_from_coefficients(cubic, {2 * sign, -sign, 0});
        cases.push_back({power_of(base, 3), 3, true});
        cases.push_back({power_of(base, 5), 5, true});
    }
    const silex::Element pure_base =
            element_from_coefficients(pure_cubic, {1, 1, 1});
    cases.push_back({power_of(pure_base, 5), 5, true});
    cases.push_back(
            {power_of(element_from_coefficients(zeta_eight, {1, 2, 0, -1}), 3),
             3, true});
    cases.push_back(
            {power_of(element_from_coefficients(quintic, {3, 0, -1}), 7), 7,
             true});
    // Not cubes: a cube times 1 + theta, and 2 + theta itself.
    cases.push_back({times(power_of(pure_base, 3),
                           element_from_coefficients(pure_cubic, {1, 1})),
                     3, false});
    cases.push_back(
            {element_from_coefficients(cubic, {2, 1}), 3, false});

    for (const Case& test_case : cases) {
        const silex::Element& input = test_case.input;
        const silex::NumberField& field = *input.parent();
        silex::Element plain_root(field);
        const PowerAnswer plain =
                element_power_answer(input, test_case.n, nullptr, plain_root,
                                     nullptr);
        assert(!test_case.power || (plain.known && plain.is_power));

        sflint::Fmpq norm;
        sflint::Fmpq negated;
        assert(input.norm(sflint::FmpqRef(norm)));
        assert(::fmpq_is_zero(norm.raw()) == 0);
        ::fmpq_neg(negated.raw(), norm.raw());
        assert(silex::detail::power_input_norm_matches(input, norm));
        assert(!silex::detail::power_input_norm_matches(input, negated));

        slong calls = 0;
        FixedInputNorm data{&norm, &calls};
        const silex::detail::PowerInputNormSource source{&fixed_input_norm,
                                                         &data};
        for (const sflint::Fmpq* value :
             {static_cast<const sflint::Fmpq*>(&norm),
              static_cast<const sflint::Fmpq*>(nullptr)}) {
            data.value = value;
            calls = 0;
            silex::Element root(field);
            const PowerAnswer answer =
                    element_power_answer(input, test_case.n, &source, root,
                                         nullptr);
            assert(answer.known == plain.known);
            assert(answer.is_power == plain.is_power);
            assert(!answer.is_power || root.equal(plain_root));
            assert(calls <= 1);
            assert(!test_case.power || calls == 1);
        }

        data.value = &negated;
        calls = 0;
        silex::Element root(field);
        const PowerAnswer wrong =
                element_power_answer(input, test_case.n, &source, root,
                                     nullptr);
        assert(calls <= 1);
        assert(!wrong.known ||
               (plain.known && wrong.is_power == plain.is_power));
        assert(!wrong.is_power || root.equal(plain_root));
        if (test_case.power) {
            assert(!wrong.known);
        }

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        slong failures = 0;
        silex::diagnostics_set_debug_checks(
                diagnostics, silex::DebugLevel::expensive,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::element),
                count_debug_failure, &failures);
        for (const sflint::Fmpq* value :
             {static_cast<const sflint::Fmpq*>(&norm),
              static_cast<const sflint::Fmpq*>(&negated)}) {
            data.value = value;
            calls = 0;
            failures = 0;
            silex::Element checked_root(field);
            (void)element_power_answer(input, test_case.n, &source,
                                       checked_root, &diagnostics);
            assert(failures == (value == &negated ? calls : 0));
        }
#endif
    }
}

// The whole pure_power_hensel_root answer is memoized per thread, keyed on
// the field polynomial and backend, the radicand coordinates, the exponent
// and the pre-lift mode.  A hit must give the cold answer and root, for "not
// a power" as well as for a root; "unsupported" is never stored; a different
// pre-lift mode must not be served; and a root served to a second field
// object with the same polynomial must belong to that object.
void test_power_hensel_answer_memo() noexcept {
    // Q(sqrt 2, sqrt 5): 3 is neither a square nor a cube there.
    const silex::NumberField field = field_from_coefficients({9, 0, -14, 0, 1});
    const std::vector<HenselPowerAnswer> cold = hensel_power_answers(field, true);
    std::size_t definite = 0;
    std::size_t roots = 0;
    std::size_t nonpowers = 0;
    for (const HenselPowerAnswer& answer : cold) {
        definite += answer.supported ? 1 : 0;
        roots += answer.supported && answer.is_power ? 1 : 0;
        nonpowers += answer.supported && !answer.is_power ? 1 : 0;
    }
    assert(roots >= 4);
    assert(nonpowers >= 1);
    const slong unsupported =
            static_cast<slong>(cold.size()) - static_cast<slong>(definite);

    silex::detail::clear_hensel_data_caches();
    const silex::detail::HenselDataCacheCounters empty =
            silex::detail::hensel_data_cache_counters();
    const std::vector<HenselPowerAnswer> first = hensel_power_answers(field, false);
    const silex::detail::HenselDataCacheCounters filled =
            silex::detail::hensel_data_cache_counters();
    const std::vector<HenselPowerAnswer> second = hensel_power_answers(field, false);
    const silex::detail::HenselDataCacheCounters reused =
            silex::detail::hensel_data_cache_counters();
    assert(same_hensel_power_answers(cold, first));
    assert(same_hensel_power_answers(cold, second));
    // Every radicand is distinct, so the first pass only misses; the second
    // is served for every definite answer and recomputes only the
    // unsupported ones, without reaching the memos below.
    assert(filled.power_root_answer_hits == empty.power_root_answer_hits);
    assert(filled.power_root_answer_misses - empty.power_root_answer_misses ==
           static_cast<slong>(cold.size()));
    assert(reused.power_root_answer_hits - filled.power_root_answer_hits ==
           static_cast<slong>(definite));
    assert(reused.power_root_answer_misses -
                   filled.power_root_answer_misses ==
           unsupported);
    if (unsupported == 0) {
        assert(reused.prime_setup_hits == filled.prime_setup_hits);
        assert(reused.prime_setup_misses == filled.prime_setup_misses);
    }

    // 3 (1 + theta)^2 is not a square here: a definite "no" from a residue
    // disproof, then a memo hit.
    const silex::Element one_plus_theta =
            element_from_coefficients(field, {1, 1});
    silex::Element three(field);
    assert(three.set_si(3));
    silex::Element nonsquare(field);
    assert(nonsquare.multiply(one_plus_theta, one_plus_theta));
    assert(nonsquare.multiply(nonsquare, three));
    silex::detail::clear_hensel_data_caches();
    bool is_power = true;
    silex::Element root(field);
    assert(silex::detail::pure_power_hensel_root(is_power, root, nonsquare, 2,
                                                 nullptr));
    assert(!is_power);
    const silex::detail::HenselDataCacheCounters stored =
            silex::detail::hensel_data_cache_counters();
    is_power = true;
    assert(silex::detail::pure_power_hensel_root(is_power, root, nonsquare, 2,
                                                 nullptr));
    assert(!is_power);
    const silex::detail::HenselDataCacheCounters hit =
            silex::detail::hensel_data_cache_counters();
    assert(hit.power_root_answer_hits == stored.power_root_answer_hits + 1);
    assert(hit.power_root_answer_misses == stored.power_root_answer_misses);

    // The other pre-lift mode is a different key: it misses, and its answer
    // is the cold one of that mode.
    bool disabled_cold_is_power = false;
    silex::detail::clear_hensel_data_caches();
    const bool disabled_cold_supported = silex::detail::pure_power_hensel_root(
            disabled_cold_is_power, root, nonsquare, 2, nullptr,
            silex::detail::PreLiftResidueDisproof::disabled);
    silex::detail::clear_hensel_data_caches();
    assert(silex::detail::pure_power_hensel_root(is_power, root, nonsquare, 2,
                                                 nullptr));
    const silex::detail::HenselDataCacheCounters before_disabled =
            silex::detail::hensel_data_cache_counters();
    bool disabled_is_power = false;
    const bool disabled_supported = silex::detail::pure_power_hensel_root(
            disabled_is_power, root, nonsquare, 2, nullptr,
            silex::detail::PreLiftResidueDisproof::disabled);
    const silex::detail::HenselDataCacheCounters after_disabled =
            silex::detail::hensel_data_cache_counters();
    assert(disabled_supported == disabled_cold_supported);
    assert(!disabled_supported || disabled_is_power == disabled_cold_is_power);
    assert(after_disabled.power_root_answer_misses ==
           before_disabled.power_root_answer_misses + 1);
    assert(after_disabled.power_root_answer_hits ==
           before_disabled.power_root_answer_hits);

    // A root stored through `field` and served to a second field object with
    // the same polynomial is an element of that second object.
    silex::detail::clear_hensel_data_caches();
    const silex::Element base = element_from_coefficients(field, {3, -2, 1});
    silex::Element square(field);
    assert(square.multiply(base, base));
    silex::Element field_root(field);
    assert(silex::detail::pure_power_hensel_root(is_power, field_root, square,
                                                 2, nullptr));
    assert(is_power);
    const silex::NumberField same_polynomial =
            field_from_coefficients({9, 0, -14, 0, 1});
    assert(!same_polynomial.has_same_data(field));
    const silex::Element copy_base =
            element_from_coefficients(same_polynomial, {3, -2, 1});
    silex::Element copy_square(same_polynomial);
    assert(copy_square.multiply(copy_base, copy_base));
    const silex::detail::HenselDataCacheCounters before_copy =
            silex::detail::hensel_data_cache_counters();
    silex::Element copy_root(same_polynomial);
    is_power = false;
    assert(silex::detail::pure_power_hensel_root(is_power, copy_root,
                                                 copy_square, 2, nullptr));
    const silex::detail::HenselDataCacheCounters after_copy =
            silex::detail::hensel_data_cache_counters();
    assert(is_power);
    assert(after_copy.power_root_answer_hits ==
           before_copy.power_root_answer_hits + 1);
    assert(copy_root.has_parent(same_polynomial));
    assert(!copy_root.has_parent(field));
    silex::Element check(same_polynomial);
    assert(check.multiply(copy_root, copy_root));
    assert(check.equal(copy_square));
    sflint::FmpqPoly field_coordinates;
    sflint::FmpqPoly copy_coordinates;
    assert(field_root.get_fmpq_poly(sflint::FmpqPolyRef(field_coordinates)));
    assert(copy_root.get_fmpq_poly(sflint::FmpqPolyRef(copy_coordinates)));
    assert(fmpq_poly_equal(field_coordinates.raw(), copy_coordinates.raw()) != 0);

    // Eviction: the memo is bounded (64 entries).  Store the answer for the
    // square of (1 + 2 theta), then many more distinct radicands; the first
    // key must be evicted, so asking again misses and recomputes the same
    // answer with the right parent.
    silex::detail::clear_hensel_data_caches();
    silex::Element first_base = element_from_coefficients(field, {1, 2});
    silex::Element first_square(field);
    assert(first_square.multiply(first_base, first_base));
    silex::Element first_root(field);
    is_power = false;
    assert(silex::detail::pure_power_hensel_root(is_power, first_root,
                                                 first_square, 2, nullptr));
    assert(is_power);
    silex::Element resident_root(field);
    is_power = false;
    const silex::detail::HenselDataCacheCounters before_resident =
            silex::detail::hensel_data_cache_counters();
    assert(silex::detail::pure_power_hensel_root(is_power, resident_root,
                                                 first_square, 2, nullptr));
    assert(silex::detail::hensel_data_cache_counters()
                   .power_root_answer_hits ==
           before_resident.power_root_answer_hits + 1);
    for (slong k = 2; k < 2 + 80; ++k) {
        silex::Element other_base = element_from_coefficients(field, {k, 1});
        silex::Element other_square(field);
        assert(other_square.multiply(other_base, other_base));
        silex::Element other_root(field);
        is_power = false;
        assert(silex::detail::pure_power_hensel_root(is_power, other_root,
                                                     other_square, 2, nullptr));
        assert(is_power);
    }
    const silex::detail::HenselDataCacheCounters before_evicted =
            silex::detail::hensel_data_cache_counters();
    silex::Element evicted_root(field);
    is_power = false;
    assert(silex::detail::pure_power_hensel_root(is_power, evicted_root,
                                                 first_square, 2, nullptr));
    const silex::detail::HenselDataCacheCounters after_evicted =
            silex::detail::hensel_data_cache_counters();
    assert(is_power);
    assert(after_evicted.power_root_answer_misses ==
           before_evicted.power_root_answer_misses + 1);
    assert(after_evicted.power_root_answer_hits ==
           before_evicted.power_root_answer_hits);
    assert(evicted_root.has_parent(field));
    silex::Element evicted_check(field);
    assert(evicted_check.multiply(evicted_root, evicted_root));
    assert(evicted_check.equal(first_square));
    assert(evicted_root.equal(resident_root));
}

// Independent oracle for "no": each element below is not an n-th power in its
// field according to an independent computer algebra system: with
// K = nfinit(<field polynomial>) and a the element as a polynomial in the
// generator, nfroots(K, x^n - Mod(a, K.pol)) is empty.  The production answer must be a definite "no".
void test_power_gp_nonpowers() noexcept {
    struct Case {
        std::initializer_list<slong> field;
        slong exponent;
        std::initializer_list<slong> element;
    };
    const Case cases[] = {
            {{-2, 0, 0, 1}, 2, {3, 0, 1}},
            {{-2, 0, 0, 1}, 2, {-1, 2}},
            {{-2, 0, 0, 1}, 3, {5, 1}},
            {{-2, 0, 0, 1}, 3, {2, -1, 1}},
            {{1, 0, -10, 0, 1}, 2, {2, 1}},
            {{1, 0, -10, 0, 1}, 2, {5, -3, 0, 1}},
            {{1, 0, -10, 0, 1}, 2, {-1, 0, 3}},
            {{1, 0, -10, 0, 1}, 2, {-1}},
            {{1, 0, -10, 0, 1}, 2, {5}},
            {{-3, 1, 0, 0, 0, 1}, 5, {2, 1}},
            {{-3, 1, 0, 0, 0, 1}, 5, {-1, 0, 1}},
            {{-3, 1, 0, 0, 0, 1}, 5, {2}},
            {{1201, 598, -524, -146, 69, 2, 4, -4, 1}, 2, {3, 1}},
            {{1201, 598, -524, -146, 69, 2, 4, -4, 1}, 2, {-5, 0, 1}},
            {{1201, 598, -524, -146, 69, 2, 4, -4, 1}, 2, {1, 0, 0, 2}},
            {{1201, 598, -524, -146, 69, 2, 4, -4, 1}, 2, {5}},
    };
    for (const Case& test_case : cases) {
        silex::NumberField field = field_from_coefficients(test_case.field);
        silex::Element value =
                element_from_coefficients(field, test_case.element);
        sflint::Fmpz n;
        sflint::fmpz_set_si(sflint::FmpzRef(n), test_case.exponent);
        silex::Element root(field);
        assert(root.set_si(7));
        bool is_power = true;
        assert(value.is_power(is_power, root, sflint::FmpzConstRef(n)));
        assert(!is_power);
        assert(root.equal_si(7));
    }
}

// Degree 10 and higher: the residue disproof is exact in every degree.  Q(zeta_25) and Q(zeta_44) both
// have degree 20.  Each non-power was checked independently with `nfroots` (no
// root of x^n - a).  1 + zeta is a cyclotomic unit (norm Phi_25(-1) = 1),
// so the norm alone cannot disprove it.  zeta_25 is not a fifth power: a
// fifth root would be a root of unity of order 125, which is not in the
// field.
void test_power_degree_twenty_cyclotomic_residue_disproof() noexcept {
    silex::NumberField phi25 = field_from_coefficients(
            {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});
    silex::NumberField phi44 = field_from_coefficients(
            {1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0,
             1});
    for (slong exponent : {2, 3, 5}) {
        assert_definitely_not_power(element_from_coefficients(phi25, {1, 1}),
                                    exponent);
        assert_definitely_not_power(element_from_coefficients(phi44, {1, 1}),
                                    exponent);
    }
    assert_definitely_not_power(element_from_coefficients(phi25, {2, 1}), 3);
    assert_definitely_not_power(element_from_coefficients(phi25, {0, 1}), 5);
    assert_definitely_not_power(element_from_coefficients(phi44, {1, 0, 1}),
                                3);

    // 1 + zeta is not a 43rd power in either field (`nfroots` finds no root
    // of x^43 - (1 + zeta)).  Its first disproving residue lies beyond the
    // first 40 admissible primes; the primes p with gcd(43, p^f - 1) = 1 for
    // every f <= 20 cannot disprove it and are skipped without counting.
    assert_definitely_not_power(element_from_coefficients(phi25, {1, 1}), 43);
    assert_definitely_not_power(element_from_coefficients(phi44, {1, 1}), 43);

    // True powers in degree 20.  A rational cube is still found.
    sflint::Fmpz three;
    sflint::fmpz_set_si(sflint::FmpzRef(three), 3);
    silex::Element eight(phi25);
    assert(eight.set_si(8));
    assert_is_power_with_root(eight, three);

    // zeta_25 = (zeta_25^17)^3 and (1 + zeta_25)^3 are cubes.  No residue
    // disproves a true power; the Hensel lift finds their roots, verified
    // exactly.  Q(zeta_25) has no primitive cube root of unity, so each cube
    // root is unique: zeta_25^17 and 1 + zeta_25.
    silex::Element zeta = element_from_coefficients(phi25, {0, 1});
    silex::Element one_plus_zeta = element_from_coefficients(phi25, {1, 1});
    silex::Element cube(phi25);
    assert(cube.pow_fmpz(one_plus_zeta, sflint::FmpzConstRef(three)));
    sflint::Fmpz seventeen;
    sflint::fmpz_set_si(sflint::FmpzRef(seventeen), 17);
    silex::Element zeta_root(phi25);
    assert(zeta_root.pow_fmpz(zeta, sflint::FmpzConstRef(seventeen)));
    const silex::Element* values[] = {&zeta, &cube};
    const silex::Element* roots[] = {&zeta_root, &one_plus_zeta};
    for (std::size_t i = 0; i < std::size(values); ++i) {
        silex::Element root(phi25);
        bool is_power = false;
        assert(values[i]->is_power(is_power, root,
                                   sflint::FmpzConstRef(three)));
        assert(is_power);
        assert(root.equal(*roots[i]));
    }
}

// Hensel roots in degree 10 and higher (reference v0.38.6 `_roots_hensel`,
// src/NumFieldOrd/NfOrd/Hensel.jl lines 57-232, which has no degree limit and
// only changes its prime choice from degree 10 on, STABILIZED = 2).  Expected
// roots as returned by the reference and by `nfroots`, each also checked by
// exact powering here: in Q(zeta_19) the square roots of zeta are
// +-zeta^10 and its only cube root is zeta^13 (no primitive cube root of
// unity in the field); in Q(zeta_32) the square roots of zeta^4 = zeta_8 are
// +-zeta^2 and those of 2 zeta^4 are +-(zeta^14 - zeta^6).  zeta_19 is not a
// 19th power (a 19th root would be a root of unity of order 361), so any
// definite answer must be "not a power".
void assert_root_is_one_of(const silex::Element& value,
                           slong exponent,
                           const silex::Element& expected,
                           bool up_to_sign) noexcept {
    const silex::NumberField& field = *value.parent();
    sflint::Fmpz n;
    sflint::fmpz_set_si(sflint::FmpzRef(n), exponent);
    silex::Element root(field);
    bool is_power = false;
    assert(value.is_power(is_power, root, sflint::FmpzConstRef(n)));
    assert(is_power);
    silex::Element check(field);
    assert(check.pow_fmpz(root, sflint::FmpzConstRef(n)));
    assert(check.equal(value));
    silex::Element negated(field);
    assert(negated.negate(expected));
    assert(root.equal(expected) || (up_to_sign && root.equal(negated)));
    if (exponent == 2) {
        silex::Element square_root(field);
        bool is_square = false;
        assert(value.is_square(is_square, square_root));
        assert(is_square && square_root.equal(root));
    }
}

void test_power_high_degree_hensel_roots() noexcept {
    silex::detail::clear_hensel_data_caches();
    const silex::NumberField phi19 = field_from_coefficients(
            {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1});
    silex::Element zeta19 = element_from_coefficients(phi19, {0, 1});
    silex::Element zeta19_10(phi19);
    silex::Element zeta19_13(phi19);
    sflint::Fmpz power;
    sflint::fmpz_set_si(sflint::FmpzRef(power), 10);
    assert(zeta19_10.pow_fmpz(zeta19, sflint::FmpzConstRef(power)));
    sflint::fmpz_set_si(sflint::FmpzRef(power), 13);
    assert(zeta19_13.pow_fmpz(zeta19, sflint::FmpzConstRef(power)));
    assert_root_is_one_of(zeta19, 2, zeta19_10, true);
    assert_root_is_one_of(zeta19, 3, zeta19_13, false);
    sflint::Fmpz nineteen;
    sflint::fmpz_set_si(sflint::FmpzRef(nineteen), 19);
    assert_power_answer_consistent(zeta19, nineteen, false);

    // Q(zeta_32), degree 16: f = x^16 + 1.
    const silex::NumberField phi32 = field_from_coefficients(
            {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1});
    silex::Element zeta8 = element_from_coefficients(phi32, {0, 0, 0, 0, 1});
    silex::Element two_zeta8 =
            element_from_coefficients(phi32, {0, 0, 0, 0, 2});
    silex::Element zeta32_2 = element_from_coefficients(phi32, {0, 0, 1});
    silex::Element two_zeta8_root = element_from_coefficients(
            phi32, {0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 1});
    assert_root_is_one_of(zeta8, 2, zeta32_2, true);
    assert_root_is_one_of(two_zeta8, 2, two_zeta8_root, true);
    sflint::Fmpz eight;
    sflint::fmpz_set_si(sflint::FmpzRef(eight), 8);
    assert_power_answer_consistent(zeta8, eight, false);

    // Inside a SaturationLiftLimit scope for squares (the square tests of
    // grh relation saturation with units) a square test in degree
    // kSaturationLiftDegree and higher does not lift, so the true square
    // zeta_8 of Q(zeta_32) is left undecided; exponent 3 still lifts, and in
    // degree 8 (Q(zeta_16), f = x^8 + 1) the square root is still found.  A
    // scope for every exponent (the kernel-row root tests of the local
    // saturation proofs) also leaves the cube zeta_19 of Q(zeta_19)
    // undecided, and a nested squares scope does not narrow it.  Leaving the
    // scopes restores the lift.
    const silex::NumberField phi16 =
            field_from_coefficients({1, 0, 0, 0, 0, 0, 0, 0, 1});
    silex::Element zeta16_square = element_from_coefficients(phi16, {0, 0, 1});
    sflint::Fmpz two;
    sflint::fmpz_set_si(sflint::FmpzRef(two), 2);
    sflint::Fmpz three;
    sflint::fmpz_set_si(sflint::FmpzRef(three), 3);
    {
        silex::detail::SaturationLiftLimit limit(
                silex::detail::SaturationLiftExponents::squares);
        assert(silex::detail::SaturationLiftLimit::covers(2));
        assert(!silex::detail::SaturationLiftLimit::covers(3));
        bool flag = false;
        silex::Element root32(phi32);
        assert(!zeta8.is_square(flag, root32));
        assert(!zeta8.is_power(flag, root32, sflint::FmpzConstRef(two)));
        silex::Element root19(phi19);
        assert(zeta19.is_power(flag, root19, sflint::FmpzConstRef(three)));
        assert(flag && root19.equal(zeta19_13));
        silex::Element root16(phi16);
        assert(zeta16_square.is_square(flag, root16));
        assert(flag);
    }
    assert(!silex::detail::SaturationLiftLimit::covers(2));
    {
        silex::detail::SaturationLiftLimit limit(
                silex::detail::SaturationLiftExponents::all);
        {
            silex::detail::SaturationLiftLimit inner(
                    silex::detail::SaturationLiftExponents::squares);
            assert(silex::detail::SaturationLiftLimit::covers(3));
        }
        assert(silex::detail::SaturationLiftLimit::covers(2));
        assert(silex::detail::SaturationLiftLimit::covers(3));
        bool flag = false;
        silex::Element root32(phi32);
        assert(!zeta8.is_square(flag, root32));
        silex::Element root19(phi19);
        assert(!zeta19.is_power(flag, root19, sflint::FmpzConstRef(three)));
        silex::Element root16(phi16);
        assert(zeta16_square.is_square(flag, root16));
        assert(flag);
    }
    assert(!silex::detail::SaturationLiftLimit::covers(3));
    {
        bool flag = false;
        silex::Element root19(phi19);
        assert(zeta19.is_power(flag, root19, sflint::FmpzConstRef(three)));
        assert(flag && root19.equal(zeta19_13));
    }
    bool flag = false;
    silex::Element root32(phi32);
    assert(zeta8.is_square(flag, root32));
    assert(flag);
}

// The residue disproof of degree >= 10 memoizes the distinct-degree
// factorization of f mod p per (field, prime) in src/element/hensel.cpp.  A
// memoized decision must equal a cold one (every memo emptied first) for
// non-powers and true powers alike, and a field must never be served another
// field's factorizations.
struct ResidueDisproofDecision {
    bool decided = false;
    bool is_power = true;
};

std::vector<ResidueDisproofDecision> residue_disproof_decisions(
        const silex::NumberField& field, bool cold) noexcept {
    const std::initializer_list<slong> bases[] = {
            {1, 1},
            {2, 1},
            {0, 1},
            {1, 0, 1},
            {3, -1, 0, 2},
            {-5, 2, 1, 0, 0, 7},
    };
    std::vector<ResidueDisproofDecision> decisions;
    for (slong n : {2, 3, 5}) {
        sflint::Fmpz exponent;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent), n);
        for (const std::initializer_list<slong>& coefficients : bases) {
            const silex::Element base =
                    element_from_coefficients(field, coefficients);
            silex::Element power(field);
            assert(power.pow_fmpz(base, sflint::FmpzConstRef(exponent)));
            silex::Element scaled(field);
            assert(scaled.set_si(3));
            assert(scaled.multiply(scaled, power));
            const silex::Element* values[] = {&base, &power, &scaled};
            for (const silex::Element* value : values) {
                if (cold) {
                    silex::detail::clear_hensel_data_caches();
                }
                ResidueDisproofDecision decision;
                decision.decided = silex::detail::pure_power_residue_disproves(
                        decision.is_power, *value, n, nullptr);
                // A true power is never disproved.
                assert(value != &power || !decision.decided);
                decisions.push_back(decision);
            }
        }
    }
    return decisions;
}

bool same_residue_disproof_decisions(
        const std::vector<ResidueDisproofDecision>& left,
        const std::vector<ResidueDisproofDecision>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (left[i].decided != right[i].decided ||
            left[i].is_power != right[i].is_power) {
            return false;
        }
    }
    return true;
}

void test_power_residue_disproof_field_setup_cache_matches_cold() noexcept {
    // Q(zeta_25) and Q(zeta_44), both of degree 20.
    const silex::NumberField phi25 = field_from_coefficients(
            {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});
    const silex::NumberField phi44 = field_from_coefficients(
            {1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0,
             1});

    const std::vector<ResidueDisproofDecision> cold =
            residue_disproof_decisions(phi25, true);
    const std::vector<ResidueDisproofDecision> other_cold =
            residue_disproof_decisions(phi44, true);
    std::size_t disproved = 0;
    for (const ResidueDisproofDecision& decision : cold) {
        disproved += decision.decided ? 1 : 0;
    }
    assert(disproved >= 12);

    silex::detail::clear_hensel_data_caches();
    const silex::detail::HenselDataCacheCounters emptied =
            silex::detail::hensel_data_cache_counters();
    const std::vector<ResidueDisproofDecision> warm_first =
            residue_disproof_decisions(phi25, false);
    const silex::detail::HenselDataCacheCounters filled =
            silex::detail::hensel_data_cache_counters();
    // The whole-scan answer memo would otherwise hide the setup memo.
    silex::detail::clear_residue_disproof_answer_cache();
    const std::vector<ResidueDisproofDecision> warm_second =
            residue_disproof_decisions(phi25, false);
    const silex::detail::HenselDataCacheCounters reused =
            silex::detail::hensel_data_cache_counters();
    assert(same_residue_disproof_decisions(cold, warm_first));
    assert(same_residue_disproof_decisions(cold, warm_second));
    // The first pass already reuses the primes of earlier elements, and the
    // second pass factors nothing again.
    assert(filled.residue_setup_hits - emptied.residue_setup_hits >
           filled.residue_setup_misses - emptied.residue_setup_misses);
    assert(reused.residue_setup_misses == filled.residue_setup_misses);
    assert(reused.residue_setup_hits > filled.residue_setup_hits);

    // Another field with the memo holding the first field's entries: it
    // misses first, and its decisions are the cold ones.
    const std::vector<ResidueDisproofDecision> other_warm =
            residue_disproof_decisions(phi44, false);
    const silex::detail::HenselDataCacheCounters switched =
            silex::detail::hensel_data_cache_counters();
    assert(same_residue_disproof_decisions(other_cold, other_warm));
    assert(switched.residue_setup_misses > reused.residue_setup_misses);
    assert(same_residue_disproof_decisions(
            cold, residue_disproof_decisions(phi25, false)));
}

// The degree >= 10 residue disproof also memoizes its whole answer per
// (field, radicand, exponent).  A repeat must return the cold decision without
// scanning again, both for a disproved non-power and for a true power that the
// scan can never disprove (theta = (theta^10)^2 in Q(zeta_19)), and another
// field must miss even for the same radicand coordinates.
void test_power_residue_disproof_answer_cache_matches_cold() noexcept {
    // Q(zeta_19), degree 18, and Q(zeta_25), degree 20.
    const silex::NumberField phi19 = field_from_coefficients(
            {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1});
    const silex::NumberField phi25 = field_from_coefficients(
            {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});
    struct Case {
        std::initializer_list<slong> coefficients;
        slong exponent;
    };
    const Case cases[] = {
            {{0, 1}, 2}, {{3}, 2}, {{1, 1}, 2}, {{2, 1}, 3}, {{0, 1}, 3}};
    auto decide = [&](const silex::NumberField& field,
                      const Case& test_case) noexcept {
        const silex::Element value =
                element_from_coefficients(field, test_case.coefficients);
        ResidueDisproofDecision decision;
        decision.decided = silex::detail::pure_power_residue_disproves(
                decision.is_power, value, test_case.exponent, nullptr);
        return decision;
    };

    std::vector<ResidueDisproofDecision> cold;
    for (const Case& test_case : cases) {
        silex::detail::clear_hensel_data_caches();
        cold.push_back(decide(phi19, test_case));
    }
    // theta is a square, so no residue disproves it; 3 is not.
    assert(!cold[0].decided);
    assert(cold[1].decided && !cold[1].is_power);

    silex::detail::clear_hensel_data_caches();
    const silex::detail::HenselDataCacheCounters emptied =
            silex::detail::hensel_data_cache_counters();
    std::vector<ResidueDisproofDecision> warm_first;
    for (const Case& test_case : cases) {
        warm_first.push_back(decide(phi19, test_case));
    }
    const silex::detail::HenselDataCacheCounters filled =
            silex::detail::hensel_data_cache_counters();
    std::vector<ResidueDisproofDecision> warm_second;
    for (const Case& test_case : cases) {
        warm_second.push_back(decide(phi19, test_case));
    }
    const silex::detail::HenselDataCacheCounters reused =
            silex::detail::hensel_data_cache_counters();
    assert(same_residue_disproof_decisions(cold, warm_first));
    assert(same_residue_disproof_decisions(cold, warm_second));
    const slong case_count = static_cast<slong>(std::size(cases));
    assert(filled.residue_disproof_answer_misses -
                   emptied.residue_disproof_answer_misses ==
           case_count);
    assert(filled.residue_disproof_answer_hits ==
           emptied.residue_disproof_answer_hits);
    // The repeats are answered from the memo: no residue field is consulted.
    assert(reused.residue_disproof_answer_hits -
                   filled.residue_disproof_answer_hits ==
           case_count);
    assert(reused.residue_disproof_answer_misses ==
           filled.residue_disproof_answer_misses);
    assert(reused.residue_setup_hits == filled.residue_setup_hits);
    assert(reused.residue_setup_misses == filled.residue_setup_misses);

    // Same radicand coordinates in another field: a miss, and its own cold
    // decision.
    silex::detail::clear_hensel_data_caches();
    const ResidueDisproofDecision other_cold = decide(phi25, cases[0]);
    silex::detail::clear_hensel_data_caches();
    (void)decide(phi19, cases[0]);
    const silex::detail::HenselDataCacheCounters before_other =
            silex::detail::hensel_data_cache_counters();
    const ResidueDisproofDecision other_warm = decide(phi25, cases[0]);
    const silex::detail::HenselDataCacheCounters after_other =
            silex::detail::hensel_data_cache_counters();
    assert(after_other.residue_disproof_answer_misses ==
           before_other.residue_disproof_answer_misses + 1);
    assert(other_warm.decided == other_cold.decided &&
           other_warm.is_power == other_cold.is_power);
}

// detail::factored_power_residue_disproves runs the first admissible prime of
// the degree >= 10 residue scan of pure_power_residue_disproves on the
// residues of the factors of prod g_i^(e_i) without forming the product.  It
// may only disprove where the scan of the evaluated product disproves.
struct FactoredTerm {
    std::initializer_list<slong> coefficients;
    slong denominator;
    slong exponent;
};

std::vector<silex::FactorPower<silex::Element>> factored_terms(
        const silex::NumberField& field,
        std::initializer_list<FactoredTerm> terms) noexcept {
    std::vector<silex::FactorPower<silex::Element>> factors;
    for (const FactoredTerm& term : terms) {
        silex::Element factor = element_from_coefficients(field,
                                                          term.coefficients);
        if (term.denominator != 1) {
            assert(factor.scalar_div_si(factor, term.denominator));
        }
        factors.push_back(
                silex::FactorPower<silex::Element>{std::move(factor),
                                                   term.exponent});
    }
    return factors;
}

ResidueDisproofDecision evaluated_residue_decision(
        const silex::NumberField& field,
        const std::vector<silex::FactorPower<silex::Element>>& factors,
        slong exponent) noexcept {
    silex::Element product(field);
    assert(product.one());
    for (const auto& entry : factors) {
        sflint::Fmpz power;
        sflint::fmpz_set_si(sflint::FmpzRef(power), entry.exponent);
        silex::Element term(field);
        assert(term.pow_fmpz(entry.factor, sflint::FmpzConstRef(power)));
        assert(product.multiply(product, term));
    }
    ResidueDisproofDecision decision;
    decision.decided = silex::detail::pure_power_residue_disproves(
            decision.is_power, product, exponent, nullptr);
    return decision;
}

ResidueDisproofDecision factored_residue_decision(
        const silex::NumberField& field,
        const std::vector<silex::FactorPower<silex::Element>>& factors,
        slong exponent) noexcept {
    ResidueDisproofDecision decision;
    decision.decided = silex::detail::factored_power_residue_disproves(
            decision.is_power, field,
            std::span<const silex::FactorPower<silex::Element>>(factors),
            exponent, nullptr);
    return decision;
}

void test_factored_power_residue_disproof() noexcept {
    // Q(zeta_25), degree 20.
    const silex::NumberField phi25 = field_from_coefficients(
            {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});

    // (1 + zeta)^2 (1 + zeta)^2 = (1 + zeta)^3 (1 + zeta) and 8 (1 + zeta)
    // are not cubes, since 1 + zeta is not a cube (test above): the screen
    // disproves them from the factors.
    for (const auto& factors :
         {factored_terms(phi25, {{{1, 1}, 1, 2}, {{1, 1}, 1, 2}}),
          factored_terms(phi25, {{{8}, 1, 1}, {{1, 1}, 1, 1}})}) {
        bool is_power = true;
        assert(silex::detail::factored_power_residue_disproves(
                is_power, phi25,
                std::span<const silex::FactorPower<silex::Element>>(factors),
                3, nullptr));
        assert(!is_power);
        const ResidueDisproofDecision evaluated =
                evaluated_residue_decision(phi25, factors, 3);
        assert(evaluated.decided && !evaluated.is_power);
    }

    // True cubes are never disproved, so the screen leaves them to the
    // caller: 2 * 4 = 2^3 (a rational cube, which Element::is_power then
    // finds) and (1 + zeta) (1 + zeta)^2.
    for (const auto& factors :
         {factored_terms(phi25, {{{2}, 1, 1}, {{4}, 1, 1}}),
          factored_terms(phi25, {{{1, 1}, 1, 1}, {{1, 1}, 1, 2}})}) {
        bool is_power = true;
        assert(!silex::detail::factored_power_residue_disproves(
                is_power, phi25,
                std::span<const silex::FactorPower<silex::Element>>(factors),
                3, nullptr));
        assert(is_power);
    }

    // ((1 + zeta) / 7) * 7 = 1 + zeta is disproved by the scan of the
    // product, but at p = 7, the first usable prime (5 ramifies), a factor
    // is not 7-integral, so the product's admissibility there is unknown
    // from the factors and the screen gives up instead of skipping p.
    {
        const auto factors =
                factored_terms(phi25, {{{1, 1}, 7, 1}, {{7}, 1, 1}});
        assert(!factored_residue_decision(phi25, factors, 3).decided);
        const ResidueDisproofDecision evaluated =
                evaluated_residue_decision(phi25, factors, 3);
        assert(evaluated.decided && !evaluated.is_power);
    }

    // h(zeta) (1 + zeta), with h = x^4 + 2x^3 + 4x^2 + 2x + 1 one of the five
    // factors of Phi_25 mod 7 (gp `factormod`): at p = 7 the first factor's
    // residue is zero at the prime above 7 that h defines and at no other, so
    // the product's residue is zero there and the test runs on the other
    // four primes (condition (3) on the product).  h(zeta) lies in that prime
    // to valuation one, so the product is not a cube; h(zeta) h(zeta)^2 is a
    // cube whose residue is zero there too, and must not be disproved.
    {
        const auto factors = factored_terms(
                phi25, {{{1, 2, 4, 2, 1}, 1, 1}, {{1, 1}, 1, 1}});
        const ResidueDisproofDecision screened =
                factored_residue_decision(phi25, factors, 3);
        const ResidueDisproofDecision evaluated =
                evaluated_residue_decision(phi25, factors, 3);
        assert(screened.decided && !screened.is_power);
        assert(evaluated.decided && !evaluated.is_power);
        const auto cube = factored_terms(
                phi25, {{{1, 2, 4, 2, 1}, 1, 1}, {{1, 2, 4, 2, 1}, 1, 2}});
        assert(!factored_residue_decision(phi25, cube, 3).decided);
    }

    // Unsupported inputs decide nothing: degree below 10, a non-positive
    // exponent of a factor, and an exponent below 2.
    {
        const silex::NumberField cubic = cubic_field();
        const auto small = factored_terms(cubic, {{{1, 1}, 1, 1}});
        assert(!factored_residue_decision(cubic, small, 3).decided);
        const auto negative = factored_terms(phi25, {{{1, 1}, 1, -1}});
        assert(!factored_residue_decision(phi25, negative, 3).decided);
        const auto single = factored_terms(phi25, {{{1, 1}, 1, 1}});
        assert(!factored_residue_decision(phi25, single, 1).decided);
    }

    // Differential: with or without denominators, the screen disproves only
    // where the evaluated scan does, and it does decide some of these.
    const std::initializer_list<slong> bases[] = {
            {1, 1}, {2, 1}, {0, 1}, {1, 0, 1}, {3, -1, 0, 2},
            {-5, 2, 1, 0, 0, 7}, {6}, {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}};
    const slong denominators[] = {1, 2, 3, 11};
    slong decided = 0;
    for (slong n : {3, 5, 7}) {
        for (std::size_t i = 0; i < std::size(bases); ++i) {
            for (std::size_t j = 0; j < std::size(bases); ++j) {
                for (slong denominator : denominators) {
                    const slong first = 1 + static_cast<slong>(i) % (n - 1);
                    const slong second = 1 + static_cast<slong>(j + 1) % (n - 1);
                    std::vector<silex::FactorPower<silex::Element>> factors;
                    silex::Element left = element_from_coefficients(
                            phi25, bases[i]);
                    silex::Element right = element_from_coefficients(
                            phi25, bases[j]);
                    if (denominator != 1) {
                        assert(right.scalar_div_si(right, denominator));
                    }
                    factors.push_back(silex::FactorPower<silex::Element>{
                            std::move(left), first});
                    factors.push_back(silex::FactorPower<silex::Element>{
                            std::move(right), second});
                    const ResidueDisproofDecision screened =
                            factored_residue_decision(phi25, factors, n);
                    const ResidueDisproofDecision evaluated =
                            evaluated_residue_decision(phi25, factors, n);
                    if (screened.decided) {
                        ++decided;
                        assert(!screened.is_power);
                        assert(evaluated.decided && !evaluated.is_power);
                    }
                }
            }
        }
    }
    assert(decided > 0);
}

// The same comparison on the degree < 10 pre-lift path, which also fills the
// memo (primes after the chosen one, varying with the element).
void test_prelift_disproof_field_setup_cache_matches_cold() noexcept {
    struct Case {
        silex::NumberField field;
        slong exponent;
    };
    Case cases[] = {
            {cubic_field(), 2},
            {cubic_field(), 3},
            {field_from_coefficients({1, 0, -10, 0, 1}), 2},
            {field_from_coefficients({-3, 1, 0, 0, 0, 1}), 5},
    };
    const std::initializer_list<slong> bases[] = {
            {-1}, {6}, {1, 1}, {3, 1}, {2, 1, 1}, {1, 0, 1}, {-5, 2, 1}};
    const silex::detail::HenselDataCacheCounters start =
            silex::detail::hensel_data_cache_counters();
    slong total_misses = start.residue_setup_misses;
    slong total_hits = start.residue_setup_hits;
    for (Case& test_case : cases) {
        for (const std::initializer_list<slong>& coefficients : bases) {
            silex::Element value = element_from_coefficients(
                    test_case.field, coefficients);
            silex::Element root_cold(test_case.field);
            silex::Element root_warm(test_case.field);
            silex::detail::clear_hensel_data_caches();
            const PowerAnswer cold = hensel_power_answer(
                    value, test_case.exponent,
                    silex::detail::PreLiftResidueDisproof::enabled,
                    root_cold);
            const silex::detail::HenselDataCacheCounters filled =
                    silex::detail::hensel_data_cache_counters();
            total_misses = filled.residue_setup_misses;
            // Warm: memo left as the cold call filled it, then again.
            for (int pass = 0; pass < 2; ++pass) {
                // The whole-answer memo would otherwise hide the setup memo.
                silex::detail::clear_power_root_answer_cache();
                const PowerAnswer warm = hensel_power_answer(
                        value, test_case.exponent,
                        silex::detail::PreLiftResidueDisproof::enabled,
                        root_warm);
                assert(warm.known == cold.known);
                assert(warm.is_power == cold.is_power);
                const silex::detail::HenselDataCacheCounters now =
                        silex::detail::hensel_data_cache_counters();
                if (pass == 1) {
                    total_hits = now.residue_setup_hits;
                }
                if (cold.known && cold.is_power) {
                    assert(root_warm.equal(root_cold));
                }
            }
        }
    }
    // The pre-lift path really used the memo, both missing and hitting.
    assert(total_misses > start.residue_setup_misses);
    assert(total_hits > start.residue_setup_hits);
}

void set_rational(silex::Element& element, slong numerator, ulong denominator) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    sflint::fmpq_set_si(coefficient, numerator, denominator);
    sflint::fmpq_poly_set_coeff_fmpq(polynomial, 0, coefficient);
    assert(element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
}

// Replaces the FLINT context behind an already-defined field with a context
// for `reducible`, bypassing NumberField construction checks.  The public
// constructors reject reducible polynomials, so this white-box path is the
// only way to exercise Element::invert's own zero-divisor guard.
void reinitialize_flint_field(silex::NumberField& field,
                              const sflint::FmpqPoly& reducible) noexcept {
    nf_struct* raw = field.raw_flint_field();
    assert(raw != nullptr);
    nf_clear(raw);
    nf_init(raw, reducible.raw());
}

void check_invert_rejects_zero_divisor(silex::NumberField field,
                                       const sflint::FmpqPoly& reducible,
                                       slong root) noexcept {
    reinitialize_flint_field(field, reducible);

    silex::Element zero_divisor(field);
    silex::Element theta(field);
    silex::Element out(field);
    assert(theta.gen());
    assert(zero_divisor.add_si(theta, -root));
    assert(!zero_divisor.equal_si(0));

    assert(out.set_si(7));
    assert(!out.invert(zero_divisor));
    assert(out.equal_si(7));

    sflint::Fmpz exponent;
    sflint::fmpz_set_si(exponent, -1);
    assert(!out.pow_fmpz(zero_divisor, sflint::FmpzConstRef(exponent)));
    assert(out.equal_si(7));

    // Aliased invert (out == input): Element::invert writes into a separate
    // temporary and only swaps it in on success (src/element/element.cpp,
    // Element::invert), so a rejected zero divisor must fail the same way
    // and leave the aliased element's own value untouched.
    silex::Element aliased(field);
    assert(aliased.add_si(theta, -root));
    assert(!aliased.invert(aliased));
    assert(aliased.equal(zero_divisor));
}

void check_invert_round_trip(const silex::NumberField& field) noexcept {
    silex::Element theta(field);
    silex::Element value(field);
    silex::Element inverse(field);
    silex::Element product(field);
    assert(theta.gen());
    assert(value.add_si(theta, 1));
    assert(inverse.invert(value));
    assert(product.multiply(value, inverse));
    assert(product.equal_si(1));
    assert(value.invert(value));
    assert(value.equal(inverse));
}

void test_invert_zero_divisors() noexcept {
    // Nonmonic, nonintegral irreducible cubic (numerator 21x^3 + 14x + 30 is
    // 2-Eisenstein), plus the quadratic and linear representations.
    sflint::FmpqPoly nonmonic;
    sflint::Fmpq coefficient;
    sflint::fmpq_set_si(coefficient, 1, 2);
    sflint::fmpq_poly_set_coeff_fmpq(nonmonic, 3, coefficient);
    sflint::fmpq_set_si(coefficient, 1, 3);
    sflint::fmpq_poly_set_coeff_fmpq(nonmonic, 1, coefficient);
    sflint::fmpq_set_si(coefficient, 5, 7);
    sflint::fmpq_poly_set_coeff_fmpq(nonmonic, 0, coefficient);
    check_invert_round_trip(silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(nonmonic)));
    check_invert_round_trip(cubic_field());
    check_invert_round_trip(quadratic_field());
    check_invert_round_trip(imaginary_quadratic_field());
    check_invert_round_trip(degree_one_field());

    // Quadratic representation: x^2 - 4, zero divisor theta - 2.
    sflint::FmpqPoly quadratic_reducible;
    sflint::fmpq_poly_set_coeff_si(quadratic_reducible, 2, 1);
    sflint::fmpq_poly_set_coeff_si(quadratic_reducible, 0, -4);
    check_invert_rejects_zero_divisor(
            quadratic_field(), quadratic_reducible, 2);

    // The same quadratic (degree two) representation, but starting from a
    // NumberField whose own backend_kind() is generic rather than the
    // Silex quadratic backend: x^2 - 12 is irreducible but its radicand 12
    // is not squarefree, so by_polynomial() never installs the quadratic
    // backend for it (T-015).  Element::invert's own dispatch instead reads
    // FLINT's own nf_struct flag (element.cpp:262, NF_QUADRATIC), which is
    // set from the reinitialized degree-two polynomial regardless of
    // backend_kind(), so this exercises the same guard independently of
    // Silex's backend classification.
    sflint::FmpqPoly generic_quadratic_seed;
    sflint::fmpq_poly_set_coeff_si(generic_quadratic_seed, 2, 1);
    sflint::fmpq_poly_set_coeff_si(generic_quadratic_seed, 0, -12);
    silex::NumberField generic_quadratic_field =
            silex::test::field_by_polynomial(
                    sflint::FmpqPolyConstRef(generic_quadratic_seed));
    assert(generic_quadratic_field.backend_kind() ==
           silex::NumberFieldBackendKind::generic);
    check_invert_rejects_zero_divisor(
            generic_quadratic_field, quadratic_reducible, 2);

    // Generic representation: (x^2 + 1)(x - 3), zero divisor theta - 3.
    sflint::FmpqPoly cubic_reducible;
    sflint::fmpq_poly_set_coeff_si(cubic_reducible, 3, 1);
    sflint::fmpq_poly_set_coeff_si(cubic_reducible, 2, -3);
    sflint::fmpq_poly_set_coeff_si(cubic_reducible, 1, 1);
    sflint::fmpq_poly_set_coeff_si(cubic_reducible, 0, -3);
    check_invert_rejects_zero_divisor(cubic_field(), cubic_reducible, 3);

    // Nonmonic generic representation: 2(x - 1)(x^2 + 2), zero divisor
    // theta - 1.
    sflint::FmpqPoly nonmonic_reducible;
    sflint::fmpq_poly_set_coeff_si(nonmonic_reducible, 3, 2);
    sflint::fmpq_poly_set_coeff_si(nonmonic_reducible, 2, -2);
    sflint::fmpq_poly_set_coeff_si(nonmonic_reducible, 1, 4);
    sflint::fmpq_poly_set_coeff_si(nonmonic_reducible, 0, -4);
    check_invert_rejects_zero_divisor(silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(nonmonic)), nonmonic_reducible, 1);
}


// Element::norm computes the norm in fields x^n + c (n even, n >= 4) by
// repeated Graeffe halving of the defining polynomial (see
// src/element/element.cpp).  The result must be the same canonical rational
// as FLINT's nf_elem_norm, which every other field uses.
std::uint64_t next_random(std::uint64_t& state) noexcept {
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t z = state;
    z = (z ^ (z >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27U)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31U);
}

void random_integer(fmpz_t out, std::uint64_t& state, ulong max_bits) noexcept {
    const ulong bits = static_cast<ulong>(next_random(state) % (max_bits + 1));
    fmpz_zero(out);
    for (ulong done = 0; done < bits; done += 32) {
        fmpz_mul_2exp(out, out, 32);
        fmpz_add_ui(out, out, static_cast<ulong>(next_random(state) >> 32U));
    }
    if (bits > 0) {
        fmpz_fdiv_r_2exp(out, out, bits);
    }
    if ((next_random(state) & 1U) != 0) {
        fmpz_neg(out, out);
    }
}

void check_norm_matches_flint(const silex::NumberField& field,
                              const sflint::FmpqPoly& polynomial) noexcept {
    silex::Element element(field);
    assert(element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    sflint::Fmpq norm;
    sflint::Fmpq expected;
    assert(element.norm(sflint::FmpqRef(norm)));
    nf_elem_norm(expected.raw(), element.raw_flint_element(),
                 field.raw_flint_field());
    assert(fmpq_equal(norm.raw(), expected.raw()) != 0);
}

silex::NumberField binomial_field(slong degree, const fmpz_t constant) noexcept {
    sflint::FmpqPoly polynomial;
    fmpq_poly_set_coeff_si(polynomial.raw(), degree, 1);
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, constant);
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
}

slong check_binomial_norms(slong degree,
                           const fmpz_t constant,
                           slong count,
                           std::uint64_t& state) noexcept {
    silex::NumberField field = binomial_field(degree, constant);
    sflint::FmpqPoly polynomial;
    sflint::Fmpz numerator;
    sflint::Fmpz denominator;
    sflint::Fmpq coefficient;
    for (slong i = 0; i < count; ++i) {
        fmpq_poly_zero(polynomial.raw());
        const slong length =
                static_cast<slong>(next_random(state) % (degree + 1));
        const ulong shape = static_cast<ulong>(next_random(state) % 4);
        const ulong max_bits = shape == 0 ? 4 : (shape == 1 ? 40 : 200);
        for (slong k = 0; k < length; ++k) {
            if (shape == 3 && next_random(state) % 3 != 0) {
                continue;
            }
            random_integer(numerator.raw(), state, max_bits);
            random_integer(denominator.raw(), state, 24);
            fmpz_abs(denominator.raw(), denominator.raw());
            fmpz_add_ui(denominator.raw(), denominator.raw(), 1);
            fmpq_set_fmpz_frac(coefficient.raw(), numerator.raw(),
                               denominator.raw());
            fmpq_poly_set_coeff_fmpq(polynomial.raw(), k, coefficient.raw());
        }
        check_norm_matches_flint(field, polynomial);
    }
    return count;
}

void test_binomial_field_norm_matches_flint() noexcept {
    // Known values in Q(alpha), alpha^12 = -7: N(alpha) = 7 and
    // N(1 + alpha) = f(-1) = 8.
    sflint::Fmpz constant;
    fmpz_set_si(constant.raw(), 7);
    silex::NumberField field = binomial_field(12, constant.raw());
    silex::Element alpha(field);
    silex::Element shifted(field);
    sflint::Fmpq norm;
    assert(alpha.gen());
    assert(alpha.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, 7));
    assert(shifted.add_si(alpha, 1));
    assert(shifted.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, 8));
    assert(shifted.zero());
    assert(shifted.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, 0));

    // Irreducible x^n + c (Eisenstein, or cyclotomic for c = 1), plus odd
    // and non-binomial controls that take the generic path.
    struct Case {
        slong degree;
        slong constant;
    };
    const Case cases[] = {
            {4, 2},   {4, -6},  {4, 1},   {6, 5},   {6, -3},  {8, -2},
            {8, 5},   {8, 1},   {10, 5},  {12, 7},  {12, -10}, {14, 3},
            {16, -2}, {16, 1},  {18, 6},  {24, -5}, {7, -3},  {5, 2},
    };
    std::uint64_t state = 0x5eed1e5ULL;
    slong checked = 0;
    for (const Case& entry : cases) {
        fmpz_set_si(constant.raw(), entry.constant);
        checked += check_binomial_norms(
                entry.degree, constant.raw(), 600, state);
    }

    // Constants beyond one word: 3 (2^70 + 1) and -2 (2^64 + 1), Eisenstein
    // at 3 and 2.
    fmpz_one(constant.raw());
    fmpz_mul_2exp(constant.raw(), constant.raw(), 70);
    fmpz_add_ui(constant.raw(), constant.raw(), 1);
    fmpz_mul_ui(constant.raw(), constant.raw(), 3);
    checked += check_binomial_norms(8, constant.raw(), 300, state);
    fmpz_one(constant.raw());
    fmpz_mul_2exp(constant.raw(), constant.raw(), 64);
    fmpz_add_ui(constant.raw(), constant.raw(), 1);
    fmpz_mul_si(constant.raw(), constant.raw(), -2);
    checked += check_binomial_norms(6, constant.raw(), 300, state);

    // Non-binomial even-degree control: x^4 + x + 2 (irreducible) takes the
    // generic path.
    sflint::FmpqPoly control;
    fmpq_poly_set_coeff_si(control.raw(), 4, 1);
    fmpq_poly_set_coeff_si(control.raw(), 1, 1);
    fmpq_poly_set_coeff_si(control.raw(), 0, 2);
    silex::NumberField control_field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(control));
    sflint::FmpqPoly element_poly;
    fmpq_poly_set_coeff_si(element_poly.raw(), 3, -2);
    fmpq_poly_set_coeff_si(element_poly.raw(), 0, 5);
    check_norm_matches_flint(control_field, element_poly);

    assert(checked >= 10000);
}
}  // namespace

int main() {
    test_binomial_field_norm_matches_flint();
    test_invert_zero_divisors();
    test_power_skips_primes_dividing_exponent();
    test_power_huge_exponent_is_bounded();
    test_power_disproof_at_prime_dividing_exponent();
    test_power_huge_exponent_unit_candidates();
    test_power_height_check_keeps_roots();
    test_power_non_integral_unit_norm_roots();
    test_power_leading_coefficient_large_coefficients();
    test_power_prelift_residue_disproof();
    test_power_prelift_disproof_differential();
    test_power_prelift_named_cases_unknown_without_disproof();
    test_power_gp_nonpowers();
    test_power_degree_twenty_cyclotomic_residue_disproof();
    test_power_high_degree_hensel_roots();
    test_power_residue_disproof_field_setup_cache_matches_cold();
    test_power_residue_disproof_answer_cache_matches_cold();
    test_factored_power_residue_disproof();
    test_prelift_disproof_field_setup_cache_matches_cold();
    test_power_hensel_data_cache_reuse();
    test_power_hensel_field_caches_match_cold();
    test_power_hensel_answer_memo();
    test_power_input_norm_source();
    silex::NumberField field = quadratic_field();
    silex::NumberField same_model = quadratic_field();

    silex::Element empty;
    assert(!empty.is_defined());
    assert(empty.parent() == nullptr);
    assert(empty.raw_flint_element() == nullptr);
    assert(!empty.zero());
    assert(!empty.equal_si(0));

    silex::Element x(field);
    assert(x.is_defined());
    assert(x.parent() != nullptr && x.parent()->has_same_data(field));
    assert(x.raw_flint_element() != nullptr);
    assert(x.equal_si(0));

    assert(x.one());
    assert(x.equal_si(1));
    assert(x.zero());
    assert(x.equal_si(0));
    assert(x.set_si(7));
    assert(x.equal_si(7));
    sflint::Fmpz large_integer;
    sflint::fmpz_one(sflint::FmpzRef(large_integer));
    sflint::fmpz_mul_2exp(sflint::FmpzRef(large_integer),
                          sflint::FmpzConstRef(large_integer), 80);
    sflint::fmpz_add_ui(sflint::FmpzRef(large_integer),
                        sflint::FmpzConstRef(large_integer), 123);
    assert(!sflint::fmpz_fits_si(sflint::FmpzConstRef(large_integer)));
    assert(x.set_fmpz(sflint::FmpzConstRef(large_integer)));
    sflint::FmpqPoly large_poly;
    sflint::Fmpq large_coeff;
    assert(x.get_fmpq_poly(sflint::FmpqPolyRef(large_poly)));
    assert(sflint::fmpq_poly_degree(large_poly) == 0);
    sflint::fmpq_poly_get_coeff_fmpq(
            sflint::FmpqRef(large_coeff), large_poly, 0);
    assert(sflint::fmpz_equal(sflint::fmpq_num_ref(large_coeff),
                              sflint::FmpzConstRef(large_integer)));
    assert(sflint::fmpz_is_one(sflint::fmpq_den_ref(large_coeff)));

    silex::Element theta(field);
    assert(theta.gen());

    sflint::FmpqPoly theta_poly;
    assert(theta.get_fmpq_poly(sflint::FmpqPolyRef(theta_poly)));
    assert(sflint::fmpq_poly_degree(theta_poly) == 1);
    assert(qcoeff_equal_si(theta_poly, 0, 0));
    assert(qcoeff_equal_si(theta_poly, 1, 1));

    sflint::FmpqPoly input_poly;
    sflint::fmpq_poly_set_coeff_si(input_poly, 0, 3);
    sflint::fmpq_poly_set_coeff_si(input_poly, 1, 2);
    assert(x.set_fmpq_poly(sflint::FmpqPolyConstRef(input_poly)));

    sflint::FmpqPoly output_poly;
    assert(x.get_fmpq_poly(sflint::FmpqPolyRef(output_poly)));
    assert(sflint::fmpq_poly_degree(output_poly) == 1);
    assert(qcoeff_equal_si(output_poly, 0, 3));
    assert(qcoeff_equal_si(output_poly, 1, 2));
    auto owned_poly = x.to_fmpq_poly();
    assert(owned_poly.has_value());
    assert(sflint::fmpq_poly_degree(*owned_poly) == 1);
    assert(qcoeff_equal_si(*owned_poly, 0, 3));
    assert(qcoeff_equal_si(*owned_poly, 1, 2));

    silex::Element y(field);
    assert(y.set(x));
    assert(y.equal(x));

    silex::Element moved(std::move(y));
    assert(moved.is_defined());
    assert(!y.is_defined());
    assert(moved.equal(x));

    silex::Element assigned;
    assigned = std::move(moved);
    assert(assigned.is_defined());
    assert(!moved.is_defined());
    assert(assigned.equal(x));

    assigned.clear();
    assert(!assigned.is_defined());
    assert(assigned.parent() == nullptr);
    assert(assigned.raw_flint_element() == nullptr);
    assert(!assigned.to_fmpq_poly().has_value());
    assert(!assigned.set(x));
    assert(assigned.define(field));
    assert(assigned.set(x));
    assert(assigned.equal(x));

    silex::Element z(field);
    assert(z.set_si(-4));
    swap(assigned, z);
    assert(z.equal(x));
    assert(assigned.equal_si(-4));
    assert(assigned.parent() != nullptr &&
           assigned.parent()->has_same_data(field));

    silex::Element other_parent(same_model);
    assert(other_parent.set_si(7));
    assert(!other_parent.has_same_parent(assigned));
    assert(!other_parent.set(assigned));
    assert(other_parent.equal_si(7));
    assert(!other_parent.equal(assigned));

    sflint::Fmpq trace;
    sflint::Fmpq norm;
    assert(x.trace(sflint::FmpqRef(trace)));
    assert(sflint::fmpq_equal_si(trace, 6));
    assert(x.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, -11));

    silex::Element conjugate(field);
    assert(x.conjugate(conjugate));
    assert(conjugate.get_fmpq_poly(sflint::FmpqPolyRef(output_poly)));
    assert(qcoeff_equal_si(output_poly, 0, 3));
    assert(qcoeff_equal_si(output_poly, 1, -2));
    assert(conjugate.trace(sflint::FmpqRef(trace)));
    assert(sflint::fmpq_equal_si(trace, 6));
    assert(conjugate.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, -11));

    sflint::FmpqPoly generic_polynomial;
    sflint::fmpq_poly_set_coeff_si(generic_polynomial, 2, 1);
    sflint::fmpq_poly_set_coeff_si(generic_polynomial, 0, -12);

    silex::NumberField generic_field = silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(generic_polynomial));
    assert(generic_field.backend_kind() ==
            silex::NumberFieldBackendKind::generic);
    silex::Element generic_x(generic_field);
    silex::Element generic_out(generic_field);
    assert(generic_x.set_fmpq_poly(sflint::FmpqPolyConstRef(input_poly)));
    assert(generic_x.trace(sflint::FmpqRef(trace)));
    assert(sflint::fmpq_equal_si(trace, 6));
    assert(generic_x.norm(sflint::FmpqRef(norm)));
    assert(sflint::fmpq_equal_si(norm, -39));

    // A quadratic-family field of generic backend kind takes the quadratic
    // conjugate formula through the family metadata.
    assert(generic_out.set_si(7));
    assert(generic_x.conjugate(generic_out));
    assert(generic_out.get_fmpq_poly(sflint::FmpqPolyRef(output_poly)));
    assert(qcoeff_equal_si(output_poly, 0, 3));
    assert(qcoeff_equal_si(output_poly, 1, -2));

    silex::Element half_theta(field);
    assert(half_theta.scalar_div_si(theta, 2));

    silex::Element product(field);
    assert(product.multiply(half_theta, half_theta));
    assert(product.norm(sflint::FmpqRef(norm)));
    sflint::Fmpq expected_norm;
    sflint::fmpq_set_si(expected_norm, 25, 16);
    assert(sflint::fmpq_equal(norm, expected_norm));

    silex::Element shifted(field);
    silex::Element negated(field);
    silex::Element cancelled(field);
    assert(shifted.add_si(half_theta, 3));
    assert(negated.negate(shifted));
    assert(cancelled.add(shifted, negated));
    assert(cancelled.equal_si(0));

    silex::Element half(field);
    assert(half.set_si_over_si(1, 2));
    assert(shifted.add_si(half, 3));
    assert(shifted.get_fmpq_poly(sflint::FmpqPolyRef(output_poly)));
    assert(qcoeff_equal_si(output_poly, 1, 0));
    sflint::Fmpq rational_constant;
    sflint::Fmpq expected_constant;
    sflint::fmpq_poly_get_coeff_fmpq(
            sflint::FmpqRef(rational_constant), output_poly, 0);
    sflint::fmpq_set_si(expected_constant, 7, 2);
    assert(sflint::fmpq_equal(rational_constant, expected_constant));
    assert(half.set_si(9));
    assert(!half.set_si_over_si(1, 0));
    assert(half.equal_si(9));
    assert(half_theta.set_si(11));
    assert(!half_theta.scalar_div_si(theta, 0));
    assert(half_theta.equal_si(11));
    assert(!half_theta.scalar_div_si(other_parent, 2));
    assert(half_theta.equal_si(11));
    assert(half_theta.scalar_div_si(theta, 2));

    silex::Element twice_theta(field);
    assert(twice_theta.add(theta, theta));
    assert(cancelled.subtract(twice_theta, theta));
    assert(cancelled.equal(theta));

    assert(twice_theta.set_si(42));
    assert(!twice_theta.add(theta, other_parent));
    assert(twice_theta.equal_si(42));
    assert(!twice_theta.multiply(theta, other_parent));
    assert(twice_theta.equal_si(42));

    silex::Element two(field);
    silex::Element zero(field);
    silex::Element expected(field);
    silex::Element power_out(field);
    sflint::Fmpz exponent;
    assert(two.set_si(2));
    assert(zero.zero());

    assert(power_out.invert(two));
    sflint::FmpqPoly half_poly;
    sflint::fmpq_poly_set_coeff_si(half_poly, 0, 1);
    sflint::fmpq_poly_scalar_div_ui(half_poly, half_poly, 2);
    assert(expected.set_fmpq_poly(sflint::FmpqPolyConstRef(half_poly)));
    assert(power_out.equal(expected));

    sflint::fmpz_set_si(exponent, 0);
    assert(power_out.pow_fmpz(zero, sflint::FmpzConstRef(exponent)));
    assert(power_out.equal_si(1));

    sflint::fmpz_set_si(exponent, 3);
    assert(power_out.pow_fmpz(two, sflint::FmpzConstRef(exponent)));
    assert(power_out.equal_si(8));

    sflint::fmpz_set_si(exponent, -1);
    assert(power_out.pow_fmpz(two, sflint::FmpzConstRef(exponent)));
    assert(power_out.equal(expected));

    assert(power_out.set_si(7));
    assert(!power_out.invert(zero));
    assert(power_out.equal_si(7));
    assert(!power_out.pow_fmpz(zero, sflint::FmpzConstRef(exponent)));
    assert(power_out.equal_si(7));

    sflint::fmpz_set_si(exponent, 4);
    assert(two.pow_fmpz(two, sflint::FmpzConstRef(exponent)));
    assert(two.equal_si(16));

    silex::Element one_plus_theta(field);
    assert(one_plus_theta.add_si(theta, 1));
    sflint::fmpz_set_si(exponent, 2);
    assert(power_out.pow_fmpz(one_plus_theta, sflint::FmpzConstRef(exponent)));
    assert(expected.multiply(one_plus_theta, one_plus_theta));
    assert(power_out.equal(expected));

    sflint::fmpz_set_si(exponent, -1);
    assert(power_out.pow_fmpz(one_plus_theta, sflint::FmpzConstRef(exponent)));
    assert(z.multiply(one_plus_theta, power_out));
    assert(z.equal_si(1));

    sflint::fmpz_set_si(exponent, 2);
    assert(power_out.pow_fmpz(one_plus_theta, sflint::FmpzConstRef(exponent)));
    sflint::fmpz_set_si(exponent, 3);
    assert(z.pow_fmpz(one_plus_theta, sflint::FmpzConstRef(exponent)));
    assert(expected.multiply(power_out, z));
    sflint::fmpz_set_si(exponent, 5);
    assert(power_out.pow_fmpz(one_plus_theta, sflint::FmpzConstRef(exponent)));
    assert(power_out.equal(expected));

    silex::NumberField rational_field = degree_one_field();
    silex::Element rational_x(rational_field);
    silex::Element rational_root(rational_field);
    silex::Element rational_check(rational_field);
    bool is_square = false;
    bool is_power = false;

    set_rational(rational_x, 9, 16);
    assert(rational_x.is_square(is_square, rational_root));
    assert(is_square);
    assert(rational_check.multiply(rational_root, rational_root));
    assert(rational_check.equal(rational_x));
    set_rational(rational_check, 3, 4);
    assert(rational_root.equal(rational_check));

    assert(rational_x.set_si(0));
    assert(rational_x.is_square(is_square, rational_root));
    assert(is_square);
    assert(rational_root.equal_si(0));

    assert(rational_root.set_si(7));
    is_square = true;
    assert(rational_x.set_si(2));
    assert(rational_x.is_square(is_square, rational_root));
    assert(!is_square);
    assert(rational_root.equal_si(7));

    is_square = true;
    assert(rational_x.set_si(-4));
    assert(rational_x.is_square(is_square, rational_root));
    assert(!is_square);
    assert(rational_root.equal_si(7));

    set_rational(rational_x, 27, 8);
    sflint::fmpz_set_ui(exponent, 3);
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_check.pow_fmpz(rational_root,
                                   sflint::FmpzConstRef(exponent)));
    assert(rational_check.equal(rational_x));
    set_rational(rational_check, 3, 2);
    assert(rational_root.equal(rational_check));

    assert(rational_x.set_si(-8));
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_root.equal_si(-2));

    assert(rational_root.set_si(7));
    sflint::fmpz_set_ui(exponent, 2);
    is_power = true;
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(rational_root.equal_si(7));

    assert(rational_x.set_si(16));
    sflint::fmpz_set_ui(exponent, 3);
    is_power = true;
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(rational_root.equal_si(7));

    assert(rational_x.set_si(0));
    sflint::fmpz_set_ui(exponent, 5);
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_root.equal_si(0));

    assert(rational_x.set_si(1));
    sflint::fmpz_one(exponent);
    sflint::fmpz_mul_2exp(exponent, exponent, 70);
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_root.equal_si(1));

    assert(rational_x.set_si(2));
    assert(rational_root.set_si(7));
    is_power = true;
    assert(rational_x.is_power(is_power, rational_root,
                               sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(rational_root.equal_si(7));

    assert(rational_x.set_si(11));
    sflint::fmpz_one(exponent);
    assert(rational_x.is_power(is_power, rational_x,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_x.equal_si(11));

    assert(rational_root.set_si(7));
    sflint::fmpz_zero(exponent);
    is_power = true;
    assert(!rational_x.is_power(is_power, rational_root,
                                sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(rational_root.equal_si(7));

    assert(one_plus_theta.add_si(theta, 1));
    assert(expected.multiply(one_plus_theta, one_plus_theta));
    assert(power_out.set(expected));
    assert(power_out.is_square(is_square, power_out));
    assert(is_square);
    assert(z.multiply(power_out, power_out));
    assert(z.equal(expected));

    assert(power_out.set_si(5));
    assert(power_out.is_square(is_square, power_out));
    assert(is_square);
    assert(z.multiply(power_out, power_out));
    assert(z.equal_si(5));

    assert(power_out.set_si(2));
    assert(z.set_si(7));
    is_square = true;
    assert(power_out.is_square(is_square, z));
    assert(!is_square);
    assert(z.equal_si(7));

    sflint::fmpz_set_ui(exponent, 2);
    assert(expected.multiply(one_plus_theta, one_plus_theta));
    assert(expected.is_power(is_power, power_out,
                             sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(z.pow_fmpz(power_out, sflint::FmpzConstRef(exponent)));
    assert(z.equal(expected));

    sflint::fmpz_set_ui(exponent, 3);
    assert(power_out.set_si(7));
    is_power = true;
    assert(expected.is_power(is_power, power_out,
                             sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(power_out.equal_si(7));

    silex::NumberField imaginary_field = imaginary_quadratic_field();
    silex::Element imaginary_theta(imaginary_field);
    silex::Element imaginary_x(imaginary_field);
    silex::Element imaginary_root(imaginary_field);
    silex::Element imaginary_check(imaginary_field);
    assert(imaginary_theta.gen());
    assert(imaginary_x.set_si(-1));
    assert(imaginary_x.is_square(is_square, imaginary_root));
    assert(is_square);
    assert(imaginary_check.multiply(imaginary_root, imaginary_root));
    assert(imaginary_check.equal(imaginary_x));
    assert(imaginary_root.equal(imaginary_theta));

    silex::NumberField cubic = cubic_field();
    silex::Element cubic_x(cubic);
    silex::Element cubic_root(cubic);
    silex::Element cubic_check(cubic);
    assert(cubic_x.set_si(8));
    assert(cubic_root.set_si(7));
    sflint::fmpz_set_ui(exponent, 3);
    is_power = false;
    assert(cubic_x.is_power(is_power, cubic_root,
                            sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(cubic_root.equal_si(2));
    assert(cubic_check.pow_fmpz(cubic_root, sflint::FmpzConstRef(exponent)));
    assert(cubic_check.equal(cubic_x));

    silex::Element cubic_theta(cubic);
    silex::Element cubic_shift(cubic);
    silex::Element cubic_cube(cubic);
    assert(cubic_theta.gen());
    assert(cubic_shift.add_si(cubic_theta, 1));
    assert(cubic_cube.pow_fmpz(cubic_shift, sflint::FmpzConstRef(exponent)));
    assert(cubic_root.set_si(7));
    is_power = false;
    assert(cubic_cube.is_power(is_power, cubic_root,
                               sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(cubic_check.pow_fmpz(cubic_root, sflint::FmpzConstRef(exponent)));
    assert(cubic_check.equal(cubic_cube));

    assert(cubic_x.set_si(16));
    assert(cubic_root.set_si(7));
    is_power = true;
    assert(cubic_x.is_power(is_power, cubic_root,
                            sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(cubic_check.pow_fmpz(cubic_root, sflint::FmpzConstRef(exponent)));
    assert(cubic_check.equal(cubic_x));

    assert(cubic_x.set_si(4));
    sflint::fmpz_set_ui(exponent, 2);
    assert(cubic_x.is_power(is_power, cubic_root,
                            sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(cubic_root.equal_si(2));

    assert(cubic_x.set_si(4));
    assert(cubic_root.set_si(7));
    is_square = false;
    assert(cubic_x.is_square(is_square, cubic_root));
    assert(is_square);
    assert(cubic_root.equal_si(2));

    assert(cubic_x.set_si(2));
    assert(cubic_root.set_si(7));
    is_square = true;
    assert(cubic_x.is_square(is_square, cubic_root));
    assert(!is_square);
    assert(cubic_root.equal_si(7));

    assert(cubic_x.gen());
    assert(cubic_root.set_si(7));
    is_square = true;
    assert(cubic_x.is_square(is_square, cubic_root));
    assert(!is_square);
    assert(cubic_root.equal_si(7));

    sflint::fmpz_set_ui(exponent, 2);
    is_power = true;
    assert(cubic_x.is_power(is_power, cubic_root,
                            sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(cubic_root.equal_si(7));

    silex::NumberField full_residue_cubic =
        full_residue_degree_cubic_field();
    silex::Element full_residue_theta(full_residue_cubic);
    silex::Element full_residue_shift(full_residue_cubic);
    silex::Element full_residue_square(full_residue_cubic);
    silex::Element full_residue_root(full_residue_cubic);
    silex::Element full_residue_check(full_residue_cubic);
    assert(full_residue_theta.gen());
    assert(full_residue_shift.add_si(full_residue_theta, 2));
    assert(full_residue_square.multiply(full_residue_shift,
                                        full_residue_shift));
    assert(full_residue_root.set_si(7));
    is_square = false;
    assert(full_residue_square.is_square(is_square, full_residue_root));
    assert(is_square);
    assert(full_residue_check.multiply(full_residue_root,
                                       full_residue_root));
    assert(full_residue_check.equal(full_residue_square));

    assert(full_residue_root.set_si(7));
    sflint::fmpz_set_ui(exponent, 2);
    is_power = false;
    assert(full_residue_square.is_power(
            is_power, full_residue_root, sflint::FmpzConstRef(exponent)));
    assert(is_power);
    assert(full_residue_check.pow_fmpz(
            full_residue_root, sflint::FmpzConstRef(exponent)));
    assert(full_residue_check.equal(full_residue_square));

    // theta = 2^(1/3) is not a cube: N(theta) = 2 is not a rational cube.
    // The first good prime leaves it undecided after the lift; the pre-lift
    // residue disproof at a further prime now answers "not a power" (this
    // query used to fail), and the root stays untouched.
    sflint::fmpz_set_ui(exponent, 3);
    is_power = true;
    assert(cubic_x.is_power(is_power, cubic_root,
                            sflint::FmpzConstRef(exponent)));
    assert(!is_power);
    assert(cubic_root.equal_si(7));

    return 0;
}
