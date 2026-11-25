#include "class_group/relation_candidate_internal.hpp"
#include "order/order_internal.hpp"
#include "test_support.hpp"

#include <silex/element.hpp>
#include <silex/embedding.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/order.hpp>
#include <silex/order_element.hpp>

#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include <cstdio>
#include <vector>

namespace {
namespace sflint = silex::flint;
namespace relation_search = silex::detail::relation_search;

int failures = 0;

void check(bool condition, const char* what) noexcept {
    if (!condition) {
        std::fprintf(stderr, "t-norm-prefilter: %s\n", what);
        ++failures;
    }
}

ulong next_random(ulong& state) noexcept {
    state = state * UWORD(6364136223846793005) + UWORD(1442695040888963407);
    return state >> 11;
}

std::vector<ulong> primes_below(ulong bound) noexcept {
    std::vector<ulong> primes;
    for (ulong p = 2; p < bound; ++p) {
        if (n_is_prime(p)) {
            primes.push_back(p);
        }
    }
    return primes;
}

void set_product(sflint::Fmpz& out, const std::vector<ulong>& primes) noexcept {
    fmpz_one(out.raw());
    for (ulong p : primes) {
        fmpz_mul_ui(out.raw(), out.raw(), p);
    }
}

// Reference: divide out every listed prime by trial division.
void reference_strip(sflint::Fmpz& out,
                     const fmpz_t n,
                     const std::vector<ulong>& primes) noexcept {
    fmpz_abs(out.raw(), n);
    for (ulong p : primes) {
        while (!fmpz_is_zero(out.raw()) && fmpz_divisible_si(out.raw(), p)) {
            fmpz_divexact_ui(out.raw(), out.raw(), p);
        }
    }
}

// Reference: the strip loop the screen ran before word arithmetic, on fmpz
// throughout: g = gcd(product, n), then n /= g and g = gcd(g, n) until
// g = 1.
void reference_old_loop(sflint::Fmpz& out,
                        const fmpz_t n,
                        const sflint::Fmpz& product) noexcept {
    sflint::Fmpz gcd;
    fmpz_abs(out.raw(), n);
    fmpz_gcd(gcd.raw(), product.raw(), out.raw());
    while (!fmpz_is_one(gcd.raw())) {
        fmpz_divexact(out.raw(), out.raw(), gcd.raw());
        fmpz_gcd(gcd.raw(), gcd.raw(), out.raw());
    }
}

// Reference: the screen as it ran before word arithmetic, on the integer
// norm n.
bool reference_screen(const relation_search::NormPrefilter& prefilter,
                      const fmpz_t n) noexcept {
    if (fmpz_is_zero(n) || fmpz_is_pm1(n)) {
        return true;
    }
    sflint::Fmpz remainder;
    reference_old_loop(remainder, n, prefilter.rational_prime_product);
    if (fmpz_is_one(remainder.raw())) {
        return true;
    }
    return prefilter.allow_large_prime &&
           fmpz_cmp(remainder.raw(), prefilter.large_prime_norm_bound.raw()) <=
                   0 &&
           fmpz_is_prime(remainder.raw());
}

// Both strip forms agree with trial division and with the old loop on
// |n| >= 1; the word form is checked whenever |n| fits a word.
void check_strip(const fmpz_t n,
                 const sflint::Fmpz& product,
                 const std::vector<ulong>& primes,
                 const char* what) noexcept {
    if (fmpz_is_zero(n)) {
        return;
    }
    sflint::Fmpz expected;
    reference_strip(expected, n, primes);
    sflint::Fmpz old_loop;
    reference_old_loop(old_loop, n, product);
    check(fmpz_equal(old_loop.raw(), expected.raw()) != 0, what);

    sflint::Fmpz remainder;
    sflint::Fmpz gcd;
    fmpz_abs(remainder.raw(), n);
    relation_search::strip_factor_base_primes(
            sflint::FmpzRef(remainder), sflint::FmpzRef(gcd),
            sflint::FmpzConstRef(product));
    check(fmpz_equal(remainder.raw(), expected.raw()) != 0, what);

    if (fmpz_abs_fits_ui(n)) {
        sflint::Fmpz abs_n;
        fmpz_abs(abs_n.raw(), n);
        const ulong word = relation_search::strip_factor_base_primes_word(
                fmpz_get_ui(abs_n.raw()), sflint::FmpzConstRef(product));
        check(fmpz_cmp_ui(expected.raw(), word) == 0, what);
    }
}

// Runs the screen on the integer norm n (both signs) and checks the result.
void check_screen(relation_search::NormPrefilter& prefilter,
                  const std::vector<ulong>& primes,
                  const fmpz_t n,
                  bool expected,
                  const char* what) noexcept {
    for (int sign = 0; sign < 2; ++sign) {
        sflint::Fmpz signed_n;
        fmpz_set(signed_n.raw(), n);
        if (sign == 1) {
            fmpz_neg(signed_n.raw(), signed_n.raw());
        }
        fmpq_set_fmpz(prefilter.norm_scratch.raw(), signed_n.raw());
        const slong rejected_before = prefilter.rejected_count;
        bool accepts = !expected;
        check(relation_search::norm_prefilter_accepts_current_norm(
                      accepts, prefilter, nullptr),
              what);
        check(accepts == expected, what);
        check(accepts == reference_screen(prefilter, signed_n.raw()), what);
        check(prefilter.rejected_count ==
                      rejected_before + (expected ? 0 : 1),
              what);
        check_strip(signed_n.raw(), prefilter.rational_prime_product, primes,
                    what);
    }
}

void set_power(sflint::Fmpz& out, ulong base, ulong exponent) noexcept {
    fmpz_set_ui(out.raw(), base);
    fmpz_pow_ui(out.raw(), out.raw(), exponent);
}

int test_screen_at_word_boundary() noexcept {
    const int before = failures;
    // The product of the primes below 100 already spans two limbs.
    const std::vector<ulong> primes = primes_below(100);
    relation_search::NormPrefilter prefilter;
    set_product(prefilter.rational_prime_product, primes);
    fmpz_set_ui(prefilter.large_prime_norm_bound.raw(), 100 * 100);
    prefilter.valid = true;

    sflint::Fmpz n;
    sflint::Fmpz two_63;
    set_power(two_63, 2, 63);
    sflint::Fmpz two_64;
    set_power(two_64, 2, 64);

    fmpz_zero(n.raw());
    check_screen(prefilter, primes, n.raw(), true, "zero norm");
    fmpz_one(n.raw());
    check_screen(prefilter, primes, n.raw(), true, "norm +-1");
    fmpz_set_ui(n.raw(), 2);
    check_screen(prefilter, primes, n.raw(), true, "norm +-2");
    fmpz_set_ui(n.raw(), 97);
    check_screen(prefilter, primes, n.raw(), true, "norm +-97");
    fmpz_set_ui(n.raw(), 101);
    check_screen(prefilter, primes, n.raw(), false, "norm +-101");

    // 2^63 - 1 = 7^2 * 73 * 127 * 337 * 92737 * 649657: the largest word
    // norm, with a repeated prime and primes outside the base.
    fmpz_sub_ui(n.raw(), two_63.raw(), 1);
    check(fmpz_bits(n.raw()) == 63, "2^63 - 1 has 63 bits");
    check_screen(prefilter, primes, n.raw(), false, "norm 2^63 - 1");
    // 2^63 is the first norm on the fmpz path.
    check_screen(prefilter, primes, two_63.raw(), true, "norm 2^63");
    // 2^63 + 1 = 3^3 * 19 * 43 * 5419 * 77158673929.
    fmpz_add_ui(n.raw(), two_63.raw(), 1);
    check_screen(prefilter, primes, n.raw(), false, "norm 2^63 + 1");
    // 2^64 - 1 = 3 * 5 * 17 * 257 * 641 * 65537 * 6700417.
    fmpz_sub_ui(n.raw(), two_64.raw(), 1);
    check_screen(prefilter, primes, n.raw(), false, "norm 2^64 - 1");
    check_screen(prefilter, primes, two_64.raw(), true, "norm 2^64");
    fmpz_add_ui(n.raw(), two_64.raw(), 1);
    check_screen(prefilter, primes, n.raw(), false, "norm 2^64 + 1");

    // Smooth prime powers on either side of the cutoff.
    set_power(n, 3, 39);
    check(fmpz_bits(n.raw()) < 64, "3^39 is below 2^63");
    check_screen(prefilter, primes, n.raw(), true, "norm 3^39");
    set_power(n, 3, 40);
    check(fmpz_bits(n.raw()) == 64, "3^40 is above 2^63");
    check_screen(prefilter, primes, n.raw(), true, "norm 3^40");
    set_power(n, 97, 9);
    check_screen(prefilter, primes, n.raw(), true, "norm 97^9");
    set_power(n, 97, 10);
    check_screen(prefilter, primes, n.raw(), true, "norm 97^10");
    set_power(n, 2, 127);
    check_screen(prefilter, primes, n.raw(), true, "norm 2^127");

    // Repeated factor-base primes with one prime outside the base, below
    // and above the cutoff: rejected without a large prime ...
    fmpz_set_ui(n.raw(), UWORD(2) * 2 * 2 * 2 * 2 * 3 * 3 * 3 * 3 * 101);
    check_screen(prefilter, primes, n.raw(), false, "2^5 3^4 101");
    set_power(n, 2, 56);
    fmpz_mul_ui(n.raw(), n.raw(), 101);
    check(fmpz_bits(n.raw()) == 63, "2^56 * 101 has 63 bits");
    check_screen(prefilter, primes, n.raw(), false, "2^56 101");
    set_power(n, 2, 57);
    fmpz_mul_ui(n.raw(), n.raw(), 101);
    check(fmpz_bits(n.raw()) == 64, "2^57 * 101 has 64 bits");
    check_screen(prefilter, primes, n.raw(), false, "2^57 101");

    // ... and accepted with one, while two outside primes stay rejected.
    prefilter.allow_large_prime = true;
    fmpz_set_ui(n.raw(), UWORD(2) * 2 * 2 * 2 * 2 * 3 * 3 * 3 * 3 * 101);
    check_screen(prefilter, primes, n.raw(), true, "2^5 3^4 101 large");
    set_power(n, 2, 56);
    fmpz_mul_ui(n.raw(), n.raw(), 101);
    check_screen(prefilter, primes, n.raw(), true, "2^56 101 large");
    set_power(n, 2, 57);
    fmpz_mul_ui(n.raw(), n.raw(), 101);
    check_screen(prefilter, primes, n.raw(), true, "2^57 101 large");
    fmpz_set_ui(n.raw(), UWORD(2) * 2 * 2 * 2 * 2 * 101 * 103);
    check_screen(prefilter, primes, n.raw(), false, "2^5 101 103 large");
    // A prime above the large-prime bound 100^2.
    fmpz_set_ui(n.raw(), UWORD(2) * 3 * 10007);
    check_screen(prefilter, primes, n.raw(), false, "6 * 10007 large");
    fmpz_sub_ui(n.raw(), two_63.raw(), 1);
    check_screen(prefilter, primes, n.raw(), false, "2^63 - 1 large");
    prefilter.allow_large_prime = false;

    // A non-integral norm is not screened.
    fmpq_set_si(prefilter.norm_scratch.raw(), 101, 3);
    bool accepts = false;
    check(relation_search::norm_prefilter_accepts_current_norm(
                  accepts, prefilter, nullptr),
          "non-integral norm");
    check(accepts, "non-integral norm accepted");
    return failures == before ? 0 : 1;
}

// Random norms built from primes inside and outside the base, with
// repeats, plus arbitrary words: both strip forms match trial division.
int test_strip_forms_match_trial_division() noexcept {
    const int before = failures;
    const std::vector<ulong> small_primes = primes_below(100);
    const std::vector<ulong> large_primes = primes_below(2000);
    const std::vector<ulong> pool = primes_below(3000);
    sflint::Fmpz small_product;
    sflint::Fmpz large_product;
    sflint::Fmpz word_product;
    set_product(small_product, small_primes);
    set_product(large_product, large_primes);
    const std::vector<ulong> word_primes = {2, 3, 5, 7, 11, 13};
    set_product(word_product, word_primes);
    const std::vector<ulong> no_primes;
    sflint::Fmpz one_product;
    fmpz_one(one_product.raw());

    ulong state = 915;
    sflint::Fmpz n;
    for (int i = 0; i < 20000; ++i) {
        const ulong kind = next_random(state) % 3;
        if (kind == 0) {
            fmpz_set_ui(n.raw(), (next_random(state) << 11) |
                                         (next_random(state) % 2048));
        } else {
            const ulong target_bits = 1 + next_random(state) % 80;
            fmpz_one(n.raw());
            while (fmpz_bits(n.raw()) < target_bits) {
                const ulong p = kind == 1
                                        ? small_primes[next_random(state) %
                                                       small_primes.size()]
                                        : pool[next_random(state) %
                                               pool.size()];
                const ulong e = 1 + next_random(state) % 4;
                for (ulong j = 0; j < e; ++j) {
                    fmpz_mul_ui(n.raw(), n.raw(), p);
                }
            }
        }
        check_strip(n.raw(), small_product, small_primes, "random small");
        check_strip(n.raw(), large_product, large_primes, "random large");
        check_strip(n.raw(), word_product, word_primes, "random word");
        check_strip(n.raw(), one_product, no_primes, "random empty");
    }
    return failures == before ? 0 : 1;
}

// Norms whose factor-base part carries high prime powers, so the word
// strip takes several squaring and descending steps per round, with primes
// of unequal exponents in one gcd so it takes several rounds.  They start
// on the word path (below 2^63), on the fmpz path with a word tail, and at
// the word-size limits.
int test_screen_with_high_prime_powers() noexcept {
    const int before = failures;
    const std::vector<ulong> primes = primes_below(100);
    relation_search::NormPrefilter prefilter;
    set_product(prefilter.rational_prime_product, primes);
    fmpz_set_ui(prefilter.large_prime_norm_bound.raw(), 100 * 100);
    prefilter.valid = true;

    struct Factor {
        ulong prime;
        ulong exponent;
    };
    struct Case {
        Factor factors[4];
        const char* what;
    };
    const Case cases[] = {
            {{{2, 62}, {1, 0}, {1, 0}, {1, 0}}, "2^62"},
            {{{2, 63}, {1, 0}, {1, 0}, {1, 0}}, "2^63"},
            {{{2, 61}, {101, 0}, {1, 0}, {1, 0}}, "2^61"},
            {{{3, 39}, {1, 0}, {1, 0}, {1, 0}}, "3^39"},
            {{{2, 31}, {3, 15}, {1, 0}, {1, 0}}, "2^31 3^15"},
            {{{2, 1}, {3, 37}, {1, 0}, {1, 0}}, "2 3^37"},
            {{{2, 15}, {3, 7}, {5, 3}, {7, 1}}, "2^15 3^7 5^3 7"},
            {{{2, 31}, {97, 3}, {101, 1}, {1, 0}}, "2^31 97^3 101"},
            {{{5, 14}, {7, 13}, {101, 1}, {1, 0}}, "5^14 7^13 101"},
            {{{3, 14}, {97, 1}, {101, 2}, {1, 0}}, "3^14 97 101^2"},
            {{{2, 100}, {3, 20}, {1, 0}, {1, 0}}, "2^100 3^20"},
            {{{2, 14}, {3, 15}, {5, 40}, {1, 0}}, "2^14 3^15 5^40"},
            {{{7, 40}, {11, 9}, {101, 1}, {1, 0}}, "7^40 11^9 101"},
            {{{97, 15}, {89, 14}, {2, 7}, {1, 0}}, "97^15 89^14 2^7"},
            {{{2, 60}, {3, 2}, {1, 0}, {1, 0}}, "2^60 3^2"},
            {{{2, 59}, {3, 3}, {1, 0}, {1, 0}}, "2^59 3^3"},
            {{{2, 64}, {1, 0}, {1, 0}, {1, 0}}, "2^64"},
            {{{3, 40}, {101, 1}, {1, 0}, {1, 0}}, "3^40 101"},
            {{{61, 10}, {1, 0}, {1, 0}, {1, 0}}, "61^10"},
            {{{61, 11}, {1, 0}, {1, 0}, {1, 0}}, "61^11"},
    };
    sflint::Fmpz n;
    sflint::Fmpz power;
    for (const Case& c : cases) {
        bool smooth = true;
        fmpz_one(n.raw());
        for (const Factor& factor : c.factors) {
            set_power(power, factor.prime, factor.exponent);
            fmpz_mul(n.raw(), n.raw(), power.raw());
            if (factor.exponent != 0 && factor.prime > 100) {
                smooth = false;
            }
        }
        check_screen(prefilter, primes, n.raw(), smooth, c.what);
        // With one large prime 101 (or 101^2 > bound) allowed.
        prefilter.allow_large_prime = true;
        check_screen(prefilter, primes, n.raw(),
                     reference_screen(prefilter, n.raw()), c.what);
        prefilter.allow_large_prime = false;
    }
    return failures == before ? 0 : 1;
}

// Random norms from a few base primes with exponents up to 40, times an
// optional outside prime, around and across the word cutoffs: the screen
// and both strip forms match the old loop.
int test_random_high_powers_match_old_loop() noexcept {
    const int before = failures;
    const std::vector<ulong> primes = primes_below(100);
    const std::vector<ulong> outside = {101, 103, 9973, 65537, 4294967311};
    relation_search::NormPrefilter prefilter;
    set_product(prefilter.rational_prime_product, primes);
    fmpz_set_ui(prefilter.large_prime_norm_bound.raw(), 100 * 100);
    prefilter.valid = true;

    ulong state = 942;
    sflint::Fmpz n;
    for (int i = 0; i < 20000; ++i) {
        const ulong target_bits = 2 + next_random(state) % 130;
        const ulong distinct = 1 + next_random(state) % 4;
        fmpz_one(n.raw());
        if (next_random(state) % 2 == 0) {
            fmpz_set_ui(n.raw(),
                        outside[next_random(state) % 5]);
        }
        for (ulong k = 0; fmpz_bits(n.raw()) < target_bits; ++k) {
            const ulong p = primes[next_random(state) %
                                   (k < distinct ? primes.size() : 4)];
            const ulong e = 1 + next_random(state) % 40;
            for (ulong j = 0; j < e && fmpz_bits(n.raw()) < target_bits;
                 ++j) {
                fmpz_mul_ui(n.raw(), n.raw(), p);
            }
        }
        prefilter.allow_large_prime = next_random(state) % 2 == 0;
        check_screen(prefilter, primes, n.raw(),
                     reference_screen(prefilter, n.raw()), "random powers");
    }
    prefilter.allow_large_prime = false;
    return failures == before ? 0 : 1;
}

// The degree-8 field of x^8 + 129 x^5 - 201 x^2 + 6 x + 3 (Eisenstein at 3,
// so irreducible; 8-bit coefficients), or of `polynomial` when given.
silex::NumberField field_from_coefficients(const slong* coefficients,
                                           slong length) noexcept {
    sflint::FmpzPoly polynomial;
    for (slong i = 0; i < length; ++i) {
        fmpz_poly_set_coeff_si(polynomial.raw(), i, coefficients[i]);
    }
    return silex::test::field_by_polynomial(
            sflint::FmpzPolyConstRef(polynomial));
}

constexpr slong kArbFieldCoefficients[] = {3, 6, -201, 0, 0, 129, 0, 0, 1};

// Z[theta] of `field` with the basis 1, theta + 1, theta^2 + theta, ...,
// so order coordinates are not power-basis coefficients.
silex::Order shifted_equation_order(const silex::NumberField& field) noexcept {
    const slong n = field.degree();
    sflint::FmpqMat basis(n, n);
    for (slong i = 0; i < n; ++i) {
        fmpq_one(fmpq_mat_entry(basis.raw(), i, i));
        if (i > 0) {
            fmpq_one(fmpq_mat_entry(basis.raw(), i, i - 1));
        }
    }
    silex::Order order(field);
    const bool ok = order.set_basis(sflint::FmpqMatConstRef(basis));
    check(ok, "shifted equation order basis");
    return order;
}

bool cache_minkowski_rows(const silex::Order& order, slong precision) noexcept {
    sflint::ArbMat rows(order.degree(), order.degree());
    return silex::detail::order_minkowski_embedding_rows(
            sflint::ArbMatRef(rows), order, precision);
}

void random_coordinates(sflint::FmpzMat& coordinates,
                        ulong& state,
                        ulong magnitude) noexcept {
    for (slong i = 0; i < fmpz_mat_ncols(coordinates.raw()); ++i) {
        const slong value = static_cast<slong>(
                next_random(state) % (2 * magnitude + 1)) -
                static_cast<slong>(magnitude);
        fmpz_set_si(fmpz_mat_entry(coordinates.raw(), 0, i), value);
    }
}

bool exact_norm(sflint::Fmpq& out,
                const silex::Order& order,
                const sflint::FmpzMat& coordinates) noexcept {
    silex::OrderElement element(order);
    silex::Element alpha(*order.parent());
    return element.set_coordinates(sflint::FmpzMatConstRef(coordinates)) &&
           element.get_element(alpha) && alpha.norm(sflint::FmpqRef(out));
}

void enable_arb_route(relation_search::NormPrefilter& prefilter,
                      const silex::Order& order) noexcept {
    prefilter.valid = true;
    prefilter.use_arb_coordinate_norm =
            relation_search::norm_prefilter_prefers_arb_norm(order);
    prefilter.arb_norm.source = nullptr;
    prefilter.arb_norm.source_precision = 0;
}

// Above the cost threshold the certified Arb route gives the exact norm.
int test_arb_norm_matches_exact_norm() noexcept {
    const int before = failures;
    const silex::NumberField field =
            field_from_coefficients(kArbFieldCoefficients, 9);
    const silex::Order order = shifted_equation_order(field);
    check(relation_search::norm_prefilter_prefers_arb_norm(order),
          "degree 8, 8-bit polynomial takes the Arb route");
    check(cache_minkowski_rows(order, 128), "Minkowski rows cached");

    relation_search::NormPrefilter prefilter;
    enable_arb_route(prefilter, order);
    sflint::FmpzMat coordinates(1, order.degree());
    sflint::Fmpq expected;
    sflint::Fmpz one;
    fmpz_one(one.raw());
    ulong state = 0x5eed1121;
    slong handled_count = 0;
    slong small_handled_count = 0;
    for (int trial = 0; trial < 200; ++trial) {
        random_coordinates(coordinates, state, trial < 100 ? 20 : 2000);
        bool handled = false;
        relation_search::norm_prefilter_arb_coordinate_norm(
                handled, prefilter, order,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpzConstRef(one), nullptr);
        if (!handled) {
            continue;
        }
        ++handled_count;
        if (trial < 100) {
            ++small_handled_count;
        }
        check(exact_norm(expected, order, coordinates), "exact norm");
        check(fmpq_equal(prefilter.norm_scratch.raw(), expected.raw()) != 0,
              "Arb norm equals the exact norm");
    }
    // Coordinates up to 20 give norms well inside the 128-bit working
    // precision; up to 2000 most norms have about 240 bits and their
    // enclosures are left to the exact norm.
    check(small_handled_count == 100,
          "Arb route certifies every small-coordinate norm");
    check(handled_count > small_handled_count,
          "Arb route certifies some large-coordinate norms");

    // A zero candidate has norm 0.
    fmpz_mat_zero(coordinates.raw());
    bool handled = false;
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, order, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(one), nullptr);
    check(handled && fmpq_is_zero(prefilter.norm_scratch.raw()) != 0,
          "Arb norm of zero");

    // A denominator other than one takes the exact path.
    random_coordinates(coordinates, state, 20);
    sflint::Fmpz two;
    fmpz_set_ui(two.raw(), 2);
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, order, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(two), nullptr);
    check(!handled, "den != 1 falls back to the exact norm");
    return failures == before ? 0 : 1;
}

// One prefilter reused across a rebuild of the order's cached rows at a
// higher precision recopies them (the copy is keyed on the source rows and
// their precision) and still gives the exact norm.
int test_copy_refreshes_after_row_rebuild() noexcept {
    const int before = failures;
    const silex::NumberField field =
            field_from_coefficients(kArbFieldCoefficients, 9);
    const silex::Order order = shifted_equation_order(field);
    check(cache_minkowski_rows(order, 128), "Minkowski rows cached at 128");
    relation_search::NormPrefilter prefilter;
    enable_arb_route(prefilter, order);
    sflint::FmpzMat coordinates(1, order.degree());
    sflint::Fmpq expected;
    sflint::Fmpz one;
    fmpz_one(one.raw());
    ulong state = 0x5eed1122;
    random_coordinates(coordinates, state, 20);
    bool handled = false;
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, order, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(one), nullptr);
    check(handled, "route handles the candidate at 128 bits");
    const slong first_precision = prefilter.arb_norm.source_precision;
    check(cache_minkowski_rows(order, 512), "Minkowski rows rebuilt at 512");
    random_coordinates(coordinates, state, 20);
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, order, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(one), nullptr);
    check(handled, "route handles the candidate after the rebuild");
    check(prefilter.arb_norm.source_precision > first_precision,
          "copy refreshed to the higher source precision");
    check(exact_norm(expected, order, coordinates), "exact norm");
    check(fmpq_equal(prefilter.norm_scratch.raw(), expected.raw()) != 0,
          "norm after the rebuild equals the exact norm");
    return failures == before ? 0 : 1;
}

// An enclosure holding more than one integer is not accepted: the route
// leaves the norm unset and the caller computes it exactly.
int test_ambiguous_enclosure_falls_back() noexcept {
    const int before = failures;
    const silex::NumberField field =
            field_from_coefficients(kArbFieldCoefficients, 9);
    const silex::Order order = shifted_equation_order(field);
    check(cache_minkowski_rows(order, 128), "Minkowski rows cached");
    const slong n = order.degree();
    sflint::FmpzMat coordinates(1, n);
    ulong state = 0xa5b1;
    random_coordinates(coordinates, state, 20);
    sflint::Fmpq expected;
    check(exact_norm(expected, order, coordinates), "exact norm");

    slong precision = 0;
    const sflint::ArbMat* cached =
            silex::detail::OrderAccess::cached_minkowski_embedding_rows(
                    precision, order);
    check(cached != nullptr && precision == 128, "cached rows read");
    if (cached == nullptr) {
        return 1;
    }
    const silex::EmbeddingContext* embeddings =
            silex::detail::OrderAccess::minkowski_embedding_context(order);
    check(embeddings != nullptr, "embedding context read");
    if (embeddings == nullptr) {
        return 1;
    }
    const silex::Signature signature = embeddings->signature();
    check(signature.r1() > 0 && signature.r2() > 0,
          "test field has real and complex places");
    relation_search::ArbCoordinateNorm scratch;
    sflint::Fmpz norm;
    bool unique = false;
    relation_search::weighted_rows_unique_integral_norm(
            unique, sflint::FmpzRef(norm), scratch,
            sflint::ArbMatConstRef(*cached), signature.r1(), signature.r2(),
            sflint::FmpzMatConstRef(coordinates), 128);
    check(unique && fmpz_equal(norm.raw(), fmpq_numref(expected.raw())) != 0,
          "tight rows give the exact norm");

    // Widen every entry: the enclosure then holds several integers.
    sflint::ArbMat wide(n, n);
    arb_mat_set(wide.raw(), cached->raw());
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            arb_add_error_2exp_si(arb_mat_entry(wide.raw(), i, j), -4);
        }
    }
    fmpz_set_si(norm.raw(), -12345);
    relation_search::weighted_rows_unique_integral_norm(
            unique, sflint::FmpzRef(norm), scratch,
            sflint::ArbMatConstRef(wide), signature.r1(), signature.r2(),
            sflint::FmpzMatConstRef(coordinates), 128);
    check(!unique && fmpz_equal_si(norm.raw(), -12345) != 0,
          "ambiguous enclosure is rejected and leaves the output");

    // Through the prefilter: rows cached at 16 bits only cannot pin a
    // large norm down, so the route hands the candidate back.
    const silex::Order coarse = shifted_equation_order(field);
    check(cache_minkowski_rows(coarse, 16), "coarse Minkowski rows cached");
    relation_search::NormPrefilter prefilter;
    enable_arb_route(prefilter, coarse);
    random_coordinates(coordinates, state, 1000000);
    fmpq_set_si(prefilter.norm_scratch.raw(), 7, 1);
    sflint::Fmpz one;
    fmpz_one(one.raw());
    bool handled = true;
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, coarse, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(one), nullptr);
    check(!handled && fmpq_equal_si(prefilter.norm_scratch.raw(), 7) != 0,
          "coarse rows fall back to the exact norm");

    // An order without cached rows also falls back; no rows are built.
    const silex::Order uncached = shifted_equation_order(field);
    enable_arb_route(prefilter, uncached);
    relation_search::norm_prefilter_arb_coordinate_norm(
            handled, prefilter, uncached,
            sflint::FmpzMatConstRef(coordinates), sflint::FmpzConstRef(one),
            nullptr);
    check(!handled, "no cached rows falls back to the exact norm");
    check(silex::detail::OrderAccess::cached_minkowski_embedding_rows(
                  precision, uncached) == nullptr,
          "the route builds no rows");
    return failures == before ? 0 : 1;
}

// Below the cost threshold (degree < 8, or every coefficient below 8 bits)
// the route stays off and the exact norm is used.
int test_below_threshold_takes_exact_norm() noexcept {
    const int before = failures;
    constexpr slong sparse[] = {-5, 0, 0, 0, 0, 0, 0, 0, 1};
    constexpr slong small_degree[] = {3, 6, -201, 0, 0, 129, 1};
    constexpr slong seven_bits[] = {3, 6, -105, 0, 0, 123, 0, 0, 1};
    const slong* polynomials[] = {sparse, small_degree, seven_bits};
    const slong lengths[] = {9, 7, 9};
    for (int k = 0; k < 3; ++k) {
        const silex::NumberField field =
                field_from_coefficients(polynomials[k], lengths[k]);
        const silex::Order order = shifted_equation_order(field);
        check(!relation_search::norm_prefilter_prefers_arb_norm(order),
              "below the threshold the Arb route is off");
        check(cache_minkowski_rows(order, 128), "Minkowski rows cached");
        relation_search::NormPrefilter prefilter;
        enable_arb_route(prefilter, order);
        sflint::FmpzMat coordinates(1, order.degree());
        ulong state = 0x7e57 + static_cast<ulong>(k);
        random_coordinates(coordinates, state, 20);
        sflint::Fmpz one;
        fmpz_one(one.raw());
        bool handled = true;
        relation_search::norm_prefilter_arb_coordinate_norm(
                handled, prefilter, order,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpzConstRef(one), nullptr);
        check(!handled, "below the threshold the exact norm is used");
    }
    return failures == before ? 0 : 1;
}

// The order-basis coordinate norm on orders that are not the equation
// order: maximal orders of Q(sqrt 5) (basis denominator 2), of
// x^3 - 12 x^2 - 15 x - 1 (index 27) and of x^4 - 5 (index 4), and the
// shifted equation order of the degree-8 field.  The norm equals
// Element::norm and the element equals the converted coordinates.
int test_order_basis_norm_matches_exact_norm() noexcept {
    const int before = failures;
    constexpr slong quadratic[] = {-5, 0, 1};
    constexpr slong cubic[] = {-1, -15, -12, 1};
    constexpr slong quartic[] = {-5, 0, 0, 0, 1};
    const slong* polynomials[] = {quadratic, cubic, quartic,
                                  kArbFieldCoefficients};
    const slong lengths[] = {3, 4, 5, 9};
    sflint::Fmpz one;
    fmpz_one(one.raw());
    for (int k = 0; k < 4; ++k) {
        const silex::NumberField field =
                field_from_coefficients(polynomials[k], lengths[k]);
        silex::Order order(field);
        if (k < 3) {
            check(order.maximal_order(silex::test::equation_order(field)),
                  "maximal order");
        } else {
            order = shifted_equation_order(field);
        }
        check(order.is_defined() && !order.is_equation_order(),
              "order is not the equation order");
        relation_search::NormPrefilter prefilter;
        prefilter.valid = true;
        check(relation_search::norm_prefilter_enable_order_basis_norm(
                      prefilter, order),
              "order-basis norm enabled");
        check(k == 3 || fmpz_cmp_ui(prefilter.order_basis_denominator.raw(),
                                    1) > 0,
              "maximal order basis has a denominator");
        sflint::FmpzMat coordinates(1, order.degree());
        sflint::Fmpq expected;
        silex::Element alpha(field);
        silex::Element converted(field);
        ulong state = 0x0b5e + static_cast<ulong>(k);
        for (int trial = 0; trial < 201; ++trial) {
            if (trial == 200) {
                fmpz_mat_zero(coordinates.raw());
            } else {
                random_coordinates(coordinates, state,
                                   trial < 100 ? 20 : 2000);
            }
            bool handled = false;
            relation_search::norm_prefilter_order_basis_norm(
                    handled, prefilter, sflint::FmpzMatConstRef(coordinates),
                    sflint::FmpzConstRef(one), nullptr);
            check(handled, "order-basis norm handled");
            check(exact_norm(expected, order, coordinates), "exact norm");
            check(fmpq_equal(prefilter.norm_scratch.raw(), expected.raw()) !=
                          0,
                  "order-basis norm equals the exact norm");
            silex::OrderElement element(order);
            check(element.set_coordinates(
                          sflint::FmpzMatConstRef(coordinates)) &&
                          element.get_element(converted),
                  "coordinates converted");
            check(relation_search::element_from_order_basis_polynomial(
                          alpha, prefilter) &&
                          alpha.equal(converted),
                  "order-basis element equals the converted coordinates");
        }
        // A denominator other than one takes the exact path.
        sflint::Fmpz two;
        fmpz_set_ui(two.raw(), 2);
        bool handled = true;
        relation_search::norm_prefilter_order_basis_norm(
                handled, prefilter, sflint::FmpzMatConstRef(coordinates),
                sflint::FmpzConstRef(two), nullptr);
        check(!handled, "den != 1 falls back to the exact norm");
    }
    return failures == before ? 0 : 1;
}

// A defining polynomial that is not monic makes the enable step fail: the
// flag stays false and the norm is not handled (the exact norm runs).
int test_order_basis_norm_non_monic_field_not_handled() noexcept {
    const int before = failures;
    constexpr slong non_monic[] = {-5, 0, 2};
    const silex::NumberField field = field_from_coefficients(non_monic, 3);
    // Z[2 theta] = Z[sqrt 10] is an order of the field (theta^2 = 5/2).
    sflint::FmpqMat basis(2, 2);
    fmpq_one(fmpq_mat_entry(basis.raw(), 0, 0));
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 1), 2, 1);
    silex::Order order(field);
    check(order.set_basis(sflint::FmpqMatConstRef(basis)), "order basis");
    relation_search::NormPrefilter prefilter;
    prefilter.valid = true;
    check(!relation_search::norm_prefilter_enable_order_basis_norm(prefilter,
                                                                   order),
          "enable fails for a non-monic defining polynomial");
    check(!prefilter.has_order_basis_norm_polynomial, "flag stays false");
    sflint::FmpzMat coordinates(1, order.degree());
    fmpz_set_si(fmpz_mat_entry(coordinates.raw(), 0, 0), 3);
    fmpz_set_si(fmpz_mat_entry(coordinates.raw(), 0, 1), 1);
    sflint::Fmpz one;
    fmpz_one(one.raw());
    bool handled = true;
    relation_search::norm_prefilter_order_basis_norm(
            handled, prefilter, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpzConstRef(one), nullptr);
    check(!handled, "non-monic field is not handled");
    return failures == before ? 0 : 1;
}

// The coordinate-only scalar test of try_coordinate_candidate_den on orders
// other than the equation order (coordinates_are_scalar) agrees with the
// test it replaces there, element_is_scalar_rational on the element that
// OrderCoordinateElementConversion::set builds: on maximal orders, on an
// order with first basis element 1 + theta + ... (the shifted order), and
// on Z[sqrt 5] with basis 1 + sqrt 5, sqrt 5, whose first element is not 1.
// Rows include random ones, rational multiples of the coordinates of 1 (the
// scalars) and the zero row.  On the equation order the coordinates of 1
// are not set and the test declines.
int test_coordinate_scalar_matches_element_scalar() noexcept {
    const int before = failures;
    constexpr slong quadratic[] = {-5, 0, 1};
    constexpr slong cubic[] = {-1, -15, -12, 1};
    constexpr slong quartic[] = {-5, 0, 0, 0, 1};
    const slong* polynomials[] = {quadratic, cubic, quartic,
                                  kArbFieldCoefficients, quadratic};
    const slong lengths[] = {3, 4, 5, 9, 3};
    for (int k = 0; k < 5; ++k) {
        const silex::NumberField field =
                field_from_coefficients(polynomials[k], lengths[k]);
        silex::Order order(field);
        if (k < 3) {
            check(order.maximal_order(silex::test::equation_order(field)),
                  "maximal order");
        } else if (k == 3) {
            order = shifted_equation_order(field);
        } else {
            sflint::FmpqMat basis(2, 2);
            fmpq_one(fmpq_mat_entry(basis.raw(), 0, 0));
            fmpq_one(fmpq_mat_entry(basis.raw(), 0, 1));
            fmpq_one(fmpq_mat_entry(basis.raw(), 1, 1));
            check(order.set_basis(sflint::FmpqMatConstRef(basis)),
                  "Z[sqrt 5] basis 1 + sqrt 5, sqrt 5");
        }
        check(order.is_defined() && !order.is_equation_order(),
              "order is not the equation order");
        relation_search::OrderCoordinateElementConversion conversion;
        check(conversion.reset(order), "conversion reset");
        const slong n = order.degree();
        check(fmpz_mat_nrows(conversion.one_coordinates.raw()) == 1 &&
                      fmpz_mat_ncols(conversion.one_coordinates.raw()) == n,
              "coordinates of 1 set");
        sflint::FmpzMat coordinates(1, n);
        sflint::Fmpz den;
        silex::Element alpha(field);
        ulong state = 0x5ca1 + static_cast<ulong>(k);
        slong scalars = 0;
        for (int trial = 0; trial < 301; ++trial) {
            if (trial == 300) {
                fmpz_mat_zero(coordinates.raw());
            } else if (trial % 3 == 0) {
                // A rational multiple of the coordinates of 1.
                const slong m = static_cast<slong>(next_random(state) % 41) -
                                20;
                for (slong i = 0; i < n; ++i) {
                    fmpz_mul_si(fmpz_mat_entry(coordinates.raw(), 0, i),
                                fmpz_mat_entry(
                                        conversion.one_coordinates.raw(), 0,
                                        i),
                                m);
                }
            } else {
                random_coordinates(coordinates, state,
                                   trial % 3 == 1 ? 2 : 20);
            }
            fmpz_set_ui(den.raw(), 1 + next_random(state) % 3);
            bool coordinate_scalar = true;
            check(conversion.coordinates_are_scalar(
                          coordinate_scalar,
                          sflint::FmpzMatConstRef(coordinates)),
                  "coordinate scalar test decides");
            sflint::FmpzMat wrong_shape(1, n + 1);
            bool wrong_scalar = true;
            check(!conversion.coordinates_are_scalar(
                          wrong_scalar,
                          sflint::FmpzMatConstRef(wrong_shape)) &&
                          !wrong_scalar,
                  "coordinate scalar test declines a wrong-shape row");
            bool element_scalar = false;
            check(conversion.set(alpha, sflint::FmpzMatConstRef(coordinates),
                                 sflint::FmpzConstRef(den)) &&
                          relation_search::element_is_scalar_rational(
                                  element_scalar, alpha),
                  "element scalar test");
            check(coordinate_scalar == element_scalar,
                  "coordinate scalar test matches the element test");
            scalars += element_scalar ? 1 : 0;
        }
        check(scalars >= 101, "scalar rows are exercised");
    }
    const silex::NumberField field = field_from_coefficients(quadratic, 3);
    const silex::Order equation = silex::test::equation_order(field);
    relation_search::OrderCoordinateElementConversion conversion;
    check(conversion.reset(equation), "equation-order conversion reset");
    sflint::FmpzMat coordinates(1, 2);
    bool scalar = true;
    check(!conversion.coordinates_are_scalar(
                  scalar, sflint::FmpzMatConstRef(coordinates)) &&
                  !scalar,
          "equation order leaves the coordinates of 1 unset");
    return failures == before ? 0 : 1;
}

}  // namespace

int main() {
    const int screen = test_screen_at_word_boundary();
    const int strip = test_strip_forms_match_trial_division();
    const int powers = test_screen_with_high_prime_powers();
    const int random_powers = test_random_high_powers_match_old_loop();
    const int arb_exact = test_arb_norm_matches_exact_norm();
    const int arb_ambiguous = test_ambiguous_enclosure_falls_back();
    const int arb_refresh = test_copy_refreshes_after_row_rebuild();
    const int arb_threshold = test_below_threshold_takes_exact_norm();
    const int order_basis = test_order_basis_norm_matches_exact_norm();
    const int non_monic = test_order_basis_norm_non_monic_field_not_handled();
    const int coordinate_scalar =
            test_coordinate_scalar_matches_element_scalar();
    return screen != 0 || strip != 0 || powers != 0 || random_powers != 0 ||
                           arb_exact != 0 || arb_ambiguous != 0 ||
                           arb_refresh != 0 || arb_threshold != 0 ||
                           order_basis != 0 || non_monic != 0 ||
                           coordinate_scalar != 0
                   ? 1
                   : 0;
}
