#include "class_group/relation_candidate_internal.hpp"

#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz.hpp>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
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

}  // namespace

int main() {
    const int screen = test_screen_at_word_boundary();
    const int strip = test_strip_forms_match_trial_division();
    const int powers = test_screen_with_high_prime_powers();
    const int random_powers = test_random_high_powers_match_old_loop();
    return screen != 0 || strip != 0 || powers != 0 || random_powers != 0
                   ? 1
                   : 0;
}
