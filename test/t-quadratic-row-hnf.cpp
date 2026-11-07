// Differential tests of the maximal imaginary quadratic witness row ideal:
// the HNF built from Hensel-lifted prime roots and CRT must equal the HNF the
// ideal power/product route builds, with the same norm and denominator.

#include "class_group/maximal_imaginary_quadratic_row_hnf_internal.hpp"
#include "factor_base/factor_base_internal.hpp"
#include "prime_ideal/prime_ideal_internal.hpp"
#include "test_hook_access.hpp"

#include <silex/element.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/qfb.hpp>
#include <silex/number_field.hpp>
#include <silex/order.hpp>
#include <silex/prime_ideal.hpp>

#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>

#include <cstdio>
#include <limits>

namespace {
namespace sflint = silex::flint;
namespace detail = silex::detail;

int failures = 0;

void check(bool condition, const char* message, slong index) noexcept {
    if (!condition) {
        std::fprintf(stderr, "FAIL [%ld]: %s\n", static_cast<long>(index),
                     message);
        ++failures;
    }
}

ulong next_random(ulong& state) noexcept {
    state = state * UWORD(6364136223846793005) + UWORD(1442695040888963407);
    return state >> 11;
}

struct Fixture {
    silex::NumberField field;
    silex::Order order;
    silex::FactorBase base;
};

// incomplete: the relation backend's own base (one prime per split block);
// otherwise every degree-one prime ideal of norm <= bound (both primes per
// split block; inert primes are left out, as the backend requires).
bool make_fixture(Fixture& fixture, slong radicand, slong bound,
                  bool incomplete) noexcept {
    sflint::Fmpz value;
    sflint::fmpz_set_si(sflint::FmpzRef(value), radicand);
    fixture.field = silex::NumberField::quadratic(sflint::FmpzConstRef(value));
    sflint::fmpz_one(sflint::FmpzRef(value));
    fixture.order = silex::Order::quadratic_order(
            fixture.field, sflint::FmpzConstRef(value));
    if (!fixture.order.is_defined() || !fixture.order.is_maximal() ||
        !fixture.base.define(fixture.order)) {
        return false;
    }
    sflint::fmpz_set_si(sflint::FmpzRef(value), bound);
    return incomplete
            ? detail::TestHookAccess::
                      build_maximal_imaginary_quadratic(
                              fixture.base, sflint::FmpzConstRef(value))
            : detail::FactorBaseBlockAccess::build_prime_ideal_norm_bounded(
                      fixture.base, sflint::FmpzConstRef(value), false, 0,
                      false, nullptr, nullptr);
}

// The same, on the maximal order of the field defined by x^2 + b x + c, whose
// order basis (1, omega) is not the power basis when the equation order has
// index above one (generic-kind fields).
bool make_family_fixture(Fixture& fixture, slong b, slong c, slong bound,
                         bool incomplete) noexcept {
    sflint::FmpzPoly polynomial;
    fmpz_poly_set_coeff_si(polynomial.raw(), 0, c);
    fmpz_poly_set_coeff_si(polynomial.raw(), 1, b);
    fmpz_poly_set_coeff_si(polynomial.raw(), 2, 1);
    fixture.field =
            silex::NumberField::by_polynomial(sflint::FmpzPolyConstRef(polynomial));
    if (!fixture.field.is_defined()) {
        return false;
    }
    silex::Order equation = silex::Order::equation_order(fixture.field);
    fixture.order = silex::Order(fixture.field);
    if (!fixture.order.maximal_order(equation) ||
        !fixture.base.define(fixture.order)) {
        return false;
    }
    sflint::Fmpz value;
    sflint::fmpz_set_si(sflint::FmpzRef(value), bound);
    return incomplete
            ? detail::TestHookAccess::
                      build_maximal_imaginary_quadratic(
                              fixture.base, sflint::FmpzConstRef(value))
            : detail::FactorBaseBlockAccess::build_prime_ideal_norm_bounded(
                      fixture.base, sflint::FmpzConstRef(value), false, 0,
                      false, nullptr, nullptr);
}

// Runs both routes on row and checks that they agree.  Returns false when
// either route failed (which is itself recorded as a failure).
bool routes_agree(const Fixture& fixture, const sflint::FmpzMat& row,
                  slong index) noexcept {
    sflint::FmpzMat binary_hnf(2, 2);
    sflint::FmpzMat ideal_hnf(2, 2);
    sflint::Fmpz binary_norm;
    sflint::Fmpz ideal_norm;
    sflint::Fmpz binary_denominator;
    sflint::Fmpz ideal_denominator;
    const bool ideal_ok = detail::maximal_imaginary_quadratic_row_hnf(
            ideal_hnf, ideal_norm, ideal_denominator, fixture.order,
            fixture.base, sflint::FmpzMatConstRef(row),
            detail::QuadraticRowHnfRoute::ideal_product);
    const bool binary_ok = detail::maximal_imaginary_quadratic_row_hnf(
            binary_hnf, binary_norm, binary_denominator, fixture.order,
            fixture.base, sflint::FmpzMatConstRef(row),
            detail::QuadraticRowHnfRoute::binary_form);
    check(ideal_ok, "ideal-product route failed", index);
    check(binary_ok, "binary-form route failed", index);
    if (!ideal_ok || !binary_ok) {
        return false;
    }
    check(fmpz_mat_equal(binary_hnf.raw(), ideal_hnf.raw()) != 0,
          "row HNF differs", index);
    check(fmpz_equal(binary_norm.raw(), ideal_norm.raw()) != 0,
          "row norm differs", index);
    check(fmpz_equal(binary_denominator.raw(), ideal_denominator.raw()) != 0,
          "row denominator differs", index);
    return true;
}

// Counts the split blocks of length one whose factor-base prime is the
// conjugate of the prime form's ideal p Z + ((-b + sqrt(D)) / 2) Z, that is
// whose cached omega root differs from the prime form's shift (reversed),
// and those whose root equals it (oriented).  False if a count fails.
bool single_prime_block_orientations(slong& reversed, slong& oriented,
                                     const Fixture& fixture) noexcept {
    reversed = 0;
    oriented = 0;
    sflint::Fmpz discriminant;
    if (!fixture.order.discriminant(sflint::FmpzRef(discriminant))) {
        return false;
    }
    for (slong block = 0; block < fixture.base.rational_prime_block_count();
         ++block) {
        sflint::Fmpz p;
        slong start = 0;
        slong length = 0;
        if (!fixture.base.rational_prime_block(sflint::FmpzRef(p), start,
                                               length, block)) {
            return false;
        }
        if (length != 1 || fmpz_divisible(discriminant.raw(), p.raw())) {
            continue;
        }
        const silex::PrimeIdeal* prime = fixture.base.prime_at(start);
        const sflint::Fmpz* root =
                prime == nullptr ? nullptr
                                 : detail::linear_residue_root_ptr(*prime);
        if (root == nullptr) {
            return false;
        }
        sflint::Qfb form;
        sflint::qfb_prime_form(sflint::QfbRef(form),
                               sflint::FmpzConstRef(discriminant),
                               sflint::FmpzConstRef(p));
        sflint::Fmpz shift;
        fmpz_set(shift.raw(), sflint::qfb_b(sflint::QfbConstRef(form)).raw());
        if (fmpz_is_odd(discriminant.raw())) {
            fmpz_add_ui(shift.raw(), shift.raw(), 1);
        }
        fmpz_fdiv_q_2exp(shift.raw(), shift.raw(), 1);
        fmpz_mod(shift.raw(), shift.raw(), p.raw());
        if (fmpz_equal(shift.raw(), root->raw())) {
            ++oriented;
        } else {
            ++reversed;
        }
    }
    return true;
}

void random_rows(const Fixture& fixture, ulong seed, slong count,
                 slong max_exponent, ulong density, slong index_base) noexcept {
    ulong state = seed;
    const slong length = fixture.base.length();
    for (slong trial = 0; trial < count; ++trial) {
        sflint::FmpzMat row(1, length);
        for (slong j = 0; j < length; ++j) {
            if (next_random(state) % 8 >= density) {
                continue;
            }
            const slong exponent = static_cast<slong>(
                    next_random(state) %
                    static_cast<ulong>(2 * max_exponent + 1)) -
                    max_exponent;
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, j), exponent);
        }
        routes_agree(fixture, row, index_base + trial);
    }
}

void check_fixture(slong radicand, slong bound, bool incomplete,
                   ulong seed, slong index_base) noexcept {
    Fixture fixture;
    if (!make_fixture(fixture, radicand, bound, incomplete)) {
        check(false, "fixture construction failed", index_base);
        return;
    }
    const slong length = fixture.base.length();

    // Zero row: the unit ideal.
    {
        sflint::FmpzMat row(1, length);
        routes_agree(fixture, row, index_base);
    }
    // Every single column with exponents of both signs, including exponents
    // deep enough that the Hensel lift takes several Newton steps.
    const slong single_exponents[] = {1, -1, 2, -2, 3, -5, 17, -40, 129};
    for (slong j = 0; j < length; ++j) {
        for (const slong exponent : single_exponents) {
            sflint::FmpzMat row(1, length);
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, j), exponent);
            routes_agree(fixture, row, index_base + 1 + j);
        }
    }
    // Sparse and dense random rows with small and larger exponents.
    random_rows(fixture, seed, 40, 6, 3, index_base + 100);
    random_rows(fixture, seed + 1, 40, 6, 8, index_base + 200);
    random_rows(fixture, seed + 2, 10, 60, 5, index_base + 300);

    // Out-of-range exponents fail on both routes.
    if (length > 0) {
        sflint::FmpzMat hnf(2, 2);
        sflint::Fmpz norm;
        sflint::Fmpz denominator;
        sflint::FmpzMat row(1, length);
        fmpz_set_si(fmpz_mat_entry(row.raw(), 0, 0),
                    std::numeric_limits<slong>::min());
        for (const auto route : {detail::QuadraticRowHnfRoute::binary_form,
                                 detail::QuadraticRowHnfRoute::ideal_product}) {
            check(!detail::maximal_imaginary_quadratic_row_hnf(
                          hnf, norm, denominator, fixture.order, fixture.base,
                          sflint::FmpzMatConstRef(row), route),
                  "LONG_MIN exponent accepted", index_base + 400);
        }
        fmpz_one(fmpz_mat_entry(row.raw(), 0, 0));
        fmpz_mul_2exp(fmpz_mat_entry(row.raw(), 0, 0),
                      fmpz_mat_entry(row.raw(), 0, 0), 70);
        for (const auto route : {detail::QuadraticRowHnfRoute::binary_form,
                                 detail::QuadraticRowHnfRoute::ideal_product}) {
            check(!detail::maximal_imaginary_quadratic_row_hnf(
                          hnf, norm, denominator, fixture.order, fixture.base,
                          sflint::FmpzMatConstRef(row), route),
                  "exponent beyond slong accepted", index_base + 401);
        }
    }
}

// A complete base (both primes of each split p) with both columns of a
// split prime set, so the row ideal has content m > 1 or cancels to p^k.
void check_both_conjugates(slong radicand, slong bound,
                           slong index_base) noexcept {
    Fixture fixture;
    if (!make_fixture(fixture, radicand, bound, false)) {
        check(false, "complete fixture construction failed", index_base);
        return;
    }
    slong pairs = 0;
    const slong exponent_pairs[][2] = {{1, 1},  {3, 1},  {1, 3},  {-2, -2},
                                       {-3, 1}, {2, -5}, {4, 4},  {-1, 6},
                                       {7, -7}, {0, -3}, {-9, 0}, {12, 5}};
    for (slong block = 0; block < fixture.base.rational_prime_block_count();
         ++block) {
        sflint::Fmpz p;
        slong start = 0;
        slong length = 0;
        slong first = 0;
        slong second = 0;
        if (!fixture.base.rational_prime_block(sflint::FmpzRef(p), start,
                                               length, block) ||
            length != 2 ||
            !fixture.base.rational_prime_block_index(first, block, 0) ||
            !fixture.base.rational_prime_block_index(second, block, 1)) {
            continue;
        }
        ++pairs;
        for (const auto& exponents : exponent_pairs) {
            sflint::FmpzMat row(1, fixture.base.length());
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, first), exponents[0]);
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, second), exponents[1]);
            routes_agree(fixture, row, index_base + block);
        }
    }
    check(pairs > 1, "complete base has no split pair", index_base);
}

// The proven witness generator of row with the row HNF builder (if
// builder) or with the builder skipped so the Ideal route (the fallback)
// builds the row HNF.
bool row_generator(silex::Element& out, const Fixture& fixture,
                   const sflint::FmpzMat& row, bool builder) noexcept {
    return detail::TestHookAccess::maximal_imaginary_quadratic_row_generator(
            out, fixture.order, fixture.base, sflint::FmpzMatConstRef(row),
            builder);
}

// Principal rows (every exponent a multiple of an exponent of the class
// group, class_exponent) give the same witness generator through the
// builder and through the fallback.
void check_fallback_generator(slong radicand, slong bound, bool incomplete,
                              slong class_exponent, ulong seed,
                              slong index_base) noexcept {
    Fixture fixture;
    if (!make_fixture(fixture, radicand, bound, incomplete)) {
        check(false, "generator fixture construction failed", index_base);
        return;
    }
    const slong length = fixture.base.length();
    ulong state = seed;
    for (slong trial = 0; trial < length + 20; ++trial) {
        sflint::FmpzMat row(1, length);
        if (trial < length) {
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, trial),
                        (trial % 2 == 0 ? 1 : -1) * class_exponent);
        } else {
            for (slong j = 0; j < length; ++j) {
                if (next_random(state) % 4 != 0) {
                    continue;
                }
                const slong multiple =
                        static_cast<slong>(next_random(state) % 5) - 2;
                fmpz_set_si(fmpz_mat_entry(row.raw(), 0, j),
                            multiple * class_exponent);
            }
        }
        silex::Element built(*fixture.order.parent());
        silex::Element fallback(*fixture.order.parent());
        const bool built_ok = row_generator(built, fixture, row, true);
        const bool fallback_ok = row_generator(fallback, fixture, row, false);
        check(built_ok, "builder witness generator failed",
              index_base + trial);
        check(fallback_ok, "fallback witness generator failed",
              index_base + trial);
        if (built_ok && fallback_ok) {
            check(built.equal(fallback), "fallback generator differs",
                  index_base + trial);
        }
    }
}

// D = -15, p = 17: the prime P = 17 Z + (omega - 12) Z has theta = 2 omega -
// 1 = 6 mod P, and 6 is the omega root of its conjugate.  A copy of P whose
// residue data is recorded in the theta convention therefore caches the
// conjugate's root.  The builder must not use that root: it declines, and
// the witness step's fallback gives the generator of P^2 (h(-15) = 2).
void check_root_orientation_guard(slong index_base) noexcept {
    sflint::Fmpz value;
    sflint::fmpz_set_si(sflint::FmpzRef(value), -15);
    const silex::NumberField field =
            silex::NumberField::quadratic(sflint::FmpzConstRef(value));
    sflint::fmpz_one(sflint::FmpzRef(value));
    const silex::Order order = silex::Order::quadratic_order(
            field, sflint::FmpzConstRef(value));
    sflint::fmpz_set_si(sflint::FmpzRef(value), 17);
    silex::PrimeIdealList primes;
    if (!order.is_defined() || !order.is_maximal() ||
        !silex::decompose_prime(primes, order, sflint::FmpzConstRef(value)) ||
        primes.size() != 2) {
        check(false, "decomposition of 17 failed", index_base);
        return;
    }
    const silex::PrimeIdeal* chosen = nullptr;
    for (slong i = 0; i < primes.size(); ++i) {
        const sflint::Fmpz* root =
                detail::linear_residue_root_ptr(*primes.at(i));
        if (root != nullptr && fmpz_equal_si(root->raw(), 12)) {
            chosen = primes.at(i);
        }
    }
    silex::PrimeIdeal relabelled(order);
    sflint::FmpzPoly theta_residue;
    fmpz_poly_set_coeff_si(theta_residue.raw(), 0, -6);
    fmpz_poly_set_coeff_si(theta_residue.raw(), 1, 1);
    if (chosen == nullptr || !relabelled.set(*chosen) ||
        !detail::TestHookAccess::set_alpha_residue_polynomial(
                relabelled, sflint::FmpzPolyConstRef(theta_residue))) {
        check(false, "relabelled prime construction failed", index_base);
        return;
    }
    const sflint::Fmpz* relabelled_root =
            detail::linear_residue_root_ptr(relabelled);
    check(relabelled_root != nullptr &&
                  fmpz_equal_si(relabelled_root->raw(), 6),
          "relabelled prime does not cache the conjugate root", index_base);

    Fixture clean{field, order, silex::FactorBase(order)};
    Fixture relabelled_base{field, order, silex::FactorBase(order)};
    if (!detail::TestHookAccess::append_prime(clean.base,
                                                                 *chosen) ||
        !detail::TestHookAccess::append_prime(
                relabelled_base.base, relabelled)) {
        check(false, "single-prime base construction failed", index_base);
        return;
    }

    sflint::FmpzMat row(1, 1);
    sflint::FmpzMat hnf(2, 2);
    sflint::Fmpz norm;
    sflint::Fmpz denominator;
    fmpz_one(fmpz_mat_entry(row.raw(), 0, 0));
    // The clean base agrees on both routes; the relabelled base's builder
    // declines rather than returning the conjugate's HNF.
    routes_agree(clean, row, index_base + 1);
    check(!detail::maximal_imaginary_quadratic_row_hnf(
                  hnf, norm, denominator, relabelled_base.order,
                  relabelled_base.base, sflint::FmpzMatConstRef(row),
                  detail::QuadraticRowHnfRoute::binary_form),
          "builder used a root that is not the column's prime",
          index_base + 2);

    fmpz_set_si(fmpz_mat_entry(row.raw(), 0, 0), 2);
    silex::Element expected(*clean.order.parent());
    silex::Element relabelled_generator(*relabelled_base.order.parent());
    const bool expected_ok = row_generator(expected, clean, row, true);
    const bool relabelled_ok =
            row_generator(relabelled_generator, relabelled_base, row, true);
    check(expected_ok, "clean witness generator failed", index_base + 3);
    check(relabelled_ok, "relabelled witness generator failed",
          index_base + 3);
    if (expected_ok && relabelled_ok) {
        check(expected.equal(relabelled_generator),
              "relabelled witness generator differs", index_base + 3);
    }
}

// A split prime p whose prime form is ambiguous (a == c, so qfb_inverse
// returns it unchanged) and a one-prime base holding either prime above p.
// A negative exponent multiplies by the conjugate prime over p; that ideal
// must be the other prime above p in both orientations of the stored prime:
// the two routes agree, and the exponents +1 and -1 give different ideals.
void check_ambiguous_form_conjugate(slong radicand, slong prime,
                                    slong index_base) noexcept {
    sflint::Fmpz value;
    sflint::fmpz_set_si(sflint::FmpzRef(value), radicand);
    const silex::NumberField field =
            silex::NumberField::quadratic(sflint::FmpzConstRef(value));
    sflint::fmpz_one(sflint::FmpzRef(value));
    const silex::Order order = silex::Order::quadratic_order(
            field, sflint::FmpzConstRef(value));
    sflint::Fmpz discriminant;
    sflint::Fmpz p;
    sflint::fmpz_set_si(sflint::FmpzRef(p), prime);
    silex::PrimeIdealList primes;
    if (!order.is_defined() || !order.is_maximal() ||
        !order.discriminant(sflint::FmpzRef(discriminant)) ||
        !silex::decompose_prime(primes, order, sflint::FmpzConstRef(p)) ||
        primes.size() != 2) {
        check(false, "split decomposition failed", index_base);
        return;
    }
    sflint::Qfb form;
    sflint::qfb_prime_form(sflint::QfbRef(form),
                           sflint::FmpzConstRef(discriminant),
                           sflint::FmpzConstRef(p));
    check(fmpz_equal(sflint::qfb_a(sflint::QfbConstRef(form)).raw(),
                     sflint::qfb_c(sflint::QfbConstRef(form)).raw()) != 0,
          "prime form is not ambiguous", index_base);
    for (slong i = 0; i < primes.size(); ++i) {
        Fixture fixture{field, order, silex::FactorBase(order)};
        if (!detail::TestHookAccess::append_prime(fixture.base,
                                                  *primes.at(i))) {
            check(false, "single-prime base construction failed",
                  index_base + 1 + i);
            continue;
        }
        sflint::FmpzMat hnf[2] = {sflint::FmpzMat(2, 2),
                                  sflint::FmpzMat(2, 2)};
        const slong exponents[] = {1, -1};
        bool ok = true;
        for (slong k = 0; k < 2; ++k) {
            sflint::FmpzMat row(1, 1);
            sflint::Fmpz norm;
            sflint::Fmpz denominator;
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, 0), exponents[k]);
            ok = ok && detail::maximal_imaginary_quadratic_row_hnf(
                               hnf[k], norm, denominator, fixture.order,
                               fixture.base, sflint::FmpzMatConstRef(row),
                               detail::QuadraticRowHnfRoute::ideal_product);
        }
        check(ok, "ideal-product route failed", index_base + 1 + i);
        if (ok) {
            check(fmpz_mat_equal(hnf[0].raw(), hnf[1].raw()) == 0,
                  "conjugate prime equals the stored prime",
                  index_base + 1 + i);
        }
        for (const slong exponent : {-1, -2, 3, -7}) {
            sflint::FmpzMat row(1, 1);
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, 0), exponent);
            routes_agree(fixture, row, index_base + 1 + i);
        }
    }
}

// Non-identity order basis: the form route and the ideal route agree, and
// the witness generator of a principal row (an exponent multiple of the class
// exponent) generates the row ideal and equals the builder-free one.
void check_family_fixture(slong b, slong c, bool incomplete, slong class_exponent,
                          ulong seed, slong index_base) noexcept {
    Fixture fixture;
    if (!make_family_fixture(fixture, b, c, 150, incomplete)) {
        check(false, "family fixture construction failed", index_base);
        return;
    }
    const slong length = fixture.base.length();
    check(length > 2, "family base too small", index_base);
    for (slong j = 0; j < length; ++j) {
        for (const slong exponent : {1, -1, 2, -3, 17}) {
            sflint::FmpzMat row(1, length);
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, j), exponent);
            routes_agree(fixture, row, index_base + 1 + j);
        }
    }
    random_rows(fixture, seed, 30, 6, 4, index_base + 100);
    ulong state = seed + 7;
    for (slong trial = 0; trial < length + 10; ++trial) {
        sflint::FmpzMat row(1, length);
        if (trial < length) {
            fmpz_set_si(fmpz_mat_entry(row.raw(), 0, trial), class_exponent);
        } else {
            for (slong j = 0; j < length; ++j) {
                fmpz_set_si(fmpz_mat_entry(row.raw(), 0, j),
                            class_exponent *
                                    (static_cast<slong>(next_random(state) % 5) - 2));
            }
        }
        silex::Element with_builder(*fixture.order.parent());
        silex::Element without_builder(*fixture.order.parent());
        const bool ok_builder = row_generator(with_builder, fixture, row, true);
        const bool ok_ideal = row_generator(without_builder, fixture, row, false);
        check(ok_builder, "family witness generator failed", index_base + 200 + trial);
        check(ok_ideal, "family fallback generator failed", index_base + 200 + trial);
        if (ok_builder && ok_ideal) {
            // The two routes generate the same ideal; generators agree up to
            // the units +-1 of an imaginary quadratic field.
            silex::Element negated(*fixture.order.parent());
            check(negated.negate(without_builder) &&
                          (with_builder.equal(without_builder) ||
                           with_builder.equal(negated)),
                  "family witness generators differ", index_base + 200 + trial);
        }
    }
}

}  // namespace

int main() {
    // D = -100000007 (odd, 2 split since D = 1 mod 8): the proven benchmark
    // field, with the backend's one-prime-per-split-block base.
    {
        Fixture fixture;
        check(make_fixture(fixture, -100000007, 300, true),
              "fixture construction failed", 0);
        slong reversed = 0;
        slong oriented = 0;
        check(single_prime_block_orientations(reversed, oriented, fixture),
              "orientation count failed", 0);
        // Both orientations of a single split prime must be exercised.
        check(reversed > 0, "no reversed single-prime block", 0);
        check(oriented > 0, "no form-oriented single-prime block", 0);
    }
    check_fixture(-100000007, 300, true, UWORD(0x7101), 1000);
    check_fixture(-100000007, 120, false, UWORD(0x7102), 2000);
    // D = -23 and -31: odd D with 2 split.
    check_fixture(-23, 200, true, UWORD(0x7103), 3000);
    check_fixture(-31, 200, false, UWORD(0x7104), 4000);
    // D = 4 * -30030: even D with ramified 2, 3, 5, 7, 11, 13.
    check_fixture(-30030, 250, true, UWORD(0x7105), 5000);
    check_fixture(-30030, 150, false, UWORD(0x7106), 6000);
    // D = 4 * -105 = -420 (radicand 3 mod 4): ramified 2, 3, 5, 7.
    check_fixture(-105, 250, true, UWORD(0x7107), 7000);
    check_fixture(-105, 150, false, UWORD(0x7108), 8000);
    // D = -2 * 3 * 5 * 7 * 11 * 13 * 19 * 1009 (radicand 2 mod 4).
    check_fixture(-2 * 3 * 5 * 7 * 11 * 13 * 19 * 1009, 200, true,
                  UWORD(0x7109), 9000);
    // D = -1155 = -3 * 5 * 7 * 11 (odd D, odd ramified primes: the double
    // root is 1/2 mod p).
    check_fixture(-1155, 250, true, UWORD(0x710a), 13000);
    check_fixture(-1155, 150, false, UWORD(0x710b), 14000);
    check_both_conjugates(-1155, 150, 15000);
    check_both_conjugates(-100000007, 120, 10000);
    check_both_conjugates(-23, 200, 11000);
    check_both_conjugates(-30030, 150, 12000);
    // The witness generator through the fallback equals the one through the
    // builder: h(-15) = 2, h(-23) = h(-31) = 3, and Cl(-420) = (Z/2)^3.
    check_fallback_generator(-15, 150, false, 2, UWORD(0x710c), 16000);
    check_fallback_generator(-23, 150, true, 3, UWORD(0x710d), 17000);
    check_fallback_generator(-31, 150, false, 3, UWORD(0x710e), 18000);
    check_fallback_generator(-105, 150, false, 2, UWORD(0x710f), 19000);
    check_root_orientation_guard(20000);
    // Non-identity order bases: x^2 + 4x + 51 (D = -47, index 2) and
    // x^2 + x + 52 (D = -23, index 3); h(-47) = 5, h(-23) = 3.
    check_family_fixture(4, 51, false, 5, UWORD(0x7110), 23000);
    check_family_fixture(4, 51, true, 5, UWORD(0x7111), 24000);
    check_family_fixture(1, 52, false, 3, UWORD(0x7112), 25000);
    check_family_fixture(1, 52, true, 3, UWORD(0x7113), 26000);
    // Ambiguous prime forms of split primes: (11, 8, 11) for D = -420 and
    // (17, 1, 17) for D = -1155.
    check_ambiguous_form_conjugate(-105, 11, 21000);
    check_ambiguous_form_conjugate(-1155, 17, 22000);

    if (failures != 0) {
        std::fprintf(stderr, "%d failure(s)\n", failures);
        return 1;
    }
    return 0;
}
