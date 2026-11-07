#include "class_group/relation_factor_base_plan_internal.hpp"
#include "factor_base/factor_base_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"
#include "zeta/zeta_internal.hpp"

#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/order.hpp>
#include <silex/prime_ideal.hpp>

#include <flint/fmpq_poly.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <initializer_list>
#include <vector>

namespace {
namespace sflint = silex::flint;

struct FieldSetup {
    silex::NumberField field;
    silex::Order maximal_order;
};

FieldSetup cubic_x3_minus_2() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -2);

    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

FieldSetup degree_one() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);

    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    setup.maximal_order = silex::test::equation_order(setup.field);
    assert(setup.maximal_order.is_defined());
    assert(setup.maximal_order.degree() == 1);
    return setup;
}

FieldSetup imaginary_quadratic_minus_three() noexcept {
    FieldSetup setup;
    setup.field = silex::test::quadratic_field(-3);
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

FieldSetup quintic_discriminant_negative_401370255() noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 5, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 4, -7);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, -6);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, -3);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -3);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 3);

    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

// A field defined by the integer polynomial with coefficients `coeffs`
// (constant term first), with its maximal order.
FieldSetup monic_field(std::initializer_list<slong> coeffs) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    slong i = 0;
    for (const slong c : coeffs) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i++, c);
    }
    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

// order_index of the equation order in `order`, the route the
// prime-degree cache used before the discriminant shortcut.
bool reference_equation_order_index(sflint::Fmpz& out,
                                    const silex::Order& order) noexcept {
    const silex::Order equation =
            silex::Order::equation_order(*order.parent());
    return equation.is_defined() &&
           silex::order_index(sflint::FmpzRef(out), equation, order);
}

// The prime-degree cache's equation-order index from
// disc(f) = [O_K : Z[theta]]^2 disc(O_K) equals order_index on fields with
// index 1 and greater than 1, and the arithmetic falls back on an inexact,
// non-positive or non-square quotient and on a zero field discriminant.
int test_equation_order_index_from_discriminants() {
    namespace rs = silex::detail::relation_search;
    struct Case {
        FieldSetup setup;
        slong expected_index;
    };
    const Case cases[] = {
            {monic_field({1, 0, 1}), 1},           // x^2 + 1
            {monic_field({-5, 0, 1}), 2},          // x^2 - 5
            {monic_field({3, 0, 1}), 2},           // x^2 + 3
            {monic_field({-45, 0, 1}), 6},         // x^2 - 45
            {monic_field({-10, 0, 0, 1}), 3},      // x^3 - 10
            {monic_field({-2, 0, 0, 1}), 1},       // x^3 - 2
            {monic_field({-5, 0, 0, 0, 1}), 0},    // x^4 - 5
            {monic_field({1, 0, 0, 0, 0, 0, 0, 0, 1}), 1},  // x^8 + 1
            {quintic_discriminant_negative_401370255(), 0},
            {degree_one(), 1},
    };
    for (const Case& c : cases) {
        const silex::Order& order = c.setup.maximal_order;
        sflint::Fmpz expected;
        assert(reference_equation_order_index(expected, order));
        if (c.expected_index > 0) {
            assert(sflint::fmpz_equal_si(expected, c.expected_index));
        }
        sflint::Fmpz shortcut;
        assert(rs::equation_order_index_from_discriminants(shortcut, order));
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(shortcut),
                                  sflint::FmpzConstRef(expected)));
        sflint::Fmpz used;
        assert(rs::equation_order_index_for_prime_degrees(used, order));
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(used),
                                  sflint::FmpzConstRef(expected)));
    }

    // x^4 - 5 has index greater than 1 (it contains (1 + theta^2) / 2).
    sflint::Fmpz quartic_index;
    assert(reference_equation_order_index(quartic_index,
                                          cases[6].setup.maximal_order));
    assert(fmpz_cmp_ui(quartic_index.raw(), 1) > 0);

    struct Values {
        slong polynomial_discriminant;
        slong field_discriminant;
        slong expected;  // 0: falls back
    };
    const Values values[] = {
            {180, 5, 6},        {-2700, -300, 3}, {-4, -4, 1},
            {12, 1, 0},         {7, 2, 0},        {-4, 1, 0},
            {0, 5, 0},          {5, 0, 0},        {45, 5, 3},
            {20, 5, 2},         {50, 5, 0},
    };
    for (const Values& v : values) {
        sflint::Fmpz polynomial_discriminant;
        sflint::Fmpz field_discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(polynomial_discriminant),
                            v.polynomial_discriminant);
        sflint::fmpz_set_si(sflint::FmpzRef(field_discriminant),
                            v.field_discriminant);
        sflint::Fmpz out;
        sflint::fmpz_set_si(sflint::FmpzRef(out), -17);
        const bool ok = rs::equation_order_index_from_discriminant_values(
                out, sflint::FmpzConstRef(polynomial_discriminant),
                sflint::FmpzConstRef(field_discriminant));
        assert(ok == (v.expected != 0));
        assert(sflint::fmpz_equal_si(out, ok ? v.expected : -17));
    }
    return 0;
}

// On a non-monic or non-integral defining polynomial the discriminant
// shortcut does not apply, and the prime-degree cache index is what
// order_index of the equation order gives (or unavailable with it).
int test_equation_order_index_fallback_on_nonmonic_polynomial() {
    namespace rs = silex::detail::relation_search;
    // 2 x^2 - 1 and x^2 - 1/2 both define Q(sqrt 2) with theta = 1/sqrt 2.
    for (const bool integral : {true, false}) {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        if (integral) {
            sflint::fmpq_poly_set_coeff_si(polynomial, 2, 2);
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
        } else {
            sflint::fmpq_poly_set_coeff_si(polynomial, 2, 2);
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
            fmpq_poly_scalar_div_si(polynomial.raw(), polynomial.raw(), 2);
        }
        const silex::NumberField field = silex::test::field_by_polynomial(
                sflint::FmpqPolyConstRef(polynomial));
        // Z[2 theta] = Z[sqrt 2], with basis 1, 2 theta.
        sflint::FmpqMat basis(2, 2);
        fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
        fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 1), 2, 1);
        const silex::Order input = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(basis));
        assert(input.is_defined());
        silex::Order maximal(field);
        assert(maximal.maximal_order(input));
        assert(maximal.is_maximal());

        sflint::Fmpz shortcut;
        sflint::fmpz_set_si(sflint::FmpzRef(shortcut), -17);
        assert(!rs::equation_order_index_from_discriminants(shortcut,
                                                            maximal));
        assert(sflint::fmpz_equal_si(shortcut, -17));
        sflint::Fmpz expected;
        const bool expected_ok =
                reference_equation_order_index(expected, maximal);
        sflint::Fmpz used;
        const bool used_ok =
                rs::equation_order_index_for_prime_degrees(used, maximal);
        assert(used_ok == expected_ok);
        assert(!used_ok || sflint::fmpz_equal(sflint::FmpzConstRef(used),
                                              sflint::FmpzConstRef(expected)));
        // The defining-polynomial residue-degree route does not apply.
        std::vector<slong> degrees;
        sflint::Fmpz p;
        sflint::fmpz_set_si(sflint::FmpzRef(p), 7);
        sflint::Fmpz one;
        sflint::fmpz_set_si(sflint::FmpzRef(one), 1);
        assert(!rs::nonindex_prime_residue_degrees(
                degrees, maximal, sflint::FmpzConstRef(p),
                sflint::FmpzConstRef(one),
                rs::NonindexResidueDegreeRoute::automatic));
        assert(degrees.empty());
    }
    return 0;
}

// The word-size route (nmod_poly square-free and distinct-degree
// factorization) gives the residue degrees the generic route
// (fmpz_mod_poly_factor) and decompose_prime give at every prime not
// dividing the equation-order index, ramified primes included (x^2 + 1 and
// x^8 + 1 at 2, x^2 - 5 and x^4 - 5 at 5), where f modulo p is not
// squarefree; and neither route applies at a prime dividing the index.
int test_nonindex_residue_degree_routes_agree() {
    namespace rs = silex::detail::relation_search;
    const FieldSetup setups[] = {
            monic_field({1, 0, 1}),                        // x^2 + 1
            monic_field({-5, 0, 1}),                       // x^2 - 5
            monic_field({-45, 0, 1}),                      // x^2 - 45
            monic_field({-10, 0, 0, 1}),                   // x^3 - 10
            monic_field({-5, 0, 0, 0, 1}),                 // x^4 - 5
            quintic_discriminant_negative_401370255(),
            monic_field({1, 1, 1, 1, 1, 1, 1}),            // Phi_7
            monic_field({1, 0, 0, 0, 0, 0, 0, 0, 1}),      // x^8 + 1
            monic_field({-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}),  // x^12 - 3
    };
    slong ramified_checked = 0;
    for (const FieldSetup& setup : setups) {
        const silex::Order& order = setup.maximal_order;
        sflint::Fmpz index;
        assert(reference_equation_order_index(index, order));
        sflint::Fmpz discriminant;
        assert(order.discriminant(sflint::FmpzRef(discriminant)));
        for (slong q = 2; q < 200; ++q) {
            if (n_is_prime(static_cast<ulong>(q)) == 0) {
                continue;
            }
            sflint::Fmpz p;
            sflint::fmpz_set_si(sflint::FmpzRef(p), q);
            std::vector<slong> word;
            std::vector<slong> generic;
            const bool word_ok = rs::nonindex_prime_residue_degrees(
                    word, order, sflint::FmpzConstRef(p),
                    sflint::FmpzConstRef(index),
                    rs::NonindexResidueDegreeRoute::word_size);
            const bool generic_ok = rs::nonindex_prime_residue_degrees(
                    generic, order, sflint::FmpzConstRef(p),
                    sflint::FmpzConstRef(index),
                    rs::NonindexResidueDegreeRoute::generic);
            if (fmpz_divisible(index.raw(), p.raw()) != 0) {
                assert(!word_ok && !generic_ok);
                continue;
            }
            assert(word_ok && generic_ok);
            assert(word == generic);
            silex::PrimeIdealList decomposed;
            assert(silex::decompose_prime(decomposed, order,
                                          sflint::FmpzConstRef(p)));
            std::vector<slong> reference;
            for (slong i = 0; i < decomposed.size(); ++i) {
                reference.push_back(decomposed.at(i)->residue_degree());
            }
            std::sort(reference.begin(), reference.end());
            assert(word == reference);
            if (fmpz_divisible(discriminant.raw(), p.raw()) != 0) {
                ++ramified_checked;
            }
        }
    }
    assert(ramified_checked >= 8);
    return 0;
}

bool cache_shape_is_valid(
        const silex::detail::ZetaBfResidueDegreeCache& cache,
        slong field_degree) noexcept {
    if (cache.entries.empty() || cache.residue_degrees.empty()) {
        return false;
    }

    ulong previous_prime = 0;
    for (const auto& entry : cache.entries) {
        if (entry.p <= previous_prime || entry.length == 0 ||
            entry.offset > cache.residue_degrees.size() ||
            entry.length > cache.residue_degrees.size() - entry.offset) {
            return false;
        }
        previous_prime = entry.p;
        for (std::size_t i = 0; i < entry.length; ++i) {
            const slong degree = cache.residue_degrees[entry.offset + i];
            if (degree <= 0 || degree > field_degree) {
                return false;
            }
        }
    }
    return true;
}

bool caches_are_equal(
        const silex::detail::ZetaBfResidueDegreeCache& left,
        const silex::detail::ZetaBfResidueDegreeCache& right) noexcept {
    if (left.entries.size() != right.entries.size() ||
        left.residue_degrees != right.residue_degrees ||
        left.lookup_hint != right.lookup_hint) {
        return false;
    }
    for (std::size_t i = 0; i < left.entries.size(); ++i) {
        if (left.entries[i].p != right.entries[i].p ||
            left.entries[i].offset != right.entries[i].offset ||
            left.entries[i].length != right.entries[i].length) {
            return false;
        }
    }
    return true;
}

int test_exact_working_bounds_and_order_scoped_cache() {
    FieldSetup cubic = cubic_x3_minus_2();
    silex::detail::RelationFactorBasePlan cubic_plan;
    if (!silex::detail::relation_search::build_relation_factor_base_plan(
                cubic_plan, cubic.maximal_order, nullptr) ||
        !cubic_plan.valid ||
        !sflint::fmpz_equal_si(
                sflint::FmpzConstRef(cubic_plan.working_bound), 17)) {
        return 1;
    }

    auto* cubic_cache =
            silex::detail::relation_factor_base_plan_residue_degrees(
                    cubic_plan, cubic.maximal_order);
    if (cubic_cache != &cubic_plan.residue_degrees ||
        !cache_shape_is_valid(*cubic_cache, cubic.maximal_order.degree())) {
        return 1;
    }

    FieldSetup quintic = quintic_discriminant_negative_401370255();
    silex::detail::RelationFactorBasePlan quintic_plan;
    sflint::Fmpz public_bound;
    if (!silex::detail::relation_search::build_relation_factor_base_plan(
                quintic_plan, quintic.maximal_order, nullptr) ||
        !quintic_plan.valid ||
        !sflint::fmpz_equal_si(
                sflint::FmpzConstRef(quintic_plan.working_bound), 33) ||
        !silex::factor_base_class_group_bound(
                sflint::FmpzRef(public_bound), quintic.maximal_order) ||
        !sflint::fmpz_equal_si(
                sflint::FmpzConstRef(public_bound), 624)) {
        return 1;
    }

    if (silex::detail::relation_factor_base_plan_residue_degrees(
                cubic_plan, quintic.maximal_order) != nullptr) {
        return 1;
    }

    silex::ClassGroupContext context(cubic.maximal_order);
    silex::detail::ClassUnitTransactionReport audit;
    audit.reset();
    silex::detail::ClassUnitTransactionContext run_context{
            .audit = audit,
            .relation_factor_base_plan = &cubic_plan,
            .imaginary_quadratic_exact_order_discriminant = {},
            .imaginary_quadratic_exact_order = {},
            .imaginary_quadratic_exact_order_valid = false};
    silex::detail::ClassUnitTransactionAccess::set_run_context(
            context, &run_context);
    const bool same_order =
            silex::detail::ClassUnitTransactionAccess::
                    relation_factor_base_plan_residue_degrees(
                            context, cubic.maximal_order) == cubic_cache;
    const bool crossed_order =
            silex::detail::ClassUnitTransactionAccess::
                    relation_factor_base_plan_residue_degrees(
                            context, quintic.maximal_order) != nullptr;
    silex::detail::ClassUnitTransactionAccess::set_run_context(context, nullptr);

    silex::ClassGroupContext foreign_context(quintic.maximal_order);
    silex::detail::ClassUnitTransactionAccess::set_run_context(
            foreign_context, &run_context);
    const bool crossed_context_parent =
            silex::detail::ClassUnitTransactionAccess::
                    relation_factor_base_plan_residue_degrees(
                            foreign_context, cubic.maximal_order) != nullptr;
    silex::detail::ClassUnitTransactionAccess::set_run_context(
            foreign_context, nullptr);
    return same_order && !crossed_order && !crossed_context_parent ? 0 : 1;
}

int test_degree_one_and_failed_build_preservation() {
    FieldSetup linear = degree_one();
    silex::detail::RelationFactorBasePlan linear_plan;
    const auto* linear_cache =
            silex::detail::relation_factor_base_plan_residue_degrees(
                    linear_plan, linear.maximal_order);
    if (linear_cache != nullptr ||
        !silex::detail::relation_search::build_relation_factor_base_plan(
                linear_plan, linear.maximal_order, nullptr) ||
        !linear_plan.valid ||
        !sflint::fmpz_is_one(
                sflint::FmpzConstRef(linear_plan.working_bound)) ||
        !linear_plan.residue_degrees.entries.empty() ||
        !linear_plan.residue_degrees.residue_degrees.empty() ||
        silex::detail::relation_factor_base_plan_residue_degrees(
                linear_plan, linear.maximal_order) !=
                &linear_plan.residue_degrees) {
        return 1;
    }

    FieldSetup cubic = cubic_x3_minus_2();
    silex::detail::RelationFactorBasePlan plan;
    if (!silex::detail::relation_search::build_relation_factor_base_plan(
                plan, cubic.maximal_order, nullptr)) {
        return 1;
    }
    sflint::Fmpz saved_bound;
    sflint::fmpz_set(sflint::FmpzRef(saved_bound),
                     sflint::FmpzConstRef(plan.working_bound));
    const silex::Order saved_order = plan.order;
    const auto saved_cache = plan.residue_degrees;
    const bool saved_valid = plan.valid;

    const silex::Order undefined_order;
    return silex::detail::relation_search::build_relation_factor_base_plan(
                   plan, undefined_order, nullptr) ||
                   plan.valid != saved_valid ||
                   !plan.order.has_same_data(saved_order) ||
                   !sflint::fmpz_equal(
                           sflint::FmpzConstRef(plan.working_bound),
                           sflint::FmpzConstRef(saved_bound)) ||
                   !caches_are_equal(plan.residue_degrees, saved_cache)
            ? 1
            : 0;
}

int test_producer_cache_matches_fresh_bf_evaluation() {
    FieldSetup setup = cubic_x3_minus_2();
    silex::detail::RelationFactorBasePlan plan;
    if (!silex::detail::relation_search::build_relation_factor_base_plan(
                plan, setup.maximal_order, nullptr)) {
        return 1;
    }

    sflint::Arb cached_product;
    sflint::Arb cached_error;
    ulong cached_cutoff = 0;
    slong cached_precision = 0;
    auto consumed_cache = plan.residue_degrees;
    if (!silex::detail::zeta_class_regulator_product_bf_audit_with_diagnostics(
                sflint::ArbRef(cached_product),
                sflint::ArbRef(cached_error), cached_cutoff,
                cached_precision, setup.maximal_order, 20000, 128, nullptr,
                nullptr, &consumed_cache)) {
        return 1;
    }

    sflint::Arb fresh_product;
    sflint::Arb fresh_error;
    ulong fresh_cutoff = 0;
    slong fresh_precision = 0;
    silex::detail::ZetaBfResidueDegreeCache fresh_cache;
    return !silex::detail::zeta_class_regulator_product_bf_audit_with_diagnostics(
                   sflint::ArbRef(fresh_product),
                   sflint::ArbRef(fresh_error), fresh_cutoff,
                   fresh_precision, setup.maximal_order, 20000, 128, nullptr,
                   nullptr, &fresh_cache) ||
                   cached_cutoff != fresh_cutoff ||
                   cached_precision != fresh_precision ||
                   !sflint::arb_overlaps(cached_product, fresh_product) ||
                   !sflint::arb_overlaps(cached_error, fresh_error)
            ? 1
            : 0;
}

int test_restart_bound_progression() {
    FieldSetup setup = cubic_x3_minus_2();
    sflint::Fmpz limit;
    if (!silex::detail::relation_search::relation_factor_base_restart_limit(
                limit, setup.maximal_order) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(limit), 87)) {
        return 1;
    }

    sflint::Fmpz current;
    sflint::Fmpz next;
    sflint::fmpz_set_si(sflint::FmpzRef(current), 17);
    constexpr std::array<slong, 7> expected = {
            21, 25, 29, 33, 37, 41, 45};
    for (const slong value : expected) {
        if (!silex::detail::relation_search::next_relation_factor_base_bound(
                    next, sflint::FmpzConstRef(current),
                    sflint::FmpzConstRef(limit)) ||
            !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), value)) {
            return 1;
        }
        sflint::fmpz_set(sflint::FmpzRef(current),
                         sflint::FmpzConstRef(next));
    }
    if (silex::detail::relation_search::next_relation_factor_base_bound(
                next, sflint::FmpzConstRef(current),
                sflint::FmpzConstRef(limit))) {
        return 1;
    }

    sflint::fmpz_set_si(sflint::FmpzRef(current), 85);
    if (!silex::detail::relation_search::
                 next_relation_factor_base_bound_to_limit(
                         next, sflint::FmpzConstRef(current),
                         sflint::FmpzConstRef(limit)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), 87)) {
        return 1;
    }

    sflint::fmpz_set_si(sflint::FmpzRef(limit), 100);
    sflint::fmpz_set_si(sflint::FmpzRef(current), 1);
    if (!silex::detail::relation_search::
                 next_relation_factor_base_bound_to_limit(
                         next, sflint::FmpzConstRef(current),
                         sflint::FmpzConstRef(limit)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), 2)) {
        return 1;
    }

    sflint::fmpz_set_si(sflint::FmpzRef(current), 8);
    if (!silex::detail::relation_search::
                 next_relation_factor_base_bound_to_limit(
                         next, sflint::FmpzConstRef(current),
                         sflint::FmpzConstRef(limit)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), 13)) {
        return 1;
    }

    sflint::fmpz_set_si(sflint::FmpzRef(current), 50);
    if (!silex::detail::relation_search::next_relation_factor_base_bound(
                next, sflint::FmpzConstRef(current),
                sflint::FmpzConstRef(limit)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), 55)) {
        return 1;
    }

    sflint::fmpz_set_si(sflint::FmpzRef(current), 51);
    sflint::fmpz_set_si(sflint::FmpzRef(next), 999);
    return silex::detail::relation_search::next_relation_factor_base_bound(
                   next, sflint::FmpzConstRef(current),
                   sflint::FmpzConstRef(limit)) ||
                   !sflint::fmpz_equal_si(sflint::FmpzConstRef(next), 999)
            ? 1
            : 0;
}

int test_discriminant_minus_three_exact_plan() {
    FieldSetup setup = imaginary_quadratic_minus_three();
    silex::detail::RelationFactorBasePlan plan;
    sflint::Fmpz public_generation_bound;
    sflint::Fmpz generic_restart_limit;
    if (!silex::detail::relation_search::
                 build_maximal_imaginary_quadratic_factor_base_plan(
                         plan, setup.maximal_order, nullptr) ||
        !plan.valid || !plan.order.has_same_data(setup.maximal_order) ||
        !silex::factor_base_class_group_bound(
                sflint::FmpzRef(public_generation_bound),
                setup.maximal_order) ||
        sflint::fmpz_cmp(
                sflint::FmpzConstRef(plan.working_bound),
                sflint::FmpzConstRef(public_generation_bound)) < 0 ||
        !silex::detail::relation_search::relation_factor_base_restart_limit(
                generic_restart_limit, setup.maximal_order) ||
        sflint::fmpz_cmp(
                sflint::FmpzConstRef(plan.working_bound),
                sflint::FmpzConstRef(generic_restart_limit)) <= 0) {
        return 1;
    }
    return 0;
}

// For discriminant -3 the analytic bound's cap floor(4 log(3)^2) = 4 is
// below the bound the analytic criterion asks for, so both analytic-bound
// searches (generic and imaginary quadratic) fail the criterion at 4 and
// stop at the cap.  The working bounds are then the nth-ideal bound 7 and
// the imaginary quadratic floor 20, the same values as before the doubling
// was capped.
int test_discriminant_minus_three_analytic_bound_cap() {
    using Hook = silex::detail::TestHookAccess;
    FieldSetup setup = imaginary_quadratic_minus_three();
    silex::detail::RelationFactorBasePlan generic_plan;
    Hook::analytic_bound_cap_counts_reset();
    // The generic search takes its early return once and the quadratic
    // search is not run.
    if (!silex::detail::relation_search::build_relation_factor_base_plan(
                generic_plan, setup.maximal_order, nullptr) ||
        Hook::analytic_bound_cap_count(false) != 1 ||
        Hook::analytic_bound_cap_count(true) != 0 ||
        !generic_plan.valid ||
        !sflint::fmpz_equal_si(
                sflint::FmpzConstRef(generic_plan.working_bound), 7)) {
        return 1;
    }
    const auto* generic_cache =
            silex::detail::relation_factor_base_plan_residue_degrees(
                    generic_plan, setup.maximal_order);
    if (generic_cache == nullptr ||
        !cache_shape_is_valid(*generic_cache, 2) ||
        generic_cache->entries.back().p != 11) {
        return 1;
    }

    silex::detail::RelationFactorBasePlan quadratic_plan;
    return silex::detail::relation_search::
                           build_maximal_imaginary_quadratic_factor_base_plan(
                                   quadratic_plan, setup.maximal_order,
                                   nullptr) &&
                           Hook::analytic_bound_cap_count(false) == 1 &&
                           Hook::analytic_bound_cap_count(true) == 1 &&
                           quadratic_plan.valid &&
                           sflint::fmpz_equal_si(
                                   sflint::FmpzConstRef(
                                           quadratic_plan.working_bound),
                                   20)
                   ? 0
                   : 1;
}

// Expected values come from the reference implementation itself: a C
// harness containing verbatim copies of the static routines is_bad and
// nthidealquad from src/basemath/buch1.c:364-386 of the 2.17.3 release,
// compiled against the installed 2.17.4 library (whose mod16, kroiu, and
// forprime iterator it calls) and run on each discriminant below.  Two
// behaviors of the reference are pinned: the 2-adic test reads |D| mod 16
// (mod16 reads the low word of the sign-magnitude integer), and the loop
// "while ((p = next prime) && n > 0)" advances p once more after the n-th
// suitable prime, so the returned value is the prime that follows it.
struct QuadraticNthIdealCase {
    slong discriminant;
    bool two_is_bad;
    slong second_bound;
};

int test_quadratic_nth_suitable_ideal_matches_reference() {
    constexpr std::array<QuadraticNthIdealCase, 26> cases = {{
            {-3, false, 11},   {-4, false, 7},    {-7, false, 11},
            {-8, false, 5},    {-15, true, 7},    {-20, false, 5},
            {-23, false, 5},   {-24, false, 5},   {-47, true, 11},
            {-71, false, 5},   {-84, false, 5},   {-120, false, 5},
            {-212, false, 5},  {-228, false, 5},  {-260, false, 5},
            {5, true, 13},     {8, false, 11},    {12, false, 5},
            {13, false, 17},   {17, true, 19},    {21, true, 7},
            {24, false, 5},    {40, false, 5},    {41, false, 7},
            {60, false, 5},    {229, true, 7},
    }};
    sflint::Fmpz discriminant;
    sflint::Fmpz two;
    sflint::Fmpz bound;
    sflint::fmpz_set_si(sflint::FmpzRef(two), 2);
    for (const QuadraticNthIdealCase& row : cases) {
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), row.discriminant);
        if (silex::detail::relation_search::quadratic_prime_is_bad(
                    sflint::FmpzConstRef(discriminant),
                    sflint::FmpzConstRef(two)) != row.two_is_bad ||
            !silex::detail::relation_search::
                    quadratic_nth_suitable_ideal_bound(
                            bound, sflint::FmpzConstRef(discriminant), 2) ||
            !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound),
                                   row.second_bound)) {
            return 1;
        }
    }
    return 0;
}

// Expected floors come from the reference expressions of
// buch1.c:Buchquad_i (2.17.3, lines 1000-1004) evaluated by a C harness
// linked against the installed 2.17.4 library: drc = fabs(gtodouble(D)),
// LOGD = log(drc), cp = (ulong)exp(sqrt(LOGD * log(LOGD) / 8.0)), and
// cp = 20 when smaller.  Unfloored values: -5e10 -> 23.131,
// -1e12 -> 29.540, -4e18 -> 88.694, -(2^63 - 1) -> 93.724.
int test_quadratic_working_bound_floor_matches_reference() {
    struct FloorCase {
        slong discriminant;
        slong floor_value;
    };
    constexpr std::array<FloorCase, 8> cases = {{
            {-3, 20},
            {-4, 20},
            {-1000, 20},
            {-100000000, 20},
            {-50000000000, 23},
            {-1000000000000, 29},
            {-4000000000000000000, 88},
            {-9223372036854775807, 93},
    }};
    sflint::Fmpz discriminant;
    for (const FloorCase& row : cases) {
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), row.discriminant);
        slong value = 0;
        if (!silex::detail::relation_search::quadratic_working_bound_floor(
                    value, sflint::FmpzConstRef(discriminant)) ||
            value != row.floor_value) {
            return 1;
        }
    }
    return 0;
}

// D = -4 has a single split prime (5) below the generic restart limit 7, so
// its imaginary quadratic plan exists only because the working bound starts
// at the reference floor 20.
int test_discriminant_minus_four_plan_uses_floor() {
    FieldSetup setup;
    setup.field = silex::test::quadratic_field(-1);
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    if (!setup.maximal_order.maximal_order(equation_order)) {
        return 1;
    }
    silex::detail::RelationFactorBasePlan plan;
    return silex::detail::relation_search::
                           build_maximal_imaginary_quadratic_factor_base_plan(
                                   plan, setup.maximal_order, nullptr) &&
                           plan.valid &&
                           sflint::fmpz_equal_si(
                                   sflint::FmpzConstRef(plan.working_bound),
                                   20)
                   ? 0
                   : 1;
}

// On a radicand field (x^2 + d) whose compact base stops short of the
// generation bound, the form plan lifts the base to that bound only while
// |D| < 2^kImaginaryQuadraticFormLiftMaxBits; from there it declines, so the
// transaction keeps the generic plan, unless the base up to the generation
// bound exceeds the relation module limit, where it keeps the compact base
// for the structure certificate.  D = -100003 lifts (bound 182), D =
// -131071 = -(2^17 - 1) lifts, D = -140071 and D = -100000031 decline, and
// D = -1000000000039 (23592 generators up to the bound) keeps the
// structure certificate.
int test_radicand_plan_declines_lift_from_two_to_the_seventeen() {
    struct RadicandCase {
        slong d;  // x^2 + d, d = 3 mod 4 squarefree, D = -d
        bool lifted;
        bool structure_certificate;
    };
    constexpr std::array<RadicandCase, 5> cases = {{
            {100003, true, false},
            {131071, true, false},
            {140071, false, false},
            {100000031, false, false},
            {1000000000039, false, true},
    }};
    for (const RadicandCase& row : cases) {
        FieldSetup setup;
        setup.field = silex::test::quadratic_field(-row.d);
        if (setup.field.backend_kind() !=
            silex::NumberFieldBackendKind::quadratic) {
            return 1;
        }
        const silex::Order equation_order =
                silex::test::equation_order(setup.field);
        setup.maximal_order = silex::Order(setup.field);
        if (!setup.maximal_order.maximal_order(equation_order)) {
            return 1;
        }
        sflint::Fmpz generation_bound;
        if (!silex::factor_base_class_group_bound(
                    sflint::FmpzRef(generation_bound), setup.maximal_order)) {
            return 1;
        }
        if (row.lifted) {
            // The generic plan keeps the compact base; the lift is tested
            // only if that base stops short of the generation bound.
            silex::detail::RelationFactorBasePlan compact_plan;
            if (!silex::detail::relation_search::
                         build_relation_factor_base_plan(
                                 compact_plan, setup.maximal_order,
                                 nullptr) ||
                sflint::fmpz_cmp(
                        sflint::FmpzConstRef(compact_plan.working_bound),
                        sflint::FmpzConstRef(generation_bound)) >= 0) {
                return 1;
            }
        }
        silex::detail::RelationFactorBasePlan plan;
        bool declined = true;
        const bool built = silex::detail::relation_search::
                build_maximal_imaginary_quadratic_factor_base_plan(
                        plan, setup.maximal_order, nullptr, &declined);
        if (row.lifted || row.structure_certificate) {
            if (!built || declined || !plan.valid ||
                !plan.maximal_imaginary_quadratic_form_route ||
                plan.imaginary_quadratic_structure_certificate !=
                        row.structure_certificate ||
                (sflint::fmpz_cmp(
                         sflint::FmpzConstRef(plan.working_bound),
                         sflint::FmpzConstRef(generation_bound)) >= 0) !=
                        row.lifted) {
                return 1;
            }
        } else if (built || !declined) {
            return 1;
        }
    }
    return 0;
}

// Counts the profile events of nth_ideal_bound reading a prime from its seed.
struct SeedHitCounter {
    slong events = 0;
};

void seed_hit_callback(void* user,
                       silex::DiagnosticsModule,
                       silex::ProfileEvent event,
                       const char*,
                       const char* label) noexcept {
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "class_group.relation_factor_base_plan."
                    "prime_degrees_from_seed") == 0) {
        ++static_cast<SeedHitCounter*>(user)->events;
    }
}

// nth_ideal_bound reads the residue degrees of the primes a decomposition
// cache of the same order holds decomposed instead of factoring them again,
// and gives the same bound with or without the cache: an empty cache, one
// filled by a norm-bounded build (every prime decomposed or skipped), one
// filled by counts (primes the defining-polynomial route covers left as
// placeholders), and one bound to another order (ignored).
int test_nth_ideal_bound_seeded_by_decomposition_cache() {
    const FieldSetup setups[] = {cubic_x3_minus_2(),
                                 quintic_discriminant_negative_401370255()};
    const FieldSetup other = imaginary_quadratic_minus_three();
    for (const FieldSetup& setup : setups) {
        const silex::Order& order = setup.maximal_order;
        sflint::Fmpz expected;
        assert(silex::detail::relation_search::nth_ideal_bound(expected,
                                                               order));
        silex::detail::PrimeDecompositionCache empty;
        silex::detail::PrimeDecompositionCache built;
        silex::detail::PrimeDecompositionCache counted;
        silex::detail::PrimeDecompositionCache foreign;
        sflint::Fmpz bound;
        sflint::fmpz_set_si(sflint::FmpzRef(bound), 1024);
        silex::FactorBase base(order);
        assert(silex::detail::FactorBaseBlockAccess::
                       build_prime_ideal_norm_bounded_cached(
                               base, sflint::FmpzConstRef(bound), built));
        slong count = 0;
        bool positive = false;
        assert(silex::detail::FactorBaseBlockAccess::
                       count_prime_ideal_norm_bounded_cached(
                               count, positive, order,
                               sflint::FmpzConstRef(bound), counted));
        assert(count == base.length());
        silex::FactorBase other_base(other.maximal_order);
        assert(silex::detail::FactorBaseBlockAccess::
                       build_prime_ideal_norm_bounded_cached(
                               other_base, sflint::FmpzConstRef(bound),
                               foreign));
        SeedHitCounter seed_hits;
        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        silex::diagnostics_set_profiling(
                diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::class_group),
                seed_hit_callback, &seed_hits);
        for (const silex::detail::PrimeDecompositionCache* seed :
             {&empty, &built, &counted, &foreign}) {
            sflint::Fmpz seeded;
            seed_hits.events = 0;
            assert(silex::detail::relation_search::nth_ideal_bound(
                    seeded, order, &diagnostics, seed));
            assert(sflint::fmpz_equal(sflint::FmpzConstRef(seeded),
                                      sflint::FmpzConstRef(expected)));
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
            // The fully decomposed cache is actually read.
            assert(seed != &built || seed_hits.events > 0);
#endif
        }
    }
    return 0;
}

}  // namespace

int main() {
    return test_exact_working_bounds_and_order_scoped_cache() != 0 ||
                   test_degree_one_and_failed_build_preservation() != 0 ||
                   test_producer_cache_matches_fresh_bf_evaluation() != 0 ||
                   test_restart_bound_progression() != 0 ||
                   test_discriminant_minus_three_exact_plan() != 0 ||
                   test_discriminant_minus_three_analytic_bound_cap() != 0 ||
                   test_quadratic_nth_suitable_ideal_matches_reference() != 0 ||
                   test_quadratic_working_bound_floor_matches_reference() !=
                           0 ||
                   test_discriminant_minus_four_plan_uses_floor() != 0 ||
                   test_radicand_plan_declines_lift_from_two_to_the_seventeen() !=
                           0 ||
                   test_nth_ideal_bound_seeded_by_decomposition_cache() !=
                           0 ||
                   test_equation_order_index_from_discriminants() != 0 ||
                   test_equation_order_index_fallback_on_nonmonic_polynomial() !=
                           0 ||
                   test_nonindex_residue_degree_routes_agree() != 0
            ? 1
            : 0;
}
